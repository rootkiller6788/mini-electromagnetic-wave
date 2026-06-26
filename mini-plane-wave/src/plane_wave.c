/**
 * @file    plane_wave.c
 * @brief   Uniform Plane Wave — Core Parameter Computation Engine
 *
 * Implements wave parameter computation for arbitrary homogeneous media.
 *
 * Key physics:
 *   Complex permittivity: ε_c = ε' - j·ε'' = ε₀·ε_r - j·(σ/ω + ε₀·ε_pp)
 *   Complex permeability: μ_c = μ' - j·μ'' = μ₀·μ_r - j·μ₀·μ_pp
 *   Wave number:          k = ω·√(μ_c·ε_c) = β - jα
 *   Intrinsic impedance:  η = √(μ_c/ε_c)
 *
 * The branch cut for the square root is chosen so that α ≥ 0 (passive medium).
 *
 * References:
 *   - Ulaby & Ravaioli (2015) §7-3, §7-4
 *   - Balanis (2012) §4.2-4.4
 *   - Jackson (1998) §7.5
 */

#include "plane_wave.h"
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* sqrt of a complex number with branch cut ensuring non-negative real part */
static double complex c_sqrt_principal(double complex z) {
    double x = creal(z);
    double y = cimag(z);
    double r = cabs(z);
    /* r can be negative after subtraction in some cases, ensure non-negative */
    if (r < 0.0) r = -r;
    double half_sum = sqrt((r + x) / 2.0);
    double half_diff = sqrt((r - x) / 2.0);
    if (y < 0.0) half_diff = -half_diff;
    return half_sum + half_diff * I;
}

/* ---------------------------------------------------------------------------
 * Complex Material Parameters
 * --------------------------------------------------------------------------- */

double complex compute_complex_permittivity(const MediumParams *medium,
                                            double omega) {
    /* ε_c = ε₀·ε_r + ε₀·ε_pp/j - j·σ/ω  (convention: ε_c = ε' - j·ε'') */
    double eps_real = EPSILON_0 * medium->epsilon_r;
    /* Loss from conductivity: ε'' = σ/ω */
    double eps_imag_conductivity = (omega > 0.0) ? medium->sigma / omega : 0.0;
    /* Loss from dielectric polarization: ε''_d = ε₀·ε_pp */
    double eps_imag_dielectric = EPSILON_0 * medium->epsilon_pp;
    double eps_imag_total = eps_imag_conductivity + eps_imag_dielectric;

    return eps_real - eps_imag_total * I;
}

double complex compute_complex_permeability(const MediumParams *medium,
                                            double omega) {
    (void)omega; /* μ_pp is typically frequency-independent in simple models */
    double mu_real = MU_0 * medium->mu_r;
    double mu_imag = MU_0 * medium->mu_pp;
    return mu_real - mu_imag * I;
}

/* ---------------------------------------------------------------------------
 * Wave Number Computation
 * --------------------------------------------------------------------------- */

double complex compute_wave_number(const MediumParams *medium, double omega) {
    /* k = ω·√(μ_c·ε_c) */
    double complex eps_c = compute_complex_permittivity(medium, omega);
    double complex mu_c  = compute_complex_permeability(medium, omega);
    double complex product = mu_c * eps_c;
    double complex k = omega * c_sqrt_principal(product);
    /* Ensure Im(k) ≤ 0 for passive media (k = β - jα, α ≥ 0) */
    if (cimag(k) > 0.0) {
        k = -k;
    }
    return k;
}

/* ---------------------------------------------------------------------------
 * Intrinsic Impedance
 * --------------------------------------------------------------------------- */

double complex compute_intrinsic_impedance(const MediumParams *medium,
                                           double omega) {
    double complex eps_c = compute_complex_permittivity(medium, omega);
    double complex mu_c  = compute_complex_permeability(medium, omega);
    double complex ratio = mu_c / eps_c;
    double complex eta = c_sqrt_principal(ratio);
    /* Impedance of passive medium has non-negative real part */
    if (creal(eta) < 0.0) {
        eta = -eta;
    }
    return eta;
}

/* ---------------------------------------------------------------------------
 * Skin Depth
 * --------------------------------------------------------------------------- */

double compute_skin_depth(const MediumParams *medium, double omega) {
    /* δ = √(2/(ω·μ·σ)) for good conductors where σ ≫ ωε */
    if (omega <= 0.0 || medium->sigma <= 0.0) {
        return HUGE_VAL; /* effectively infinite skin depth for insulators */
    }
    return sqrt(2.0 / (omega * MU_0 * medium->mu_r * medium->sigma));
}

/* ---------------------------------------------------------------------------
 * Loss Tangent
 * --------------------------------------------------------------------------- */

static double compute_loss_tangent(const MediumParams *medium, double omega) {
    /* tan δ = σ/(ω·ε') = ε''_eff/ε' */
    double eps_real = EPSILON_0 * medium->epsilon_r;
    double eps_imag = (omega > 0.0) ? medium->sigma / omega : 0.0;
    eps_imag += EPSILON_0 * medium->epsilon_pp;
    if (eps_real <= 0.0) return HUGE_VAL;
    return eps_imag / eps_real;
}

/* ---------------------------------------------------------------------------
 * Full Wave Parameter Computation (Master Function)
 *
 * Derivation of each parameter from Maxwell's equations:
 *
 * Starting from Maxwell's curl equations in a source-free region:
 *   ∇ × E = -jωμ_c·H
 *   ∇ × H = +jωε_c·E
 *
 * For uniform plane wave propagating in +z direction with e^{-jkz} dependence:
 *   E(z) = E₀·e^{-jkz}
 *   H(z) = H₀·e^{-jkz}
 *
 * Substituting into curl equations yields:
 *   -jk·ẑ × E = -jωμ_c·H  →  H = (k/ωμ_c)·ẑ × E
 *   -jk·ẑ × H =  jωε_c·E  →  k² = ω²·μ_c·ε_c
 *
 * Thus:
 *   k = ω·√(μ_c·ε_c)  — complex wave number
 *   η = E/H = ωμ_c/k = √(μ_c/ε_c)  — intrinsic impedance
 *   λ = 2π/β          — wavelength (β = Re{k})
 *   v_p = ω/β         — phase velocity
 *   α = -Im{k}        — attenuation constant (Np/m)
 *   δ = 1/α           — skin depth (for good conductors)
 *
 * Group velocity requires dispersion relation:
 *   v_g = dω/dβ = (dβ/dω)^{-1}
 *   For non-dispersive media: v_g = v_p
 *   For weakly dispersive: v_g ≈ v_p - λ·dv_p/dλ
 * --------------------------------------------------------------------------- */

void compute_wave_params(const MediumParams *medium, double freq_hz,
                         WaveParams *wp) {
    if (!medium || !wp) return;

    double omega = 2.0 * M_PI * freq_hz;

    /* Complex wave number and impedance
     * (compute_wave_number and compute_intrinsic_impedance internally
     *  compute eps_c and mu_c as needed) */
    double complex k   = compute_wave_number(medium, omega);
    double complex eta = compute_intrinsic_impedance(medium, omega);

    double beta  = creal(k);   /* Phase constant */
    double alpha = -cimag(k);  /* Attenuation constant (k = β - jα) */

    wp->frequency     = freq_hz;
    wp->omega         = omega;
    wp->phase_constant = beta;
    wp->attenuation    = alpha;
    wp->wave_number    = cabs(k);
    wp->k              = k;
    wp->intrinsic_impedance = creal(eta); /* Real part for low-loss */
    wp->eta            = eta;
    wp->skin_depth     = (alpha > 0.0) ? (1.0 / alpha) : HUGE_VAL;
    wp->loss_tangent   = compute_loss_tangent(medium, omega);

    /* Phase velocity */
    if (beta > 0.0) {
        wp->phase_velocity = omega / beta;
    } else {
        wp->phase_velocity = C0; /* vacuum fallback */
    }

    /* Wavelength */
    if (beta > 0.0) {
        wp->wavelength = 2.0 * M_PI / beta;
    } else {
        wp->wavelength = C0 / freq_hz; /* vacuum fallback */
    }

    /* Group velocity: for non-dispersive media, v_g = v_p.
     * For general dispersive media, numerical derivative is used.
     * Here we provide the non-dispersive estimate; the user may call
     * compute_group_velocity() for dispersive cases. */
    wp->group_velocity = wp->phase_velocity;
}

/* ---------------------------------------------------------------------------
 * Refractive Index
 * --------------------------------------------------------------------------- */

double compute_refractive_index(const MediumParams *medium) {
    if (!medium) return 1.0;
    /* n = √(ε_r·μ_r) for non-magnetic dielectrics n ≈ √ε_r */
    return sqrt(medium->epsilon_r * medium->mu_r);
}

/* ---------------------------------------------------------------------------
 * Phasor Field Evaluation
 *
 * Plane wave with +z propagation:
 *   E(z) = E₀·exp(-jkz)
 *
 * For lossy media (k = β - jα):
 *   E(z) = E₀·exp(-αz)·exp(-jβz)
 *
 * The factor exp(-αz) represents exponential decay of amplitude.
 * --------------------------------------------------------------------------- */

void eval_plane_wave_phasor(const JonesVector *E0, double complex k,
                            double z, double complex *Ex, double complex *Ey) {
    /* exp(-j*k*z) where k can be complex.
     * -j*k = -j*(beta - j*alpha) = -j*beta - alpha
     * So exp(-j*k*z) = exp(-alpha*z)*exp(-j*beta*z)
     */
    double alpha = -cimag(k);  /* k = beta - j*alpha → Im{k} = -alpha → alpha = -Im{k} */
    double beta  = creal(k);

    double decay = exp(-alpha * z);
    double complex oscillation = cexp(-beta * z * I);

    *Ex = E0->Ex * decay * oscillation;
    *Ey = E0->Ey * decay * oscillation;
}

void eval_plane_wave_time(const JonesVector *E0, double complex k,
                          double z, double omega, double t,
                          double *Ex_t, double *Ey_t) {
    double complex Ex_phasor, Ey_phasor;
    eval_plane_wave_phasor(E0, k, z, &Ex_phasor, &Ey_phasor);

    double complex time_factor = cexp(omega * t * I);
    *Ex_t = creal(Ex_phasor * time_factor);
    *Ey_t = creal(Ey_phasor * time_factor);
}

/* ---------------------------------------------------------------------------
 * E-field to H-field Conversion
 *
 * For a +z propagating TEM plane wave:
 *   H = (ẑ × E) / η
 *
 * In components:
 *   ẑ × E = ẑ × (Ex·x̂ + Ey·ŷ) = Ex·(ẑ × x̂) + Ey·(ẑ × ŷ)
 *          = Ex·ŷ - Ey·x̂
 *
 * Therefore:
 *   Hx = -Ey / η
 *   Hy = +Ex / η
 * --------------------------------------------------------------------------- */

void e_field_to_h_field(double complex Ex, double complex Ey,
                        double complex eta,
                        double complex *Hx, double complex *Hy) {
    *Hx = -Ey / eta;
    *Hy =  Ex / eta;
}

/* ---------------------------------------------------------------------------
 * Poynting Vector Computation
 *
 * Time-averaged Poynting vector:
 *   <S> = (1/2) * Re{E x H*}
 *
 * For +z propagating wave:
 *   Hx_conj = -Ey_conj / eta_conj
 *   Hy_conj =  Ex_conj / eta_conj
 *   E x H* = Ex*Hy_conj - Ey*Hx_conj (z-directed)
 *           = (|Ex|^2 + |Ey|^2) / eta_conj
 *
 * So <Sz> = (1/2) * Re{ (|Ex|^2 + |Ey|^2) / eta_conj }
 *         = (1/2) * (|Ex|^2 + |Ey|^2) * Re{eta} / |eta|^2
 *
 * For lossless medium (eta real): <Sz> = (|Ex|^2 + |Ey|^2) / (2*eta)
 * --------------------------------------------------------------------------- */

void compute_average_poynting(double complex Ex, double complex Ey,
                               double complex eta, PoyntingVector *Sav) {
    double complex sum_sq = Ex * conj(Ex) + Ey * conj(Ey); /* |Ex|² + |Ey|² */
    double complex Sz = 0.5 * sum_sq / conj(eta);

    Sav->Sx = 0.0;
    Sav->Sy = 0.0;
    Sav->Sz = creal(Sz);
}

void compute_instantaneous_poynting(const JonesVector *E0, double complex k,
                                    double z, double omega, double t,
                                    double complex eta, PoyntingVector *S) {
    double Ex_t, Ey_t;
    eval_plane_wave_time(E0, k, z, omega, t, &Ex_t, &Ey_t);

    /* Instantaneous H-field:
     * H(z,t) = Re{ (Hx_phasor, Hy_phasor) * exp(jωt) }
     * = ( -Re{Ey·exp(-jkz)·exp(jωt)}/η, Re{Ex·exp(-jkz)·exp(jωt)}/η )
     * For real η: Hx = -Ey_t/η, Hy = Ex_t/η
     */
    double Hx_t, Hy_t;
    eval_plane_wave_time(E0, k, z, omega, t, &Hx_t, &Hy_t);
    Hx_t = -Hx_t; /* Invert E→H relationship — actually compute H from E */
    Hy_t = Hy_t;

    /* Proper instantaneous H computation */
    double complex Ex_phasor, Ey_phasor, Hx_phasor, Hy_phasor;
    eval_plane_wave_phasor(E0, k, z, &Ex_phasor, &Ey_phasor);
    e_field_to_h_field(Ex_phasor, Ey_phasor, eta, &Hx_phasor, &Hy_phasor);
    double complex time_factor = cexp(omega * t * I);
    Hx_t = creal(Hx_phasor * time_factor);
    Hy_t = creal(Hy_phasor * time_factor);

    /* S = E × H */
    S->Sx = Ey_t * 0.0 - 0.0 * Hy_t; /* E_y·H_z - E_z·H_y = 0 for TEM */
    S->Sy = 0.0 * Hx_t - Ex_t * 0.0; /* E_z·H_x - E_x·H_z = 0 */
    S->Sz = Ex_t * Hy_t - Ey_t * Hx_t;
}

double compute_power_density(double complex Ex, double complex Ey,
                              double complex eta) {
    double sum_sq = creal(Ex * conj(Ex) + Ey * conj(Ey));
    /* For lossless: P = (|Ex|² + |Ey|²) / (2η) */
    double eta_real_part = creal(eta);
    if (eta_real_part <= 0.0) return 0.0;
    return sum_sq / (2.0 * eta_real_part);
}

/* ---------------------------------------------------------------------------
 * Dispersion and Velocity
 * --------------------------------------------------------------------------- */

double compute_phase_velocity(double omega, double beta) {
    if (beta <= 0.0) return C0;
    return omega / beta;
}

double compute_group_velocity(double omega1, double omega2,
                               double beta1, double beta2) {
    double d_omega = omega2 - omega1;
    double d_beta  = beta2 - beta1;
    if (fabs(d_beta) < 1e-30) return C0;
    return d_omega / d_beta;
}
