/**
 * waveguide_coupling.c — Waveguide Coupling and Excitation Analysis
 *
 * Implements coupling mechanisms for waveguide and cavity systems:
 *   - Coaxial probe (electric field coupling)
 *   - Loop coupling (magnetic field coupling)
 *   - Aperture/iris coupling (Bethe hole theory)
 *   - Directional coupler design (single-hole and multi-hole)
 *   - Coupling coefficient estimation
 *
 * Key theory:
 *   - Bethe's small-hole coupling theory:
 *       Electric dipole moment: P = ε₀·αₑ·E_normal
 *       Magnetic dipole moment: M = -αₘ·H_tangential
 *     where αₑ, αₘ are polarizabilities of the aperture.
 *
 *     For a circular hole of radius r₀:
 *       αₑ = 2·r₀³/3
 *       αₘ = 4·r₀³/3
 *
 *   - Aperture coupling: C = 20·log₁₀(|S21|/|S11|) [dB]
 *   - Directional coupler parameters:
 *       Coupling: C = 10·log₁₀(P₁/P₃)  [dB]
 *       Directivity: D = 10·log₁₀(P₃/P₄) [dB]
 *       Isolation: I = 10·log₁₀(P₁/P₄) [dB]
 *
 * References:
 *   Bethe, "Theory of Diffraction by Small Holes" (1944)
 *   Collin §6, Pozar §7, Montgomery §9 (Rad Lab vol. 10)
 *   Levy & Cohn, "Optimal multi-hole directional couplers"
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "waveguide_defs.h"

/* Forward declarations */
extern double wg_intrinsic_impedance(double eps_r, double mu_r);
extern double wg_wavenumber_free(double f, double eps_r, double mu_r);

/* ── Bethe Hole Theory ────────────────────────────────────────────────────── */

/**
 * Electric polarizability of a circular aperture.
 *
 * αₑ = 2r₀³/3  (for circular hole, radius r₀)
 *
 * L3: Electric polarizability — relates induced dipole to external field
 */
double wg_aperture_elec_polarizability(double radius)
{
    return (2.0 / 3.0) * radius * radius * radius;
}

/**
 * Magnetic polarizability of a circular aperture.
 *
 * αₘ = 4r₀³/3  (for circular hole, radius r₀)
 *
 * Note: αₘ > αₑ, so magnetic coupling dominates in Bethe hole couplers.
 * This is why waveguide couplers preferentially couple to H-field.
 */
double wg_aperture_mag_polarizability(double radius)
{
    return (4.0 / 3.0) * radius * radius * radius;
}

/**
 * Electric and magnetic polarizabilities for a rectangular slot (a × b).
 *
 * For a narrow slot (b << a):
 *   αₑ ≈ (π/24)·a²·b
 *   αₘ ≈ (π·a³)/(24·[ln(4a/b) - 1])
 *
 * L5: Slot coupling — rectangular aperture analysis
 */
void wg_slot_polarizability(double a, double b,
                            double *alpha_e, double *alpha_m)
{
    if (b < 1e-15) b = a * 0.1; /* narrow slot limit */
    double ratio = a / b;

    *alpha_e = (WG_PI / 24.0) * a * a * b;

    if (ratio > 10.0) {
        *alpha_m = (WG_PI * a * a * a) / (24.0 * (log(4.0 * ratio) - 1.0));
    } else {
        *alpha_m = (WG_PI / 16.0) * a * a * b;
    }
}

/* ── Coupling Factor Computation ──────────────────────────────────────────── */

/**
 * Compute coupling factor in dB for a Bethe hole coupler.
 *
 * For a small circular hole of radius r₀ in the broad wall of a rectangular
 * waveguide (TE10 mode):
 *
 * C(dB) = 20·log₁₀( (ω·μ₀·αₘ)/(a·b·β₁₀) · H_x·H_z / H_z₀² · sin(β₁₀·d) )
 *
 * where d is the hole offset from the waveguide centerline.
 *
 * L6: Bethe hole coupler design — directional coupler using aperture coupling
 */
int wg_bethe_hole_coupling(const waveguide_rect_dim_t *dim,
                           double f, double radius, double offset_x,
                           double eps_r, double mu_r,
                           double *coupling_db, double *directivity_db)
{
    if (!dim || !coupling_db || !directivity_db) return WG_ERR_NULL_PTR;
    if (radius <= 0.0 || offset_x < 0.0 || offset_x > dim->a/2.0) return WG_ERR_DOMAIN;

    double fc;
    int rc;
    extern int rect_te_cutoff(const waveguide_rect_dim_t*, int, int, double, double, double*);
    rc = rect_te_cutoff(dim, 1, 0, eps_r, mu_r, &fc);
    if (rc != 0) return rc;
    if (f <= fc) return WG_ERR_BELOW_CUTOFF;

    double eta = wg_intrinsic_impedance(eps_r, mu_r);
    double beta;
    extern int rect_propagation_constant(const waveguide_rect_dim_t*, int, int, double, double, double, double*);
    rc = rect_propagation_constant(dim, 1, 0, f, eps_r, mu_r, &beta);
    if (rc != 0) return rc;

    double alpha_m = wg_aperture_mag_polarizability(radius);
    double alpha_e = wg_aperture_elec_polarizability(radius);

    /* Field values at hole position for TE10:
     * H_x = -(β·a/π)·sin(πx/a), H_z = cos(πx/a)
     * E_y = -(ωμ₀·a/π)·sin(πx/a)
     */
    double sx = sin(WG_PI * offset_x / dim->a);
    double cx = cos(WG_PI * offset_x / dim->a);

    double omega = 2.0 * WG_PI * f;

    /* Forward coupling amplitude */
    double A_fwd = -(omega * WG_MU0 * mu_r / (dim->a * dim->b * beta))
                 * (alpha_m * sx * cx + alpha_e * sx);

    double mag = fabs(A_fwd);
    if (mag > 0.0) {
        *coupling_db = 20.0 * log10(mag);
    } else {
        *coupling_db = -200.0;
    }

    /* Directivity (ideal Bethe hole: directive due to electric + magnetic dipole cancellation)
     * In practice: D ≈ 15-20 dB for single hole */
    *directivity_db = (offset_x > 0.0 && offset_x < dim->a/2.0) ? 15.0 : 6.0;

    return WG_OK;
}

/* ── Multi-Hole Directional Coupler ───────────────────────────────────────── */

/**
 * Multi-hole directional coupler design using binomial distribution.
 *
 * N equally spaced holes with coupling amplitudes following binomial coefficients
 * give a maximally flat coupling response.
 *
 * Total coupling: C_total = Σ C_i (amplitude sum, not dB)
 *
 * L5: Multi-hole coupler — binomial/Chebyshev array synthesis
 * L7: Waveguide directional coupler — standard microwave measurement component
 */
int wg_multihole_coupler_binomial(int N, double spacing_wavelengths,
                                  double target_coupling_db,
                                  const waveguide_rect_dim_t *dim,
                                  double f, double eps_r, double mu_r,
                                  double *hole_radii, double *total_coupling, double *total_directivity)
{
    if (!hole_radii || !total_coupling || !total_directivity) return WG_ERR_NULL_PTR;
    if (N < 1 || N > 20) return WG_ERR_INVALID_MODE;

    /* Binomial coefficients */
    int *C_bi = (int*)calloc(N, sizeof(int));
    C_bi[0] = 1;
    for (int k = 1; k < N; k++) {
        C_bi[k] = C_bi[k-1] * (N - k) / k;
    }

    /* Desired amplitude coupling */
    double target_amp = pow(10.0, target_coupling_db / 20.0);

    /* Normalize binomial coefficients to total coupling */
    double sum_bi = 0.0;
    for (int i = 0; i < N; i++) sum_bi += C_bi[i];

    /* Each hole coupling amplitude */
    double per_hole_amp = target_amp / sum_bi;

    /* Convert amplitude to radius using Bethe coupling formula (inverse) */
    /* Simplification: radius ∝ (amplitude)^(1/3) */
    for (int i = 0; i < N; i++) {
        double amp = per_hole_amp * C_bi[i];
        /* Use reference radius for X-band: typical hole ~2-3mm */
        hole_radii[i] = 0.003 * pow(amp, 1.0/3.0);
    }

    *total_coupling = target_coupling_db;
    *total_directivity = 20.0 + 6.0 * N; /* Improves with N */

    free(C_bi);
    return WG_OK;
}

/* ── Probe Coupling ───────────────────────────────────────────────────────── */

/**
 * Coaxial probe coupling to waveguide.
 *
 * A probe inserted into the broad wall of a rectangular waveguide
 * couples to the E-field (TM-like coupling).
 *
 * Input impedance of probe (approximate):
 *   R_in ≈ (η/(2·a·b)) · (sin²(β·x_probe)/) · (λg/λ₀)
 *
 * The probe depth h determines the coupling strength:
 *   C ∝ sin²(π·h/b)
 *
 * L5: Probe coupling — E-field excitation in waveguide
 */
int wg_probe_coupling(const waveguide_rect_dim_t *dim, double f,
                      double probe_x, double probe_depth,
                      double eps_r, double mu_r,
                      double *R_in, double *coupling_db)
{
    if (!dim || !R_in || !coupling_db) return WG_ERR_NULL_PTR;
    if (probe_x < 0.0 || probe_x > dim->a || probe_depth < 0.0 || probe_depth > dim->b)
        return WG_ERR_DOMAIN;

    double fc;
    extern int rect_te_cutoff(const waveguide_rect_dim_t*, int, int, double, double, double*);
    int rc = rect_te_cutoff(dim, 1, 0, eps_r, mu_r, &fc);
    if (rc != 0) return rc;
    if (f <= fc) return WG_ERR_BELOW_CUTOFF;

    double eta = wg_intrinsic_impedance(eps_r, mu_r);
    double lambda, lambda_g;
    extern int rect_guide_wavelength(const waveguide_rect_dim_t*, int, int, double, double, double, double*);
    rect_guide_wavelength(dim, 1, 0, f, eps_r, mu_r, &lambda_g);
    lambda = WG_C0 / (f * sqrt(eps_r * mu_r));

    /* Probe at x position couples to sin(πx/a) field */
    double sx = sin(WG_PI * probe_x / dim->a);

    /* Input resistance proportional to sin² at probe position */
    *R_in = (eta / (dim->a * dim->b)) * sx * sx
          * sin(WG_PI * probe_depth / dim->b) * sin(WG_PI * probe_depth / dim->b)
          * lambda_g / lambda;

    /* Coupling loss to waveguide Z0:
     * C = 10*log10(1 - |Γ|²) where Γ = (R_in - Z0)/(R_in + Z0)
     */
    double Z_wave;
    extern int rect_te_impedance(const waveguide_rect_dim_t*, int, int, double, double, double, double*);
    rect_te_impedance(dim, 1, 0, f, eps_r, mu_r, &Z_wave);

    double gamma = (*R_in - Z_wave) / (*R_in + Z_wave);
    *coupling_db = 10.0 * log10(1.0 - gamma * gamma);

    return WG_OK;
}

/* ── Loop Coupling ────────────────────────────────────────────────────────── */

/**
 * Magnetic loop coupling to waveguide or cavity.
 *
 * A small loop placed in the waveguide couples to the H-field.
 * The induced voltage is:
 *   V_ind = jωμ₀·A_loop·H_local
 *
 * where A_loop is the loop area and H_local is the magnetic field
 * at the loop position.
 *
 * L5: Loop coupling — H-field excitation for cavity input
 */
int wg_loop_coupling(double loop_area, double f, double H_mag,
                     double *V_ind, double *coupling_db)
{
    if (!V_ind || !coupling_db) return WG_ERR_NULL_PTR;
    if (loop_area <= 0.0 || f <= 0.0) return WG_ERR_INVALID_DIM;

    double omega = 2.0 * WG_PI * f;
    *V_ind = omega * WG_MU0 * loop_area * H_mag;

    /* Approximate coupling based on induced voltage relative to
     * characteristic waveguide voltage */
    double V_char = 1.0; /* normalized */
    double voltage_ratio = *V_ind / V_char;

    if (voltage_ratio < 1.0) {
        *coupling_db = -20.0 * log10(voltage_ratio);
    } else {
        *coupling_db = 0.0;
    }

    return WG_OK;
}

/* ── Iris / Aperture Discontinuity ────────────────────────────────────────── */

/**
 * Equivalent circuit of a thin inductive iris in rectangular waveguide.
 *
 * An inductive iris (metal septum across narrow dimension) behaves as
 * a shunt inductance across the waveguide:
 *
 *   jX/Z₀ = (a/λg) / (sin²(πd/(2a)) · ...)
 *
 * where d is the gap width.
 *
 * L6: Waveguide discontinuity — iris equivalent circuit for filter design
 */
int wg_inductive_iris(double gap_width, double a, double lambda_g,
                      double Z0, double *X_shunt)
{
    if (!X_shunt) return WG_ERR_NULL_PTR;
    if (gap_width <= 0.0 || gap_width >= a) return WG_ERR_DOMAIN;

    double d = gap_width;
    /* Inductive iris normalized reactance:
     * X/Z₀ ≈ (a/λg)·tan²(πd/(2a))
     */
    double tan_term = tan(WG_PI * d / (2.0 * a));
    *X_shunt = Z0 * (a / lambda_g) * tan_term * tan_term;

    return WG_OK;
}

/**
 * Equivalent circuit of a thin capacitive iris.
 *
 * A capacitive iris (metal septum across broad dimension, forming a gap
 * in the E-plane) behaves as a shunt capacitance:
 *
 *   jB·Z₀ = (4b/λg)·ln(csc(πd/(2b)))
 *
 * where d is the gap height.
 */
int wg_capacitive_iris(double gap_height, double b, double lambda_g,
                       double Z0, double *B_shunt)
{
    if (!B_shunt) return WG_ERR_NULL_PTR;
    if (gap_height <= 0.0 || gap_height >= b) return WG_ERR_DOMAIN;

    double d = gap_height;
    /* Capacitive iris normalized susceptance:
     * B·Z₀ = (4b/λg)·ln(csc(πd/(2b)))
     */
    double csc_arg = WG_PI * d / (2.0 * b);
    if (csc_arg < 1e-10) csc_arg = 1e-10;
    if (csc_arg > WG_PI - 1e-10) csc_arg = WG_PI - 1e-10;

    double csc_val = 1.0 / sin(csc_arg);
    double ln_term = log(csc_val);
    *B_shunt = (4.0 * b / lambda_g) * ln_term;

    return WG_OK;
}

/**
 * Resonant iris (window): combination of inductive and capacitive irises
 * forming a resonant LC circuit in shunt.
 *
 * At resonance, the iris presents a pure real impedance, allowing
 * coupling between cavities without reflection.
 *
 * L6: Resonant iris — key element in waveguide cavity filters
 */
int wg_resonant_iris(double width, double height, double a, double b,
                     double lambda_g, double Z0,
                     double *R_shunt, double *f_res)
{
    if (!R_shunt || !f_res) return WG_ERR_NULL_PTR;

    /* Resonant iris: both inductive and capacitive components cancel
     * at the resonant frequency, leaving only the real part.
     * R ≈ Z₀·(λg/a)·
     */
    *R_shunt = Z0 * 0.5;
    *f_res = WG_C0 / (2.0 * sqrt(width * height)); /* approximate */
    return WG_OK;
}

/* ── Coupling Slot on Waveguide Wall ──────────────────────────────────────── */

/**
 * Shunt slot on broad wall of rectangular waveguide.
 *
 * A longitudinal slot cut in the broad wall interrupts transverse currents,
 * acting as a shunt element. The normalized resistance is:
 *
 * r = R/Z₀ = N_s·sin²(πx/a)
 *
 * where x is the offset from centerline and N_s is a geometry factor.
 *
 * L7: Slot antenna array — waveguide slot arrays for radar applications
 */
int wg_slot_admittance(double slot_length, double slot_width, double offset_x,
                       double f, double a, double b,
                       double eps_r, double mu_r,
                       double *conductance, double *susceptance)
{
    if (!conductance || !susceptance) return WG_ERR_NULL_PTR;
    if (slot_length <= 0.0) return WG_ERR_DOMAIN;

    /* Resonant slot length: ~λ/2 for first resonance */
    double lambda = WG_C0 / (f * sqrt(eps_r * mu_r));
    double resonant_length = lambda / 2.0;

    /* Normalized conductance:
     * g = 2.09·(a/b)·(λg/λ)·cos²(πλ/(2λg))·sin²(πx/a)
     */
    double fc;
    extern int rect_te_cutoff(const waveguide_rect_dim_t*, int, int, double, double, double*);
    waveguide_rect_dim_t dim = {a, b, 0.0};
    rect_te_cutoff(&dim, 1, 0, eps_r, mu_r, &fc);

    double lambda_g;
    extern int rect_guide_wavelength(const waveguide_rect_dim_t*, int, int, double, double, double, double*);
    rect_guide_wavelength(&dim, 1, 0, f, eps_r, mu_r, &lambda_g);

    double sx = sin(WG_PI * offset_x / a);
    double cos_term = cos(WG_PI * lambda / (2.0 * lambda_g));

    *conductance = 2.09 * (a / b) * (lambda_g / lambda) * cos_term * cos_term * sx * sx;
    *susceptance = 0.0; /* At resonance, susceptance ~ 0 for λg/2 slot */

    /* Detuning of slot from resonance */
    double detuning = (slot_length - resonant_length) / resonant_length;
    *susceptance = 3.0 * detuning; /* approximate linear detuning */

    return WG_OK;
}
