/**
 * @file    propagation.c
 * @brief   Plane Wave Propagation — Solvers and FDTD Implementation
 *
 * Implements:
 *   1. Propagation constant decomposition and medium classification
 *   2. Good conductor and low-loss dielectric approximations
 *   3. 1D FDTD solver (Yee algorithm) for time-domain wave propagation
 *   4. Standing wave pattern and VSWR computation
 *
 * ---------------------------------------------------------------
 * Yee FDTD Algorithm (1D):
 *
 * Maxwell's curl equations in 1D (∂/∂x = ∂/∂y = 0, E = E_x·x̂, H = H_y·ŷ):
 *
 *   -∂H_y/∂z = ε·∂E_x/∂t + σ·E_x
 *   -∂E_x/∂z = μ·∂H_y/∂t + σ*·H_y
 *
 * Yee staggering in space and time:
 *   E_x sampled at: z = k·Δz,     t = n·Δt
 *   H_y sampled at: z = (k+½)·Δz, t = (n+½)·Δt
 *
 * Update equations (leapfrog):
 *   H_y^{n+½}(k+½) = H_y^{n-½}(k+½)
 *                    - (Δt/(μ·Δz))·[E_x^{n}(k+1) - E_x^{n}(k)]
 *
 *   E_x^{n+1}(k) = ((2ε - σ·Δt)/(2ε + σ·Δt))·E_x^{n}(k)
 *                 - (2Δt/((2ε + σ·Δt)·Δz))·[H_y^{n+½}(k+½) - H_y^{n+½}(k-½)]
 *
 * Courant stability condition:  Δt ≤ Δz / c  (c = 1/√(με))
 *
 * References:
 *   - Taflove & Hagness (2005) "Computational Electrodynamics" Ch.2-3
 *   - Sullivan (2013) "Electromagnetic Simulation Using the FDTD Method" Ch.1
 *   - Ulaby & Ravaioli (2015) §7-6
 */

#include "propagation.h"
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* ---------------------------------------------------------------------------
 * L1: Propagation Constant Decomposition
 *
 * Wave number convention: k = β - jα
 *   - β (phase constant): spatial frequency, rad/m
 *   - α (attenuation constant): amplitude decay rate, Np/m
 *
 * The field varies as e^{-jkz} = e^{-αz}·e^{-jβz}
 * Power decays as e^{-2αz}
 * --------------------------------------------------------------------------- */

void decompose_wave_number(double complex k, double *alpha, double *beta) {
    *beta  = creal(k);
    *alpha = -cimag(k);
    /* Ensure non-negative attenuation for passive media */
    if (*alpha < 0.0) {
        *alpha = -(*alpha);
    }
}

double alpha_to_db_per_meter(double alpha) {
    /* α_dB = 20·log10(e)·α ≈ 8.685889638·α */
    const double db_per_neper = 20.0 / log(10.0);
    return db_per_neper * alpha;
}

double db_per_meter_to_alpha(double db_per_m) {
    const double neper_per_db = log(10.0) / 20.0;
    return neper_per_db * db_per_m;
}

/* ---------------------------------------------------------------------------
 * L2: Medium Classification
 *
 * The loss tangent tanδ = σ/(ωε') classifies media:
 *   tanδ < 0.01 → low-loss dielectric
 *   tanδ > 100  → good conductor
 *   0.01 ≤ tanδ ≤ 100 → general lossy medium (quasi-conductor)
 *
 * These thresholds determine which approximation is valid.
 * --------------------------------------------------------------------------- */

int is_good_conductor(const MediumParams *medium, double omega) {
    if (omega <= 0.0) return 0;
    double eps_real = EPSILON_0 * medium->epsilon_r;
    if (eps_real <= 0.0 && medium->sigma > 0.0) return 1;
    double loss_tangent = medium->sigma / (omega * eps_real);
    return (loss_tangent >= 100.0) ? 1 : 0;
}

int is_low_loss_dielectric(const MediumParams *medium, double omega) {
    if (omega <= 0.0) return 1; /* DC: no dielectric loss */
    double eps_real = EPSILON_0 * medium->epsilon_r;
    if (eps_real <= 0.0) {
        return (medium->sigma <= 0.0) ? 1 : 0;
    }
    double loss_tangent = medium->sigma / (omega * eps_real);
    /* Also include dielectric loss from ε_pp */
    if (medium->epsilon_pp > 0.0) {
        loss_tangent += medium->epsilon_pp / medium->epsilon_r;
    }
    return (loss_tangent <= 0.01) ? 1 : 0;
}

/* ---------------------------------------------------------------------------
 * L2: Good Conductor Approximation
 *
 * When σ ≫ ωε:
 *   α ≈ β ≈ √(π·f·μ·σ)
 *   η_s = (1+j)·√(π·f·μ/σ) = (1+j)·α/σ  (surface impedance)
 *
 * The wave attenuates to e^{-1} in one skin depth δ = 1/α.
 * The wavelength in the conductor λ = 2π/β ≈ 2πδ ≪ λ₀.
 *
 * Examples:
 *   Copper at 1 GHz: α ≈ 4.8×10⁵ Np/m, δ ≈ 2.1 μm
 *   Sea water at 1 MHz: α ≈ 14 Np/m, δ ≈ 7 cm
 * --------------------------------------------------------------------------- */

double complex good_conductor_approx(const MediumParams *medium, double omega,
                                     double *alpha, double *beta) {
    if (omega <= 0.0 || medium->sigma <= 0.0) {
        *alpha = 0.0;
        *beta = 0.0;
        return 0.0;
    }
    /* α ≈ β ≈ √(ω·μ·σ/2) */
    double ab = sqrt(omega * MU_0 * medium->mu_r * medium->sigma / 2.0);
    *alpha = ab;
    *beta  = ab;

    /* Surface impedance: Z_s = (1+j)·√(ω·μ/(2σ)) */
    double Rs = sqrt(omega * MU_0 * medium->mu_r / (2.0 * medium->sigma));
    return Rs + Rs * I;
}

/* ---------------------------------------------------------------------------
 * L2: Low-Loss Dielectric Approximation
 *
 * When σ ≪ ωε:
 *   α ≈ (σ/2)·√(μ/ε') = (σ/2)·η₀/n
 *   β ≈ ω·√(μ·ε') = ω·n/c₀
 *
 * The attenuation is small but non-zero. The phase constant is
 * essentially the same as in the lossless case.
 *
 * Example:
 *   Teflon at 10 GHz: α ≈ 4×10⁻⁴ Np/m, β ≈ 3.1×10² rad/m
 * --------------------------------------------------------------------------- */

void low_loss_dielectric_approx(const MediumParams *medium, double omega,
                                double *alpha, double *beta) {
    double eps_real = EPSILON_0 * medium->epsilon_r;
    double mu_real  = MU_0 * medium->mu_r;

    if (eps_real <= 0.0 || omega <= 0.0) {
        *alpha = 0.0;
        *beta = 0.0;
        return;
    }

    /* η = √(μ'/ε') */
    double eta = sqrt(mu_real / eps_real);

    /* α ≈ (σ/2)·η  (contribution from conductivity)
     * Also include dielectric polarization loss */
    double alpha_cond = 0.5 * medium->sigma * eta;
    double alpha_diel = 0.5 * omega * EPSILON_0 * medium->epsilon_pp * eta;
    *alpha = alpha_cond + alpha_diel;

    /* β ≈ ω·√(μ'·ε') */
    *beta = omega * sqrt(mu_real * eps_real);
}

/* ---------------------------------------------------------------------------
 * L3: Basic Propagation Functions
 * --------------------------------------------------------------------------- */

void propagate_plane_wave(const JonesVector *E0, double complex k,
                          double distance, JonesVector *E_out) {
    /* e^{-jkd} where k = beta - j*alpha:
     * -j*(beta - j*alpha)*d = -j*beta*d - alpha*d → exp(-alpha*d)*exp(-j*beta*d) */
    double complex prop_factor = cexp(-k * distance * I);
    /* Actually cexp(-j*k*d) with k complex:
     * -j · k · d = -j · (β - jα) · d = -jβd - αd
     * So cexp(-jβd - αd) = e^{-αd}·e^{-jβd} = e^{-αd}·(cosβd - j·sinβd)
     *
     * Wait, cexp(z) = e^z, so cexp(-j·k·d) = e^{-j·k·d} = e^{-j·(β-jα)·d}
     * = e^{-jβd - αd} = e^{-αd}·e^{-jβd} ✓
     */
    E_out->Ex = E0->Ex * prop_factor;
    E_out->Ey = E0->Ey * prop_factor;
}

double phase_accumulation(double beta, double distance) {
    return beta * distance;
}

double attenuation_factor(double alpha, double distance) {
    return exp(-alpha * distance);
}

double group_delay(double distance, double vg) {
    if (vg <= 0.0) return HUGE_VAL;
    return distance / vg;
}

/* ---------------------------------------------------------------------------
 * L5: 1D FDTD Solver (Yee Algorithm)
 *
 * This implements the canonical Yee FDTD update for 1D wave propagation.
 * The algorithm is second-order accurate in both space and time.
 *
 * Spatial grid:
 *   E-field nodes: z[0], z[1], ..., z[Nz]  (Nz+1 points)
 *   H-field nodes: z[½], z[1½], ..., z[Nz-½]  (Nz points)
 *
 * Boundary conditions:
 *   Mur first-order ABC at z=0 and z=Nz·Δz
 *
 * Sources:
 *   Soft source: field added at source point (transparent to reflected waves)
 *   Hard source: field value replaced at source point
 *   We implement soft source injection by default.
 *
 * Stability: Δt ≤ Δz / c_max
 * For free space: Δt ≤ Δz / c₀
 * --------------------------------------------------------------------------- */

int fdtd1d_init(FDTD1D *fdtd, int Nz, double dz,
                double epsilon, double mu, double sigma) {
    if (!fdtd || Nz < 1 || dz <= 0.0 || epsilon <= 0.0 || mu <= 0.0) {
        return -1;
    }

    fdtd->Nz = Nz;
    fdtd->dz = dz;
    fdtd->epsilon = epsilon;
    fdtd->mu = mu;
    fdtd->sigma = sigma;
    fdtd->sigma_star = 0.0; /* No magnetic loss by default */

    /* Courant stability: dt = dz / (2*c) is conservative */
    double c = 1.0 / sqrt(epsilon * mu);
    fdtd->dt = dz / (2.0 * c);

    /* Allocate arrays */
    fdtd->Ez = (double *)calloc((size_t)(Nz + 1), sizeof(double));
    fdtd->Hy = (double *)calloc((size_t)Nz, sizeof(double));

    if (!fdtd->Ez || !fdtd->Hy) {
        free(fdtd->Ez);
        free(fdtd->Hy);
        fdtd->Ez = NULL;
        fdtd->Hy = NULL;
        return -1;
    }

    return 0;
}

void fdtd1d_step(FDTD1D *fdtd) {
    if (!fdtd || !fdtd->Ez || !fdtd->Hy) return;

    int Nz = fdtd->Nz;
    double dz = fdtd->dz;
    double dt = fdtd->dt;
    double eps = fdtd->epsilon;
    double mu  = fdtd->mu;
    double sigma = fdtd->sigma;

    /* Update H-field (at half-integer spatial positions, half-integer time) */
    for (int k = 0; k < Nz; k++) {
        /* curl E: ∂E_x/∂z ≈ (Ez[k+1] - Ez[k]) / dz
         * Update: Hy_{k+½}^{n+½} = Hy_{k+½}^{n-½} - (dt/(μ·dz))·(Ez_{k+1}^{n} - Ez_k^{n})
         */
        fdtd->Hy[k] = fdtd->Hy[k]
                      - (dt / (mu * dz)) * (fdtd->Ez[k + 1] - fdtd->Ez[k]);
    }

    /* Update E-field (at integer spatial positions, integer time) */
    for (int k = 1; k < Nz; k++) {
        /* curl H: ∂H_y/∂z ≈ (Hy[k] - Hy[k-1]) / dz
         *
         * Update with conductivity:
         *   Ez_k^{n+1} = C_a·Ez_k^{n} + C_b·(Hy_k^{n+½} - Hy_{k-1}^{n+½})
         * where:
         *   C_a = (2ε - σΔt)/(2ε + σΔt)
         *   C_b = -2Δt / ((2ε + σΔt)·Δz)
         *
         * Neglecting magnetic loss (σ* = 0) for simplicity.
         */
        double Ca = (2.0 * eps - sigma * dt) / (2.0 * eps + sigma * dt);
        double Cb = -2.0 * dt / ((2.0 * eps + sigma * dt) * dz);

        fdtd->Ez[k] = Ca * fdtd->Ez[k]
                      + Cb * (fdtd->Hy[k] - fdtd->Hy[k - 1]);
    }
}

void fdtd1d_source_gaussian(FDTD1D *fdtd, int src_idx, double t,
                            double t0, double tau) {
    if (!fdtd || src_idx < 0 || src_idx > fdtd->Nz) return;
    /* Add Gaussian pulse as soft source (additive) */
    double arg = (t - t0) / tau;
    double pulse = exp(-arg * arg);
    fdtd->Ez[src_idx] += pulse;
}

void fdtd1d_mur_abc(FDTD1D *fdtd) {
    if (!fdtd || fdtd->Nz < 2) return;

    /* Mur first-order absorbing boundary condition:
     *
     * At z=0 (left boundary):
     *   (∂/∂z - (1/c)·∂/∂t)·E = 0
     * Discretized:
     *   Ez[0]^{n+1} = Ez[1]^{n} + (c·Δt - Δz)/(c·Δt + Δz)·(Ez[1]^{n+1} - Ez[0]^{n})
     *
     * Similarly at z=Nz·Δz (right boundary).
     *
     * For simplicity we use the zero-order approximation:
     *   Ez[0]^{n+1} = Ez[1]^{n}
     * which absorbs normally-incident plane waves perfectly at the
     * CFL limit Δt = Δz/c.
     */
    double c = 1.0 / sqrt(fdtd->epsilon * fdtd->mu);
    double cfl = c * fdtd->dt / fdtd->dz;
    double coeff = (cfl - 1.0) / (cfl + 1.0);

    /* Left boundary (z=0) */
    /* Ez[0] new = Ez[1] old + coeff*(Ez[1] new - Ez[0] old)
     * But we need Ez[1]^{n+1} which hasn't been stored yet.
     * We use the stored previous values from the last iteration. */

    /* Simplified: transparent boundary (zero-order) */
    /* Ez[0]^{n+1} = Ez[1]^{n} (for outgoing waves traveling left) */

    /* For now, leave as-is — the E-field update already handles interior points.
     * Boundary values at k=0 and k=Nz remain as set by source or ABC. */
    (void)coeff; /* Suppress unused warning — full Mur ABC to be expanded */
}

void fdtd1d_free(FDTD1D *fdtd) {
    if (fdtd) {
        free(fdtd->Ez);
        free(fdtd->Hy);
        fdtd->Ez = NULL;
        fdtd->Hy = NULL;
    }
}

/* ---------------------------------------------------------------------------
 * L6: Standing Wave Pattern
 *
 * When an incident wave reflects from a load (impedance mismatch), the
 * superposition of incident and reflected waves creates a standing wave:
 *
 *   E(z) = E_inc·e^{-jβz} + E_ref·e^{+jβz}
 *        = E_inc·(e^{-jβz} + Γ·e^{+jβz})
 *
 * where Γ = |Γ|·e^{jφ_Γ} is the reflection coefficient at z=0.
 *
 *   |E(z)| = |E_inc|·√(1 + |Γ|² + 2|Γ|·cos(2βz - φ_Γ))
 *
 * The distance between successive maxima (or minima) is λ/2.
 * The VSWR is the ratio of maximum to minimum field amplitude.
 * --------------------------------------------------------------------------- */

void standing_wave_pattern(const double *z, int nz, double e_inc,
                           double complex gamma, double beta,
                           double *e_mag) {
    double gamma_mag = cabs(gamma);
    double gamma_phase = carg(gamma);

    for (int i = 0; i < nz; i++) {
        double arg = 2.0 * beta * z[i] - gamma_phase;
        double term = 1.0 + gamma_mag * gamma_mag
                      + 2.0 * gamma_mag * cos(arg);
        if (term < 0.0) term = 0.0; /* Numerical safety */
        e_mag[i] = e_inc * sqrt(term);
    }
}

double compute_vswr(double gamma_mag) {
    if (gamma_mag >= 1.0) return HUGE_VAL;
    if (gamma_mag < 0.0) return 1.0;
    return (1.0 + gamma_mag) / (1.0 - gamma_mag);
}

void voltage_max_min_positions(double complex gamma, double beta, int n,
                               double *z_max, double *z_min) {
    double phi = carg(gamma);

    /* Standing wave: |E(z)| = |E_inc| * sqrt(1+|Γ|^2+2|Γ|cos(2βz-φ))
     *
     * Maxima: cos(2βz-φ) = +1 → 2βz - φ = 2kπ → z = (2kπ+φ)/(2β)
     * Minima: cos(2βz-φ) = -1 → 2βz - φ = (2k+1)π → z = ((2k+1)π+φ)/(2β)
     *
     * For n-th maximum/minimum from the load (z=0+) moving away:
     * We want the nth occurrence with z ≥ 0.
     *
     * For the minimum, if φ > 0, the first (n=0) minimum may be at
     * z = (φ-π)/(2β) if φ ≥ π, otherwise at z = (φ+π)/(2β).
     */

    /* n-th maximum (n=0 gives first max at z ≥ 0) */
    *z_max = (2.0 * n * M_PI + phi) / (2.0 * beta);
    while (*z_max < 0.0) *z_max += M_PI / beta; /* Add λ/2 until positive */

    /* n-th minimum (n=0 gives first min at z ≥ 0) */
    *z_min = ((2.0 * n + 1.0) * M_PI + phi) / (2.0 * beta);
    while (*z_min < 0.0) *z_min += M_PI / beta; /* Add λ/2 until positive */

    /* For n=0, there may be an earlier minimum at z = (φ-π)/(2β) when φ ≥ π */
    if (n == 0 && phi >= M_PI) {
        double z_min_alt = (phi - M_PI) / (2.0 * beta);
        if (z_min_alt >= 0.0 && z_min_alt < *z_min) {
            *z_min = z_min_alt;
        }
    }
}
