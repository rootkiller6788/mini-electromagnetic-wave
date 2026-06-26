/**
 * waveguide_circular.c — Circular Waveguide TE/TM Mode Analysis
 *
 * Implements circular waveguide theory using Bessel functions.
 *
 * Key concepts:
 *   - TE_np cutoff depends on zeros of J'_n(x) (derivative of Bessel J)
 *   - TM_np cutoff depends on zeros of J_n(x)
 *   - Dominant mode: TE11 (p'_11 ≈ 1.8412)
 *   - Low-loss mode: TE01 (p'_01 ≈ 3.8317) — attenuation decreases with frequency
 *   - First TM: TM01 (p_01 ≈ 2.4048)
 *   - TE01 mode: unique property of circular waveguide — wall currents are
 *     purely azimuthal, no longitudinal current → lower loss at high frequencies
 *
 * Bessel function implementation:
 *   Series expansion: J_n(x) = Σ_{k=0}^∞ (-1)^k·(x/2)^(n+2k) / (k!·(n+k)!)
 *   Converges for all x. Uses iterative computation until term < 1e-15.
 *
 *   Root finding: Newton's method with McMahon asymptotic initial guess.
 *
 * References:
 *   Balanis §8.5, Pozar §3.4, Collin §3.5
 *   Abramowitz & Stegun §9.5 (Bessel zeros)
 *   MIT 6.630 · Stanford EE247 · ETH 227-0455
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "waveguide_defs.h"
#include "waveguide_circular.h"

/* Forward declarations */
extern double wg_intrinsic_impedance(double eps_r, double mu_r);
extern double wg_surface_resistance(double f, double sigma, double mu_r);
extern double wg_wavenumber_free(double f, double eps_r, double mu_r);
extern waveguide_propagation_t wg_classify_propagation(double f, double fc);
extern int wg_propagation_beta(double f, double fc, double eps_r, double mu_r,
                               double *beta, waveguide_propagation_t *state);
extern int wg_guide_wavelength(double f, double fc, double eps_r, double mu_r, double *lg);
extern int wg_phase_velocity(double f, double fc, double eps_r, double mu_r, double *vp);
extern int wg_group_velocity(double f, double fc, double eps_r, double mu_r, double *vg);
extern int wg_te_impedance(double f, double fc, double eps_r, double mu_r, double *z);
extern int wg_tm_impedance(double f, double fc, double eps_r, double mu_r, double *z);
extern int wg_dielectric_attenuation_base(double f, double fc, double eps_r,
                                          double mu_r, double tan_d, double *ad);
extern int wg_validate_circ_dim(const waveguide_circ_dim_t *dim);

/* ── Bessel Function J_n(x) ───────────────────────────────────────────────── */

/**
 * Compute Bessel function of the first kind J_n(x) by series expansion.
 *
 * J_n(x) = Σ_{k=0}^∞ [(-1)^k / (k!·Γ(n+k+1))] · (x/2)^{n+2k}
 *
 * For integer n: Γ(n+k+1) = (n+k)!
 *
 * Uses recurrence to compute terms without repeated factorial evaluation.
 * Converges in ~(x/2) terms for moderate x.
 *
 * L3: Special functions — Bessel functions are the eigenfunctions of
 *     the radial Helmholtz equation in cylindrical coordinates.
 *
 * Complexity: O(|x|) iterations for convergence.
 */
double bessel_jn(int n, double x)
{
    if (n < 0) {
        /* J_{-n}(x) = (-1)^n·J_n(x) */
        return ((n & 1) ? -1.0 : 1.0) * bessel_jn(-n, x);
    }
    if (x < 0.0) {
        /* J_n(-x) = (-1)^n·J_n(x) */
        return ((n & 1) ? -1.0 : 1.0) * bessel_jn(n, -x);
    }

    /* For very small x: J_n(x) ≈ (x/2)^n / n! */
    if (fabs(x) < 1e-10) {
        if (n == 0) return 1.0;
        double fact = 1.0;
        for (int k = 1; k <= n; k++) fact *= k;
        return pow(x / 2.0, n) / fact;
    }

    /* Series expansion with term recurrence */
    double term = 1.0;
    for (int k = 1; k <= n; k++) {
        term *= x / (2.0 * k);
    }
    /* term = (x/2)^n / n! */
    double sum = term;
    double half_x_sq = (x / 2.0) * (x / 2.0);

    for (int k = 1; k < 200; k++) {
        term = -term * half_x_sq / (k * (n + k));
        sum += term;
        if (fabs(term) < 1e-16 * fabs(sum)) break;
    }
    return sum;
}

/**
 * Derivative of Bessel J_n(x).
 *
 * J'_n(x) = J_{n-1}(x) - (n/x)·J_n(x)
 *         = -J_{n+1}(x) + (n/x)·J_n(x)
 *         = (J_{n-1}(x) - J_{n+1}(x)) / 2
 *
 * Uses the middle form for numerical stability when x is not near 0.
 */
double bessel_jn_derivative(int n, double x)
{
    if (fabs(x) < 1e-10) {
        /* J'_0(0) = 0, J'_1(0) = 1/2, J'_n(0) = 0 for n>1 */
        if (n == 1) return 0.5;
        return 0.0;
    }
    return bessel_jn(n - 1, x) - (n / x) * bessel_jn(n, x);
}

/* ── Bessel Root Computation ──────────────────────────────────────────────── */

/**
 * McMahon asymptotic expansion for Bessel J_n zeros.
 *
 * j_{n,p} ≈ β - (μ-1)/(8β) · [1 + (μ-1)(7μ-31)/(3(8β)²) + ...]
 *
 * where β = (p + n/2 - 1/4)·π, μ = 4n²
 *
 * Reference: Abramowitz & Stegun 9.5.12
 *
 * L5: Root-finding — asymptotic expansion for transcendental equation
 * L8: Asymptotic methods for special functions
 */
static double bessel_j_asymptotic_guess(int n, int p)
{
    double mu = 4.0 * n * n;
    double beta = (p + 0.5 * n - 0.25) * WG_PI;
    double term1 = (mu - 1.0) / (8.0 * beta);
    double term2 = (mu - 1.0) * (7.0 * mu - 31.0) / (3.0 * pow(8.0 * beta, 3));
    return beta - term1 * (1.0 + term2);
}

/**
 * Newton's method to refine Bessel root.
 * Solves J_n(x) = 0.
 *
 * L5: Newton-Raphson — iterative root refinement for transcendental equations
 */
static double bessel_j_root_newton(int n, double guess)
{
    double x = guess;
    for (int iter = 0; iter < 50; iter++) {
        double jn = bessel_jn(n, x);
        double jnp = bessel_jn_derivative(n, x);
        double dx = jn / jnp;
        x = x - dx;
        if (fabs(dx) < 1e-15) break;
    }
    return x;
}

/**
 * Newton's method to refine Bessel J'_n root.
 * Solves J'_n(x) = 0.
 */
static double bessel_jprime_root_newton(int n, double guess)
{
    double x = guess;
    for (int iter = 0; iter < 50; iter++) {
        double jnp = bessel_jn_derivative(n, x);
        /* J''_n = -J'_n/x - (1 - n²/x²)·J_n */
        double jnpp = -jnp / x - (1.0 - n*n/(x*x)) * bessel_jn(n, x);
        double dx = jnp / jnpp;
        x = x - dx;
        if (fabs(dx) < 1e-15) break;
    }
    return x;
}

/**
 * Precomputed high-precision roots of J_n and J'_n for small n,p.
 *
 * J_n zeros (TM modes): j_{n,p}
 * J'_n zeros (TE modes): j'_{n,p}
 *
 * Reference: Abramowitz & Stegun Tables 9.5, 9.6
 * Verified to 8 decimal places.
 */

/* Table: precomputed J_n roots for n=0..5, p=1..8 */
static const double jn_roots_table[6][8] = {
    /* n=0 */ { 2.404825558, 5.520078110, 8.653727913, 11.79153444,
                14.93091771, 18.07106397, 21.21163663, 24.35247153 },
    /* n=1 */ { 3.831705970, 7.015586670, 10.17346814, 13.32369194,
                16.47063005, 19.61585851, 22.76008438, 25.90367209 },
    /* n=2 */ { 5.135622302, 8.417244140, 11.61984117, 14.79595178,
                17.95981949, 21.11699705, 24.27011231, 27.42057355 },
    /* n=3 */ { 6.380161896, 9.761023130, 13.01520072, 16.22346616,
                19.40941523, 22.58272959, 25.74816670, 28.90835078 },
    /* n=4 */ { 7.588342435, 11.06470949, 14.37253667, 17.61596605,
                20.82693296, 24.01901994, 27.19908777, 30.37100767 },
    /* n=5 */ { 8.771483816, 12.33860420, 15.70017408, 18.98013388,
                22.21779990, 25.43034115, 28.62661831, 31.81171672 },
};

/* Table: precomputed J'_n roots for n=0..5, p=1..8
 * Note: J'_0 = -J_1, so j'_{0,p} = j_{1,p}
 */
static const double jnp_roots_table[6][8] = {
    /* n=0 */ { 3.831705970, 7.015586670, 10.17346814, 13.32369194,
                16.47063005, 19.61585851, 22.76008438, 25.90367209 },
    /* n=1 */ { 1.841183781, 5.331442774, 8.536316366, 11.70600490,
                14.86358863, 18.01552786, 21.16436986, 24.31132686 },
    /* n=2 */ { 3.054236928, 6.706133194, 9.969467823, 13.17037086,
                16.34752232, 19.51291249, 22.67158177, 25.82603714 },
    /* n=3 */ { 4.201188941, 8.015236598, 11.34592431, 14.58584829,
                17.78874787, 20.97247694, 24.14489743, 27.31005793 },
    /* n=4 */ { 5.317553126, 9.282396285, 12.68190844, 15.96410704,
                19.19602880, 22.40103227, 25.58975968, 28.76783622 },
    /* n=5 */ { 6.415616701, 10.51986087, 13.98718863, 17.31284249,
                20.57551452, 23.80358130, 27.01030790, 30.20284910 },
};

double bessel_j_zero(int n, int p)
{
    if (n < 0 || p < 1) return 0.0;
    if (n <= 5 && p <= 8) return jn_roots_table[n][p-1];
    /* Asymptotic for larger n,p */
    return bessel_j_root_newton(n, bessel_j_asymptotic_guess(n, p));
}

double bessel_jprime_zero(int n, int p)
{
    if (n < 0 || p < 1) return 0.0;
    if (n == 0) {
        /* J'_0 = -J_1, so J'_0 roots = J_1 roots */
        return bessel_j_zero(1, p);
    }
    if (n <= 5 && p <= 8) return jnp_roots_table[n][p-1];
    /* For n=1, McMahon's formula for J'_1 is different.
     * Use Newton from asymptotic guess. */
    double guess = bessel_j_asymptotic_guess(n, p);
    return bessel_jprime_root_newton(n, guess);
}

/* ── Cutoff Calculations ──────────────────────────────────────────────────── */

/**
 * TE_np cutoff frequency for circular waveguide.
 *
 * fc = (c·p'_np) / (2π·a·√(μrεr))
 *
 * where p'_np is the p-th root of J'_n(x)=0.
 *
 * L4: Circular waveguide cutoff theorem
 */
int circ_te_cutoff(const waveguide_circ_dim_t *dim, int n, int p,
                   double eps_r, double mu_r, double *fc)
{
    if (!dim || !fc) return WG_ERR_NULL_PTR;
    if (n < 0 || p < 1) return WG_ERR_INVALID_MODE;
    int rc = wg_validate_circ_dim(dim);
    if (rc != WG_OK) return rc;

    double p_np = bessel_jprime_zero(n, p);
    *fc = (WG_C0 * p_np) / (2.0 * WG_PI * dim->radius * sqrt(eps_r * mu_r));
    return WG_OK;
}

/**
 * TM_np cutoff frequency for circular waveguide.
 *
 * fc = (c·p_np) / (2π·a·√(μrεr))
 *
 * where p_np is the p-th root of J_n(x)=0.
 */
int circ_tm_cutoff(const waveguide_circ_dim_t *dim, int n, int p,
                   double eps_r, double mu_r, double *fc)
{
    if (!dim || !fc) return WG_ERR_NULL_PTR;
    if (n < 0 || p < 1) return WG_ERR_INVALID_MODE;
    int rc = wg_validate_circ_dim(dim);
    if (rc != WG_OK) return rc;

    double p_np = bessel_j_zero(n, p);
    *fc = (WG_C0 * p_np) / (2.0 * WG_PI * dim->radius * sqrt(eps_r * mu_r));
    return WG_OK;
}

/**
 * Cutoff wavenumber for circular waveguide.
 */
int circ_cutoff_wavenumber(const waveguide_circ_dim_t *dim,
                           waveguide_mode_t mode, int n, int p, double *kc)
{
    if (!dim || !kc) return WG_ERR_NULL_PTR;
    int rc = wg_validate_circ_dim(dim);
    if (rc != WG_OK) return rc;

    double root;
    if (mode == WG_MODE_TE)
        root = bessel_jprime_zero(n, p);
    else if (mode == WG_MODE_TM)
        root = bessel_j_zero(n, p);
    else
        return WG_ERR_INVALID_MODE;

    *kc = root / dim->radius;
    return WG_OK;
}

/* ── Propagation Parameters ───────────────────────────────────────────────── */

int circ_guide_wavelength(const waveguide_circ_dim_t *dim, waveguide_mode_t mode,
                          int n, int p, double f, double eps_r, double mu_r,
                          double *lambda_g)
{
    if (!dim || !lambda_g) return WG_ERR_NULL_PTR;
    double fc;
    int rc = (mode == WG_MODE_TE) ? circ_te_cutoff(dim, n, p, eps_r, mu_r, &fc)
                                  : circ_tm_cutoff(dim, n, p, eps_r, mu_r, &fc);
    if (rc != WG_OK) return rc;
    return wg_guide_wavelength(f, fc, eps_r, mu_r, lambda_g);
}

int circ_propagation_constant(const waveguide_circ_dim_t *dim, waveguide_mode_t mode,
                              int n, int p, double f, double eps_r, double mu_r,
                              double *beta)
{
    if (!dim || !beta) return WG_ERR_NULL_PTR;
    double fc;
    int rc = (mode == WG_MODE_TE) ? circ_te_cutoff(dim, n, p, eps_r, mu_r, &fc)
                                  : circ_tm_cutoff(dim, n, p, eps_r, mu_r, &fc);
    if (rc != WG_OK) return rc;
    waveguide_propagation_t state;
    return wg_propagation_beta(f, fc, eps_r, mu_r, beta, &state);
}

int circ_te_impedance(const waveguide_circ_dim_t *dim, int n, int p,
                      double f, double eps_r, double mu_r, double *z_te)
{
    if (!dim || !z_te) return WG_ERR_NULL_PTR;
    double fc;
    int rc = circ_te_cutoff(dim, n, p, eps_r, mu_r, &fc);
    if (rc != WG_OK) return rc;
    return wg_te_impedance(f, fc, eps_r, mu_r, z_te);
}

int circ_tm_impedance(const waveguide_circ_dim_t *dim, int n, int p,
                      double f, double eps_r, double mu_r, double *z_tm)
{
    if (!dim || !z_tm) return WG_ERR_NULL_PTR;
    double fc;
    int rc = circ_tm_cutoff(dim, n, p, eps_r, mu_r, &fc);
    if (rc != WG_OK) return rc;
    return wg_tm_impedance(f, fc, eps_r, mu_r, z_tm);
}

int circ_phase_velocity(const waveguide_circ_dim_t *dim, waveguide_mode_t mode,
                        int n, int p, double f, double eps_r, double mu_r, double *vp)
{
    if (!dim || !vp) return WG_ERR_NULL_PTR;
    double fc;
    int rc = (mode == WG_MODE_TE) ? circ_te_cutoff(dim, n, p, eps_r, mu_r, &fc)
                                  : circ_tm_cutoff(dim, n, p, eps_r, mu_r, &fc);
    if (rc != WG_OK) return rc;
    return wg_phase_velocity(f, fc, eps_r, mu_r, vp);
}

int circ_group_velocity(const waveguide_circ_dim_t *dim, waveguide_mode_t mode,
                        int n, int p, double f, double eps_r, double mu_r, double *vg)
{
    if (!dim || !vg) return WG_ERR_NULL_PTR;
    double fc;
    int rc = (mode == WG_MODE_TE) ? circ_te_cutoff(dim, n, p, eps_r, mu_r, &fc)
                                  : circ_tm_cutoff(dim, n, p, eps_r, mu_r, &fc);
    if (rc != WG_OK) return rc;
    return wg_group_velocity(f, fc, eps_r, mu_r, vg);
}

/* ── Complete Mode Descriptor ─────────────────────────────────────────────── */

int circ_mode_descriptor(const waveguide_circ_dim_t *dim,
                         waveguide_mode_t mode, int n, int p,
                         double f, double sigma,
                         const dielectric_props_t *diel,
                         waveguide_mode_descriptor_t *desc)
{
    if (!dim || !desc) return WG_ERR_NULL_PTR;
    int rc = wg_validate_circ_dim(dim);
    if (rc != WG_OK) return rc;
    if (mode != WG_MODE_TE && mode != WG_MODE_TM) return WG_ERR_INVALID_MODE;

    double eps_r = diel ? diel->eps_r : 1.0;
    double mu_r  = diel ? diel->mu_r  : 1.0;
    double tan_d = diel ? diel->tan_delta : 0.0;

    /* Cutoff */
    if (mode == WG_MODE_TE)
        rc = circ_te_cutoff(dim, n, p, eps_r, mu_r, &desc->fc);
    else
        rc = circ_tm_cutoff(dim, n, p, eps_r, mu_r, &desc->fc);
    if (rc != WG_OK) return rc;

    /* Cutoff wavenumber */
    circ_cutoff_wavenumber(dim, mode, n, p, &desc->kc);
    desc->lambda_c = (desc->kc > 0.0) ? (2.0 * WG_PI) / desc->kc : INFINITY;

    /* Propagation */
    desc->prop_state = wg_classify_propagation(f, desc->fc);

    if (desc->prop_state == WG_PROP_PROPAGATING) {
        double k0 = wg_wavenumber_free(f, eps_r, mu_r);
        double factor = sqrt(1.0 - (desc->fc/f)*(desc->fc/f));
        desc->beta = k0 * factor;
        desc->lambda_g = (2.0 * WG_PI) / desc->beta;

        double eta = wg_intrinsic_impedance(eps_r, mu_r);
        desc->z_wave = (mode == WG_MODE_TE) ? (eta / factor) : (eta * factor);
        desc->z0 = desc->z_wave;

        desc->vp = WG_C0 / sqrt(eps_r * mu_r) / factor;
        desc->vg = WG_C0 / sqrt(eps_r * mu_r) * factor;

        /* Conductor attenuation (simplified for TE01 and TM01) */
        if (sigma > 0.0) {
            double Rs = wg_surface_resistance(f, sigma, mu_r);
            double eta_val = wg_intrinsic_impedance(eps_r, mu_r);
            double a = dim->radius;
            if (mode == WG_MODE_TE) {
                /* α_c(TE) = Rs/(a·η·√(1-(fc/f)²)) · [(fc/f)² + n²/(p'²-n²)] */
                double pnp = bessel_jprime_zero(n, p);
                double n2_term = (n == 0 && p == 1) ? 0.0 : n*n / (pnp*pnp - n*n);
                desc->alpha_c = Rs * ((desc->fc/f)*(desc->fc/f) + n2_term)
                              / (a * eta_val * factor);
            } else {
                /* α_c(TM) = Rs / (a·η·√(1-(fc/f)²)) */
                desc->alpha_c = Rs / (a * eta_val * factor);
            }
        } else {
            desc->alpha_c = 0.0;
        }

        desc->alpha_d = (tan_d > 0.0)
            ? (k0 * k0 * tan_d) / (2.0 * desc->beta) : 0.0;
    } else {
        desc->beta = 0.0;
        desc->lambda_g = INFINITY;
        desc->z_wave = INFINITY;
        desc->z0 = INFINITY;
        desc->vp = INFINITY;
        desc->vg = 0.0;
        desc->alpha_c = 0.0;
        desc->alpha_d = 0.0;
    }

    desc->geometry = WG_GEO_CIRCULAR;
    desc->mode_type = mode;
    desc->circ_idx.n = n;
    desc->circ_idx.p = p;
    desc->name = NULL;
    desc->is_degenerate = ((n > 0) ? 1 : 0); /* cos(nφ) and sin(nφ) are degenerate */

    return WG_OK;
}

/* ── Attenuation ──────────────────────────────────────────────────────────── */

int circ_te_attenuation(const waveguide_circ_dim_t *dim, int n, int p,
                        double f, double sigma, double eps_r, double mu_r,
                        double *alpha_c)
{
    if (!dim || !alpha_c) return WG_ERR_NULL_PTR;
    double fc;
    int rc = circ_te_cutoff(dim, n, p, eps_r, mu_r, &fc);
    if (rc != WG_OK) return rc;
    if (f <= fc) return WG_ERR_BELOW_CUTOFF;

    double Rs = wg_surface_resistance(f, sigma, mu_r);
    double eta = wg_intrinsic_impedance(eps_r, mu_r);
    double a = dim->radius;
    double factor = sqrt(1.0 - (fc/f)*(fc/f));
    double pnp = bessel_jprime_zero(n, p);
    double n2_term = (n == 0 && p == 1) ? 0.0 : n*n / (pnp*pnp - n*n);

    *alpha_c = Rs * ((fc/f)*(fc/f) + n2_term) / (a * eta * factor);
    return WG_OK;
}

int circ_tm_attenuation(const waveguide_circ_dim_t *dim, int n, int p,
                        double f, double sigma, double eps_r, double mu_r,
                        double *alpha_c)
{
    if (!dim || !alpha_c) return WG_ERR_NULL_PTR;
    double fc;
    int rc = circ_tm_cutoff(dim, n, p, eps_r, mu_r, &fc);
    if (rc != WG_OK) return rc;
    if (f <= fc) return WG_ERR_BELOW_CUTOFF;

    double Rs = wg_surface_resistance(f, sigma, mu_r);
    double eta = wg_intrinsic_impedance(eps_r, mu_r);
    double a = dim->radius;
    double factor = sqrt(1.0 - (fc/f)*(fc/f));

    *alpha_c = Rs / (a * eta * factor);
    return WG_OK;
}

int circ_dielectric_attenuation(const waveguide_circ_dim_t *dim,
                                waveguide_mode_t mode, int n, int p,
                                double f, double tan_delta, double eps_r, double mu_r,
                                double *alpha_d)
{
    if (!dim || !alpha_d) return WG_ERR_NULL_PTR;
    double fc;
    int rc = (mode == WG_MODE_TE) ? circ_te_cutoff(dim, n, p, eps_r, mu_r, &fc)
                                  : circ_tm_cutoff(dim, n, p, eps_r, mu_r, &fc);
    if (rc != WG_OK) return rc;
    return wg_dielectric_attenuation_base(f, fc, eps_r, mu_r, tan_delta, alpha_d);
}

/* ── Field Computation ────────────────────────────────────────────────────── */

/**
 * TE_np fields in cylindrical coordinates.
 *
 * H_z = H0 · J_n(kc·ρ) · cos(nφ) · cos(ωt - βz)
 *
 * From Maxwell:
 *   E_ρ = -(jωμ/(kc²ρ))·∂H_z/∂φ    (→ sin(nφ), sin(ωt-βz))
 *   E_φ = (jωμ/kc²)·∂H_z/∂ρ       (→ cos(nφ), sin(ωt-βz))
 *   H_ρ = -(jβ/kc²)·∂H_z/∂ρ       (→ cos(nφ), sin(ωt-βz))
 *   H_φ = -(jβ/(kc²ρ))·∂H_z/∂φ    (→ sin(nφ), sin(ωt-βz))
 *
 * Convert to Cartesian for output:
 *   E_x = E_ρ·cos(φ) - E_φ·sin(φ)
 *   E_y = E_ρ·sin(φ) + E_φ·cos(φ)
 */
int circ_te_fields(const waveguide_circ_dim_t *dim, int n, int p,
                   double f, double eps_r, double mu_r,
                   double rho, double phi, double z, double t, double H0,
                   waveguide_field_point_t *field)
{
    if (!dim || !field) return WG_ERR_NULL_PTR;
    if (n < 0 || p < 1) return WG_ERR_INVALID_MODE;
    if (rho > dim->radius) return WG_ERR_DOMAIN;

    double fc;
    int rc = circ_te_cutoff(dim, n, p, eps_r, mu_r, &fc);
    if (rc != WG_OK) return rc;
    if (f <= fc) return WG_ERR_BELOW_CUTOFF;

    double kc = bessel_jprime_zero(n, p) / dim->radius;
    double omega = 2.0 * WG_PI * f;
    double beta;
    waveguide_propagation_t state;
    wg_propagation_beta(f, fc, eps_r, mu_r, &beta, &state);

    double phase = omega * t - beta * z;

    /* Bessel function at rho */
    double Jn = bessel_jn(n, kc * rho);
    double Jnp = bessel_jn_derivative(n, kc * rho);

    double cn = cos(n * phi), sn = sin(n * phi);

    /* Hz */
    field->Hz_re = H0 * Jn * cn * cos(phase);
    field->Hz_im = 0.0;
    field->Ez_re = 0.0;
    field->Ez_im = 0.0;

    /* E_ρ = (ωμ·n/(kc²ρ)) · H0 · Jn · sn · sin(ωt-βz)  [j→-sin] */
    double Erho_amp;
    if (rho > 1e-15)
        Erho_amp = (omega * WG_MU0 * mu_r * n / (kc * kc * rho)) * H0 * Jn;
    else
        Erho_amp = 0.0; /* n>0 gives 0 at origin, n=0 also 0 */
    double Erho = -Erho_amp * sn * sin(phase);

    /* E_φ = (jωμ/kc) · H0 · J'_n · cn  → (ωμ/kc)·H0·J'_n·cn·(-sin) */
    double Ephi_amp = (omega * WG_MU0 * mu_r / kc) * H0 * Jnp;
    double Ephi = -Ephi_amp * cn * sin(phase);

    /* H_ρ = -(jβ/kc)·H0·J'_n·cn → -(β/kc)·H0·J'_n·cn·(-sin) = (β/kc)·H0·J'_n·cn·sin */
    double Hrho_amp = (beta / kc) * H0 * Jnp;
    double Hrho = Hrho_amp * cn * sin(phase);

    /* H_φ = -(jβ/(kc²ρ))·n·H0·Jn·(-sn) = -(β/(kc²ρ))·n·H0·Jn·sn·(-sin) */
    double Hphi_amp;
    if (rho > 1e-15)
        Hphi_amp = (beta * n / (kc * kc * rho)) * H0 * Jn;
    else
        Hphi_amp = 0.0;
    double Hphi = Hphi_amp * sn * sin(phase);

    /* Convert to Cartesian */
    double cp = cos(phi), sp = sin(phi);
    field->Ex_re = Erho * cp - Ephi * sp;
    field->Ey_re = Erho * sp + Ephi * cp;
    field->Hx_re = Hrho * cp - Hphi * sp;
    field->Hy_re = Hrho * sp + Hphi * cp;
    field->Ex_im = field->Ey_im = field->Hx_im = field->Hy_im = 0.0;

    field->poynting_z = 0.5 * (field->Ex_re * field->Hy_re - field->Ey_re * field->Hx_re);

    return WG_OK;
}

/**
 * TM_np fields in cylindrical coordinates.
 */
int circ_tm_fields(const waveguide_circ_dim_t *dim, int n, int p,
                   double f, double eps_r, double mu_r,
                   double rho, double phi, double z, double t, double E0,
                   waveguide_field_point_t *field)
{
    if (!dim || !field) return WG_ERR_NULL_PTR;
    if (n < 0 || p < 1) return WG_ERR_INVALID_MODE;
    if (rho > dim->radius) return WG_ERR_DOMAIN;

    double fc;
    int rc = circ_tm_cutoff(dim, n, p, eps_r, mu_r, &fc);
    if (rc != WG_OK) return rc;
    if (f <= fc) return WG_ERR_BELOW_CUTOFF;

    double kc = bessel_j_zero(n, p) / dim->radius;
    double omega = 2.0 * WG_PI * f;
    double beta;
    waveguide_propagation_t state;
    wg_propagation_beta(f, fc, eps_r, mu_r, &beta, &state);

    double phase = omega * t - beta * z;

    double Jn = bessel_jn(n, kc * rho);
    double Jnp = bessel_jn_derivative(n, kc * rho);

    double cn = cos(n * phi), sn = sin(n * phi);

    /* E_z */
    field->Ez_re = E0 * Jn * cn * cos(phase);
    field->Ez_im = 0.0;
    field->Hz_re = 0.0;
    field->Hz_im = 0.0;

    /* E_ρ = -(jβ/kc)·E0·J'_n·cn → (β/kc)·E0·J'_n·cn·sin(phase) */
    double Erho_amp = (beta / kc) * E0 * Jnp;
    double Erho = Erho_amp * cn * sin(phase);

    /* E_φ = (jβ/(kc²ρ))·n·E0·Jn·(-sn) → -(β/(kc²ρ))·n·E0·Jn·sn·(-sin) */
    double Ephi_amp;
    if (rho > 1e-15)
        Ephi_amp = (beta * n / (kc * kc * rho)) * E0 * Jn;
    else
        Ephi_amp = 0.0;
    double Ephi = Ephi_amp * sn * sin(phase);

    /* H_ρ = (jωε/(kc²ρ))·n·E0·Jn·(-sn) = -(ωε/(kc²ρ))·n·E0·Jn·sn·(-sin)
     *      = (ωε/(kc²ρ))·n·E0·Jn·sn·sin */
    double Hrho_amp;
    if (rho > 1e-15)
        Hrho_amp = (omega * WG_EPS0 * eps_r * n / (kc * kc * rho)) * E0 * Jn;
    else
        Hrho_amp = 0.0;
    double Hrho = Hrho_amp * sn * sin(phase);

    /* H_φ = -(jωε/kc)·E0·J'_n·cn → -(ωε/kc)·E0·J'_n·cn·(-sin) = (ωε/kc)·E0·J'_n·cn·sin */
    double Hphi_amp = (omega * WG_EPS0 * eps_r / kc) * E0 * Jnp;
    double Hphi = Hphi_amp * cn * sin(phase);

    /* Convert to Cartesian */
    double cp = cos(phi), sp = sin(phi);
    field->Ex_re = Erho * cp - Ephi * sp;
    field->Ey_re = Erho * sp + Ephi * cp;
    field->Hx_re = Hrho * cp - Hphi * sp;
    field->Hy_re = Hrho * sp + Hphi * cp;
    field->Ex_im = field->Ey_im = field->Hx_im = field->Hy_im = 0.0;

    field->poynting_z = 0.5 * (field->Ex_re * field->Hy_re - field->Ey_re * field->Hx_re);

    return WG_OK;
}

/* ── Propagating Mode Listing ─────────────────────────────────────────────── */

int circ_propagating_modes(const waveguide_circ_dim_t *dim, double f,
                           double eps_r, double mu_r,
                           circ_mode_index_t *modes, waveguide_mode_t *types,
                           int max_modes, int max_n, int max_p)
{
    if (!dim) return WG_ERR_NULL_PTR;
    if (max_n < 1) max_n = 10;
    if (max_p < 1) max_p = 10;

    int count = 0;

    for (int n = 0; n <= max_n; n++) {
        for (int p = 1; p <= max_p; p++) {
            double fc;
            /* TE */
            circ_te_cutoff(dim, n, p, eps_r, mu_r, &fc);
            if (fc < f) {
                if (modes && types && count < max_modes) {
                    modes[count].n = n;
                    modes[count].p = p;
                    types[count] = WG_MODE_TE;
                }
                count++;
            }
            /* TM (n≥0, p≥1 valid; n=0 allowed for TM) */
            circ_tm_cutoff(dim, n, p, eps_r, mu_r, &fc);
            if (fc < f) {
                if (modes && types && count < max_modes) {
                    modes[count].n = n;
                    modes[count].p = p;
                    types[count] = WG_MODE_TM;
                }
                count++;
            }
            if (count >= max_modes && modes) break;
        }
        if (count >= max_modes && modes) break;
    }
    return count;
}

/* ── Utility ──────────────────────────────────────────────────────────────── */

/**
 * Dominant mode for circular waveguide (always TE11).
 */
int circ_dominant_mode(const waveguide_circ_dim_t *dim, double eps_r, double mu_r,
                       int *n, int *p, double *fc)
{
    if (!dim || !n || !p || !fc) return WG_ERR_NULL_PTR;
    *n = 1; *p = 1;
    return circ_te_cutoff(dim, 1, 1, eps_r, mu_r, fc);
}

/**
 * Equivalent rectangular waveguide dimensions.
 *
 * For bandwidth equivalence: a_eq ≈ π·a_circ / 2 (broad wall of equivalent rect waveguide)
 * For impedance equivalence: more complex; uses the approximation that
 * the TE10 cutoff of the rectangular matches the TE11 cutoff of the circular.
 *
 * TE11 cutoff: fc = 1.8412·c/(2π·a)
 * TE10 cutoff: fc = c/(2·a_eq)
 * Therefore: a_eq = π·a / 1.8412 ≈ 1.706·a
 */
int circ_equivalent_rectangular(const waveguide_circ_dim_t *circ_dim,
                                waveguide_rect_dim_t *rect_dim)
{
    if (!circ_dim || !rect_dim) return WG_ERR_NULL_PTR;
    int rc = wg_validate_circ_dim(circ_dim);
    if (rc != WG_OK) return rc;

    double p11 = bessel_jprime_zero(1, 1); /* ≈ 1.8412 */
    rect_dim->a = WG_PI * circ_dim->radius / p11;
    rect_dim->b = rect_dim->a / 2.0;
    rect_dim->l = circ_dim->length;

    return WG_OK;
}
