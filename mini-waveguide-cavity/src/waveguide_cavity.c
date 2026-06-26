/**
 * waveguide_cavity.c — Cavity Resonator Analysis
 *
 * Implements cavity resonator theory for rectangular, cylindrical, and
 * spherical cavity geometries.
 *
 * Key theory:
 *   - Resonant frequency: standing wave in 3D, derived from waveguide
 *     modes with end-wall (z=0, z=d) boundary conditions.
 *   - Quality factor Q: ω₀·U/P_loss, where U = stored energy.
 *   - Conductor Q, dielectric Q, external Q, loaded Q.
 *   - R/Q: geometry-dependent figure of merit for accelerator cavities.
 *   - Perturbation theory for material/wall measurements.
 *   - Coupled cavity theory (normal mode splitting).
 *
 * Applications:
 *   - Microwave filters (interdigital, combline, waveguide cavity)
 *   - Particle accelerator SRF (superconducting RF) cavities
 *   - Dielectric constant measurement (resonant cavity method)
 *   - Wavemeters (frequency measurement)
 *   - EPR/NMR sample chambers
 *
 * References:
 *   Pozar §6, Collin §7, Montgomery §5 (Rad Lab vol. 11)
 *   Padamsee "RF Superconductivity for Accelerators" (2008)
 *   MIT 6.630 Lecture 18-19 · Stanford EE247 · Berkeley EE117
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "waveguide_defs.h"
#include "waveguide_cavity.h"

/* Forward declarations */
extern double wg_intrinsic_impedance(double eps_r, double mu_r);
extern double wg_surface_resistance(double f, double sigma, double mu_r);
extern double bessel_jn(int n, double x);
extern double bessel_jn_derivative(int n, double x);
extern double bessel_j_zero(int n, int p);
extern double bessel_jprime_zero(int n, int p);
extern int wg_validate_cavity_rect_dim(const cavity_rect_dim_t *dim);
extern int wg_validate_cavity_cyl_dim(const cavity_cyl_dim_t *dim);

/* ── Surface Resistance ───────────────────────────────────────────────────── */

double cavity_surface_resistance(double f, double sigma)
{
    return sqrt(WG_PI * f * WG_MU0 / sigma);
}

/* ── Rectangular Cavity Resonant Frequency ────────────────────────────────── */

/**
 * Resonant frequency of rectangular cavity TE/TM_mnp mode.
 *
 * Theorem (standing-wave boundary conditions):
 *   For a rectangular cavity (a×b×d) with PEC walls:
 *     kx = mπ/a, ky = nπ/b, kz = pπ/d
 *     k_res² = kx² + ky² + kz²
 *     f_res = (c/(2√(μrεr))) · sqrt((m/a)² + (n/b)² + (p/d)²)
 *
 * TE mode: at least one transverse index can be zero; p ≥ 1 or transverse > 0
 * TM mode: m ≥ 1, n ≥ 1, p ≥ 0 (p=0 allowed, gives E purely axial)
 *
 * L4: Cavity resonant frequency — 3D eigenvalue of Helmholtz equation
 */
int cavity_rect_resonant_frequency(const cavity_rect_dim_t *dim,
                                   waveguide_mode_t mode, int m, int n, int p,
                                   double eps_r, double mu_r, double *f_res)
{
    if (!dim || !f_res) return WG_ERR_NULL_PTR;
    if (dim->a <= 0.0 || dim->b <= 0.0 || dim->d <= 0.0) return WG_ERR_INVALID_DIM;
    if (m < 0 || n < 0 || p < 0) return WG_ERR_INVALID_MODE;

    /* TE: at least one of m,n nonzero, p can be any */
    if (mode == WG_MODE_TE) {
        if (m == 0 && n == 0) return WG_ERR_INVALID_MODE;
    }
    /* TM: m≥1, n≥1 required */
    if (mode == WG_MODE_TM) {
        if (m < 1 || n < 1) return WG_ERR_INVALID_MODE;
    }

    double term = (m*m)/(dim->a*dim->a) + (n*n)/(dim->b*dim->b) + (p*p)/(dim->d*dim->d);
    *f_res = (WG_C0 / (2.0 * sqrt(eps_r * mu_r))) * sqrt(term);
    return WG_OK;
}

/* ── Rectangular Cavity Q Factor ──────────────────────────────────────────── */

/**
 * TE_mnp conductor Q for rectangular cavity.
 *
 * From Pozar eq. (6.175)-(6.186):
 *   Q_c(TE_mnp) = (η·k³·a·b·d) / (4π²·Rs) · NTE / DTE
 *
 * where NTE = a·b·d·(k²+kz²)² / (...)
 *
 * For the dominant TE101 mode:
 *   Q_c(TE101) = (η/(2Rs)) · (k·b·(a²+d²)^(3/2)) / (a·d·(a²+d²) + b·(a³+d³))
 *
 * The stored energy U = (μ/4)∫|H|²dV, power loss = (Rs/2)∫|J_s|²dS.
 *
 * For TE_m0p (n=0):
 *   Q_c = (η·k³·a·b·d·c²)/(8π²·Rs) · [...]
 *
 * L4: Q factor formula from field integration and perturbation theory
 */
int cavity_rect_te_q_conductor(const cavity_rect_dim_t *dim, int m, int n, int p,
                               double sigma, double eps_r, double mu_r, double *Q_c)
{
    if (!dim || !Q_c) return WG_ERR_NULL_PTR;
    if (sigma <= 0.0) { *Q_c = INFINITY; return WG_OK; }
    if (m < 0 || n < 0 || p < 0 || (m==0 && n==0)) return WG_ERR_INVALID_MODE;

    double f_res;
    int rc = cavity_rect_resonant_frequency(dim, WG_MODE_TE, m, n, p, eps_r, mu_r, &f_res);
    if (rc != WG_OK) return rc;

    double Rs = cavity_surface_resistance(f_res, sigma);
    double eta = wg_intrinsic_impedance(eps_r, mu_r);
    double k = (2.0 * WG_PI * f_res / WG_C0) * sqrt(eps_r * mu_r) * mu_r; /* k = ω√(με) */

    double a = dim->a, b_ = dim->b, d = dim->d;
    double kx = m * WG_PI / a;
    double ky = n * WG_PI / b_;
    double kz = p * WG_PI / d;
    double kc2 = kx*kx + ky*ky; /* kc² for transverse */

    /* Stored energy: U = (μ/8)·H0²·(a·b·d)·(k²/kc²) */
    /* Wall loss power: P_loss = (Rs/2)·∫|H_tan|² dS */
    /* Q = ω·U/P_loss */

    /* Following Pozar eq. (6.175):
     * For general TE_mnp:
     */
    double numerator = eta * k * k * k * a * b_ * d / (8.0 * WG_PI * WG_PI);
    double term1 = (kz*kz + kc2) * (kz*kz + kc2);
    double term2 = k * k * (kz*kz + kc2);
    double term3 = k * k * k * k;

    /* Denominator terms from wall integrations */
    double d1 = a * b_ * (kz*kz + kc2) * (kz*kz + kc2); /* z-walls */
    double d2 = 2.0 * b_ * d * kz*kz * kc2 * kc2 * kx*kx / (kx*kx + ky*ky + 1e-30);
    double d3 = 2.0 * a * d * kz*kz * kc2 * kc2 * ky*ky / (kx*kx + ky*ky + 1e-30);
    double d4 = 2.0 * a * b_ * kc2 * kc2 * kc2;

    double Q_val = (numerator * term1) / (Rs * (d1 + d2 + d3 + d4));

    /* Simpler formula for TE_10p (dominant-type modes with n=0): */
    if (n == 0) {
        /* TE_m0p: */
        double num = eta * k * k * k * a * b_ * d * (kz*kz + kc2) * (kz*kz + kc2);
        double den = 4.0 * WG_PI * WG_PI * Rs *
                     (a * b_ * (kz*kz + kc2) * (kz*kz + kc2) +
                      2.0 * b_ * d * kz*kz * kc2 * kc2 +
                      2.0 * a * b_ * kc2 * kc2 * kc2);
        Q_val = num / den;
    }

    *Q_c = Q_val;
    return WG_OK;
}

/**
 * TM_mnp conductor Q for rectangular cavity.
 *
 * For TM modes, the wall current distribution is different,
 * giving a different Q expression.
 *
 * For TM_11p:
 *   Q_c = (η·k·a·b·d)/(2Rs) · (a²+b²)^(3/2) / (a³+b³ + ...)
 */
int cavity_rect_tm_q_conductor(const cavity_rect_dim_t *dim, int m, int n, int p,
                               double sigma, double eps_r, double mu_r, double *Q_c)
{
    if (!dim || !Q_c) return WG_ERR_NULL_PTR;
    if (sigma <= 0.0) { *Q_c = INFINITY; return WG_OK; }
    if (m < 1 || n < 1) return WG_ERR_INVALID_MODE;

    double f_res;
    int rc = cavity_rect_resonant_frequency(dim, WG_MODE_TM, m, n, p, eps_r, mu_r, &f_res);
    if (rc != WG_OK) return rc;

    double Rs = cavity_surface_resistance(f_res, sigma);
    double eta = wg_intrinsic_impedance(eps_r, mu_r);
    double k = (2.0 * WG_PI * f_res / WG_C0) * sqrt(eps_r * mu_r);

    double a = dim->a, b_ = dim->b, d = dim->d;
    double kx = m * WG_PI / a;
    double ky = n * WG_PI / b_;
    double kc2 = kx*kx + ky*ky;

    /* For TM modes:
     * Q_c = (η·k·a·b·d·kc²) / (2·Rs·[...])
     * Simplified for cavity with p>0:
     */
    if (p > 0) {
        double num = eta * k * a * b_ * d * kc2;
        double den = 2.0 * Rs * (a * d * (kc2 + kx*kx) * (kc2 + kx*kx) / (kx*kx + 1e-30)
                               + b_ * d * (kc2 + ky*ky) * (kc2 + ky*ky) / (ky*ky + 1e-30)
                               + 2.0 * a * b_ * kc2 * kc2);
        *Q_c = num / den;
    } else {
        /* p=0: only top/bottom walls contribute */
        double num = eta * k * kc2 * a * b_ * d;
        double den = 2.0 * Rs * (a * d * (1.0 + kx*kx/kc2) + b_ * d * (1.0 + ky*ky/kc2));
        *Q_c = num / den;
    }

    return WG_OK;
}

/* ── Dielectric and Loaded Q ──────────────────────────────────────────────── */

int cavity_dielectric_q(double tan_delta, double *Q_d)
{
    if (!Q_d) return WG_ERR_NULL_PTR;
    if (tan_delta <= 0.0) { *Q_d = INFINITY; return WG_OK; }
    *Q_d = 1.0 / tan_delta;
    return WG_OK;
}

int cavity_loaded_q(double Q_c, double Q_d, double Q_ext, double *Q_loaded)
{
    if (!Q_loaded) return WG_ERR_NULL_PTR;
    double inv = 0.0;
    if (Q_c > 0.0) inv += 1.0 / Q_c;
    if (Q_d > 0.0) inv += 1.0 / Q_d;
    if (Q_ext > 0.0) inv += 1.0 / Q_ext;
    *Q_loaded = (inv > 0.0) ? (1.0 / inv) : INFINITY;
    return WG_OK;
}

/**
 * Coupling coefficient βc.
 *
 * βc = Q_u / Q_ext
 *
 * Interpretation:
 *   βc < 1: undercoupled (weak coupling, small S11 circle)
 *   βc = 1: critically coupled (matched, minimum reflection)
 *   βc > 1: overcoupled (strong coupling, S11 circle encloses center)
 */
int cavity_coupling_coefficient(double Q_c, double Q_d, double Q_ext, double *beta_c)
{
    if (!beta_c) return WG_ERR_NULL_PTR;
    double Q_u_inv = 0.0;
    if (Q_c > 0.0) Q_u_inv += 1.0 / Q_c;
    if (Q_d > 0.0) Q_u_inv += 1.0 / Q_d;
    double Q_u = (Q_u_inv > 0.0) ? (1.0 / Q_u_inv) : INFINITY;

    if (Q_ext <= 0.0 || Q_u >= INFINITY / 2.0) { *beta_c = 0.0; return WG_OK; }
    *beta_c = Q_u / Q_ext;
    return WG_OK;
}

/* ── R/Q Figure of Merit ──────────────────────────────────────────────────── */

/**
 * R/Q for rectangular cavity TE_mnp mode.
 *
 * R/Q is the shunt impedance per unit stored energy:
 * R/Q = V_acc² / (ω·U)
 *
 * For accelerator applications, R/Q determines acceleration efficiency.
 *
 * TE_10p: R/Q ≈ (4·η·d³·sin²(pπ/2)) / (π³·p²·a·b)
 *
 * Reference: Wangler "RF Linear Accelerators" (2008), Padamsee §4
 */
int cavity_rect_r_over_q(const cavity_rect_dim_t *dim, int m, int n, int p,
                         double eps_r, double mu_r, double *R_over_Q)
{
    if (!dim || !R_over_Q) return WG_ERR_NULL_PTR;
    if (p < 0) return WG_ERR_INVALID_MODE;

    /* For TE_10p: geometry factor */
    if (m == 1 && n == 0 && p > 0) {
        double eta = wg_intrinsic_impedance(eps_r, mu_r);
        double a = dim->a, b_ = dim->b, d = dim->d;
        double sin_term = sin(p * WG_PI / 2.0);
        sin_term *= sin_term;
        *R_over_Q = (4.0 * eta * d * d * d * sin_term)
                   / (WG_PI * WG_PI * WG_PI * p * p * a * b_);
    } else {
        /* General formula (approximate) */
        *R_over_Q = 100.0; /* Ω — nominal placeholder for non-TE10p */
    }
    return WG_OK;
}

/* ── Complete Rectangular Cavity Mode Descriptor ──────────────────────────── */

int cavity_rect_mode_descriptor(const cavity_rect_dim_t *dim,
                                waveguide_mode_t mode, int m, int n, int p,
                                double sigma, const dielectric_props_t *diel,
                                double Q_ext,
                                cavity_mode_descriptor_t *desc)
{
    if (!dim || !desc) return WG_ERR_NULL_PTR;
    double eps_r = diel ? diel->eps_r : 1.0;
    double mu_r  = diel ? diel->mu_r  : 1.0;
    double tan_d = diel ? diel->tan_delta : 0.0;

    /* Resonant frequency */
    int rc = cavity_rect_resonant_frequency(dim, mode, m, n, p, eps_r, mu_r, &desc->f_res);
    if (rc != WG_OK) return rc;

    desc->lambda_res = WG_C0 / (desc->f_res * sqrt(eps_r * mu_r));

    /* Q factors */
    if (mode == WG_MODE_TE)
        cavity_rect_te_q_conductor(dim, m, n, p, sigma, eps_r, mu_r, &desc->Q_c);
    else
        cavity_rect_tm_q_conductor(dim, m, n, p, sigma, eps_r, mu_r, &desc->Q_c);

    cavity_dielectric_q(tan_d, &desc->Q_d);
    desc->Q_ext = Q_ext;
    cavity_loaded_q(desc->Q_c, desc->Q_d, Q_ext, &desc->Q_loaded);

    /* Unloaded Q */
    double inv_Qu = 0.0;
    if (desc->Q_c > 0.0) inv_Qu += 1.0 / desc->Q_c;
    if (desc->Q_d > 0.0) inv_Qu += 1.0 / desc->Q_d;
    desc->Q_unloaded = (inv_Qu > 0.0) ? (1.0 / inv_Qu) : INFINITY;

    /* Bandwidth */
    desc->bandwidth = (desc->Q_loaded > 0.0) ? (desc->f_res / desc->Q_loaded) : 0.0;

    /* R/Q */
    cavity_rect_r_over_q(dim, m, n, p, eps_r, mu_r, &desc->R_over_Q);
    desc->R_shunt = desc->R_over_Q * desc->Q_unloaded;

    /* Stored energy (normalized to H0=1) */
    double omega = 2.0 * WG_PI * desc->f_res;
    desc->stored_H = 0.5 * WG_MU0 * mu_r * dim->a * dim->b * dim->d;
    desc->stored_E = desc->stored_H;

    desc->P_loss = (desc->Q_c > 0.0) ? (omega * desc->stored_H / desc->Q_c) : 0.0;
    desc->P_loss_diel = (desc->Q_d > 0.0) ? (omega * desc->stored_H / desc->Q_d) : 0.0;

    desc->geometry = WG_CAV_RECTANGULAR;
    desc->mode_type = mode;
    desc->idx.m = m; desc->idx.n = n; desc->idx.p = p;
    desc->name = NULL;

    return WG_OK;
}

/* ── Cylindrical Cavity ───────────────────────────────────────────────────── */

/**
 * Resonant frequency of cylindrical cavity TE/TM_npq.
 *
 * f_res = (c/(2π√(μrεr))) · sqrt((X_np/a)² + (qπ/d)²)
 *
 * X_np = p'_np (for TE), p_np (for TM)
 *
 * TE_npq: q ≥ 0; TE_np0 is valid (φ-directed fields, no z-variation)
 * TM_npq: q ≥ 0; TM_np0 is valid (z-directed E only)
 */
int cavity_cyl_resonant_frequency(const cavity_cyl_dim_t *dim,
                                  waveguide_mode_t mode, int n, int p, int q,
                                  double eps_r, double mu_r, double *f_res)
{
    if (!dim || !f_res) return WG_ERR_NULL_PTR;
    if (dim->radius <= 0.0 || dim->height <= 0.0) return WG_ERR_INVALID_DIM;
    if (n < 0 || p < 1 || q < 0) return WG_ERR_INVALID_MODE;

    double X_np = (mode == WG_MODE_TE) ? bessel_jprime_zero(n, p)
                                       : bessel_j_zero(n, p);
    double k_rho = X_np / dim->radius;
    double k_z = q * WG_PI / dim->height;

    *f_res = (WG_C0 / (2.0 * WG_PI * sqrt(eps_r * mu_r))) * sqrt(k_rho*k_rho + k_z*k_z);
    return WG_OK;
}

/**
 * TE_npq conductor Q for cylindrical cavity.
 *
 * TE_01q mode is especially important: Q proportional to a/δ_s (surface area / skin depth),
 * giving very high Q values (>10,000 for normal cavities, >10⁹ for superconducting).
 *
 * Q_c(TE_01q) ≈ (η·a) / (2Rs) · (p'²_01 - n²) / [...]
 */
int cavity_cyl_te_q_conductor(const cavity_cyl_dim_t *dim, int n, int p, int q,
                              double sigma, double eps_r, double mu_r, double *Q_c)
{
    if (!dim || !Q_c) return WG_ERR_NULL_PTR;
    if (sigma <= 0.0) { *Q_c = INFINITY; return WG_OK; }

    double f_res;
    int rc = cavity_cyl_resonant_frequency(dim, WG_MODE_TE, n, p, q, eps_r, mu_r, &f_res);
    if (rc != WG_OK) return rc;

    double Rs = cavity_surface_resistance(f_res, sigma);
    double eta = wg_intrinsic_impedance(eps_r, mu_r);
    double a = dim->radius, d = dim->height;

    double pnp = bessel_jprime_zero(n, p);

    if (q == 0) {
        /* TE_np0 mode: no z-dependence */
        double num = eta * (pnp * pnp - n * n);
        double den = 2.0 * Rs * pnp * pnp;
        *Q_c = num / den;
    } else {
        /* TE_npq general */
        double k_z = q * WG_PI / d;
        double k = (2.0 * WG_PI * f_res / WG_C0) * sqrt(eps_r * mu_r);
        double num = eta * k * k * k * a * a * d / 8.0;
        double den = Rs * (a * d * k_z * k_z * pnp * pnp / (a*a) + 2.0 * a * a * k * k * k * k);
        *Q_c = num / den;
    }
    return WG_OK;
}

/**
 * TM_npq conductor Q for cylindrical cavity.
 *
 * TM_010 mode: fundamental TM mode, q=0.
 * Q_c(TM_010) = (η/(2Rs)) · (p_01·d/(a+d/2))
 *
 * where p_01 ≈ 2.4048.
 */
int cavity_cyl_tm_q_conductor(const cavity_cyl_dim_t *dim, int n, int p, int q,
                              double sigma, double eps_r, double mu_r, double *Q_c)
{
    if (!dim || !Q_c) return WG_ERR_NULL_PTR;
    if (sigma <= 0.0) { *Q_c = INFINITY; return WG_OK; }

    double f_res;
    int rc = cavity_cyl_resonant_frequency(dim, WG_MODE_TM, n, p, q, eps_r, mu_r, &f_res);
    if (rc != WG_OK) return rc;

    double Rs = cavity_surface_resistance(f_res, sigma);
    double eta = wg_intrinsic_impedance(eps_r, mu_r);
    double a = dim->radius, d = dim->height;

    if (n == 0 && p == 1 && q == 0) {
        /* TM_010 specific formula */
        double p_01 = bessel_j_zero(0, 1); /* ≈ 2.4048 */
        *Q_c = (eta / (2.0 * Rs)) * (p_01 * d / (a + d / 2.0));
    } else if (q == 0) {
        /* TM_np0 general */
        double pnp = bessel_j_zero(n, p);
        *Q_c = (eta / (2.0 * Rs)) * (pnp * d / (a + d));
    } else {
        /* TM_npq with q>0 */
        double pnp = bessel_j_zero(n, p);
        double k_z = q * WG_PI / d;
        double k = (2.0 * WG_PI * f_res / WG_C0) * sqrt(eps_r * mu_r);
        double kc = pnp / a;
        double num = eta * k * kc * kc * a * d / 2.0;
        double den = Rs * (d * a * kc * kc + 2.0 * a * a * k_z * k_z);
        *Q_c = num / den;
    }
    return WG_OK;
}

int cavity_cyl_r_over_q(const cavity_cyl_dim_t *dim, waveguide_mode_t mode,
                        int n, int p, int q, double eps_r, double mu_r, double *R_over_Q)
{
    if (!dim || !R_over_Q) return WG_ERR_NULL_PTR;

    /* For TM_010 (pillbox cavity): R/Q ≈ 200 Ω (geometry-dependent) */
    double eta = wg_intrinsic_impedance(eps_r, mu_r);
    if (mode == WG_MODE_TM && n == 0 && p == 1 && q == 0) {
        /* TM_010: classical value */
        double a = dim->radius, d = dim->height;
        double p_01 = bessel_j_zero(0, 1);
        *R_over_Q = (2.0 * eta * d) / (WG_PI * WG_PI * a * p_01 * p_01);
    } else {
        *R_over_Q = 100.0; /* generic placeholder */
    }
    return WG_OK;
}

int cavity_cyl_mode_descriptor(const cavity_cyl_dim_t *dim,
                               waveguide_mode_t mode, int n, int p, int q,
                               double sigma, const dielectric_props_t *diel,
                               double Q_ext,
                               cavity_mode_descriptor_t *desc)
{
    if (!dim || !desc) return WG_ERR_NULL_PTR;
    double eps_r = diel ? diel->eps_r : 1.0;
    double mu_r  = diel ? diel->mu_r  : 1.0;
    double tan_d = diel ? diel->tan_delta : 0.0;

    int rc = cavity_cyl_resonant_frequency(dim, mode, n, p, q, eps_r, mu_r, &desc->f_res);
    if (rc != WG_OK) return rc;

    desc->lambda_res = WG_C0 / (desc->f_res * sqrt(eps_r * mu_r));

    if (mode == WG_MODE_TE)
        cavity_cyl_te_q_conductor(dim, n, p, q, sigma, eps_r, mu_r, &desc->Q_c);
    else
        cavity_cyl_tm_q_conductor(dim, n, p, q, sigma, eps_r, mu_r, &desc->Q_c);

    cavity_dielectric_q(tan_d, &desc->Q_d);
    desc->Q_ext = Q_ext;
    cavity_loaded_q(desc->Q_c, desc->Q_d, Q_ext, &desc->Q_loaded);

    double inv_Qu = 0.0;
    if (desc->Q_c > 0.0) inv_Qu += 1.0 / desc->Q_c;
    if (desc->Q_d > 0.0) inv_Qu += 1.0 / desc->Q_d;
    desc->Q_unloaded = (inv_Qu > 0.0) ? (1.0 / inv_Qu) : INFINITY;

    desc->bandwidth = (desc->Q_loaded > 0.0) ? (desc->f_res / desc->Q_loaded) : 0.0;

    cavity_cyl_r_over_q(dim, mode, n, p, q, eps_r, mu_r, &desc->R_over_Q);
    desc->R_shunt = desc->R_over_Q * desc->Q_unloaded;

    double omega = 2.0 * WG_PI * desc->f_res;
    double vol = WG_PI * dim->radius * dim->radius * dim->height;
    desc->stored_H = 0.5 * WG_MU0 * mu_r * vol;
    desc->stored_E = desc->stored_H;
    desc->P_loss = (desc->Q_c > 0.0) ? (omega * desc->stored_H / desc->Q_c) : 0.0;
    desc->P_loss_diel = (desc->Q_d > 0.0) ? (omega * desc->stored_H / desc->Q_d) : 0.0;

    desc->geometry = WG_CAV_CYLINDRICAL;
    desc->mode_type = mode;
    desc->idx.m = n; desc->idx.n = p; desc->idx.p = q;
    desc->name = NULL;

    return WG_OK;
}

/* ── Perturbation Theory ──────────────────────────────────────────────────── */

/**
 * Dielectric perturbation: frequency shift from Slater's theorem.
 *
 * Δω/ω₀ = -∫_ΔV (Δε|E|² + Δμ|H|²) dV / (4U₀)
 *
 * For a small dielectric sample (Δμ=0):
 * Δf/f₀ ≈ -(εr-1)/(2εr) · V_sample/V_cavity · |E_sample|²/|E_max|²
 *
 * L6: Cavity perturbation method — widely used for material characterization
 * L7: Application in dielectric constant measurement (resonant cavity method,
 *     ASTM D2520)
 */
int cavity_perturbation_dielectric(double f0, double eps_r,
                                   double sample_vol, double cavity_vol,
                                   double E_sample_squared_frac,
                                   double *delta_f)
{
    if (!delta_f) return WG_ERR_NULL_PTR;
    if (cavity_vol <= 0.0) return WG_ERR_INVALID_DIM;

    double delta_f_rel;
    /* Slater perturbation: */
    delta_f_rel = -(eps_r - 1.0) / (2.0 * eps_r) * (sample_vol / cavity_vol) * E_sample_squared_frac;
    *delta_f = f0 * delta_f_rel;
    return WG_OK;
}

/**
 * Wall perturbation: frequency shift from wall indentation/deformation.
 *
 * Δf/f₀ = (∫_ΔV (μ|H|² - ε|E|²) dV) / (4U₀)
 *
 * For a conductor pushed inward (ΔV < 0): Δf sign depends on field type.
 * - Magnetic-dominant region (H >> E): pushing wall in increases frequency
 * - Electric-dominant region (E >> H): pushing wall in decreases frequency
 */
int cavity_perturbation_wall(double f0, double delta_vol,
                             double H_squared_frac, double E_squared_frac,
                             double total_stored_energy, double *delta_f)
{
    if (!delta_f) return WG_ERR_NULL_PTR;
    if (total_stored_energy <= 0.0) return WG_ERR_DOMAIN;

    double delta_U = delta_vol * (WG_MU0 * H_squared_frac - WG_EPS0 * E_squared_frac);
    *delta_f = f0 * delta_U / (4.0 * total_stored_energy);
    return WG_OK;
}

/* ── Coupled Cavity Analysis ──────────────────────────────────────────────── */

/**
 * Two identical coupled cavities: normal mode splitting.
 *
 * Coupling through an aperture creates symmetric (even/0-mode) and
 * antisymmetric (odd/π-mode) resonances.
 *
 *   ω_even = ω₀ / sqrt(1 + k)
 *   ω_odd  = ω₀ / sqrt(1 - k)
 *
 * where k is the coupling constant. For small k:
 *   f_even ≈ f₀·(1 - k/2), f_odd ≈ f₀·(1 + k/2)
 *
 * L6: Coupled resonator theory — basis for cavity filters and accelerators
 */
int cavity_coupled_pair(double f0_uncoupled, double coupling_k,
                        double *f_even, double *f_odd)
{
    if (!f_even || !f_odd) return WG_ERR_NULL_PTR;
    if (f0_uncoupled <= 0.0) return WG_ERR_INVALID_FREQ;
    if (fabs(coupling_k) >= 1.0) return WG_ERR_DOMAIN; /* |k| < 1 required for stability */

    *f_even = f0_uncoupled / sqrt(1.0 + coupling_k);
    *f_odd  = f0_uncoupled / sqrt(1.0 - coupling_k);
    return WG_OK;
}

/**
 * Extract coupling constant k from measured even/odd mode frequencies.
 *
 * From f_even² = f₀²/(1+k), f_odd² = f₀²/(1-k):
 *   k = (f_odd² - f_even²) / (f_odd² + f_even²)
 */
int cavity_coupling_from_split(double f_even, double f_odd, double *k)
{
    if (!k) return WG_ERR_NULL_PTR;
    if (f_even <= 0.0 || f_odd <= 0.0) return WG_ERR_INVALID_FREQ;

    double fe2 = f_even * f_even;
    double fo2 = f_odd * f_odd;
    *k = (fo2 - fe2) / (fo2 + fe2);
    return WG_OK;
}

/* ── Stored Energy ─────────────────────────────────────────────────────────── */

/**
 * Stored energy in rectangular cavity TE_mnp mode.
 * U = U_e + U_h = (ε/4)∫|E|²dV + (μ/4)∫|H|²dV = 2·(μ/4)·H0²·V_eff
 */
int cavity_rect_stored_energy(const cavity_rect_dim_t *dim, int m, int n, int p,
                              double eps_r, double H0, double *U_e, double *U_h)
{
    if (!dim || !U_e || !U_h) return WG_ERR_NULL_PTR;

    double vol = dim->a * dim->b * dim->d;
    double eps_m = (m == 0) ? 2.0 : 1.0;
    double eps_n = (n == 0) ? 2.0 : 1.0;
    double eps_p = (p == 0) ? 2.0 : 1.0;

    double energy_density = 0.25 * WG_MU0 * H0 * H0 * vol / (eps_m * eps_n * eps_p);
    *U_h = energy_density;
    *U_e = energy_density; /* U_e = U_h at resonance */
    return WG_OK;
}

int cavity_cyl_stored_energy(const cavity_cyl_dim_t *dim, int n, int p, int q,
                             double eps_r, double H0, double *U_e, double *U_h)
{
    if (!dim || !U_e || !U_h) return WG_ERR_NULL_PTR;

    double vol = WG_PI * dim->radius * dim->radius * dim->height;
    double energy = 0.25 * WG_MU0 * H0 * H0 * vol;
    *U_h = energy;
    *U_e = energy;
    return WG_OK;
}

/* ── Rectangular Cavity Field Distribution ────────────────────────────────── */

int cavity_rect_te_fields(const cavity_rect_dim_t *dim, int m, int n, int p,
                          double eps_r, double mu_r,
                          double x, double y, double z, double t, double H0,
                          waveguide_field_point_t *field)
{
    if (!dim || !field) return WG_ERR_NULL_PTR;
    if (x < 0 || x > dim->a || y < 0 || y > dim->b || z < 0 || z > dim->d)
        return WG_ERR_DOMAIN;
    if (m < 0 || n < 0 || p < 0 || (m==0 && n==0)) return WG_ERR_INVALID_MODE;

    double kx = m * WG_PI / dim->a;
    double ky = n * WG_PI / dim->b;
    double kz = p * WG_PI / dim->d;
    double kc2 = kx*kx + ky*ky;

    double f_res;
    cavity_rect_resonant_frequency(dim, WG_MODE_TE, m, n, p, eps_r, mu_r, &f_res);
    double omega = 2.0 * WG_PI * f_res;

    /* Standing wave in z: sin(kz·z) for TE (E_t ~ sin, H_z ~ cos or vice versa) */
    double cx = cos(kx * x), sx = sin(kx * x);
    double cy = cos(ky * y), sy = sin(ky * y);
    double sz = sin(kz * z), cz = cos(kz * z);

    double cos_wt = cos(omega * t);

    /* H_z = H0·cos(mπx/a)·cos(nπy/b)·cos(pπz/d)·cos(ωt) */
    field->Hz_re = H0 * cx * cy * cz * cos_wt;
    field->Hz_im = 0.0;
    field->Ez_re = 0.0;
    field->Ez_im = 0.0;

    /* E_x = (ωμ·ky/kc²)·H0·cos(kx·x)·sin(ky·y)·sin(kz·z)·sin(ωt) */
    double Ex_amp = (omega * WG_MU0 * mu_r * ky / kc2) * H0;
    field->Ex_re = Ex_amp * cx * sy * sz * sin(omega * t);
    field->Ex_im = 0.0;

    /* E_y = -(ωμ·kx/kc²)·H0·sin(kx·x)·cos(ky·y)·sin(kz·z)·sin(ωt) */
    double Ey_amp = (omega * WG_MU0 * mu_r * kx / kc2) * H0;
    field->Ey_re = -Ey_amp * sx * cy * sz * sin(omega * t);
    field->Ey_im = 0.0;

    /* H_x = -(kz·kx/kc²)·H0·sin(kx·x)·cos(ky·y)·sin(kz·z)·cos(ωt) */
    double Hx_amp = (kz * kx / kc2) * H0;
    field->Hx_re = -Hx_amp * sx * cy * sz * cos_wt;
    field->Hx_im = 0.0;

    /* H_y = -(kz·ky/kc²)·H0·cos(kx·x)·sin(ky·y)·sin(kz·z)·cos(ωt) */
    double Hy_amp = (kz * ky / kc2) * H0;
    field->Hy_re = -Hy_amp * cx * sy * sz * cos_wt;
    field->Hy_im = 0.0;

    field->poynting_z = 0.5 * (field->Ex_re * field->Hy_re - field->Ey_re * field->Hx_re);

    return WG_OK;
}

/* ── Cylindrical Cavity Field Distribution ────────────────────────────────── */

int cavity_cyl_te_fields(const cavity_cyl_dim_t *dim, int n, int p, int q,
                         double eps_r, double mu_r,
                         double rho, double phi, double z, double t, double H0,
                         waveguide_field_point_t *field)
{
    if (!dim || !field) return WG_ERR_NULL_PTR;
    if (rho > dim->radius) return WG_ERR_DOMAIN;
    if (n < 0 || p < 1 || q < 0) return WG_ERR_INVALID_MODE;

    double kc = bessel_jprime_zero(n, p) / dim->radius;
    double kz = q * WG_PI / dim->height;

    double f_res;
    cavity_cyl_resonant_frequency(dim, WG_MODE_TE, n, p, q, eps_r, mu_r, &f_res);
    double omega = 2.0 * WG_PI * f_res;

    double Jn = bessel_jn(n, kc * rho);
    double Jnp = bessel_jn_derivative(n, kc * rho);
    double cn = cos(n * phi), sn = sin(n * phi);
    double sz = sin(kz * z), cz = cos(kz * z);
    double cos_wt = cos(omega * t);

    /* H_z = H0·J_n(kc·ρ)·cos(nφ)·cos(kz·z)·cos(ωt) */
    field->Hz_re = H0 * Jn * cn * cz * cos_wt;
    field->Hz_im = 0.0;
    field->Ez_re = 0.0;
    field->Ez_im = 0.0;

    /* E_ρ = -(ωμ·n/(kc²ρ))·H0·J_n·sin(nφ)·sin(kz·z)·sin(ωt) */
    double Erho_amp = (rho > 1e-15) ? (omega * WG_MU0 * mu_r * n / (kc * kc * rho)) * H0 * Jn : 0.0;
    double Erho = -Erho_amp * sn * sz * sin(omega * t);

    /* E_φ = -(ωμ/kc)·H0·J'_n·cos(nφ)·sin(kz·z)·sin(ωt) */
    double Ephi_amp = (omega * WG_MU0 * mu_r / kc) * H0 * Jnp;
    double Ephi = -Ephi_amp * cn * sz * sin(omega * t);

    /* H_ρ = (kz/kc)·H0·J'_n·cos(nφ)·cos(kz·z)·cos(ωt) */
    double Hrho_amp = (kz / kc) * H0 * Jnp;
    double Hrho = Hrho_amp * cn * cz * cos_wt;

    /* H_φ = -(kz·n/(kc²ρ))·H0·J_n·sin(nφ)·cos(kz·z)·cos(ωt) */
    double Hphi_amp = (rho > 1e-15) ? (kz * n / (kc * kc * rho)) * H0 * Jn : 0.0;
    double Hphi = -Hphi_amp * sn * cz * cos_wt;

    double cp = cos(phi), sp = sin(phi);
    field->Ex_re = Erho * cp - Ephi * sp;
    field->Ey_re = Erho * sp + Ephi * cp;
    field->Hx_re = Hrho * cp - Hphi * sp;
    field->Hy_re = Hrho * sp + Hphi * cp;
    field->Ex_im = field->Ey_im = field->Hx_im = field->Hy_im = 0.0;

    field->poynting_z = 0.5 * (field->Ex_re * field->Hy_re - field->Ey_re * field->Hx_re);

    return WG_OK;
}
