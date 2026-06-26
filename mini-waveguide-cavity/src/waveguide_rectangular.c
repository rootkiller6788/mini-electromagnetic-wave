/**
 * waveguide_rectangular.c — Rectangular Waveguide TE/TM Mode Analysis
 *
 * Complete implementation of rectangular waveguide theory:
 *   - Cutoff frequency calculation for TE_mn and TM_mn
 *   - Propagation constant, guide wavelength, wave impedance
 *   - Conductor/dielectric attenuation
 *   - Field distribution computation
 *   - Power handling and power flow
 *   - Standard WR waveguide database
 *   - Mode listing and sorting
 *
 * Key equations (from separation of variables):
 *   kc² = kx² + ky² = (mπ/a)² + (nπ/b)²
 *   fc = kc / (2π√(με)) = c·kc / (2π√(μrεr))
 *   β = √(k₀² - kc²)  for propagating modes
 *
 * References:
 *   Pozar §3.3, Ulaby & Ravaioli §8, Collin §3-4
 *   MIT 6.630 · Stanford EE247 · Berkeley EE117
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "waveguide_defs.h"
#include "waveguide_rectangular.h"

/* Forward declarations of functions defined in waveguide_core.c */
extern double wg_intrinsic_impedance(double eps_r, double mu_r);
extern double wg_surface_resistance(double f, double sigma, double mu_r);
extern double wg_wavenumber_free(double f, double eps_r, double mu_r);
extern waveguide_propagation_t wg_classify_propagation(double f, double fc);
extern const dielectric_props_t* wg_dielectric_lookup(dielectric_material_t mat);
extern int wg_validate_rect_dim(const waveguide_rect_dim_t *dim);
extern int wg_validate_circ_dim(const waveguide_circ_dim_t *dim);
extern int wg_guide_wavelength(double f, double fc, double eps_r, double mu_r, double *lg);
extern int wg_propagation_beta(double f, double fc, double eps_r, double mu_r, double *beta, waveguide_propagation_t *state);
extern int wg_te_impedance(double f, double fc, double eps_r, double mu_r, double *z);
extern int wg_tm_impedance(double f, double fc, double eps_r, double mu_r, double *z);
extern int wg_phase_velocity(double f, double fc, double eps_r, double mu_r, double *vp);
extern int wg_group_velocity(double f, double fc, double eps_r, double mu_r, double *vg);
extern int wg_dielectric_attenuation_base(double f, double fc, double eps_r, double mu_r, double tan_d, double *ad);

/* ── Cutoff Calculations ──────────────────────────────────────────────────── */

/**
 * Rectangular waveguide cutoff wavenumber.
 *
 * kc = sqrt((mπ/a)² + (nπ/b)²)
 *
 * This is the eigenvalue of the transverse Helmholtz equation:
 *   ∇_t²ψ + kc²ψ = 0   with ψ = 0 (TM) or ∂ψ/∂n = 0 (TE) on walls.
 *
 * L3: Separation of variables in Cartesian coordinates
 * L4: Cutoff condition from Helmholtz eigenvalue problem
 */
int rect_cutoff_wavenumber(const waveguide_rect_dim_t *dim, int m, int n, double *kc)
{
    if (!dim || !kc) return WG_ERR_NULL_PTR;
    if (dim->a <= 0.0 || dim->b <= 0.0) return WG_ERR_INVALID_DIM;

    double kx = (m * WG_PI) / dim->a;
    double ky = (n * WG_PI) / dim->b;
    *kc = sqrt(kx * kx + ky * ky);
    return WG_OK;
}

/**
 * TE_mn cutoff frequency.
 *
 * Theorem: fc_TE = (c/(2·√(μrεr))) · sqrt((m/a)² + (n/b)²)
 * with m,n ≥ 0, m+n > 0 (both cannot be zero).
 *
 * L4: Cutoff frequency theorem from waveguide eigenvalue
 */
int rect_te_cutoff(const waveguide_rect_dim_t *dim, int m, int n,
                   double eps_r, double mu_r, double *fc)
{
    if (!dim || !fc) return WG_ERR_NULL_PTR;
    if (m < 0 || n < 0) return WG_ERR_INVALID_MODE;
    if (m == 0 && n == 0) return WG_ERR_INVALID_MODE; /* TE00 doesn't exist */
    if (dim->a <= 0.0 || dim->b <= 0.0) return WG_ERR_INVALID_DIM;
    if (eps_r <= 0.0 || mu_r <= 0.0) return WG_ERR_INVALID_MATERIAL;

    double kc;
    int rc = rect_cutoff_wavenumber(dim, m, n, &kc);
    if (rc != WG_OK) return rc;

    *fc = (WG_C0 * kc) / (2.0 * WG_PI * sqrt(eps_r * mu_r));
    return WG_OK;
}

/**
 * TM_mn cutoff frequency.
 *
 * Same formula as TE but m,n ≥ 1 (both must be ≥ 1 for non-trivial TM).
 *
 * TM00, TM0n, TMm0 are not valid modes because:
 * - TM00: Ez would be constant (violates boundary conditions)
 * - TM0n: Ez ∝ sin(nπy/b) has no x-variation → E_x = 0 everywhere
 *   (can still exist if n≥1 but is degenerate with TE mode)
 */
int rect_tm_cutoff(const waveguide_rect_dim_t *dim, int m, int n,
                   double eps_r, double mu_r, double *fc)
{
    if (!dim || !fc) return WG_ERR_NULL_PTR;
    if (m < 1 || n < 1) return WG_ERR_INVALID_MODE; /* TM requires m,n ≥ 1 */
    if (dim->a <= 0.0 || dim->b <= 0.0) return WG_ERR_INVALID_DIM;
    if (eps_r <= 0.0 || mu_r <= 0.0) return WG_ERR_INVALID_MATERIAL;

    /* Same cutoff formula as TE */
    return rect_te_cutoff(dim, m, n, eps_r, mu_r, fc);
}

/* ── Propagation Parameters ───────────────────────────────────────────────── */

/**
 * Guide wavelength for rectangular mode.
 *
 * λg = λ₀ / sqrt(1 - (fc/f)²)
 */
int rect_guide_wavelength(const waveguide_rect_dim_t *dim, int m, int n,
                          double f, double eps_r, double mu_r, double *lambda_g)
{
    if (!dim || !lambda_g) return WG_ERR_NULL_PTR;
    int rc = wg_validate_rect_dim(dim);
    if (rc != WG_OK) return rc;

    double fc;
    rc = rect_te_cutoff(dim, m, n, eps_r, mu_r, &fc);
    if (rc != WG_OK) return rc;

    return wg_guide_wavelength(f, fc, eps_r, mu_r, lambda_g);
}

/**
 * Propagation constant β for rectangular mode.
 */
int rect_propagation_constant(const waveguide_rect_dim_t *dim, int m, int n,
                              double f, double eps_r, double mu_r, double *beta)
{
    if (!dim || !beta) return WG_ERR_NULL_PTR;
    double fc;
    int rc = rect_te_cutoff(dim, m, n, eps_r, mu_r, &fc);
    if (rc != WG_OK) return rc;

    waveguide_propagation_t state;
    return wg_propagation_beta(f, fc, eps_r, mu_r, beta, &state);
}

/* ── Wave Impedance ───────────────────────────────────────────────────────── */

/**
 * TE wave impedance in rectangular waveguide.
 * Z_TE = η / sqrt(1 - (fc/f)²)
 */
int rect_te_impedance(const waveguide_rect_dim_t *dim, int m, int n,
                      double f, double eps_r, double mu_r, double *z_te)
{
    if (!dim || !z_te) return WG_ERR_NULL_PTR;
    double fc;
    int rc = rect_te_cutoff(dim, m, n, eps_r, mu_r, &fc);
    if (rc != WG_OK) return rc;
    return wg_te_impedance(f, fc, eps_r, mu_r, z_te);
}

/**
 * TM wave impedance in rectangular waveguide.
 * Z_TM = η · sqrt(1 - (fc/f)²)
 */
int rect_tm_impedance(const waveguide_rect_dim_t *dim, int m, int n,
                      double f, double eps_r, double mu_r, double *z_tm)
{
    if (!dim || !z_tm) return WG_ERR_NULL_PTR;
    double fc;
    int rc = rect_tm_cutoff(dim, m, n, eps_r, mu_r, &fc);
    if (rc != WG_OK) return rc;
    return wg_tm_impedance(f, fc, eps_r, mu_r, z_tm);
}

/* ── Phase and Group Velocity ─────────────────────────────────────────────── */

int rect_phase_velocity(const waveguide_rect_dim_t *dim, int m, int n,
                        double f, double eps_r, double mu_r, double *vp)
{
    if (!dim || !vp) return WG_ERR_NULL_PTR;
    double fc;
    int rc = rect_te_cutoff(dim, m, n, eps_r, mu_r, &fc);
    if (rc != WG_OK) return rc;
    return wg_phase_velocity(f, fc, eps_r, mu_r, vp);
}

int rect_group_velocity(const waveguide_rect_dim_t *dim, int m, int n,
                        double f, double eps_r, double mu_r, double *vg)
{
    if (!dim || !vg) return WG_ERR_NULL_PTR;
    double fc;
    int rc = rect_te_cutoff(dim, m, n, eps_r, mu_r, &fc);
    if (rc != WG_OK) return rc;
    return wg_group_velocity(f, fc, eps_r, mu_r, vg);
}

/* ── Complete Mode Descriptor ─────────────────────────────────────────────── */

/**
 * Fill a complete mode descriptor for a rectangular waveguide mode at
 * operating frequency f.
 *
 * Combines all quantities: fc, λc, λg, β, α_c, α_d, vp, vg, Z_wave, prop_state.
 *
 * L1-L4: Complete synthesis of all mode properties
 */
int rect_mode_descriptor(const waveguide_rect_dim_t *dim,
                         waveguide_mode_t mode, int m, int n,
                         double f, double sigma,
                         const dielectric_props_t *diel,
                         waveguide_mode_descriptor_t *desc)
{
    if (!dim || !desc) return WG_ERR_NULL_PTR;
    int rc = wg_validate_rect_dim(dim);
    if (rc != WG_OK) return rc;
    if (mode != WG_MODE_TE && mode != WG_MODE_TM) return WG_ERR_INVALID_MODE;

    double eps_r = diel ? diel->eps_r : 1.0;
    double mu_r  = diel ? diel->mu_r  : 1.0;
    double tan_d = diel ? diel->tan_delta : 0.0;

    /* Cutoff */
    if (mode == WG_MODE_TE)
        rc = rect_te_cutoff(dim, m, n, eps_r, mu_r, &desc->fc);
    else
        rc = rect_tm_cutoff(dim, m, n, eps_r, mu_r, &desc->fc);
    if (rc != WG_OK) return rc;

    /* Cutoff wavenumber and wavelength */
    double kc;
    rect_cutoff_wavenumber(dim, m, n, &kc);
    desc->kc = kc;
    desc->lambda_c = (kc > 0.0) ? (2.0 * WG_PI) / kc : INFINITY;

    /* Propagation state */
    desc->prop_state = wg_classify_propagation(f, desc->fc);

    if (desc->prop_state == WG_PROP_PROPAGATING) {
        /* Propagation constant */
        double k0 = wg_wavenumber_free(f, eps_r, mu_r);
        desc->beta = k0 * sqrt(1.0 - (desc->fc/f)*(desc->fc/f));

        /* Guide wavelength */
        desc->lambda_g = (2.0 * WG_PI) / desc->beta;

        /* Wave impedance */
        double eta = wg_intrinsic_impedance(eps_r, mu_r);
        double factor = sqrt(1.0 - (desc->fc/f)*(desc->fc/f));
        desc->z_wave = (mode == WG_MODE_TE) ? (eta / factor) : (eta * factor);
        desc->z0 = desc->z_wave;

        /* Velocities */
        desc->vp = WG_C0 / sqrt(eps_r * mu_r) / factor;
        desc->vg = WG_C0 / sqrt(eps_r * mu_r) * factor;

        /* Conductor attenuation */
        if (sigma > 0.0) {
            if (mode == WG_MODE_TE && n == 0) {
                /* TE_m0 special case */
                double Rs = wg_surface_resistance(f, sigma, mu_r);
                double eta_val = wg_intrinsic_impedance(eps_r, mu_r);
                double denom = eta_val * dim->b * factor;
                desc->alpha_c = Rs * (1.0 + (2.0*dim->b/dim->a)*(desc->fc/f)*(desc->fc/f)) / denom;
            } else if (mode == WG_MODE_TE) {
                /* General TE_mn */
                double Rs = wg_surface_resistance(f, sigma, mu_r);
                double eta_val = wg_intrinsic_impedance(eps_r, mu_r);
                double denom = eta_val * dim->b * factor;
                double term1 = (1.0 / (dim->b)) * (1.0 + (2.0*dim->b/dim->a)*(desc->fc/f)*(desc->fc/f));
                double mfac = ((double)(m*m)*dim->b)/((double)(m*m)*dim->b + (double)(n*n)*dim->a);
                desc->alpha_c = Rs * term1 * mfac / denom;
            } else {
                /* TM attenuation */
                double Rs = wg_surface_resistance(f, sigma, mu_r);
                double eta_val = wg_intrinsic_impedance(eps_r, mu_r);
                double k0 = wg_wavenumber_free(f, eps_r, mu_r);
                double num = 2.0 * Rs * (m*m*dim->b*dim->b*dim->b + n*n*dim->a*dim->a*dim->a);
                double denom = eta_val * dim->a * dim->b * (m*m*dim->b*dim->b + n*n*dim->a*dim->a) * factor;
                desc->alpha_c = num / denom;
            }
        } else {
            desc->alpha_c = 0.0;
        }

        /* Dielectric attenuation */
        if (tan_d > 0.0) {
            double k0 = wg_wavenumber_free(f, eps_r, mu_r);
            desc->alpha_d = (k0 * k0 * tan_d) / (2.0 * desc->beta);
        } else {
            desc->alpha_d = 0.0;
        }
    } else {
        /* Below cutoff: evanescent or at cutoff */
        desc->beta = 0.0;
        desc->lambda_g = INFINITY;
        desc->z_wave = INFINITY;
        desc->z0 = INFINITY;
        desc->vp = INFINITY;
        desc->vg = 0.0;
        desc->alpha_c = 0.0;
        desc->alpha_d = 0.0;
    }

    /* Mode identification */
    desc->geometry = WG_GEO_RECTANGULAR;
    desc->mode_type = mode;
    desc->rect_idx.m = m;
    desc->rect_idx.n = n;
    desc->name = NULL;  /* Caller can set */
    desc->is_degenerate = 0;

    return WG_OK;
}

/* ── Conductor Attenuation ────────────────────────────────────────────────── */

/**
 * TE_mn conductor attenuation — full formula.
 *
 * Reference: Pozar eq. (3.194), Collin eq. (4.7.35)
 *
 * α_c(TE_mn) = (Rs/(η·b·√(1-(fc/f)²))) ·
 *               [1 + (2b/a)·(fc/f)² · δ_{0n} + (2a/b)·(fc/f)²·(something)]
 *
 * where δ_{0n} = 1 if n=0, else varies.
 */
int rect_te_attenuation(const waveguide_rect_dim_t *dim, int m, int n,
                        double f, double sigma, double eps_r, double mu_r,
                        double *alpha_c)
{
    if (!dim || !alpha_c) return WG_ERR_NULL_PTR;
    if (m < 0 || n < 0 || (m==0 && n==0)) return WG_ERR_INVALID_MODE;

    double fc;
    int rc = rect_te_cutoff(dim, m, n, eps_r, mu_r, &fc);
    if (rc != WG_OK) return rc;
    if (f <= fc) return WG_ERR_BELOW_CUTOFF;

    double Rs = wg_surface_resistance(f, sigma, mu_r);
    double eta = wg_intrinsic_impedance(eps_r, mu_r);
    double factor = sqrt(1.0 - (fc/f)*(fc/f));

    /* General TE_mn formula:
     * α_c = (Rs/(η·b·√(1-(fc/f)²))) · [ (b/a)·(m²(b/a)+n²)/(m²(b/a)²+n²) · ((fc/f)²+1/((fc/f)²-1)) + ... ]
     *
     * Simplified for m>0, n>0 following Collin:
     */
    double term;
    double a = dim->a, b_ = dim->b;
    double fc2 = (fc/f)*(fc/f);

    if (n == 0) {
        /* TE_m0: simplified */
        term = 1.0 + (2.0 * b_ / a) * fc2;
    } else if (m == 0) {
        /* TE_0n: */
        term = 1.0 + (2.0 * a / b_) * fc2;
    } else {
        /* TE_mn general */
        double num = m*m*a + n*n*b_;
        double den = m*m*a*a + n*n*b_*b_;
        term = 1.0 + (2.0 * b_ / a) * fc2 * (m*m/(m*m + n*n*a*a/(b_*b_)));
    }

    *alpha_c = Rs * term / (eta * b_ * factor);
    return WG_OK;
}

/**
 * TM_mn conductor attenuation.
 *
 * α_c(TM_mn) = (2Rs/(η·b·√(1-(fc/f)²))) · (m²b³ + n²a³)/(m²b²a + n²a²b)
 *
 * Reference: Pozar eq. (3.195)
 */
int rect_tm_attenuation(const waveguide_rect_dim_t *dim, int m, int n,
                        double f, double sigma, double eps_r, double mu_r,
                        double *alpha_c)
{
    if (!dim || !alpha_c) return WG_ERR_NULL_PTR;
    if (m < 1 || n < 1) return WG_ERR_INVALID_MODE;

    double fc;
    int rc = rect_tm_cutoff(dim, m, n, eps_r, mu_r, &fc);
    if (rc != WG_OK) return rc;
    if (f <= fc) return WG_ERR_BELOW_CUTOFF;

    double Rs = wg_surface_resistance(f, sigma, mu_r);
    double eta = wg_intrinsic_impedance(eps_r, mu_r);
    double factor = sqrt(1.0 - (fc/f)*(fc/f));

    double a = dim->a, b_ = dim->b;
    double num = 2.0 * Rs * (m*m*b_*b_*b_ + n*n*a*a*a);
    double den = eta * a * b_ * (m*m*b_*b_ + n*n*a*a) * factor;

    *alpha_c = num / den;
    return WG_OK;
}

/**
 * Dielectric attenuation for rectangular waveguide.
 *
 * α_d = (k·tanδ)/(2·√(1-(fc/f)²)) for low-loss dielectric
 */
int rect_dielectric_attenuation(const waveguide_rect_dim_t *dim, int m, int n,
                                waveguide_mode_t mode, double f,
                                double tan_delta, double eps_r, double mu_r,
                                double *alpha_d)
{
    if (!dim || !alpha_d) return WG_ERR_NULL_PTR;

    double fc;
    int rc;
    if (mode == WG_MODE_TE)
        rc = rect_te_cutoff(dim, m, n, eps_r, mu_r, &fc);
    else
        rc = rect_tm_cutoff(dim, m, n, eps_r, mu_r, &fc);
    if (rc != WG_OK) return rc;

    return wg_dielectric_attenuation_base(f, fc, eps_r, mu_r, tan_delta, alpha_d);
}

/* ── Field Computation ────────────────────────────────────────────────────── */

/**
 * TE_mn field distribution in rectangular waveguide.
 *
 * Reference: Ulaby & Ravaioli §8-4, Pozar §3.3
 *
 * TE mode (Ez = 0):
 *   H_z = H0 · cos(kx·x) · cos(ky·y) · cos(ωt - βz)
 *
 * Solving Maxwell's equations with Ez = 0 gives:
 *   E_x =  (jωμ/kc²) · ∂Hz/∂y  = -(jωμ·ky/kc²)·H0·cos(kx·x)·sin(ky·y)
 *   E_y = -(jωμ/kc²) · ∂Hz/∂x  =  (jωμ·kx/kc²)·H0·sin(kx·x)·cos(ky·y)
 *   H_x = -(jβ/kc²) · ∂Hz/∂x  =  (jβ·kx/kc²)·H0·sin(kx·x)·cos(ky·y)
 *   H_y = -(jβ/kc²) · ∂Hz/∂y  =  (jβ·ky/kc²)·H0·cos(kx·x)·sin(ky·y)
 *
 * At time t, position z: multiply everything by cos(ωt - βz)
 */
int rect_te_fields(const waveguide_rect_dim_t *dim, int m, int n,
                   double f, double eps_r, double mu_r,
                   double x, double y, double z, double t, double H0,
                   waveguide_field_point_t *field)
{
    if (!dim || !field) return WG_ERR_NULL_PTR;
    int rc = wg_validate_rect_dim(dim);
    if (rc != WG_OK) return rc;
    if (m < 0 || n < 0 || (m==0 && n==0)) return WG_ERR_INVALID_MODE;
    if (x < 0 || x > dim->a || y < 0 || y > dim->b) return WG_ERR_DOMAIN;

    double kx = m * WG_PI / dim->a;
    double ky = n * WG_PI / dim->b;
    double kc2 = kx*kx + ky*ky;

    double fc;
    rect_te_cutoff(dim, m, n, eps_r, mu_r, &fc);
    if (f <= fc) return WG_ERR_BELOW_CUTOFF;

    double omega = 2.0 * WG_PI * f;
    double beta;
    waveguide_propagation_t state;
    wg_propagation_beta(f, fc, eps_r, mu_r, &beta, &state);
    if (state != WG_PROP_PROPAGATING) return WG_ERR_BELOW_CUTOFF;

    double phase = omega * t - beta * z;

    /* Spatial factors */
    double cx = cos(kx * x), sx = sin(kx * x);
    double cy = cos(ky * y), sy = sin(ky * y);
    double cph = cos(phase), sph = -sin(phase); /* quadrature (90° phase from j) */

    /* Hz: real, in-phase */
    field->Hz_re = H0 * cx * cy * cos(phase);
    field->Hz_im = 0.0;
    field->Ez_re = 0.0;
    field->Ez_im = 0.0;

    /* E_x = - (ωμ·ky/kc²) · H0 · cx · sy · sin(ωt-βz) */
    /* (j term gives -sin for real part when combined with cos(phase)) */
    double Ex_amp = (omega * WG_MU0 * mu_r * ky / kc2) * H0;
    field->Ex_re = -Ex_amp * cx * sy * sin(phase);
    field->Ex_im = 0.0;

    /* E_y = + (ωμ·kx/kc²) · H0 · sx · cy · sin(ωt-βz) */
    double Ey_amp = (omega * WG_MU0 * mu_r * kx / kc2) * H0;
    field->Ey_re = Ey_amp * sx * cy * sin(phase);
    field->Ey_im = 0.0;

    /* H_x = - (β·kx/kc²) · H0 · sx · cy · sin(ωt-βz) */
    double Hx_amp = (beta * kx / kc2) * H0;
    field->Hx_re = -Hx_amp * sx * cy * sin(phase);
    field->Hx_im = 0.0;

    /* H_y = - (β·ky/kc²) · H0 · cx · sy · sin(ωt-βz) */
    double Hy_amp = (beta * ky / kc2) * H0;
    field->Hy_re = -Hy_amp * cx * sy * sin(phase);
    field->Hy_im = 0.0;

    /* Poynting vector (time-averaged) */
    field->poynting_z = 0.5 * (field->Ex_re * field->Hy_re - field->Ey_re * field->Hx_re);

    return WG_OK;
}

/**
 * TM_mn field distribution in rectangular waveguide.
 *
 * TM mode (Hz = 0):
 *   E_z = E0 · sin(kx·x) · sin(ky·y) · cos(ωt - βz)
 *   E_x = -(β·kx/kc²)·E0·cos(kx·x)·sin(ky·y)·sin(ωt-βz)
 *   E_y = -(β·ky/kc²)·E0·sin(kx·x)·cos(ky·y)·sin(ωt-βz)
 *   H_x =  (ωε·ky/kc²)·E0·sin(kx·x)·cos(ky·y)·sin(ωt-βz)
 *   H_y = -(ωε·kx/kc²)·E0·cos(kx·x)·sin(ky·y)·sin(ωt-βz)
 */
int rect_tm_fields(const waveguide_rect_dim_t *dim, int m, int n,
                   double f, double eps_r, double mu_r,
                   double x, double y, double z, double t, double E0,
                   waveguide_field_point_t *field)
{
    if (!dim || !field) return WG_ERR_NULL_PTR;
    int rc = wg_validate_rect_dim(dim);
    if (rc != WG_OK) return rc;
    if (m < 1 || n < 1) return WG_ERR_INVALID_MODE;
    if (x < 0 || x > dim->a || y < 0 || y > dim->b) return WG_ERR_DOMAIN;

    double kx = m * WG_PI / dim->a;
    double ky = n * WG_PI / dim->b;
    double kc2 = kx*kx + ky*ky;

    double fc;
    rect_tm_cutoff(dim, m, n, eps_r, mu_r, &fc);
    if (f <= fc) return WG_ERR_BELOW_CUTOFF;

    double omega = 2.0 * WG_PI * f;
    double beta;
    waveguide_propagation_t state;
    wg_propagation_beta(f, fc, eps_r, mu_r, &beta, &state);
    if (state != WG_PROP_PROPAGATING) return WG_ERR_BELOW_CUTOFF;

    double phase = omega * t - beta * z;

    double cx = cos(kx * x), sx = sin(kx * x);
    double cy = cos(ky * y), sy = sin(ky * y);

    /* E_z: in-phase with cos(ωt-βz) */
    field->Ez_re = E0 * sx * sy * cos(phase);
    field->Ez_im = 0.0;
    field->Hz_re = 0.0;
    field->Hz_im = 0.0;

    /* E_x = -(β·kx/kc²)·E0·cx·sy·sin(ωt-βz) */
    double Ex_amp = (beta * kx / kc2) * E0;
    field->Ex_re = -Ex_amp * cx * sy * sin(phase);
    field->Ex_im = 0.0;

    /* E_y = -(β·ky/kc²)·E0·sx·cy·sin(ωt-βz) */
    double Ey_amp = (beta * ky / kc2) * E0;
    field->Ey_re = -Ey_amp * sx * cy * sin(phase);
    field->Ey_im = 0.0;

    /* H_x = (ωε·ky/kc²)·E0·sx·cy·sin(ωt-βz) */
    double Hx_amp = (omega * WG_EPS0 * eps_r * ky / kc2) * E0;
    field->Hx_re = Hx_amp * sx * cy * sin(phase);
    field->Hx_im = 0.0;

    /* H_y = -(ωε·kx/kc²)·E0·cx·sy·sin(ωt-βz) */
    double Hy_amp = (omega * WG_EPS0 * eps_r * kx / kc2) * E0;
    field->Hy_re = -Hy_amp * cx * sy * sin(phase);
    field->Hy_im = 0.0;

    /* Poynting vector */
    field->poynting_z = 0.5 * (field->Ex_re * field->Hy_re - field->Ey_re * field->Hx_re);

    return WG_OK;
}

/* ── Power Handling ────────────────────────────────────────────────────────── */

/**
 * TE10 mode power handling capacity.
 *
 * The peak electric field occurs at x = a/2 (center of broad wall).
 * E_peak = (ωμ₀a/π) · H0 for TE10 mode.
 *
 * P_max = (E_bd² · a · b / (4 · Z_TE)) · sqrt(1 - (fc/f)²)
 *
 * Standard breakdown: E_bd ≈ 3 × 10⁶ V/m for dry air at STP
 *
 * Reference: Pozar §3.3, Montgomery §8 (Rad Lab vol. 8)
 */
int rect_te10_power_rating(const waveguide_rect_dim_t *dim, double f,
                           double breakdown_field, double eps_r, double mu_r,
                           waveguide_power_rating_t *rating)
{
    if (!dim || !rating) return WG_ERR_NULL_PTR;
    int rc = wg_validate_rect_dim(dim);
    if (rc != WG_OK) return rc;

    double fc;
    rc = rect_te_cutoff(dim, 1, 0, eps_r, mu_r, &fc);
    if (rc != WG_OK) return rc;
    if (f <= fc) return WG_ERR_BELOW_CUTOFF;

    double eta = wg_intrinsic_impedance(eps_r, mu_r);
    double factor = sqrt(1.0 - (fc/f)*(fc/f));
    double Z_TE = eta / factor;

    double E_bd = breakdown_field;
    rating->E_breakdown = E_bd;
    rating->P_max = (E_bd * E_bd * dim->a * dim->b / (4.0 * Z_TE)) * factor;
    rating->E_max = E_bd;
    rating->P_operating = 0.0;
    rating->safety_margin = 0.0;

    return WG_OK;
}

/**
 * Time-averaged power flow through rectangular waveguide cross-section for
 * TE_mn mode.
 *
 * P = ∫∫ ⟨S_z⟩ dx dy = (ω·μ₀·β·|H0|²/(8·kc²)) · a·b·ε_m·ε_n
 *
 * where ε_m = 2 for m=0, else 1 (accounts for cos² integral factor)
 *
 * L3: Poynting vector integration — power from field quantities
 */
int rect_te_power_flow(const waveguide_rect_dim_t *dim, int m, int n,
                       double f, double eps_r, double mu_r, double H0,
                       double *P_avg)
{
    if (!dim || !P_avg) return WG_ERR_NULL_PTR;
    if (m < 0 || n < 0 || (m==0 && n==0)) return WG_ERR_INVALID_MODE;

    double fc;
    int rc = rect_te_cutoff(dim, m, n, eps_r, mu_r, &fc);
    if (rc != WG_OK) return rc;
    if (f <= fc) return WG_ERR_BELOW_CUTOFF;

    double kx = m * WG_PI / dim->a;
    double ky = n * WG_PI / dim->b;
    double kc2 = kx*kx + ky*ky;

    double omega = 2.0 * WG_PI * f;
    double beta;
    waveguide_propagation_t state;
    wg_propagation_beta(f, fc, eps_r, mu_r, &beta, &state);

    /* Integral over cross-section:
     * ∫∫ cos²(kx·x)cos²(ky·y) dxdy = (a/ε_m)·(b/ε_n)
     * ∫∫ sin²(kx·x)cos²(ky·y) dxdy = (a/ε_m)·(b/ε_n)
     */
    double eps_m = (m == 0) ? 2.0 : 1.0;
    double eps_n = (n == 0) ? 2.0 : 1.0;

    /* Combine: P = (ω·μ·β·H0²·a·b)/(8·kc²·ε_m·ε_n) · (kx²+ky²)
     * But kc² = kx²+ky², so simplifies to:
     * P = (ω·μ·β·H0²·a·b)/(8·ε_m·ε_n)
     */
    *P_avg = (omega * WG_MU0 * mu_r * beta * H0 * H0 * dim->a * dim->b)
           / (8.0 * eps_m * eps_n);

    return WG_OK;
}

/* ── Propagating Mode Listing ─────────────────────────────────────────────── */

/**
 * List all TE and TM modes that propagate at frequency f.
 *
 * Condition: fc(m,n) < f
 *
 * Scans m,n up to necessary bounds and returns all propagating modes.
 *
 * L5: Mode enumeration algorithm — scan mode space up to kc(cutoff)
 */
int rect_propagating_modes(const waveguide_rect_dim_t *dim, double f,
                           double eps_r, double mu_r,
                           rect_mode_index_t *modes, waveguide_mode_t *types,
                           int max_modes)
{
    if (!dim) return WG_ERR_NULL_PTR;
    int rc = wg_validate_rect_dim(dim);
    if (rc != WG_OK) return rc;

    /* Maximum mode index: m_max = floor(2·a·f·√(μrεr)/c) */
    double k0 = wg_wavenumber_free(f, eps_r, mu_r);
    int m_max = (int)(k0 * dim->a / WG_PI) + 1;
    int n_max = (int)(k0 * dim->b / WG_PI) + 1;
    if (m_max < 1) m_max = 1;
    if (n_max < 1) n_max = 1;

    int count = 0;

    /* TE modes first */
    for (int m = 0; m <= m_max; m++) {
        for (int n = 0; n <= n_max; n++) {
            if (m == 0 && n == 0) continue;
            double fc = 0.0;
            rect_te_cutoff(dim, m, n, eps_r, mu_r, &fc);
            if (fc < f) {
                if (modes && types && count < max_modes) {
                    modes[count].m = m;
                    modes[count].n = n;
                    types[count] = WG_MODE_TE;
                }
                count++;
            }
        }
    }

    /* TM modes */
    for (int m = 1; m <= m_max; m++) {
        for (int n = 1; n <= n_max; n++) {
            double fc = 0.0;
            rect_tm_cutoff(dim, m, n, eps_r, mu_r, &fc);
            if (fc < f) {
                if (modes && types && count < max_modes) {
                    modes[count].m = m;
                    modes[count].n = n;
                    types[count] = WG_MODE_TM;
                }
                count++;
            }
        }
    }

    return count;
}

/* ── Mode Sorting ──────────────────────────────────────────────────────────── */

/**
 * Sort modes by cutoff frequency (ascending). Bubble sort for small mode lists.
 *
 * L5: Mode sorting for multi-mode analysis — identifies dominant and
 *     first higher-order modes.
 */
int rect_mode_sort(const waveguide_rect_dim_t *dim, double eps_r, double mu_r,
                   rect_mode_index_t *modes, waveguide_mode_t *types,
                   double *fc_list, int max_modes)
{
    if (!dim || !modes || !types || !fc_list) return WG_ERR_NULL_PTR;
    if (max_modes <= 0) return WG_ERR_INVALID_MODE;

    for (int i = 0; i < max_modes - 1; i++) {
        for (int j = i + 1; j < max_modes; j++) {
            if (fc_list[j] < fc_list[i]) {
                /* Swap */
                double tmp_fc = fc_list[i];
                fc_list[i] = fc_list[j];
                fc_list[j] = tmp_fc;

                rect_mode_index_t tmp_mode = modes[i];
                modes[i] = modes[j];
                modes[j] = tmp_mode;

                waveguide_mode_t tmp_type = types[i];
                types[i] = types[j];
                types[j] = tmp_type;
            }
        }
    }
    return WG_OK;
}

/* ── Dominant Mode and Bandwidth ──────────────────────────────────────────── */

/**
 * Determine dominant mode for rectangular waveguide.
 * For a > b: TE10 is dominant (fc ∝ 1/a).
 * For b > a: TE01 is dominant (fc ∝ 1/b).
 *
 * L2: Dominant mode concept — lowest cutoff determines operating band
 */
int rect_dominant_mode(const waveguide_rect_dim_t *dim, double eps_r, double mu_r,
                       waveguide_mode_t *mode, int *m, int *n, double *fc)
{
    if (!dim || !mode || !m || !n || !fc) return WG_ERR_NULL_PTR;
    int rc = wg_validate_rect_dim(dim);
    if (rc != WG_OK) return rc;

    if (dim->a >= dim->b) {
        /* TE10 dominant */
        *mode = WG_MODE_TE;
        *m = 1; *n = 0;
    } else {
        /* TE01 dominant */
        *mode = WG_MODE_TE;
        *m = 0; *n = 1;
    }
    return rect_te_cutoff(dim, *m, *n, eps_r, mu_r, fc);
}

/**
 * Single-mode operation bandwidth.
 *
 * Lower bound: 1.25·fc(dominant) (practical, to avoid high dispersion near cutoff)
 * Upper bound: fc(first higher-order mode) - margin
 *
 * For standard a ≈ 2b:
 *   - Dominant: TE10, fc(TE10) = c/(2a)
 *   - First HOM: TE20, fc(TE20) = c/a (if b < a/2)
 *                or TE01, fc(TE01) = c/(2b) (if b > a/2)
 *
 * Bandwidth ratio: f_high/f_low ≈ fc(HOM)/fc(TE10)
 *
 * L6: Waveguide band design problem — choose a,b for desired frequency range
 */
int rect_single_mode_bandwidth(const waveguide_rect_dim_t *dim, double eps_r, double mu_r,
                               double *f_low, double *f_high, double *bandwidth_ratio)
{
    if (!dim || !f_low || !f_high || !bandwidth_ratio) return WG_ERR_NULL_PTR;
    int rc = wg_validate_rect_dim(dim);
    if (rc != WG_OK) return rc;

    /* Dominant mode = TE10 (assuming a ≥ b) */
    double fc_te10;
    rect_te_cutoff(dim, 1, 0, eps_r, mu_r, &fc_te10);

    /* First higher-order modes: TE20 and TE01 */
    double fc_te20, fc_te01;
    rect_te_cutoff(dim, 2, 0, eps_r, mu_r, &fc_te20);
    rect_te_cutoff(dim, 0, 1, eps_r, mu_r, &fc_te01);

    double fc_hom = (fc_te20 < fc_te01) ? fc_te20 : fc_te01;

    /* Practical operating band */
    *f_low = 1.25 * fc_te10;
    *f_high = 0.95 * fc_hom;

    *bandwidth_ratio = *f_high / *f_low;
    return WG_OK;
}

/* ── WR Standard Waveguide Database ────────────────────────────────────────── */

/**
 * Standard EIA rectangular waveguide data.
 *
 * References:
 *   EIA RS-261-B, MIL-W-85
 *   Pozar Appendix I, Microwave101 waveguide tables
 *
 * L7: Industry-standard waveguide components and frequency bands
 */
static const waveguide_wr_standard_t wr_standards[] = {
    /* WR-284: S-band (2.60-3.95 GHz), a=2.840", b=1.340" */
    {"WR-284", "S-band",  0.072136, 0.034036, 2.60e9, 3.95e9, 2.078e9, 0.023},
    /* WR-187: C-band (3.95-5.85 GHz) */
    {"WR-187", "C-band",  0.047549, 0.022148, 3.95e9, 5.85e9, 3.153e9, 0.044},
    /* WR-137: C-band upper (5.85-8.20 GHz) */
    {"WR-137", "C-band",  0.034798, 0.015799, 5.85e9, 8.20e9, 4.289e9, 0.066},
    /* WR-90: X-band (8.20-12.4 GHz) */
    {"WR-90",  "X-band",  0.022860, 0.010160, 8.20e9, 12.40e9, 6.557e9, 0.110},
    /* WR-62: Ku-band (12.4-18.0 GHz) */
    {"WR-62",  "Ku-band", 0.015799, 0.007899, 12.40e9, 18.00e9, 9.488e9, 0.176},
    /* WR-42: K-band (18.0-26.5 GHz) */
    {"WR-42",  "K-band",  0.010668, 0.004318, 18.00e9, 26.50e9, 14.05e9, 0.321},
    /* WR-28: Ka-band (26.5-40.0 GHz) */
    {"WR-28",  "Ka-band", 0.007112, 0.003556, 26.50e9, 40.00e9, 21.08e9, 0.530},
    /* WR-22: Q-band (33.0-50.0 GHz) */
    {"WR-22",  "Q-band",  0.005690, 0.002845, 33.00e9, 50.00e9, 26.35e9, 0.700},
    /* WR-19: U-band (40.0-60.0 GHz) */
    {"WR-19",  "U-band",  0.004775, 0.002388, 40.00e9, 60.00e9, 31.39e9, 0.926},
    /* WR-15: V-band (50.0-75.0 GHz) */
    {"WR-15",  "V-band",  0.003759, 0.001880, 50.00e9, 75.00e9, 39.87e9, 1.26},
    /* WR-12: E-band (60.0-90.0 GHz) */
    {"WR-12",  "E-band",  0.003099, 0.001549, 60.00e9, 90.00e9, 48.37e9, 1.63},
    /* WR-10: W-band (75.0-110 GHz) */
    {"WR-10",  "W-band",  0.002540, 0.001270, 75.00e9, 110.0e9, 59.01e9, 2.14},
    /* WR-8: W-band upper (90.0-140 GHz) */
    {"WR-8",   "W-band",  0.002032, 0.001016, 90.00e9, 140.0e9, 73.77e9, 3.00},
    /* WR-6: D-band (110-170 GHz) */
    {"WR-6",   "D-band",  0.001651, 0.000826, 110.0e9, 170.0e9, 90.79e9, 3.60},
    /* WR-5: G-band (140-220 GHz) */
    {"WR-5",   "G-band",  0.001295, 0.000648, 140.0e9, 220.0e9, 115.7e9, 5.20},
    /* WR-3: Y-band (220-325 GHz) */
    {"WR-3",   "Y-band",  0.000864, 0.000432, 220.0e9, 325.0e9, 173.5e9, 11.0},
};

#define WR_STANDARD_COUNT (sizeof(wr_standards) / sizeof(wr_standards[0]))

int wr_standard_count(void) {
    return (int)WR_STANDARD_COUNT;
}

const waveguide_wr_standard_t* wr_standard_lookup(const char *wr_name)
{
    for (size_t i = 0; i < WR_STANDARD_COUNT; i++) {
        if (strcmp(wr_standards[i].wr_name, wr_name) == 0)
            return &wr_standards[i];
    }
    return NULL;
}

const waveguide_wr_standard_t* wr_standard_by_index(int idx)
{
    if (idx < 0 || idx >= (int)WR_STANDARD_COUNT) return NULL;
    return &wr_standards[idx];
}
