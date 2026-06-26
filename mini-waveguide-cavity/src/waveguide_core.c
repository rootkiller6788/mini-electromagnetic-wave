/**
 * waveguide_core.c — Core Waveguide Calculations
 *
 * Implements fundamental computations shared across all waveguide geometries:
 *   - Propagation constant from frequency/cutoff
 *   - Guide wavelength, phase/group velocity
 *   - Wave impedance (TE/TM)
 *   - Surface resistance and skin depth
 *   - Attenuation basis
 *   - Error string lookup
 *
 * Each function implements an independent knowledge point from waveguide theory.
 *
 * References:
 *   Ulaby & Ravaioli §8-9, Pozar §3, Collin §3-4
 *   MIT 6.630 · Stanford EE247 · Berkeley EE117 · ETH 227-0455
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include "waveguide_defs.h"
#include "waveguide_rectangular.h"

/* ── Physical utility ─────────────────────────────────────────────────────── */

/**
 * Intrinsic impedance of a medium.
 * η = sqrt(μ/ε) = η₀·sqrt(μr/εr)
 *
 * L1: Impedance of free space η₀ = 376.73 Ω (exact: μ₀c)
 * L3: Mathematical structure — ratio of E to H in plane wave
 */
double wg_intrinsic_impedance(double eps_r, double mu_r)
{
    return WG_ETA0 * sqrt(mu_r / eps_r);
}

/**
 * Wavenumber in unbounded medium at frequency f.
 * k = ω·√(με) = 2πf/c · √(μrεr)
 *
 * L2: Core concept — wave number relates spatial oscillation to temporal frequency
 */
double wg_wavenumber_free(double f, double eps_r, double mu_r)
{
    return (2.0 * WG_PI * f / WG_C0) * sqrt(eps_r * mu_r);
}

/**
 * Surface resistance of a good conductor at frequency f.
 *
 * Rs = sqrt(π·f·μ₀·μr / σ)  [Ω/□]
 *
 * Derivation: For a good conductor (σ >> ωε), the surface impedance
 * Zs = (1+j)·Rs, where Rs is the real part.
 *
 * L4: Skin effect theorem — current confined to depth δ = sqrt(2/(ωμσ))
 */
double wg_surface_resistance(double f, double sigma, double mu_r)
{
    /* Rs = sqrt(ω·μ₀·μr / (2σ)) = sqrt(π·f·μ₀·μr / σ) */
    return sqrt(WG_PI * f * WG_MU0 * mu_r / sigma);
}

/**
 * Skin depth in a conductor at frequency f.
 * δ = sqrt(2/(ω·μ·σ)) = sqrt(1/(π·f·μ₀·μr·σ))
 *
 * L4: Skin depth — distance over which field amplitude decays by 1/e
 */
double wg_skin_depth(double f, double sigma, double mu_r)
{
    return sqrt(1.0 / (WG_PI * f * WG_MU0 * mu_r * sigma));
}

/* ── Propagation cut classification ───────────────────────────────────────── */

/**
 * Determine propagation state based on f vs fc comparison.
 *
 *   f > fc: propagating (γ = j·β, β > 0)
 *   f < fc: evanescent (γ = α, purely real, no phase progression)
 *   f = fc: cutoff (transition, β → 0, λg → ∞)
 *
 * L2: Cutoff concept — waveguide acts as high-pass filter
 */
waveguide_propagation_t wg_classify_propagation(double f, double fc)
{
    if (f > fc * 1.000001) return WG_PROP_PROPAGATING;
    if (f < fc * 0.999999) return WG_PROP_EVANESCENT;
    return WG_PROP_CUTOFF;
}

/* ── Propagation constant ─────────────────────────────────────────────────── */

/**
 * Propagation constant β at frequency f for given cutoff.
 *
 * β = k₀·sqrt(1 - (fc/f)²)  for f > fc   [propagating]
 * α = k₀·sqrt((fc/f)² - 1)  for f < fc   [evanescent]
 *
 * where k₀ = 2πf/c · sqrt(μrεr)
 *
 * L3: Complex propagation γ = α + jβ from wave equation separation
 * L4: Derived from Helmholtz equation ∇²E + k²E = 0
 */
int wg_propagation_beta(double f, double fc, double eps_r, double mu_r,
                        double *beta, waveguide_propagation_t *state)
{
    if (!beta) return WG_ERR_NULL_PTR;
    if (f <= 0.0 || fc < 0.0) return WG_ERR_INVALID_FREQ;

    waveguide_propagation_t s = wg_classify_propagation(f, fc);
    if (state) *state = s;

    double k0 = wg_wavenumber_free(f, eps_r, mu_r);
    double ratio = fc / f;
    double arg = 1.0 - ratio * ratio;

    if (s == WG_PROP_PROPAGATING) {
        *beta = k0 * sqrt(arg);
    } else if (s == WG_PROP_EVANESCENT) {
        /* Return attenuation constant (real), beta is imaginary */
        *beta = k0 * sqrt(-arg);
    } else {
        *beta = 0.0;
    }
    return WG_OK;
}

/* ── Guide wavelength ─────────────────────────────────────────────────────── */

/**
 * Guide wavelength λg for propagating mode.
 *
 * λg = λ₀ / sqrt(1 - (fc/f)²)  = 2π/β
 *
 * For f >> fc: λg → λ₀ (approaches free-space)
 * For f → fc⁺: λg → ∞
 *
 * L1: Definition — spatial period of field variation along guide axis
 */
int wg_guide_wavelength(double f, double fc, double eps_r, double mu_r,
                        double *lambda_g)
{
    if (!lambda_g) return WG_ERR_NULL_PTR;
    if (f <= 0.0) return WG_ERR_INVALID_FREQ;

    waveguide_propagation_t state;
    double beta;
    int rc = wg_propagation_beta(f, fc, eps_r, mu_r, &beta, &state);
    if (rc != WG_OK) return rc;

    if (state == WG_PROP_PROPAGATING) {
        *lambda_g = (2.0 * WG_PI) / beta;
    } else if (state == WG_PROP_CUTOFF) {
        *lambda_g = INFINITY;
    } else {
        /* Evanescent: guide wavelength is not physically meaningful;
           return the decay length λ_decay = 2π/α */
        *lambda_g = (2.0 * WG_PI) / beta;
    }
    return WG_OK;
}

/**
 * Cutoff wavelength for a given cutoff wavenumber kc.
 * λc = 2π / kc
 *
 * L1: Cutoff wavelength — free-space wavelength corresponding to fc
 */
double wg_cutoff_wavelength(double kc)
{
    if (kc <= 0.0) return INFINITY;
    return (2.0 * WG_PI) / kc;
}

/* ── Phase and Group Velocity ─────────────────────────────────────────────── */

/**
 * Phase velocity in waveguide.
 *
 * vp = ω/β = c / sqrt(μrεr) · 1/sqrt(1 - (fc/f)²)
 *
 * Note: vp > c for propagating modes (not a violation of relativity;
 * phase velocity carries no information).
 *
 * L2: Phase velocity concept — speed of constant-phase point
 */
int wg_phase_velocity(double f, double fc, double eps_r, double mu_r, double *vp)
{
    if (!vp) return WG_ERR_NULL_PTR;
    if (f <= 0.0 || fc < 0.0) return WG_ERR_INVALID_FREQ;
    if (f <= fc) { *vp = INFINITY; return WG_ERR_BELOW_CUTOFF; }

    double v0 = WG_C0 / sqrt(eps_r * mu_r);
    *vp = v0 / sqrt(1.0 - (fc/f)*(fc/f));
    return WG_OK;
}

/**
 * Group velocity in waveguide.
 *
 * vg = dω/dβ = c / sqrt(μrεr) · sqrt(1 - (fc/f)²)
 *
 * Note: vg < c always, and vg·vp = c²/(μrεr)
 *
 * L2: Group velocity — speed of energy/information propagation
 * L4: vp·vg = v₀² relation (derived from waveguide dispersion)
 */
int wg_group_velocity(double f, double fc, double eps_r, double mu_r, double *vg)
{
    if (!vg) return WG_ERR_NULL_PTR;
    if (f <= 0.0 || fc < 0.0) return WG_ERR_INVALID_FREQ;
    if (f <= fc) { *vg = 0.0; return WG_ERR_BELOW_CUTOFF; }

    double v0 = WG_C0 / sqrt(eps_r * mu_r);
    *vg = v0 * sqrt(1.0 - (fc/f)*(fc/f));
    return WG_OK;
}

/**
 * Verify vp·vg = v₀² relation (a fundamental check).
 *
 * This identity follows from the waveguide dispersion relation
 * β² = k₀² - kc² and vp = ω/β, vg = dω/dβ.
 *
 * L4: Waveguide dispersion product theorem
 */
int wg_verify_vp_vg_product(double f, double fc, double eps_r, double mu_r,
                            double *product)
{
    double vp, vg;
    int rc;
    rc = wg_phase_velocity(f, fc, eps_r, mu_r, &vp);
    if (rc != WG_OK) return rc;
    rc = wg_group_velocity(f, fc, eps_r, mu_r, &vg);
    if (rc != WG_OK) return rc;

    double v0_sq = (WG_C0 * WG_C0) / (eps_r * mu_r);
    *product = vp * vg - v0_sq; /* Should be ~0 (within numerical error) */
    return WG_OK;
}

/* ── Wave Impedance ───────────────────────────────────────────────────────── */

/**
 * TE wave impedance.
 *
 * Z_TE = E_x / H_y = -E_y / H_x = η / sqrt(1 - (fc/f)²)
 *
 * For f >> fc: Z_TE → η (approaches free-space)
 * For f → fc⁺: Z_TE → ∞
 *
 * L1: Wave impedance definition — ratio of transverse E to H
 */
int wg_te_impedance(double f, double fc, double eps_r, double mu_r, double *z_te)
{
    if (!z_te) return WG_ERR_NULL_PTR;
    if (f <= 0.0 || fc < 0.0) return WG_ERR_INVALID_FREQ;
    if (f <= fc) return WG_ERR_BELOW_CUTOFF;

    double eta = wg_intrinsic_impedance(eps_r, mu_r);
    *z_te = eta / sqrt(1.0 - (fc/f)*(fc/f));
    return WG_OK;
}

/**
 * TM wave impedance.
 *
 * Z_TM = E_x / H_y = -E_y / H_x = η · sqrt(1 - (fc/f)²)
 *
 * For f >> fc: Z_TM → η
 * For f → fc⁺: Z_TM → 0
 *
 * L1: Wave impedance — TM modes have lower impedance near cutoff
 */
int wg_tm_impedance(double f, double fc, double eps_r, double mu_r, double *z_tm)
{
    if (!z_tm) return WG_ERR_NULL_PTR;
    if (f <= 0.0 || fc < 0.0) return WG_ERR_INVALID_FREQ;
    if (f <= fc) return WG_ERR_BELOW_CUTOFF;

    double eta = wg_intrinsic_impedance(eps_r, mu_r);
    *z_tm = eta * sqrt(1.0 - (fc/f)*(fc/f));
    return WG_OK;
}

/* ── Dielectric material database ─────────────────────────────────────────── */

/**
 * Look up known dielectric material properties.
 *
 * References:
 *   Pozar Appendix G, Balanis Appendix B
 *   Microwave101 dielectric constant tables
 *
 * L1: Material properties — εr, tanδ define waveguide fill behavior
 */
static const dielectric_props_t dielectric_db[] = {
    { 1.0,  1.0, 0.0,      0.0,   1e9, WG_DIEL_VACUUM },
    { 1.0006, 1.0, 0.0,    0.0,   1e9, WG_DIEL_AIR },
    { 2.1,  1.0, 0.0003,   0.0,  10e9, WG_DIEL_PTFE },
    { 2.25, 1.0, 0.0004,   0.0,  10e9, WG_DIEL_POLYETHYLENE },
    { 2.56, 1.0, 0.0005,   0.0,  10e9, WG_DIEL_POLYSTYRENE },
    { 3.78, 1.0, 0.0001,   0.0,  10e9, WG_DIEL_QUARTZ },
    { 9.8,  1.0, 0.0004,   0.0,  10e9, WG_DIEL_ALUMINA },
    { 11.9, 1.0, 0.001,    0.0,  10e9, WG_DIEL_SILICON },
    { 12.9, 1.0, 0.002,    0.0,  10e9, WG_DIEL_GALLIUM_ARSENIDE },
};

/**
 * Retrieve dielectric properties by material enum.
 */
const dielectric_props_t* wg_dielectric_lookup(dielectric_material_t mat)
{
    if (mat < 0 || mat >= WG_DIEL_COUNT) return NULL;
    return &dielectric_db[mat];
}

/**
 * Effective permittivity for partially-filled waveguide (approximate).
 * Uses a simple volume-fraction weighted average.
 *
 * εeff ≈ εr_fill · fill_fraction + εr_host · (1 - fill_fraction)
 *
 * For more accurate analysis, use variational or mode-matching methods.
 */
double wg_effective_permittivity(double eps_r_fill, double eps_r_host,
                                 double fill_fraction)
{
    if (fill_fraction < 0.0) fill_fraction = 0.0;
    if (fill_fraction > 1.0) fill_fraction = 1.0;
    return eps_r_fill * fill_fraction + eps_r_host * (1.0 - fill_fraction);
}

/* ── Dielectric attenuation (basis) ──────────────────────────────────────── */

/**
 * Dielectric attenuation constant for waveguide mode.
 *
 * For low-loss dielectric (tanδ << 1):
 * α_d = (k₀² · tanδ) / (2β) · εeff
 *
 * This is the general expression reduced from:
 * α_d = σ_d·η / (2·sqrt(1-(fc/f)²)) where σ_d = ω·ε·tanδ
 *
 * L4: Dielectric loss theorem — proportional to tanδ and filling factor
 */
int wg_dielectric_attenuation_base(double f, double fc, double eps_r, double mu_r,
                                   double tan_delta, double *alpha_d)
{
    if (!alpha_d) return WG_ERR_NULL_PTR;
    if (f <= fc) return WG_ERR_BELOW_CUTOFF;

    double k0 = wg_wavenumber_free(f, eps_r, mu_r);
    double beta_val;
    waveguide_propagation_t state;
    wg_propagation_beta(f, fc, eps_r, mu_r, &beta_val, &state);

    /* α_d = k₀²·tanδ / (2β) */
    *alpha_d = (k0 * k0 * tan_delta) / (2.0 * beta_val);
    return WG_OK;
}

/* ── Power flow basis ─────────────────────────────────────────────────────── */

/**
 * Power transmitted per unit area (time-averaged Poynting vector).
 *
 * ⟨S⟩ = 0.5·Re(E × H*)·ẑ
 *
 * For TE modes in terms of Hz amplitude H0:
 * P = (ω·μ·β·|H0|²/(2·kc⁴)) · ∫∫ (|∇_t H_z|²) dS
 *
 * L3: Poynting theorem for waveguide — power = ∫ S·dA integrated over cross-section
 */
double wg_power_density(double E_x_re, double E_x_im, double E_y_re, double E_y_im,
                        double H_x_re, double H_x_im, double H_y_re, double H_y_im)
{
    /* S_z = 0.5 * Re(E × H*)_z = 0.5 * [Re(E_x)·Re(H_y*) - Re(E_y)·Re(H_x*)] */
    double cross_re = (E_x_re * H_y_re + E_x_im * H_y_im)
                    - (E_y_re * H_x_re + E_y_im * H_x_im);
    return 0.5 * cross_re;
}

/* ── Error string ─────────────────────────────────────────────────────────── */

const char* waveguide_error_string(int err)
{
    switch (err) {
    case WG_OK:                return "OK";
    case WG_ERR_NULL_PTR:      return "Null pointer argument";
    case WG_ERR_INVALID_DIM:   return "Invalid waveguide dimensions";
    case WG_ERR_INVALID_MODE:  return "Invalid mode indices";
    case WG_ERR_INVALID_FREQ:  return "Invalid frequency value";
    case WG_ERR_BELOW_CUTOFF:  return "Operation below cutoff frequency";
    case WG_ERR_NOT_TEM:       return "TEM mode not supported in this geometry";
    case WG_ERR_CONVERGENCE:   return "Numerical convergence failure";
    case WG_ERR_INVALID_MATERIAL: return "Invalid/unknown material";
    case WG_ERR_ALLOC:         return "Memory allocation failure";
    case WG_ERR_DOMAIN:        return "Mathematical domain error";
    default:                   return "Unknown error";
    }
}

/**
 * Validate rectangular waveguide dimensions.
 * Standard a > b > 0. Typical ratio a:b ≈ 2:1.
 */
int wg_validate_rect_dim(const waveguide_rect_dim_t *dim)
{
    if (!dim) return WG_ERR_NULL_PTR;
    if (dim->a <= 0.0 || dim->b <= 0.0 || dim->l < 0.0)
        return WG_ERR_INVALID_DIM;
    if (dim->b > dim->a)
        return WG_ERR_INVALID_DIM; /* b > a is unusual but physically possible */
    return WG_OK;
}

/**
 * Validate circular waveguide dimensions.
 */
int wg_validate_circ_dim(const waveguide_circ_dim_t *dim)
{
    if (!dim) return WG_ERR_NULL_PTR;
    if (dim->radius <= 0.0 || dim->length < 0.0)
        return WG_ERR_INVALID_DIM;
    return WG_OK;
}

/**
 * Validate cavity dimensions.
 */
int wg_validate_cavity_rect_dim(const cavity_rect_dim_t *dim)
{
    if (!dim) return WG_ERR_NULL_PTR;
    if (dim->a <= 0.0 || dim->b <= 0.0 || dim->d <= 0.0)
        return WG_ERR_INVALID_DIM;
    return WG_OK;
}

int wg_validate_cavity_cyl_dim(const cavity_cyl_dim_t *dim)
{
    if (!dim) return WG_ERR_NULL_PTR;
    if (dim->radius <= 0.0 || dim->height <= 0.0)
        return WG_ERR_INVALID_DIM;
    return WG_OK;
}

/**
 * Compute conductor attenuation factor for TE_m0 modes (simplified).
 *
 * For TE_m0 in rectangular waveguide:
 * α_c = Rs/(η·b·√(1-(fc/f)²)) · [1 + (2b/a)·(fc/f)²]
 *
 * This is the most common case (includes dominant TE10).
 *
 * L5: Conductor loss — perturbation of PEC fields by finite wall σ
 */
int wg_conductor_attenuation_te_m0(const waveguide_rect_dim_t *dim, int m,
                                    double f, double sigma, double eps_r, double mu_r,
                                    double *alpha_c)
{
    if (!dim || !alpha_c) return WG_ERR_NULL_PTR;
    if (m <= 0) return WG_ERR_INVALID_MODE;

    double fc;
    int rc = rect_te_cutoff(dim, m, 0, eps_r, mu_r, &fc);
    if (rc != WG_OK) return rc;
    if (f <= fc) return WG_ERR_BELOW_CUTOFF;

    double Rs = wg_surface_resistance(f, sigma, mu_r);
    double eta = wg_intrinsic_impedance(eps_r, mu_r);
    double denom = eta * dim->b * sqrt(1.0 - (fc/f)*(fc/f));
    double factor = 1.0 + (2.0 * dim->b / dim->a) * (fc/f)*(fc/f);

    *alpha_c = Rs * factor / denom;
    return WG_OK;
}
