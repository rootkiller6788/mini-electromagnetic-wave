/**
 * waveguide_rectangular.h — Rectangular Waveguide Analysis API
 *
 * Covers TE_mn and TM_mn modes in rectangular waveguide (a × b).
 * Standard waveguide bands (WR-series) and their cutoff/eigenvalue analysis.
 *
 * Core theory:
 *   - Cutoff wavenumber: kc = sqrt((mπ/a)² + (nπ/b)²)
 *   - Cutoff frequency: fc = kc / (2π√(με))
 *   - Guide wavelength: λg = λ / sqrt(1 - (fc/f)²)  for f > fc
 *   - TE wave impedance: Z_TE = η / sqrt(1 - (fc/f)²)
 *   - TM wave impedance: Z_TM = η * sqrt(1 - (fc/f)²)
 *   - Phase velocity: vp = c / sqrt(1 - (fc/f)²) / sqrt(εr)
 *   - Group velocity: vg = c * sqrt(1 - (fc/f)²) / sqrt(εr)
 *
 * References:
 *   Ulaby & Ravaioli §8, Pozar §3.3, Collin §3.4
 *   MIT 6.630 Lecture 15-16, Stanford EE247, ETH 227-0455
 */

#ifndef WAVEGUIDE_RECTANGULAR_H
#define WAVEGUIDE_RECTANGULAR_H

#include "waveguide_defs.h"

/* ── WR-Series Standard Waveguide Data ─────────────────────────────────────── */

/** Standard EIA waveguide designations and dimensions */
typedef struct {
    const char *wr_name;    /**< EIA designation (e.g., "WR-90") */
    const char *band_name;  /**< IEEE band name (e.g., "X-band") */
    double a;               /**< Inner broad-wall width [m] */
    double b;               /**< Inner narrow-wall height [m] */
    double f_low;           /**< Recommended lower frequency [Hz] */
    double f_high;          /**< Recommended upper frequency [Hz] */
    double fc_te10;         /**< TE10 cutoff frequency [Hz] */
    double attenuation_max; /**< Maximum attenuation TE10 [dB/m] at f_high */
} waveguide_wr_standard_t;

/** Retrieve WR-standard by name. Returns NULL if not found. */
const waveguide_wr_standard_t* wr_standard_lookup(const char *wr_name);

/** Number of standard WR entries */
int wr_standard_count(void);

/** Get WR-standard by index (0-based) */
const waveguide_wr_standard_t* wr_standard_by_index(int idx);

/* ── Cutoff Analysis ──────────────────────────────────────────────────────── */

/**
 * Compute TE_mn cutoff frequency for rectangular waveguide.
 *
 * Theorem: fc = (c/(2√(μrεr))) * sqrt((m/a)² + (n/b)²)
 *
 * @param dim   Waveguide dimensions (a, b)
 * @param m,n   Mode indices (m,n ≥ 0, m+n > 0 for TE)
 * @param eps_r Relative permittivity of fill medium
 * @param mu_r  Relative permeability of fill medium
 * @param fc    [out] Cutoff frequency in Hz
 * @return      WG_OK or error code
 */
int rect_te_cutoff(const waveguide_rect_dim_t *dim, int m, int n,
                   double eps_r, double mu_r, double *fc);

/**
 * Compute TM_mn cutoff frequency for rectangular waveguide.
 * Same formula as TE but m,n ≥ 1.
 *
 * @param dim   Waveguide dimensions (a, b)
 * @param m,n   Mode indices (m,n ≥ 1 for TM)
 * @param eps_r Relative permittivity
 * @param mu_r  Relative permeability
 * @param fc    [out] Cutoff frequency in Hz
 * @return      WG_OK or error code
 */
int rect_tm_cutoff(const waveguide_rect_dim_t *dim, int m, int n,
                   double eps_r, double mu_r, double *fc);

/**
 * General cutoff wavenumber kc for rectangular waveguide.
 * kc = sqrt((mπ/a)² + (nπ/b)²)
 */
int rect_cutoff_wavenumber(const waveguide_rect_dim_t *dim, int m, int n, double *kc);

/**
 * List all propagating modes at a given frequency.
 * Returns number of modes found. Pass modes=NULL to query count first.
 *
 * @param dim    Waveguide dimensions
 * @param f      Operating frequency [Hz]
 * @param eps_r  Relative permittivity
 * @param mu_r   Relative permeability
 * @param modes  [out] Array of mode indices (TE then TM), or NULL
 * @param types  [out] Array of mode types (WG_MODE_TE/WG_MODE_TM), or NULL
 * @param max_modes Maximum array size
 * @return       Number of propagating modes found
 */
int rect_propagating_modes(const waveguide_rect_dim_t *dim, double f,
                           double eps_r, double mu_r,
                           rect_mode_index_t *modes, waveguide_mode_t *types,
                           int max_modes);

/* ── Propagation Analysis ─────────────────────────────────────────────────── */

/**
 * Get complete mode descriptor for TE/TM mode at frequency f.
 * Fills all fields: fc, λc, λg, β, α_c, α_d, vp, vg, Z_TE/TM, prop_state.
 *
 * @param dim    Rectangular waveguide dimensions
 * @param mode   Mode type (TE or TM)
 * @param m,n    Mode indices
 * @param f      Operating frequency [Hz]
 * @param sigma  Wall conductivity [S/m] (e.g., 5.8e7 for copper)
 * @param diel   Dielectric properties of fill (NULL for vacuum)
 * @param desc   [out] Mode descriptor
 * @return       WG_OK or error
 */
int rect_mode_descriptor(const waveguide_rect_dim_t *dim,
                         waveguide_mode_t mode, int m, int n,
                         double f, double sigma,
                         const dielectric_props_t *diel,
                         waveguide_mode_descriptor_t *desc);

/**
 * Compute TE wave impedance at frequency f.
 * Z_TE(f) = η / sqrt(1 - (fc/f)²)
 */
int rect_te_impedance(const waveguide_rect_dim_t *dim, int m, int n,
                      double f, double eps_r, double mu_r, double *z_te);

/**
 * Compute TM wave impedance at frequency f.
 * Z_TM(f) = η * sqrt(1 - (fc/f)²)
 */
int rect_tm_impedance(const waveguide_rect_dim_t *dim, int m, int n,
                      double f, double eps_r, double mu_r, double *z_tm);

/**
 * Compute guide wavelength at frequency f.
 * λg = λ0 / sqrt(1 - (fc/f)²)   where λ0 = c/(f·√(μrεr))
 */
int rect_guide_wavelength(const waveguide_rect_dim_t *dim, int m, int n,
                          double f, double eps_r, double mu_r, double *lambda_g);

/**
 * Compute propagation constant β at frequency f.
 * β = (2πf/c)·√(μrεr)·sqrt(1 - (fc/f)²)
 */
int rect_propagation_constant(const waveguide_rect_dim_t *dim, int m, int n,
                              double f, double eps_r, double mu_r, double *beta);

/**
 * Compute phase velocity and group velocity.
 */
int rect_phase_velocity(const waveguide_rect_dim_t *dim, int m, int n,
                        double f, double eps_r, double mu_r, double *vp);

int rect_group_velocity(const waveguide_rect_dim_t *dim, int m, int n,
                        double f, double eps_r, double mu_r, double *vg);

/* ── Conductor Attenuation ────────────────────────────────────────────────── */

/**
 * Compute TE_mn conductor attenuation constant α_c [Np/m].
 *
 * Uses the perturbation method:
 * α_c = (Rs / (η·b·sqrt(1-(fc/f)²))) · [...]
 * where Rs = sqrt(π·f·μ0/σ) is the surface resistance.
 *
 * Reference: Pozar §3.3, Collin §4.7
 */
int rect_te_attenuation(const waveguide_rect_dim_t *dim, int m, int n,
                        double f, double sigma, double eps_r, double mu_r,
                        double *alpha_c);

/**
 * Compute TM_mn conductor attenuation constant.
 */
int rect_tm_attenuation(const waveguide_rect_dim_t *dim, int m, int n,
                        double f, double sigma, double eps_r, double mu_r,
                        double *alpha_c);

/**
 * Compute dielectric attenuation constant. α_d = (k·tanδ) / (2·sqrt(1-(fc/f)²))
 * for TE modes (similar expression for TM).
 */
int rect_dielectric_attenuation(const waveguide_rect_dim_t *dim, int m, int n,
                                waveguide_mode_t mode, double f,
                                double tan_delta, double eps_r, double mu_r,
                                double *alpha_d);

/* ── Field Computation ─────────────────────────────────────────────────────── */

/**
 * Compute TE_mn transverse field components at point (x,y,z).
 *
 * TE fields:
 *   Hz = H0·cos(mπx/a)·cos(nπy/b)·exp(-jβz)
 *   Ex = (jωμ/kc²)·∂Hz/∂y
 *   Ey = -(jωμ/kc²)·∂Hz/∂x
 *   Hx = -(jβ/kc²)·∂Hz/∂x
 *   Hy = -(jβ/kc²)·∂Hz/∂y
 *   Ez = 0
 *
 * @param H0   Reference magnetic field amplitude [A/m]
 * @param z    Longitudinal position [m]
 * @param t    Time instant [s] (for instantaneous fields)
 */
int rect_te_fields(const waveguide_rect_dim_t *dim, int m, int n,
                   double f, double eps_r, double mu_r,
                   double x, double y, double z, double t, double H0,
                   waveguide_field_point_t *field);

/**
 * Compute TM_mn transverse field components at point (x,y,z).
 *
 * TM fields:
 *   Ez = E0·sin(mπx/a)·sin(nπy/b)·exp(-jβz)
 *   Ex = -(jβ/kc²)·∂Ez/∂x
 *   Ey = -(jβ/kc²)·∂Ez/∂y
 *   Hx = (jωε/kc²)·∂Ez/∂y
 *   Hy = -(jωε/kc²)·∂Ez/∂x
 *   Hz = 0
 */
int rect_tm_fields(const waveguide_rect_dim_t *dim, int m, int n,
                   double f, double eps_r, double mu_r,
                   double x, double y, double z, double t, double E0,
                   waveguide_field_point_t *field);

/* ── Power Handling ────────────────────────────────────────────────────────── */

/**
 * Compute TE10 mode power handling capacity.
 *
 * P_max = (E_bd²·a·b / (4·Z_TE))·sqrt(1-(fc/f)²)
 * where E_bd ≈ 3 MV/m for dry air at STP.
 */
int rect_te10_power_rating(const waveguide_rect_dim_t *dim, double f,
                           double breakdown_field, double eps_r, double mu_r,
                           waveguide_power_rating_t *rating);

/**
 * Compute time-averaged power flow through waveguide cross-section for TE_mn.
 * Uses Poynting vector integration: P = 0.5·∫∫ Re(E × H*)·dS
 */
int rect_te_power_flow(const waveguide_rect_dim_t *dim, int m, int n,
                       double f, double eps_r, double mu_r, double H0,
                       double *P_avg);

/* ── Mode Sorting / Utility ────────────────────────────────────────────────── */

/**
 * Get the dominant (lowest cutoff) mode for rectangular waveguide.
 * Always TE10 for standard a > b rectangular waveguide (a > 2b may have TE20 first).
 */
int rect_dominant_mode(const waveguide_rect_dim_t *dim, double eps_r, double mu_r,
                       waveguide_mode_t *mode, int *m, int *n, double *fc);

/**
 * Bandwidth factor: f/fc ratio for single-mode operation.
 * For a > 2b, TE20 becomes the first higher-order mode; bandwidth limited to fc_TE20.
 * For standard a ≈ 2b, TE01 is the first HOM.
 */
int rect_single_mode_bandwidth(const waveguide_rect_dim_t *dim, double eps_r, double mu_r,
                               double *f_low, double *f_high, double *bandwidth_ratio);

/**
 * Compute mode sorting by cutoff frequency.
 * Sorts modes (TE first, then TM) in ascending fc order.
 */
int rect_mode_sort(const waveguide_rect_dim_t *dim, double eps_r, double mu_r,
                   rect_mode_index_t *modes, waveguide_mode_t *types,
                   double *fc_list, int max_modes);

#endif /* WAVEGUIDE_RECTANGULAR_H */
