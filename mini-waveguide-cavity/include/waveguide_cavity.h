/**
 * waveguide_cavity.h — Cavity Resonator Analysis API
 *
 * Covers rectangular, cylindrical, and spherical cavity resonators.
 *
 * Key theory:
 *   - Rectangular cavity TE/TM_mnp:
 *       f_res = (c/(2√(μrεr))) · sqrt((m/a)² + (n/b)² + (p/d)²)
 *   - Cylindrical cavity TE/TM_npq:
 *       f_res = (c/(2π√(μrεr))) · sqrt((X_np/a)² + (qπ/d)²)
 *       where X_np = p'_np for TE, p_np for TM
 *   - Quality factor:
 *       Q = ω·U / P_loss
 *       where U = stored energy, P_loss = power dissipated
 *       For rectangular TE_mnp: Q_c = (η·k²·a³·b·d) / (4π²·Rs·(...))
 *   - Perturbation theory: Δf/f0 ≈ -(∫Δε|E|² + ∫Δμ|H|²) / (4∫W₀ dV)
 *   - Coupling: βc = Q_u / Q_ext  (coupling coefficient)
 *
 * Applications:
 *   - Microwave filters (coupled cavity)
 *   - Particle accelerators (SRF cavities)
 *   - Material characterization (dielectric constant measurement)
 *   - Frequency meters (wavemeters)
 *   - Masers and atomic clocks
 *
 * References:
 *   Pozar §6, Collin §7, Montgomery §5 (Rad Lab vol. 11)
 *   MIT 6.630 Lecture 18, Stanford EE247 Week 9
 *   Padamsee et al., "RF Superconductivity for Accelerators" (2008)
 */

#ifndef WAVEGUIDE_CAVITY_H
#define WAVEGUIDE_CAVITY_H

#include "waveguide_defs.h"

/* ── Rectangular Cavity ───────────────────────────────────────────────────── */

/**
 * Resonant frequency of rectangular cavity TE_mnp or TM_mnp mode.
 *
 * Theorem: f_{mnp} = (c/(2√(μrεr))) · sqrt((m/a)² + (n/b)² + (p/d)²)
 *
 * For TE modes: at least one of m,n,p must be zero (but mode still exists if
 *   one transverse index + p > 0)
 * For TM modes: m≥1, n≥1, p≥0
 */
int cavity_rect_resonant_frequency(const cavity_rect_dim_t *dim,
                                   waveguide_mode_t mode, int m, int n, int p,
                                   double eps_r, double mu_r, double *f_res);

/**
 * Complete cavity mode descriptor for rectangular cavity.
 * Computes f_res, Q_c, Q_d, Q_loaded, bandwidth, R/Q, stored energy.
 */
int cavity_rect_mode_descriptor(const cavity_rect_dim_t *dim,
                                waveguide_mode_t mode, int m, int n, int p,
                                double sigma, const dielectric_props_t *diel,
                                double coupling_Q_ext,   /**< Set to INFINITY for no external coupling */
                                cavity_mode_descriptor_t *desc);

/**
 * TE_mnp mode Q_c for rectangular cavity (conductor loss).
 *
 * TE_mnp:
 * Q_c · Rs = (ω·μ0·a³·b·d·k²)/(4π²) · (... numerator from field integration)
 *
 * Reference: Pozar §6.7, eq. (6.175)
 */
int cavity_rect_te_q_conductor(const cavity_rect_dim_t *dim, int m, int n, int p,
                               double sigma, double eps_r, double mu_r, double *Q_c);

/**
 * TM_mnp mode Q_c for rectangular cavity.
 */
int cavity_rect_tm_q_conductor(const cavity_rect_dim_t *dim, int m, int n, int p,
                               double sigma, double eps_r, double mu_r, double *Q_c);

/**
 * Dielectric Q factor for any cavity mode.
 * Q_d = 1/tanδ   (assuming uniform dielectric filling)
 */
int cavity_dielectric_q(double tan_delta, double *Q_d);

/**
 * Loaded Q factor from individual contributions.
 * 1/Q_loaded = 1/Q_c + 1/Q_d + 1/Q_ext
 */
int cavity_loaded_q(double Q_c, double Q_d, double Q_ext, double *Q_loaded);

/**
 * Coupling coefficient βc.
 * βc = Q_u / Q_ext   where Q_u is unloaded Q (1/Q_u = 1/Q_c + 1/Q_d)
 *   βc < 1: undercoupled
 *   βc = 1: critically coupled (maximum power transfer)
 *   βc > 1: overcoupled
 */
int cavity_coupling_coefficient(double Q_c, double Q_d, double Q_ext, double *beta_c);

/**
 * R/Q figure of merit for rectangular cavity TE_mnp.
 * R/Q is independent of wall conductivity — purely geometry-dependent.
 */
int cavity_rect_r_over_q(const cavity_rect_dim_t *dim, int m, int n, int p,
                         double eps_r, double mu_r, double *R_over_Q);

/* ── Cylindrical Cavity ───────────────────────────────────────────────────── */

/**
 * Resonant frequency of cylindrical cavity TE_npq or TM_npq mode.
 *
 * f_{npq} = (c/(2π√(μrεr))) · sqrt((X_np/a)² + (qπ/d)²)
 *
 * where X_np = p'_np (TE), p_np (TM)
 * q = 0,1,2,... for TE (q=0 valid, azimuthal field)
 * q = 0,1,2,... for TM (q=0 gives E purely axial)
 */
int cavity_cyl_resonant_frequency(const cavity_cyl_dim_t *dim,
                                  waveguide_mode_t mode, int n, int p, int q,
                                  double eps_r, double mu_r, double *f_res);

/**
 * Complete cavity mode descriptor for cylindrical cavity.
 */
int cavity_cyl_mode_descriptor(const cavity_cyl_dim_t *dim,
                               waveguide_mode_t mode, int n, int p, int q,
                               double sigma, const dielectric_props_t *diel,
                               double Q_ext,
                               cavity_mode_descriptor_t *desc);

/**
 * TE_npq mode Q_c for cylindrical cavity.
 *
 * TE_01q: Q_c = (η·k²·a²·d) / (2Rs·(...)) — high Q (low-loss) for TE01q modes
 */
int cavity_cyl_te_q_conductor(const cavity_cyl_dim_t *dim, int n, int p, int q,
                              double sigma, double eps_r, double mu_r, double *Q_c);

/**
 * TM_npq mode Q_c for cylindrical cavity.
 *
 * TM_010: Q_c = (η/(2Rs)) · (p_01·d/(a+d/2)) for p_01 ≈ 2.405
 */
int cavity_cyl_tm_q_conductor(const cavity_cyl_dim_t *dim, int n, int p, int q,
                              double sigma, double eps_r, double mu_r, double *Q_c);

/**
 * R/Q for cylindrical cavity.
 */
int cavity_cyl_r_over_q(const cavity_cyl_dim_t *dim, waveguide_mode_t mode,
                        int n, int p, int q, double eps_r, double mu_r, double *R_over_Q);

/* ── Cavity Field Distribution ────────────────────────────────────────────── */

/**
 * Rectangular cavity TE_mnp fields.
 * Standing wave (not traveling) — superposition of ±z waves.
 *
 *   H_z = H0·cos(mπx/a)·cos(nπy/b)·sin(pπz/d)
 *   E_x = (jωμ/kc²)·∂H_z/∂y  (with sin(pπz/d))
 *   E_y = -(jωμ/kc²)·∂H_z/∂x (with sin(pπz/d))
 *   etc.
 */
int cavity_rect_te_fields(const cavity_rect_dim_t *dim, int m, int n, int p,
                          double eps_r, double mu_r,
                          double x, double y, double z, double t, double H0,
                          waveguide_field_point_t *field);

/**
 * Cylindrical cavity TE_npq fields.
 */
int cavity_cyl_te_fields(const cavity_cyl_dim_t *dim, int n, int p, int q,
                         double eps_r, double mu_r,
                         double rho, double phi, double z, double t, double H0,
                         waveguide_field_point_t *field);

/* ── Perturbation Analysis ─────────────────────────────────────────────────── */

/**
 * Dielectric perturbation: frequency shift due to small dielectric sample.
 *
 * Slater's theorem:
 * Δf/f0 = -(εr-1)/(2εr) · (∫_sample |E|² dV) / (∫_cavity |E|² dV)
 *
 * @param f0         Unperturbed resonant frequency [Hz]
 * @param eps_r      Sample relative permittivity
 * @param sample_vol Sample volume [m³]
 * @param cavity_vol Cavity volume [m³]
 * @param E_sample   Average |E|² in sample relative to max |E|²
 * @param delta_f    [out] Frequency shift [Hz]
 */
int cavity_perturbation_dielectric(double f0, double eps_r,
                                   double sample_vol, double cavity_vol,
                                   double E_sample_squared_frac,
                                   double *delta_f);

/**
 * Wall perturbation: frequency shift due to wall deformation.
 *
 * Δf/f0 = (∫_ΔV (μ|H|² - ε|E|²) dV) / (4U)
 */
int cavity_perturbation_wall(double f0, double delta_vol,
                             double H_squared_frac, double E_squared_frac,
                             double total_stored_energy, double *delta_f);

/* ── Coupled Cavity Analysis ──────────────────────────────────────────────── */

/**
 * Coupled identical cavities — normal mode splitting.
 *
 * Two identical cavities coupled through an aperture: resonance splits into
 * symmetric (even) and antisymmetric (odd) modes.
 *
 *   f_even = f0 / sqrt(1 + k)
 *   f_odd  = f0 / sqrt(1 - k)
 *   Coupling constant: k ≈ (f_odd² - f_even²) / (f_odd² + f_even²)
 */
int cavity_coupled_pair(double f0_uncoupled, double coupling_k,
                        double *f_even, double *f_odd);

/**
 * Compute coupling constant k from measured even/odd frequencies.
 */
int cavity_coupling_from_split(double f_even, double f_odd, double *k);

/* ── Stored Energy ─────────────────────────────────────────────────────────── */

/**
 * Stored electric energy in TE_mnp rectangular cavity.
 * U_e = (ε/4) ∫∫∫ |E|² dV
 */
int cavity_rect_stored_energy(const cavity_rect_dim_t *dim, int m, int n, int p,
                              double eps_r, double H0, double *U_e, double *U_h);

/**
 * Stored energy in TE_npq cylindrical cavity.
 */
int cavity_cyl_stored_energy(const cavity_cyl_dim_t *dim, int n, int p, int q,
                             double eps_r, double H0, double *U_e, double *U_h);

/**
 * Surface resistance of conductor at frequency f [Ω].
 * Rs = sqrt(π·f·μ0/σ)
 */
double cavity_surface_resistance(double f, double sigma);

#endif /* WAVEGUIDE_CAVITY_H */
