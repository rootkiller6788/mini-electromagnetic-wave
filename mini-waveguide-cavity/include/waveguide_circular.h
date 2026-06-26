/**
 * waveguide_circular.h — Circular Waveguide Analysis API
 *
 * Covers TE_np and TM_np modes in circular waveguide (radius r).
 * Based on Bessel functions J_n(x) and their roots.
 *
 * Core theory:
 *   - TE_np cutoff: kc = p'_np / a   (p'_np is p-th root of J'_n(x)=0)
 *   - TM_np cutoff: kc = p_np / a    (p_np is p-th root of J_n(x)=0)
 *   - Dominant mode: TE11 (p'_11 ≈ 1.8412)
 *   - First axisymmetric: TE01 (p'_01 ≈ 3.8317) — low-loss propagation mode
 *   - First TM: TM01 (p_01 ≈ 2.4048)
 *
 * Bessel root tables for first few modes are embedded for rapid computation.
 * For higher-order roots, McMahon's asymptotic expansion is used.
 *
 * References:
 *   Balanis §8.5, Pozar §3.4, Collin §3.5
 *   MIT 6.630 Lecture 17, Stanford EE247 Week 8
 *   Abramowitz & Stegun §9.5 (Bessel function zeros)
 */

#ifndef WAVEGUIDE_CIRCULAR_H
#define WAVEGUIDE_CIRCULAR_H

#include "waveguide_defs.h"

/* ── Bessel Function Roots ─────────────────────────────────────────────────── */

/**
 * Return p-th root of J_n(x) = 0 (used for TM_np cutoff).
 * Uses asymptotic expansion by McMahon for large p:
 *   J_n root ≈ β - (4n²-1)/(8β) - 4(4n²-1)(28n²-31)/(3(8β)³) - ...
 *   where β = (p + n/2 - 1/4)π
 *
 * For small n,p, uses precomputed high-precision roots.
 */
double bessel_j_zero(int n, int p);

/**
 * Return p-th root of J'_n(x) = 0 (used for TE_np cutoff).
 * Note: p'_01 is the root of J'_0 = -J_1, so p=1 corresponds to x≈3.8317.
 * For n=0, J'_0 root corresponds to J_1 root.
 * For n=1, p'_11 = 1.8412 (TE11 — dominant mode).
 */
double bessel_jprime_zero(int n, int p);

/* ── Cutoff Analysis ──────────────────────────────────────────────────────── */

/**
 * Compute TE_np cutoff frequency for circular waveguide.
 * fc = (c/(2πa√(μrεr))) · p'_np
 * where p'_np is the p-th root of J'_n(x)=0.
 */
int circ_te_cutoff(const waveguide_circ_dim_t *dim, int n, int p,
                   double eps_r, double mu_r, double *fc);

/**
 * Compute TM_np cutoff frequency for circular waveguide.
 * fc = (c/(2πa√(μrεr))) · p_np
 * where p_np is the p-th root of J_n(x)=0.
 */
int circ_tm_cutoff(const waveguide_circ_dim_t *dim, int n, int p,
                   double eps_r, double mu_r, double *fc);

/**
 * Cutoff wavenumber for circular waveguide.
 * kc = p_np / a (TM) or p'_np / a (TE)
 */
int circ_cutoff_wavenumber(const waveguide_circ_dim_t *dim,
                           waveguide_mode_t mode, int n, int p, double *kc);

/**
 * List all propagating modes at frequency f.
 * Returns number of modes. Pass NULL arrays to query count.
 */
int circ_propagating_modes(const waveguide_circ_dim_t *dim, double f,
                           double eps_r, double mu_r,
                           circ_mode_index_t *modes, waveguide_mode_t *types,
                           int max_modes, int max_n, int max_p);

/* ── Propagation Analysis ─────────────────────────────────────────────────── */

/** Get complete mode descriptor for circular waveguide TE/TM mode. */
int circ_mode_descriptor(const waveguide_circ_dim_t *dim,
                         waveguide_mode_t mode, int n, int p,
                         double f, double sigma,
                         const dielectric_props_t *diel,
                         waveguide_mode_descriptor_t *desc);

/** TE wave impedance in circular waveguide */
int circ_te_impedance(const waveguide_circ_dim_t *dim, int n, int p,
                      double f, double eps_r, double mu_r, double *z_te);

/** TM wave impedance in circular waveguide */
int circ_tm_impedance(const waveguide_circ_dim_t *dim, int n, int p,
                      double f, double eps_r, double mu_r, double *z_tm);

/** Guide wavelength */
int circ_guide_wavelength(const waveguide_circ_dim_t *dim, waveguide_mode_t mode,
                          int n, int p, double f, double eps_r, double mu_r,
                          double *lambda_g);

/** Propagation constant β */
int circ_propagation_constant(const waveguide_circ_dim_t *dim, waveguide_mode_t mode,
                              int n, int p, double f, double eps_r, double mu_r,
                              double *beta);

/** Phase and group velocity */
int circ_phase_velocity(const waveguide_circ_dim_t *dim, waveguide_mode_t mode,
                        int n, int p, double f, double eps_r, double mu_r, double *vp);

int circ_group_velocity(const waveguide_circ_dim_t *dim, waveguide_mode_t mode,
                        int n, int p, double f, double eps_r, double mu_r, double *vg);

/* ── Attenuation ──────────────────────────────────────────────────────────── */

/**
 * TE_np conductor attenuation in circular waveguide.
 *
 * α_c(TE_np) = (Rs/(a·η·sqrt(1-(fc/f)²))) · [ (fc/f)² + n²/(p'²_np - n²) ]  [Np/m]
 *
 * Reference: Pozar §3.4, Marcuvitz §2.5
 */
int circ_te_attenuation(const waveguide_circ_dim_t *dim, int n, int p,
                        double f, double sigma, double eps_r, double mu_r,
                        double *alpha_c);

/**
 * TM_np conductor attenuation.
 * α_c(TM_np) = Rs / (a·η·sqrt(1-(fc/f)²))  [Np/m]
 */
int circ_tm_attenuation(const waveguide_circ_dim_t *dim, int n, int p,
                        double f, double sigma, double eps_r, double mu_r,
                        double *alpha_c);

/** Dielectric attenuation */
int circ_dielectric_attenuation(const waveguide_circ_dim_t *dim,
                                waveguide_mode_t mode, int n, int p,
                                double f, double tan_delta, double eps_r, double mu_r,
                                double *alpha_d);

/* ── Field Computation ─────────────────────────────────────────────────────── */

/**
 * TE_np field components in cylindrical coordinates (ρ, φ, z).
 *
 *   H_z = H0·J_n(kc·ρ)·cos(nφ)·exp(-jβz)
 *   E_ρ = -(jωμ/(kc²ρ))·n·H0·J_n(kc·ρ)·sin(nφ)·exp(-jβz)
 *   E_φ = -(jωμ/kc)·H0·J'_n(kc·ρ)·cos(nφ)·exp(-jβz)
 *   E_z = 0
 *   H_ρ = -(jβ/kc)·H0·J'_n(kc·ρ)·cos(nφ)·exp(-jβz)
 *   H_φ = (jβ/(kc²ρ))·n·H0·J_n(kc·ρ)·sin(nφ)·exp(-jβz)
 *
 * Output in Cartesian components for convenience.
 */
int circ_te_fields(const waveguide_circ_dim_t *dim, int n, int p,
                   double f, double eps_r, double mu_r,
                   double rho, double phi, double z, double t, double H0,
                   waveguide_field_point_t *field);

/**
 * TM_np field components in cylindrical coordinates.
 *
 *   E_z = E0·J_n(kc·ρ)·cos(nφ)·exp(-jβz)
 *   E_ρ = -(jβ/kc)·E0·J'_n(kc·ρ)·cos(nφ)·exp(-jβz)
 *   E_φ = (jβ/(kc²ρ))·n·E0·J_n(kc·ρ)·sin(nφ)·exp(-jβz)
 *   H_ρ = -(jωε/(kc²ρ))·n·E0·J_n(kc·ρ)·sin(nφ)·exp(-jβz)
 *   H_φ = -(jωε/kc)·E0·J'_n(kc·ρ)·cos(nφ)·exp(-jβz)
 *   H_z = 0
 */
int circ_tm_fields(const waveguide_circ_dim_t *dim, int n, int p,
                   double f, double eps_r, double mu_r,
                   double rho, double phi, double z, double t, double E0,
                   waveguide_field_point_t *field);

/* ── Utility ──────────────────────────────────────────────────────────────── */

/** Get dominant mode (always TE11 for circular waveguide) */
int circ_dominant_mode(const waveguide_circ_dim_t *dim, double eps_r, double mu_r,
                       int *n, int *p, double *fc);

/**
 * Compute circular-to-rectangular transition.
 * Equivalent rectangular dimension: a_eq ≈ πa/2 for broad-wall estimate.
 */
int circ_equivalent_rectangular(const waveguide_circ_dim_t *circ_dim,
                                waveguide_rect_dim_t *rect_dim);

/** Compute Bessel function J_n(x) using series expansion (portable, no libm dependency on Bessel) */
double bessel_jn(int n, double x);

/** Compute derivative Bessel J'_n(x) */
double bessel_jn_derivative(int n, double x);

#endif /* WAVEGUIDE_CIRCULAR_H */
