/**
 * waveguide_analysis.h — General Waveguide Analysis and Utility Functions
 *
 * Cross-cutting analysis tools for waveguide and cavity systems:
 *   - Impedance matching in waveguide
 *   - Mode orthogonality
 *   - Dispersion diagrams
 *   - Group delay analysis
 *   - Mode conversion and scattering
 *   - Network analysis (S-parameter ↔ impedance/admittance)
 *
 * References:
 *   Pozar §4, Collin §5, Montgomery §8
 *   MIT 6.630, Berkeley EE117
 */

#ifndef WAVEGUIDE_ANALYSIS_H
#define WAVEGUIDE_ANALYSIS_H

#include "waveguide_defs.h"

/* ── Dispersion Analysis ──────────────────────────────────────────────────── */

/**
 * Compute the ω-β dispersion relation for a waveguide mode.
 *
 * Waveguide dispersion: β = sqrt(k₀² - kc²)
 *   where k₀ = ω/c (free-space wavenumber)
 *   kc = cutoff wavenumber (geometry/mode dependent)
 *
 * Free-space light line: ω = c·β
 * Waveguide is slow-wave for phase velocity, fast-wave for group velocity
 * relative to free-space.
 */
int wg_dispersion_beta(double omega, double kc, double eps_r, double mu_r, double *beta);

/**
 * Generate a frequency sweep from f_start to f_stop.
 * Allocates arrays in the sweep struct.
 *
 * @param mode_desc  Mode descriptor with pre-filled fc, kc
 * @param f_start    Start frequency [Hz]
 * @param f_stop     Stop frequency [Hz]
 * @param n_points   Number of frequency points
 * @param eps_r      Relative permittivity
 * @param mu_r       Relative permeability
 * @param sweep      [out] Sweep result (caller frees wg_freq_sweep_free)
 * @return           WG_OK or error
 */
int wg_frequency_sweep(const waveguide_mode_descriptor_t *mode_desc,
                       double f_start, double f_stop, int n_points,
                       double eps_r, double mu_r,
                       waveguide_freq_sweep_t *sweep);

/** Free allocated arrays in frequency sweep */
void wg_freq_sweep_free(waveguide_freq_sweep_t *sweep);

/* ── Mode Orthogonality ───────────────────────────────────────────────────── */

/**
 * Verify mode orthogonality for two TE modes in rectangular waveguide.
 *
 * ∫∫_S E_t^{(1)} × H_t^{(2)*} · ẑ dS = 0  for (m₁,n₁) ≠ (m₂,n₂)
 *
 * Returns the orthogonality integral (should be ~0 for orthogonal modes).
 */
int wg_mode_orthogonality_te(const waveguide_rect_dim_t *dim,
                             int m1, int n1, int m2, int n2,
                             double eps_r, double mu_r,
                             double *integral_value);

/**
 * Normalization constant for a waveguide mode.
 * Ensures ∫∫ |E_t|² dS = 1 for normalized mode patterns.
 */
int wg_mode_normalization_te(const waveguide_rect_dim_t *dim, int m, int n,
                             double *norm);

/**
 * Mode expansion coefficient: expand an arbitrary aperture field in waveguide modes.
 *
 * Given transverse field E_ap(x,y), compute coefficient a_mn for mode (m,n):
 *   a_mn = ∫∫_S E_ap(x,y) · e_mn*(x,y) dS / ∫∫_S |e_mn|² dS
 */
int wg_mode_expansion_coefficient(const waveguide_rect_dim_t *dim,
                                  int m, int n, waveguide_mode_t mode,
                                  double *aperture_field, /**< 2D array flattened row-major */
                                  int nx, int ny,          /**< Grid dimensions */
                                  double *coeff_re, double *coeff_im);

/* ── S-Parameter Utilities ────────────────────────────────────────────────── */

/**
 * Convert S-parameters to impedance matrix Z.
 * For 2-port: Z = Z0·(I-S)⁻¹·(I+S)
 *
 * @param S    2x2 S-parameter matrix (row-major: S11, S12, S21, S22)
 * @param Z0   Reference impedance [Ω]
 * @param Z    [out] 2x2 Z-matrix (row-major)
 */
int wg_s_to_z(const double S[4], double Z0, double Z[4]);

/**
 * Convert S-parameters to admittance matrix Y.
 * For 2-port: Y = Y0·(I+S)⁻¹·(I-S)
 */
int wg_s_to_y(const double S[4], double Y0, double Y[4]);

/**
 * Convert reflection coefficient to VSWR.
 * VSWR = (1 + |Γ|) / (1 - |Γ|)
 */
double wg_reflection_to_vswr(double gamma_mag);

/**
 * Convert VSWR to reflection coefficient magnitude.
 * |Γ| = (VSWR - 1) / (VSWR + 1)
 */
double wg_vswr_to_reflection(double vswr);

/**
 * Compute return loss from reflection coefficient.
 * RL = -20·log10(|Γ|)  [dB]
 */
double wg_return_loss(double S11_re, double S11_im);

/**
 * Compute insertion loss from S21.
 * IL = -20·log10(|S21|)  [dB]
 */
double wg_insertion_loss(double S21_re, double S21_im);

/* ── Impedance Matching for Waveguide ──────────────────────────────────────── */

/**
 * Single-stub matching in waveguide (shunt stub).
 *
 * For a load with normalized admittance y_L = g_L + jb_L,
 * find stub position d/λg and stub length l/λg that achieve match.
 */
int wg_single_stub_match(double g_L, double b_L,
                         double *d_over_lambda_g, double *l_over_lambda_g);

/**
 * Quarter-wave transformer in waveguide.
 *
 * Z_tr = sqrt(Z_wg1 · Z_wg2)
 *
 * @param z_wg1  Wave impedance of first section [Ω]
 * @param z_wg2  Wave impedance of second section [Ω]
 * @param z_tr   [out] Required transformer impedance [Ω]
 */
int wg_quarter_wave_transformer(double z_wg1, double z_wg2, double *z_tr);

/**
 * Binomial multisection transformer coefficients for N sections.
 *
 * Binomial (maximally flat) response:
 * Γ(θ) = A·(1 + e^{-j2θ})^N = 2^N·A·cos^N(θ)·e^{-jNθ}
 *
 * @param N          Number of sections
 * @param z_low      Lowest impedance [Ω]
 * @param z_high     Highest impedance [Ω]
 * @param z_sections [out] Array of N impedance values
 * @return           WG_OK or error
 */
int wg_binomial_transformer(int N, double z_low, double z_high, double *z_sections);

/* ── Group Delay Analysis ─────────────────────────────────────────────────── */

/**
 * Group delay through waveguide section of length L.
 * τ_g = L / v_g = (L/c)·√(μrεr)·1/sqrt(1-(fc/f)²)
 */
double wg_group_delay(double length, double f, double fc, double eps_r, double mu_r);

/**
 * Differential group delay (dispersion) between two closely spaced frequencies.
 * Δτ/Δf ≈ dτ_g/df  — measures signal distortion due to waveguide dispersion.
 */
double wg_differential_group_delay(double length, double f, double fc,
                                   double eps_r, double mu_r);

/* ── Mode Conversion ──────────────────────────────────────────────────────── */

/**
 * Mode conversion efficiency between two modes at a discontinuity.
 * Input mode (m1,n1) scatters into output mode (m2,n2).
 * Based on overlap integral of modal fields at the junction plane.
 *
 * @return Conversion coefficient magnitude |c_{12}|²
 */
int wg_mode_conversion_efficiency(const waveguide_rect_dim_t *dim,
                                  int m1, int n1, waveguide_mode_t mode1,
                                  int m2, int n2, waveguide_mode_t mode2,
                                  double f, double eps_r, double mu_r,
                                  double *efficiency);

#endif /* WAVEGUIDE_ANALYSIS_H */
