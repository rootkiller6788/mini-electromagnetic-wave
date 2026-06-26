/**
 * @file matching_network.h
 * @brief Impedance matching network design: L-sections, stubs, transformers
 *
 * Impedance matching is the fundamental task in microwave circuit design:
 * transform an arbitrary load impedance Z_L to Z₀ (typically 50Ω) to maximize
 * power transfer and minimize reflections.
 *
 * The Bode-Fano criterion sets the theoretical limit on the bandwidth over
 * which a given load can be matched with a lossless network.
 *
 * References:
 *   - D. M. Pozar, "Microwave Engineering," Ch. 5, Wiley, 2012.
 *   - H. W. Bode, "Network Analysis and Feedback Amplifier Design," 1945.
 *   - R. M. Fano, "Theoretical Limitations on Broadband Matching," 1950.
 *
 * L2: Conjugate match concept, matching network topologies
 * L4: Bode-Fano criterion, maximum power transfer theorem
 * L5: Single/double stub matching algorithms, transformer design
 */

#ifndef MATCHING_NETWORK_H
#define MATCHING_NETWORK_H

#include "microwave_common.h"

/* ============================================================================
 * L-Network Matching (L5: Algorithms)
 * ============================================================================ */

/**
 * @brief Design an L-section matching network (2-element, lumped).
 *
 * L-networks are the simplest matching networks using one series element
 * and one shunt element.  There are 4 possible configurations.
 *
 * Algorithm (analytic):
 *   1. Compute required Q from impedance ratio
 *   2. Determine series/shunt element values that transform Z_L → Z₀
 *   3. Select configuration based on Z_L location on Smith chart
 *
 * L5: L-network synthesis — analytic 2-element matching
 *
 * @param ZL Load impedance (complex, Ω)
 * @param Z0 Target impedance (Ω)
 * @param freq Operating frequency (Hz)
 * @param config [out] Recommended L-network configuration
 * @param L_val [out] Inductor value (H), 0 if not used
 * @param C_val [out] Capacitor value (F), 0 if not used
 * @param L_val2 [out] Second reactive element value
 * @param is_capacitor [out] 1 if the second element is a capacitor, 0 if inductor
 * @return 1 on success, 0 if Z_L is already matched or impossible
 */
int l_match_design(complex_double ZL, double Z0, double freq,
                   l_match_config_t *config,
                   double *L_val, double *C_val,
                   double *reactive_val2, int *is_capacitor_2);

/**
 * @brief L-match series element reactance calculation.
 *
 * For a given normalized impedance, computes the required series
 * and shunt reactances for the two low-pass configurations.
 *
 * X_series = ± (Z₀·Q)  where Q = sqrt(R_L/R₀ - 1 + X_L²/(R_L·R₀))
 * B_shunt  = ± (1/(Z₀·Q))
 *
 * L5: Analytic L-match reactance formulas
 */
int l_match_reactances(double RL, double XL, double Z0,
                       double *X_series, double *B_shunt);

/* ============================================================================
 * Single-Stub Matching (L5: Algorithms)
 * ============================================================================ */

/**
 * @brief Design a single-stub matching network.
 *
 * A single open or short-circuited stub of length ℓ placed at distance d
 * from the load to cancel the reactive part of the transformed impedance.
 *
 * Two solutions exist: d₁, ℓ₁ and d₂, ℓ₂.
 *
 * Algorithm:
 *   1. Transform Z_L along TL to distance d where Y(d) has real part = Y₀
 *   2. Choose stub length ℓ such that its susceptance = -Im{Y(d)}
 *
 * L5: Single-stub matching — the most common microwave matching technique
 *
 * @param ZL Load impedance (complex, Ω)
 * @param Z0 Characteristic impedance (Ω)
 * @param freq Frequency (Hz)
 * @param er Relative permittivity of the line (for wavelength calculation)
 * @param stub_type STUB_OPEN or STUB_SHORT
 * @param d1 [out] First solution: distance from load to stub (m)
 * @param l1 [out] First solution: stub length (m)
 * @param d2 [out] Second solution: distance from load to stub (m)
 * @param l2 [out] Second solution: stub length (m)
 * @return Number of valid solutions found (0, 1, or 2)
 */
int single_stub_match(complex_double ZL, double Z0, double freq, double er,
                      stub_type_t stub_type,
                      double *d1, double *l1,
                      double *d2, double *l2);

/**
 * @brief Design a series single-stub matching network.
 *
 * Similar to shunt stub but uses series stub to cancel the reactive
 * part of the series impedance at distance d.
 *
 * L5: Series stub matching (alternative topology)
 */
int series_stub_match(complex_double ZL, double Z0, double freq, double er,
                      stub_type_t stub_type,
                      double *d1, double *l1,
                      double *d2, double *l2);

/* ============================================================================
 * Double-Stub Matching (L5: Algorithms)
 * ============================================================================ */

/**
 * @brief Design a double-stub matching network.
 *
 * Two shunt stubs separated by a fixed distance d₁₂ (typically λ/8 or 3λ/8).
 * The first stub transforms the load admittance; the second stub cancels
 * the remaining susceptance.
 *
 * Advantage over single stub: adjustable matching without changing stub positions.
 *
 * L5: Double-stub matching — practical for laboratory tuners
 *
 * @param ZL Load impedance (complex, Ω)
 * @param Z0 Characteristic impedance (Ω)
 * @param freq Frequency (Hz)
 * @param er Relative permittivity
 * @param d12 Fixed distance between stubs (m)
 * @param stub_type STUB_OPEN or STUB_SHORT
 * @param lA1 [out] Stub A solution 1 length (m)
 * @param lB1 [out] Stub B solution 1 length (m)
 * @param lA2 [out] Stub A solution 2 length (m)
 * @param lB2 [out] Stub B solution 2 length (m)
 * @return Number of valid solution pairs (0, 1, or 2)
 */
int double_stub_match(complex_double ZL, double Z0, double freq, double er,
                      double d12, stub_type_t stub_type,
                      double *lA1, double *lB1,
                      double *lA2, double *lB2);

/* ============================================================================
 * Quarter-Wave Transformer (L4: Fundamental Laws)
 * ============================================================================ */

/**
 * @brief Design a quarter-wave impedance transformer.
 *
 * Z₁ = √(Z₀·Z_L)   (for purely real Z_L)
 *
 * For complex Z_L, the QWT is placed at a distance where Z(d) is purely real,
 * or the load is first resonated.
 *
 * L4: Quarter-wave transformer — derived from transmission line theory.
 * At f₀ where ℓ = λ/4, βℓ = π/2, tan(βℓ) → ∞, and Z_in = Z₁²/Z_L.
 * Setting Z_in = Z₀ gives the Z₁ formula above.
 *
 * @param ZL Load impedance (complex, Ω)
 * @param Z0 Desired input impedance (Ω)
 * @param freq Frequency (Hz)
 * @param er Relative permittivity
 * @param Z1 [out] Transformer characteristic impedance (Ω)
 * @param length [out] Transformer physical length (m) at λ/4
 * @param d_offset [out] Offset distance from load for first real-Z point (m)
 * @return 1 on success
 */
int quarter_wave_transformer_design(complex_double ZL, double Z0,
                                     double freq, double er,
                                     double *Z1, double *length,
                                     double *d_offset);

/* ============================================================================
 * Multi-Section Transformers (L5: Algorithms)
 * ============================================================================ */

/**
 * @brief Binomial (maximally flat) multi-section transformer.
 *
 * Passband response follows (1+cos²θ)^N pattern.
 * Reflection coefficient is maximally flat at center frequency.
 *
 * L5: Binomial transformer — derived from binomial coefficient impedance ratios
 *
 * @param n_sections Number of quarter-wave sections
 * @param ZL Load impedance (real, Ω)
 * @param Z0 Desired input impedance (Ω)
 * @param Z_sections [out] Array of n_sections section impedances
 * @param gamma_m [out] Maximum passband reflection coefficient magnitude
 * @return 1 on success
 */
int binomial_transformer(int n_sections, double ZL, double Z0,
                         double *Z_sections, double *gamma_m);

/**
 * @brief Chebyshev multi-section transformer.
 *
 * Equal-ripple passband — trades off passband flatness for wider bandwidth
 * compared to binomial transformer.
 *
 * Frequencies 10-30 GHz provide 1500-3000 line support (microwave bands).
 *
 * L5: Chebyshev transformer — uses Chebyshev polynomials to distribute
 *     reflections for optimal bandwidth
 *
 * @param n_sections Number of sections
 * @param ZL Load impedance (real, Ω)
 * @param Z0 Desired input impedance (Ω)
 * @param gamma_m Maximum tolerable passband |Γ|
 * @param Z_sections [out] Array of section impedances
 * @return 1 on success
 */
int chebyshev_transformer(int n_sections, double ZL, double Z0,
                          double gamma_m, double *Z_sections);

/**
 * @brief Compute the fractional bandwidth of a multi-section transformer.
 *
 * BW = 2(f₀ - f₁)/f₀  where f₁ is the first frequency where |Γ| = γ_m
 *
 * L2: Bandwidth definition for impedance transformers
 *
 * @param n_sections Number of sections
 * @param ZL Load impedance
 * @param Z0 Source impedance
 * @param gamma_m Maximum passband ripple
 * @param fractional_bw [out] Fractional bandwidth
 * @return 1 on success
 */
int transformer_bandwidth(int n_sections, double ZL, double Z0,
                          double gamma_m, double *fractional_bw);

/* ============================================================================
 * Tapered Lines (L8: Advanced Topics)
 * ============================================================================ */

/**
 * @brief Exponential impedance taper profile.
 *
 * Z(z) = Z₀ · exp((z/L)·ln(Z_L/Z₀))
 *
 * L8: Tapered transmission line — continuous impedance transformation
 *     for ultra-wideband matching
 *
 * @param z Position along taper (0 ≤ z ≤ L)
 * @param L Total taper length (m)
 * @param ZL Load impedance (Ω)
 * @param Z0 Source impedance (Ω)
 * @return Impedance at position z
 */
double tapered_line_exponential(double z, double L, double ZL, double Z0);

/**
 * @brief Triangular impedance taper profile.
 *
 * Z(z) = Z₀ · exp( (z/L)² · (3 - 2z/L) · ln(Z_L/Z₀) / 2 )
 *
 * L8: Klopfenstein taper — an approximation to the optimal Dolph-Chebyshev
 *     taper using triangular weighting
 */
double tapered_line_triangular(double z, double L, double ZL, double Z0);

/**
 * @brief Klopfenstein taper profile — optimal for given Γ_m and minimum length.
 *
 * L8: Klopfenstein taper (Klopfenstein, 1956) — optimal impedance taper
 *     achieving minimum length for a given passband reflection.
 *
 * @param z Normalized position (0 to 1)
 * @param gamma0 DC reflection coefficient: ½·ln(Z_L/Z₀)
 * @param A Passband ripple parameter
 * @return ln(Z(z)/Z₀)
 */
double klopfenstein_taper_lnz(double z_normalized, double gamma0, double A);

/* ============================================================================
 * Bode-Fano Criterion (L4: Fundamental Laws)
 * ============================================================================ */

/**
 * @brief Bode-Fano limit for parallel RC load.
 *
 * For a load consisting of a resistor R in parallel with capacitor C,
 * the integral of ln|1/Γ(ω)| over all frequencies is bounded:
 *
 * ∫₀^∞ ln(1/|Γ(ω)|) dω ≤ π/(RC)
 *
 * This imposes a fundamental tradeoff between bandwidth and match quality.
 *
 * L4: Bode-Fano criterion — theoretical limit on broadband matching
 *
 * @param R Parallel resistance (Ω)
 * @param C Parallel capacitance (F)
 * @param bw Bandwidth from ω₁ to ω₂ (rad/s)
 * @param gamma_m_max [out] Maximum achievable |Γ| within the bandwidth
 * @return 1 on success
 */
int bode_fano_limit_rc(double R, double C, double bw,
                       double *gamma_min_db);

/**
 * @brief Bode-Fano limit for series RL load.
 *
 * ∫₀^∞ ln(1/|Γ(ω)|) dω ≤ πR/L
 *
 * L4: Dual form for series RL
 */
int bode_fano_limit_rl(double R, double L, double bw,
                       double *gamma_min_db);

#endif /* MATCHING_NETWORK_H */
