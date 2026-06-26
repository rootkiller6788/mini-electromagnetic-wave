/**
 * @file tl_matching.h
 * @brief Impedance Matching Network Design
 *
 * Reference: Pozar §5.2–5.5
 *            C. Bowick, "RF Circuit Design" (1982)
 *            R. Ludwig & G. Bogdanov, "RF Circuit Design" (2009)
 *
 * Knowledge: L1 — stub, quarter-wave transformer, L-network definitions
 *             L2 — impedance matching concept, bandwidth tradeoff
 *             L3 — complex impedance manipulation
 *             L4 — conjugate match theorem, Bode-Fano criterion
 *             L5 — single/double-stub and lumped matching algorithms
 *             L6 — single-stub, double-stub, QWT canonical problems
 *             L7 — RF matching network design (Application)
 *             L8 — broadband matching, tapered lines (Advanced)
 */

#ifndef TL_MATCHING_H
#define TL_MATCHING_H

#include "transmission_line.h"
#include <stddef.h>

/* ---- Quarter-Wave Transformer (QWT) ----------------------------------- */

/**
 * Design a quarter-wave transformer.
 *
 * For matching a real load R_L to a real source impedance Z₀:
 *
 *   Z₁ = √(Z₀ * R_L)             (characteristic impedance of the λ/4 section)
 *   ℓ  = λ/4 = v_p / (4f)        (physical length)
 *
 * This only works for purely real loads at a single frequency.
 * For complex loads, first add a reactive element to cancel the
 * imaginary part, then use QWT on the resulting real impedance.
 *
 * Reference: Pozar §5.3
 */
TL_MatchSolution tl_match_quarter_wave(double Z0, double RL,
                                       double freq_Hz, double vp_m_per_s);

/**
 * Quarter-wave transformer with complex load compensation.
 *
 * Step 1: Place a stub or lumped element at distance d₁ from load
 *         to convert Z_load to a purely real value R'.
 * Step 2: Use QWT to match R' to Z₀.
 *
 * Multiple solutions may exist (two possible d₁ values).
 */
int tl_match_quarter_wave_complex(double Z0, double complex ZL,
                                  double freq_Hz, double vp_m_per_s,
                                  TL_MatchSolution *solutions,
                                  int max_solutions);

/* ---- Single-Stub Matching --------------------------------------------- */

/**
 * Single-stub matching (shunt stub).
 *
 * Problem: Match Z_L to Z₀ using a shunt stub of length ℓ_s
 *          placed at distance d from the load.
 *
 * Method:
 *   1. Find distance d such that Y(d) = Y₀ + jB  (admittance has
 *      real part = Y₀).
 *   2. Choose stub length ℓ_s so that stub susceptance = −jB
 *      (cancels the reactive part).
 *
 * For shunt short-circuit stub:  Y_stub = −j Y₀ cot(βℓ_s)
 * For shunt open-circuit stub:   Y_stub =  j Y₀ tan(βℓ_s)
 *
 * Usually two solutions exist for d (and hence two for ℓ_s).
 *
 * Reference: Pozar §5.2
 */
int tl_match_single_stub(double Z0, double complex ZL,
                         double freq_Hz, double vp_m_per_s,
                         TL_StubType stub_type,
                         TL_MatchSolution *solutions,
                         int max_solutions);

/**
 * Single-stub matching (series stub).
 *
 * Works with impedances instead of admittances:
 *   Find d such that Z(d) = Z₀ + jX
 *   Choose ℓ_s so that series stub reactance = −jX
 *
 * For series short-circuit stub:  Z_stub = j Z₀ tan(βℓ_s)
 * For series open-circuit stub:   Z_stub = −j Z₀ cot(βℓ_s)
 */
int tl_match_single_stub_series(double Z0, double complex ZL,
                                double freq_Hz, double vp_m_per_s,
                                TL_StubType stub_type,
                                TL_MatchSolution *solutions,
                                int max_solutions);

/* ---- Double-Stub Matching --------------------------------------------- */

/**
 * Double-stub matching.
 *
 * Problem: Match Z_L to Z₀ using two shunt stubs separated by
 *          a fixed distance d₁₂ (usually 3λ/8 or λ/4).
 *
 * Advantage over single-stub: stub positions are fixed; only
 * lengths need adjustment. This is more practical for
 * adjustable matching networks (e.g., slide-screw tuners).
 *
 * Disadvantage: Cannot match all impedances; there is a
 * forbidden region on the Smith chart.
 *
 * Reference: Pozar §5.2.2
 */
int tl_match_double_stub(double Z0, double complex ZL,
                         double d12_wavelength,
                         double freq_Hz, double vp_m_per_s,
                         TL_MatchSolution *solutions,
                         int max_solutions);

/**
 * Check if a given load impedance falls in the forbidden region
 * for double-stub matching with stub separation d₁₂.
 *
 * Returns 1 if matchable, 0 if in forbidden region.
 */
int tl_double_stub_is_matchable(double complex ZL_norm,
                                double d12_wavelength);

/* ---- L-Section Lumped-Element Matching -------------------------------- */

/**
 * L-section lumped-element matching network.
 *
 * Using one series and one shunt reactive element (inductor or capacitor),
 * match a complex load Z_L to Z₀ at a single frequency.
 *
 * There are 8 possible L-section topologies (2 element types × 2 positions ×
 * 2 sign choices), but typically only 2 yield realisable positive L/C values.
 *
 * Reference: Pozar §5.1
 */
int tl_match_L_section(double Z0, double complex ZL, double freq_Hz,
                       TL_MatchSolution *solutions, int max_solutions);

/* ---- Tapered Line Matching -------------------------------------------- */

/**
 * Exponentially tapered line.
 *
 * For broadband matching, a TL whose characteristic impedance varies
 * smoothly from Z₀ to Z_L can provide a wideband match.
 *
 * Exponential taper:  Z₀(z) = Z₀ * exp(a·z)
 *   where a = (1/ℓ) ln(Z_L / Z₀)
 *
 * The reflection coefficient of an exponential taper is:
 *
 *   |Γ| ≈ (1/2) ln(Z_L/Z₀) * |sin(βℓ) / (βℓ)|
 *
 * The longer the taper (in wavelengths), the lower the peak |Γ|.
 *
 * Reference: Pozar §5.7, R.E. Collin §5.12
 */
typedef struct {
    double    *Z0_profile;      /* Z₀(z) at each position [Ω]  */
    double    *width_profile;   /* physical width at each pos [m] */
    size_t     num_points;
    double     length_m;
    double     Z0_start;
    double     Z0_end;
} TL_TaperProfile;

/**
 * Compute exponential taper profile.
 *
 * Complexity: O(N)
 */
void tl_taper_exponential(double Z0_start, double Z0_end,
                          double length_m, size_t N,
                          TL_TaperProfile *profile);

/**
 * Compute Klopfenstein taper profile (optimum for given Γ_max).
 *
 * The Klopfenstein taper minimises the reflection coefficient in the
 * passband for a given taper length (equi-ripple in passband).
 *
 * Reference: R.W. Klopfenstein (1956), Proc. IRE
 */
void tl_taper_klopfenstein(double Z0_start, double Z0_end,
                           double Gamma_max, double length_m,
                           size_t N, TL_TaperProfile *profile);

/**
 * Compute the reflection coefficient vs frequency for a taper profile.
 *
 * Numerically integrates the Riccati equation for Γ(ω):
 *
 *   dΓ/dz = j2β Γ + (1 − Γ²) (1/(2Z₀)) dZ₀/dz
 *
 * Complexity: O(N_freq * N_sections)
 */
void tl_taper_reflection_vs_freq(const TL_TaperProfile *profile,
                                 double vp_m_per_s,
                                 const double *freqs_Hz, size_t N_freq,
                                 double *Gamma_mag_out);

/**
 * Free taper profile memory.
 */
void tl_taper_free(TL_TaperProfile *profile);

/* ---- Bandwidth of Matching Networks ----------------------------------- */

/**
 * Bode-Fano criterion: fundamental limit on the bandwidth of
 * a matching network for a given load.
 *
 * For a parallel RC load:
 *   ∫₀^∞ ln(1/|Γ(ω)|) dω ≤ π / (R C)
 *
 * This is a fundamental physical limit — no matching network can
 * exceed this bandwidth.
 *
 * Reference: Bode (1945), Fano (1950)
 */
double tl_bode_fano_limit_RC(double R_load, double C_load);

/**
 * Bode-Fano for series RL load:
 *
 *   ∫₀^∞ ln(1/|Γ(ω)|) dω ≤ π R / L
 */
double tl_bode_fano_limit_RL(double R_load, double L_load);

/**
 * Estimate the fractional bandwidth for a given matching network type.
 *
 *   QWT:         Δf/f₀ ≈ (4/π) arcsin(Γ_max √(Z₀ Z_L) / |Z_L − Z₀|)
 *   Single stub: Δf/f₀ ≈ Γ_max / Q_load
 *
 * Returns fractional bandwidth (dimensionless).
 */
double tl_matching_bandwidth_QWT(double Z0, double RL, double Gamma_max);
double tl_matching_bandwidth_single_stub(double Z0, double complex ZL,
                                         double Gamma_max);

/* ---- Multi-Section Matching ------------------------------------------- */

/**
 * Binomial (Butterworth) multi-section transformer.
 *
 * For N sections of equal electrical length at f₀, the reflection
 * coefficient follows a binomial response:
 *
 *   Γ(θ) = 2^{-N} (Z_L/Z₀ − 1) / (Z_L/Z₀ + 1) * (1 + e^{−j2θ})^N * e^{−jNθ}
 *
 * where θ = βℓ.
 *
 * The impedance of each section is computed via the binomial
 * coefficient formula.
 *
 * Reference: Pozar §5.4
 */
int tl_match_binomial_transformer(double Z0, double RL,
                                  int N_sections, double freq_Hz,
                                  double vp_m_per_s,
                                  double *section_Z0_out);

/**
 * Chebyshev multi-section transformer.
 *
 * Equal-ripple passband response with sharper cutoff than binomial.
 *
 * For a given number of sections N and maximum passband ripple Γ_max,
 * compute the characteristic impedance of each section.
 *
 * Reference: Pozar §5.5
 */
int tl_match_chebyshev_transformer(double Z0, double RL,
                                   int N_sections, double freq_Hz,
                                   double vp_m_per_s, double Gamma_max,
                                   double *section_Z0_out);

#endif /* TL_MATCHING_H */
