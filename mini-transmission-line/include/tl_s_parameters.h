/**
 * @file tl_s_parameters.h
 * @brief S-Parameter Analysis, Conversion, and Cascading
 *
 * Reference: Pozar "Microwave Engineering" §4.3–4.4
 *            Gonzalez "Microwave Transistor Amplifiers" (1997)
 *
 * Knowledge: L1 — S-parameters, Z/Y/ABCD/T-parameters
 *             L2 — network analysis, cascading, stability
 *             L3 — matrix conversions, complex algebra
 *             L4 — maximum power transfer through two-port
 *             L5 — network parameter conversion algorithms
 *             L8 — Rollett stability factor (advanced)
 */

#ifndef TL_S_PARAMETERS_H
#define TL_S_PARAMETERS_H

#include "transmission_line.h"
#include <stddef.h>

/* ---- Parameter Conversions -------------------------------------------- */

/**
 * S-parameters → Z-parameters (impedance matrix), normalised to Z₀.
 *
 *   Z₁₁ = Z₀ * ((1+S₁₁)(1−S₂₂) + S₁₂S₂₁) / Δ
 *   Z₁₂ = Z₀ * 2 S₁₂ / Δ
 *   Z₂₁ = Z₀ * 2 S₂₁ / Δ
 *   Z₂₂ = Z₀ * ((1−S₁₁)(1+S₂₂) + S₁₂S₂₁) / Δ
 *
 *   Δ = (1−S₁₁)(1−S₂₂) − S₁₂S₂₁
 *
 * Complexity: O(1)
 */
void tl_S_to_Z(const TL_SParameters *S, double Z0,
               double complex *Z11, double complex *Z12,
               double complex *Z21, double complex *Z22);

/**
 * Z-parameters → S-parameters.
 *
 * Complexity: O(1)
 */
void tl_Z_to_S(double complex Z11, double complex Z12,
               double complex Z21, double complex Z22,
               double Z0, TL_SParameters *S);

/**
 * S-parameters → Y-parameters (admittance matrix).
 *
 * Complexity: O(1)
 */
void tl_S_to_Y(const TL_SParameters *S, double Y0,
               double complex *Y11, double complex *Y12,
               double complex *Y21, double complex *Y22);

/**
 * Y-parameters → S-parameters.
 *
 * Complexity: O(1)
 */
void tl_Y_to_S(double complex Y11, double complex Y12,
               double complex Y21, double complex Y22,
               double Y0, TL_SParameters *S);

/**
 * S-parameters → T-parameters (scattering transfer matrix).
 *
 * T-parameters allow cascading by simple multiplication:
 *   T_total = T₁ × T₂
 *
 *   [b1]     [a2]
 *   [a1] = T [b2]
 *
 *   T₁₁ = −Δ/S₂₁,  T₁₂ = S₁₁/S₂₁
 *   T₂₁ = −S₂₂/S₂₁, T₂₂ = 1/S₂₁
 *
 *   where Δ = S₁₁S₂₂ − S₁₂S₂₁
 *
 * Complexity: O(1)
 */
typedef struct {
    double complex T11, T12, T21, T22;
} TL_TParameters;

void tl_S_to_T(const TL_SParameters *S, TL_TParameters *T);
void tl_T_to_S(const TL_TParameters *T, TL_SParameters *S);

/* ---- Network Cascading ------------------------------------------------- */

/**
 * Cascade two T-parameter blocks:  out = left × right
 *
 * Complexity: O(1)
 */
TL_TParameters tl_T_cascade(const TL_TParameters *left,
                             const TL_TParameters *right);

/**
 * Cascade N networks via T-parameters.
 *
 * Complexity: O(N)
 */
TL_TParameters tl_T_cascade_N(const TL_TParameters *blocks, size_t N);

/**
 * Cascade N networks via ABCD parameters.
 *
 * Complexity: O(N)
 */
TL_ABCDMatrix tl_abcd_cascade_N(const TL_ABCDMatrix *blocks, size_t N);

/* ---- Port-Termination Analysis ---------------------------------------- */

/**
 * Input reflection coefficient of a terminated two-port:
 *
 *   Γ_in = S₁₁ + (S₁₂ S₂₁ Γ_L) / (1 − S₂₂ Γ_L)
 *
 * Complexity: O(1)
 */
double complex tl_Gamma_in(const TL_SParameters *S, double complex Gamma_L);

/**
 * Output reflection coefficient of a terminated two-port:
 *
 *   Γ_out = S₂₂ + (S₁₂ S₂₁ Γ_S) / (1 − S₁₁ Γ_S)
 *
 * Complexity: O(1)
 */
double complex tl_Gamma_out(const TL_SParameters *S, double complex Gamma_S);

/**
 * Transducer power gain of a two-port:
 *
 *   G_T = P_L / P_avs
 *       = |S₂₁|² (1−|Γ_S|²)(1−|Γ_L|²) / |(1−S₁₁Γ_S)(1−S₂₂Γ_L)−S₁₂S₂₁Γ_SΓ_L|²
 *
 * Complexity: O(1)
 */
double tl_transducer_gain(const TL_SParameters *S,
                          double complex Gamma_S, double complex Gamma_L);

/**
 * Available power gain:
 *
 *   G_A = P_avn / P_avs
 *       = |S₂₁|² (1−|Γ_S|²) / (|1−S₁₁Γ_S|² (1−|Γ_out|²))
 */
double tl_available_gain(const TL_SParameters *S, double complex Gamma_S);

/**
 * Operating power gain:
 *
 *   G_P = P_L / P_in
 *       = |S₂₁|² (1−|Γ_L|²) / (|1−S₂₂Γ_L|² (1−|Γ_in|²))
 */
double tl_operating_gain(const TL_SParameters *S, double complex Gamma_L);

/**
 * Maximum unilateral transducer gain (S₁₂ = 0 case):
 *
 *   G_TU_max = |S₂₁|² / ((1−|S₁₁|²)(1−|S₂₂|²))
 */
double tl_max_unilateral_gain(const TL_SParameters *S);

/* ---- Stability Analysis ------------------------------------------------ */

/**
 * Rollett stability factor K (L8 — Advanced Topic):
 *
 *   K = (1 − |S₁₁|² − |S₂₂|² + |Δ|²) / (2 |S₁₂ S₂₁|)
 *
 *   where Δ = S₁₁ S₂₂ − S₁₂ S₂₁
 *
 * Unconditional stability:  K > 1  AND  |Δ| < 1
 *
 * Reference: Rollett (1962), IRE Trans. Circuit Theory
 */
double tl_rollett_stability_K(const TL_SParameters *S);

/**
 * Mu stability factor (Edwards & Sinsky, 1992):
 *
 *   μ = (1 − |S₁₁|²) / (|S₂₂ − S₁₁* Δ| + |S₁₂ S₂₁|)
 *
 * μ > 1 ⇒ unconditional stability (simpler check than K+|Δ|<1).
 */
double tl_mu_stability(const TL_SParameters *S);

/**
 * Maximum stable gain:
 *
 *   MSG = |S₂₁ / S₁₂|
 *
 * This is the gain when the device is stabilised to K=1.
 */
double tl_max_stable_gain_dB(const TL_SParameters *S);

/**
 * Maximum available gain (only valid when K ≥ 1):
 *
 *   MAG = |S₂₁/S₁₂| * (K − √(K² − 1))
 *
 * This is the maximum gain achievable with simultaneous conjugate match.
 */
double tl_max_available_gain_dB(const TL_SParameters *S);

/* ---- Simultaneous Conjugate Match ------------------------------------- */

/**
 * Source reflection coefficient for simultaneous conjugate match:
 *
 *   Γ_MS = (B₁ ± √(B₁² − 4|C₁|²)) / (2 C₁)
 *
 *   where B₁ = 1 + |S₁₁|² − |S₂₂|² − |Δ|²
 *         C₁ = S₁₁ − Δ S₂₂*
 *
 * Choose the sign that gives |Γ_MS| < 1.
 *
 * Returns 0 on success, −1 if no solution exists.
 */
int tl_conjugate_match_source(const TL_SParameters *S,
                              double complex *Gamma_MS);

/**
 * Load reflection coefficient for simultaneous conjugate match:
 *
 *   Γ_ML = (B₂ ± √(B₂² − 4|C₂|²)) / (2 C₂)
 *
 *   where B₂ = 1 + |S₂₂|² − |S₁₁|² − |Δ|²
 *         C₂ = S₂₂ − Δ S₁₁*
 */
int tl_conjugate_match_load(const TL_SParameters *S,
                            double complex *Gamma_ML);

/* ---- Frequency Sweep -------------------------------------------------- */

/**
 * Frequency sweep: compute S-parameters for a uniform TL over a
 * range of frequencies.
 *
 * For each frequency f[i]:
 *   γ(f) = sqrt((R+j2πfL)(G+j2πfC))
 *   S₂₁(f) = S₁₂(f) = exp(−γ(f) * length)
 *   S₁₁(f) = S₂₂(f) = Γ_L(f) * exp(−2γ(f) * length)
 *
 * Complexity: O(N)
 */
void tl_frequency_sweep(const TransmissionLine *tl,
                        const double *freqs_Hz, size_t N,
                        TL_SParameters *S_out);

/**
 * Allocate and initialise a frequency sweep result structure.
 *
 * The caller is responsible for freeing the internal arrays.
 */
TL_FreqSweep tl_freqsweep_alloc(size_t num_points);

/**
 * Free a frequency sweep result structure.
 */
void tl_freqsweep_free(TL_FreqSweep *fs);

/**
 * Run a frequency sweep and fill a TL_FreqSweep result.
 *
 * Computes S11, S21, VSWR, and Z_in at each frequency.
 */
void tl_freqsweep_run(const TransmissionLine *tl,
                      const double *freqs_Hz, size_t N,
                      TL_FreqSweep *fs);

/* ---- De-embedding ----------------------------------------------------- */

/**
 * De-embed a two-port DUT from measured S-parameters.
 *
 * Given:
 *   S_meas  = measured S of [fixture_A + DUT + fixture_B]
 *   S_fix_A = S of fixture A
 *   S_fix_B = S of fixture B
 *
 * Compute S_DUT by converting to T-parameters, inverting fixtures,
 * and converting back.
 *
 * Complexity: O(1) for two-port de-embedding.
 */
int tl_deembed(const TL_SParameters *S_meas,
               const TL_SParameters *S_fix_A,
               const TL_SParameters *S_fix_B,
               TL_SParameters *S_DUT);

#endif /* TL_S_PARAMETERS_H */
