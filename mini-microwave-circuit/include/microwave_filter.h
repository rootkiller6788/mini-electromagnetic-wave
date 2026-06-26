/**
 * @file microwave_filter.h
 * @brief Microwave filter design: prototypes, transformations, distributed filters
 *
 * Microwave filters are essential components for frequency selection in RF systems.
 * At microwave frequencies, lumped elements become impractical and distributed
 * elements (transmission line sections) are used instead.
 *
 * Reference:
 *   - G. L. Matthaei, L. Young, E. M. T. Jones,
 *     "Microwave Filters, Impedance-Matching Networks, and Coupling Structures,"
 *     Artech House, 1980.
 *   - J.-S. Hong, M. J. Lancaster, "Microstrip Filters for RF/Microwave
 *     Applications," 2nd Ed., Wiley, 2011.
 *   - D. M. Pozar, "Microwave Engineering," Ch. 8, Wiley, 2012.
 *
 * L1: Filter types, prototype values
 * L5: Butterworth/Chebyshev synthesis, impedance/frequency scaling, coupled line design
 * L8: Richards transformation, Kuroda identities (distributed filter theory)
 */

#ifndef MICROWAVE_FILTER_H
#define MICROWAVE_FILTER_H

#include "microwave_common.h"

/* ============================================================================
 * Low-Pass Prototype Filters (L5: Algorithms)
 * ============================================================================ */

/**
 * @brief Butterworth (maximally flat) low-pass prototype element values.
 *
 * For an N-th order Butterworth filter with g₀ = 1, ω_c = 1 rad/s:
 *
 *   g₀ = 1.0
 *   g_k = 2·sin((2k-1)π/(2N))  for k = 1,2,...,N
 *   g_{N+1} = 1.0
 *
 * The g_k alternate between series inductors and shunt capacitors.
 *
 * L5: Butterworth prototype — maximally flat passband, monotonic stopband
 * Complexity: O(N)
 *
 * @param order Filter order (1 to 15)
 * @param g [out] Array of size (order+2): g[0..order+1] prototype values
 * @return 1 on success, 0 for invalid order
 */
int butterworth_lpf_prototype(int order, double *g);

/**
 * @brief Chebyshev (equal-ripple) low-pass prototype element values.
 *
 * For ripple ε (related to passband ripple L_Ar):
 *   β = ln(coth(L_Ar/17.37))
 *   γ = sinh(β/(2N))
 *   a_k = sin((2k-1)π/(2N)),  k = 1..N
 *   b_k = γ² + sin²(kπ/N),     k = 1..N
 *
 *   g₀ = 1.0
 *   g₁ = 2a₁/γ
 *   g_k = (4·a_{k-1}·a_k)/(b_{k-1}·g_{k-1})  for k = 2..N
 *   g_{N+1} = 1.0 (N odd) or coth²(β/4) (N even)
 *
 * L5: Chebyshev prototype — sharper cutoff than Butterworth at expense of ripple
 * Complexity: O(N)
 *
 * @param order Filter order (≥ 1)
 * @param ripple_db Passband ripple in dB (e.g., 0.1, 0.5, 1.0)
 * @param g [out] Array of size (order+2) prototype values
 * @return 1 on success
 */
int chebyshev_lpf_prototype(int order, double ripple_db, double *g);

/**
 * @brief Chebyshev filter passband ripple parameter ε from dB ripple.
 *
 * ε = sqrt(10^(L_Ar/10) - 1)
 *
 * L1: Ripple factor — defines the equal-ripple passband
 */
double chebyshev_ripple_epsilon(double ripple_db);

/* ============================================================================
 * Frequency and Element Transformations (L5: Algorithms)
 * ============================================================================ */

/**
 * @brief Low-pass prototype to low-pass transformation with impedance scaling.
 *
 * C_k = g_k / (Z₀·ω_c)  (for shunt capacitor prototype elements)
 * L_k = g_k · Z₀ / ω_c  (for series inductor prototype elements)
 *
 * L5: Impedance + frequency scaling — maps prototype to real world
 *
 * @param g Prototype values [0..order+1]
 * @param order Filter order
 * @param fc Cutoff frequency (Hz)
 * @param Z0 Reference impedance (Ω)
 * @param C [out] Capacitor values (F), size order
 * @param L [out] Inductor values (H), size order
 */
void lpf_to_lpf_scale(const double *g, int order, double fc, double Z0,
                      double *C, double *L);

/**
 * @brief Low-pass to high-pass transformation.
 *
 * Series L → C' = 1/(ω_c·Z₀·g)  when g is inductor
 * Shunt C  → L' = Z₀/(ω_c·g)    when g is capacitor
 *
 * L5: LP→HP transformation — ω/ω_c → ω_c/ω (reciprocal mapping)
 */
void lpf_to_hpf_scale(const double *g, int order, double fc, double Z0,
                      double *C, double *L);

/**
 * @brief Low-pass to band-pass transformation.
 *
 * Each prototype element becomes a series or parallel LC resonator:
 *   Series L_k → L'_k = L_k/Δ, C'_k = Δ/(ω₀²·L_k)
 *   Shunt C_k  → C'_k = C_k/Δ, L'_k = Δ/(ω₀²·C_k)
 * where Δ = BW/f₀ is the fractional bandwidth.
 *
 * L5: LP→BP transformation — maps ω to bandpass
 *
 * @param g Prototype values [0..order+1]
 * @param order Prototype filter order (BP filter has 2*order elements)
 * @param fc Center frequency (Hz)
 * @param bw Bandwidth (Hz)
 * @param Z0 Reference impedance (Ω)
 * @param L [out] Inductor values (H), size 2*order
 * @param C [out] Capacitor values (F), size 2*order
 */
void lpf_to_bpf_scale(const double *g, int order, double fc, double bw,
                      double Z0, double *L, double *C);

/**
 * @brief Low-pass to band-stop transformation.
 *
 * Each prototype element becomes a series or parallel LC resonator
 * (dual of band-pass transformation).
 *
 * L5: LP→BS transformation — dual of BP
 */
void lpf_to_bsf_scale(const double *g, int order, double fc, double bw,
                      double Z0, double *L, double *C);

/* ============================================================================
 * Distributed Filter Design (L8: Advanced Topics)
 * ============================================================================ */

/**
 * @brief Richards' transformation: map lumped inductor/capacitor to
 * short/open stub.
 *
 * Ω = tan(βℓ) = tan(θ)
 *
 * A lumped inductor L becomes a short-circuited stub of characteristic
 * impedance Z₀_L = ω_c·L (after substitution s → j·tan(θ)).
 * A lumped capacitor C becomes an open-circuited stub of Z₀_C = 1/(ω_c·C).
 *
 * ℓ = λ/8 at ω_c (so θ_c = π/4 at cutoff).
 *
 * L8: Richards' transformation — key to distributed filter design
 *
 * @param L_or_C Lumped inductor (H) or capacitor (F)
 * @param is_inductor 1 if L, 0 if C
 * @param fc Cutoff frequency (Hz)
 * @return Characteristic impedance of the equivalent stub (Ω)
 */
double richards_transform(double L_or_C, int is_inductor, double fc);

/**
 * @brief Kuroda identity #1: transform series shorted stub to shunt open stub.
 *
 * A section consisting of a unit element (UE) and a series shorted stub
 * is equivalent to a shunt open stub followed by a UE with transformed
 * impedances.
 *
 * Identity #1:
 *   [UE(Z'₁)] → [open stub(Z'₂)] →  transforms to
 *   [short stub(Z₂)] → [UE(Z₁)] →
 *
 * where Z₁ = n·Z₀, Z₂ = n²·Z₀/(n-1) with n = 1 + Z₂_original/Z₁_original
 *
 * L8: Kuroda identities — separate stubs, make filters realizable in microstrip
 *
 * @param Z_ue Original unit element impedance (Ω)
 * @param Z_stub Original stub impedance (Ω)
 * @param Z_ue_out [out] Transformed unit element impedance (Ω)
 * @param Z_stub_out [out] Transformed stub impedance (Ω)
 * @return 1 on success
 */
int kuroda_identity_1(double Z_ue, double Z_stub,
                      double *Z_ue_out, double *Z_stub_out);

/**
 * @brief Kuroda identity #2: transform shunt open stub to series shorted stub.
 *
 * Dual of identity #1.
 *
 * L8: Kuroda identity #2
 */
int kuroda_identity_2(double Y_ue, double Y_stub,
                      double *Y_ue_out, double *Y_stub_out);

/**
 * @brief Design a stepped-impedance low-pass filter.
 *
 * Alternating sections of high-Z₀ (inductive) and low-Z₀ (capacitive)
 * transmission lines approximate a lumped-element LPF.
 *
 * L5: Stepped-impedance filter — simple distributed LPF implementation
 *
 * @param order Filter order
 * @param g Prototype values [0..order+1]
 * @param fc Cutoff frequency (Hz)
 * @param Z0 System impedance (Ω)
 * @param Z_high High impedance for inductive sections (Ω)
 * @param Z_low Low impedance for capacitive sections (Ω)
 * @param er Relative permittivity
 * @param lengths [out] Physical lengths of each section (m), size order
 * @return 1 on success
 */
int stepped_impedance_lpf(int order, const double *g, double fc, double Z0,
                          double Z_high, double Z_low, double er,
                          double *lengths);

/**
 * @brief Design a coupled-line bandpass filter.
 *
 * Based on the parallel-coupled half-wavelength resonator filter.
 * Computes even/odd mode impedances for each coupled section.
 *
 * Reference: Cohn, "Parallel-Coupled Transmission-Line-Resonator Filters,"
 * IRE T-MTT, 1958.
 *
 * L5: Coupled-line BPF — most common microstrip filter topology
 *
 * @param order Number of resonators (≥ 1)
 * @param g Prototype values [0..order+1]
 * @param fc Center frequency (Hz)
 * @param bw Bandwidth (Hz)  
 * @param Z0 System impedance (Ω)
 * @param Z0e [out] Even-mode impedances of each section, size order+1
 * @param Z0o [out] Odd-mode impedances of each section, size order+1
 * @return 1 on success
 */
int coupled_line_bandpass(int order, const double *g, double fc, double bw,
                          double Z0, double *Z0e, double *Z0o);

/**
 * @brief Compute the insertion loss of a filter at a single frequency.
 *
 * For a low-pass prototype with values g_k, the insertion loss
 * at normalized frequency Ω = ω/ω_c:
 *
 * For Butterworth: IL(Ω) = 10·log₁₀(1 + Ω^(2N))
 * For Chebyshev:   IL(Ω) = 10·log₁₀(1 + ε²·T_N²(Ω))
 *
 * L4: Filter insertion loss formula
 *
 * @param omega_norm Normalized frequency ω/ω_c
 * @param order Filter order
 * @param approx Filter approximation type
 * @param ripple_db Ripple in dB (only used for Chebyshev)
 * @return Insertion loss in dB
 */
double filter_insertion_loss(double omega_norm, int order,
                              filter_approx_t approx, double ripple_db);

#endif /* MICROWAVE_FILTER_H */
