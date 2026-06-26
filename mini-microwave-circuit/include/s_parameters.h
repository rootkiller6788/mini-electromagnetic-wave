/**
 * @file s_parameters.h
 * @brief S-Parameter analysis: conversions, stability, gain
 *
 * Scattering parameters (S-parameters) are the fundamental description
 * of linear microwave networks.  Unlike Z/Y parameters which use
 * open/short terminations (impractical at microwave frequencies),
 * S-parameters use matched loads — natural for transmission line systems.
 *
 * References:
 *   - K. Kurokawa, "Power Waves and the Scattering Matrix," IEEE T-MTT, 1965.
 *   - D. M. Pozar, "Microwave Engineering," Ch. 4, Wiley, 2012.
 *
 * L1: S-parameter definitions, gain types, stability factors
 * L3: S↔Z↔Y↔ABCD matrix conversions
 * L4: Losslessness (unitary), reciprocity, Friis cascade
 * L5: Stability circle, gain circle computation
 */

#ifndef S_PARAMETERS_H
#define S_PARAMETERS_H

#include "microwave_common.h"

/* ============================================================================
 * S-Parameter Matrix Operations (L3: Mathematical Structures)
 * ============================================================================ */

/**
 * @brief Convert S-matrix to Z-matrix.
 *
 * Z = Z₀ (I - S)⁻¹ (I + S)
 *
 * For two-port case, explicit formula:
 *   D = (1-S₁₁)(1-S₂₂) - S₁₂·S₂₁
 *   Z₁₁ = Z₀[(1+S₁₁)(1-S₂₂) + S₁₂·S₂₁] / D
 *   Z₁₂ = Z₀[2S₁₂] / D
 *   Z₂₁ = Z₀[2S₂₁] / D
 *   Z₂₂ = Z₀[(1-S₂₂)(1+S₁₁) + S₁₂·S₂₁] / D
 *
 * L3: Matrix algebra — (I-S)⁻¹ computed via 2×2 determinant
 * O(1) for 2-port, O(n³) for general n-port via LU decomposition
 */
z_matrix_2port_t s_to_z_2port(const s_params_2port_t *s);

/**
 * @brief Convert Z-matrix to S-matrix.
 *
 * S = (Z - Z₀·I)(Z + Z₀·I)⁻¹
 *
 * This is the inverse of the S→Z conversion.
 * L3: Matrix inversion and normalization
 */
s_params_2port_t z_to_s_2port(const z_matrix_2port_t *z, double Z0);

/**
 * @brief Convert S-matrix to Y-matrix.
 *
 * Y = Y₀ (I + S)⁻¹ (I - S)   where Y₀ = 1/Z₀
 *
 * L3: Admittance parameter conversion
 */
y_matrix_2port_t s_to_y_2port(const s_params_2port_t *s, double Z0);

/**
 * @brief Convert Y-matrix to S-matrix.
 *
 * S = (I + yₙ)⁻¹ (I - yₙ)   where yₙ = Z₀·Y is normalized admittance
 */
s_params_2port_t y_to_s_2port(const y_matrix_2port_t *y, double Z0);

/**
 * @brief Convert S-matrix to ABCD (transmission) matrix for a 2-port.
 *
 * T-matrix (wave cascading matrix) relates wave amplitudes:
 * [a₁] = [T₁₁ T₁₂] [b₂]
 * [b₁]   [T₂₁ T₂₂] [a₂]
 *
 * From S-parameters:
 *   T₁₁ = 1/S₂₁
 *   T₁₂ = -S₂₂/S₂₁
 *   T₂₁ = S₁₁/S₂₁
 *   T₂₂ = (S₁₂·S₂₁ - S₁₁·S₂₂)/S₂₁ = -Δ/S₂₁
 *
 * This is also called the T-matrix (transfer scattering matrix).
 * L3: Wave cascading matrix — key for cascaded network analysis
 */
abcd_matrix_t s_to_t_matrix(const s_params_2port_t *s);

/**
 * @brief Convert T-matrix to S-parameters.
 *
 * Inverse of s_to_t_matrix:
 *   S₁₁ = T₂₁/T₁₁,  S₁₂ = (T₁₁·T₂₂ - T₁₂·T₂₁)/T₁₁ = Δ_T/T₁₁
 *   S₂₁ = 1/T₁₁,    S₂₂ = -T₁₂/T₁₁
 */
s_params_2port_t t_to_s_matrix(const abcd_matrix_t *t, double Z0);

/**
 * @brief Cascade two two-ports given by their S-parameters.
 *
 * Converts each to T-matrix, multiplies T₁·T₂, converts back to S.
 * This is the fundamental operation for analyzing multi-stage circuits.
 *
 * L5: Network cascade algorithm via T-matrix multiplication
 * Complexity: O(1) (fixed 2×2)
 */
s_params_2port_t s_cascade_2port(const s_params_2port_t *s1,
                                  const s_params_2port_t *s2);

/**
 * @brief Convert S-matrix to ABCD (chain/cascade) matrix.
 *
 * Different from T-matrix!  The ABCD matrix uses total voltages/currents:
 * [V₁] = [A B] [ V₂ ]
 * [I₁]   [C D] [-I₂ ]
 *
 * From S-parameters (2-port, Z₀ equal at both ports):
 *   A = ((1+S₁₁)(1-S₂₂)+S₁₂S₂₁) / (2S₂₁)
 *   B = Z₀ ((1+S₁₁)(1+S₂₂)-S₁₂S₂₁) / (2S₂₁)
 *   C = 1/Z₀ ((1-S₁₁)(1-S₂₂)-S₁₂S₂₁) / (2S₂₁)
 *   D = ((1-S₁₁)(1+S₂₂)+S₁₂S₂₁) / (2S₂₁)
 */
abcd_matrix_t s_to_abcd(const s_params_2port_t *s);

/**
 * @brief Convert ABCD to S-parameters.
 *
 * denom = A + B/Z₀ + C·Z₀ + D
 * S₁₁ = (A + B/Z₀ - C·Z₀ - D) / denom
 * S₁₂ = 2(AD - BC) / denom
 * S₂₁ = 2 / denom
 * S₂₂ = (-A + B/Z₀ - C·Z₀ + D) / denom
 */
s_params_2port_t abcd_to_s(const abcd_matrix_t *abcd, double Z0);

/* ============================================================================
 * Network Property Tests (L4: Fundamental Laws)
 * ============================================================================ */

/**
 * @brief Check if a 2-port S-matrix is lossless.
 *
 * Condition: S†·S = I (S is unitary)
 * Equivalent to: |S₁₁|² + |S₂₁|² = 1 AND |S₁₂|² + |S₂₂|² = 1
 *               AND S₁₁·S₁₂* + S₂₁·S₂₂* = 0
 *
 * L4: Energy conservation → unitary scattering matrix
 * Physical meaning: no resistive losses, all power is either transmitted or reflected.
 */
int s_is_lossless(const s_params_2port_t *s, double tol);

/**
 * @brief Check if a 2-port is reciprocal.
 *
 * Condition: S₁₂ = S₂₁
 *
 * L4: Reciprocity theorem — applies to passive networks without
 * anisotropic materials (ferrites, plasmas) or active devices.
 * Physical meaning: transmission is symmetric.
 */
int s_is_reciprocal(const s_params_2port_t *s, double tol);

/**
 * @brief Check if a 2-port S-matrix is symmetric (S = Sᵀ).
 *
 * For a reciprocal AND geometrically symmetric device.
 */
int s_is_symmetric(const s_params_2port_t *s, double tol);

/* ============================================================================
 * Stability Analysis (L1: Definitions → L5: Algorithms)
 * ============================================================================ */

/**
 * @brief Compute Rollett stability factor K.
 *
 * K = (1 - |S₁₁|² - |S₂₂|² + |Δ|²) / (2|S₁₂·S₂₁|)
 * where Δ = S₁₁·S₂₂ - S₁₂·S₂₁
 *
 * L1 Definition: Rollett K-factor (Rollett, IRE T-CT, 1962)
 * Unconditional stability requires: K > 1 AND |Δ| < 1
 *
 * K > 1: Device cannot oscillate for any passive source/load
 * K < 1: Potentially unstable — careful matching required
 */
double rollett_k_factor(const s_params_2port_t *s);

/**
 * @brief Compute the determinant Δ = S₁₁·S₂₂ - S₁₂·S₂₁ of a 2-port.
 */
complex_double s_determinant(const s_params_2port_t *s);

/**
 * @brief Compute the μ stability factor (Edwards-Sinsky, 1992).
 *
 * μ = (1 - |S₁₁|²) / (|S₂₂ - Δ·S₁₁*| + |S₁₂·S₂₁|)
 *
 * μ > 1: unconditionally stable
 * Unlike K, μ is a single parameter and μ > 1 is necessary AND sufficient.
 * Larger μ = greater stability margin.
 *
 * L1: μ-factor — superior to K-factor because it gives the distance from
 *     the center of the Smith chart to the nearest unstable point.
 */
double mu_stability_factor(const s_params_2port_t *s);

/**
 * @brief Compute the μ' stability factor (load side).
 *
 * μ' = (1 - |S₂₂|²) / (|S₁₁ - Δ·S₂₂*| + |S₁₂·S₂₁|)
 */
double mu_prime_stability_factor(const s_params_2port_t *s);

/**
 * @brief Classify stability of a two-port.
 *
 * L2: Stability concepts — unconditional, conditional, unstable
 */
stability_class_t s_stability_classify(const s_params_2port_t *s);

/* ============================================================================
 * Power Gain Definitions (L1: Definitions)
 * ============================================================================ */

/**
 * @brief Transducer power gain: GT = P_L / P_avs
 *
 * Power delivered to load / Power available from source.
 * Depends on both Γ_S and Γ_L.
 *
 * GT = |S₂₁|² (1-|Γ_S|²)(1-|Γ_L|²) / |(1-S₁₁Γ_S)(1-S₂₂Γ_L)-S₁₂S₂₁Γ_SΓ_L|²
 *
 * L1: Transducer gain — the most general gain definition
 */
double transducer_power_gain(const s_params_2port_t *s,
                              complex_double gamma_s,
                              complex_double gamma_l);

/**
 * @brief Available power gain: GA = P_avn / P_avs
 *
 * Power available from network output / Power available from source.
 * Independent of Γ_L (assumes conjugate match at output).
 *
 * GA = |S₂₁|² (1-|Γ_S|²) / (|1-S₁₁Γ_S|² (1-|Γ_out|²))
 * where Γ_out = S₂₂ + S₁₂·S₂₁·Γ_S / (1 - S₁₁·Γ_S)
 */
double available_power_gain(const s_params_2port_t *s, complex_double gamma_s);

/**
 * @brief Operating power gain: GP = P_L / P_in
 *
 * Power delivered to load / Power input to network.
 * Independent of Γ_S.
 *
 * GP = |S₂₁|² (1-|Γ_L|²) / (|1-S₂₂Γ_L|² (1-|Γ_in|²))
 * where Γ_in = S₁₁ + S₁₂·S₂₁·Γ_L / (1 - S₂₂·Γ_L)
 */
double operating_power_gain(const s_params_2port_t *s, complex_double gamma_l);

/**
 * @brief Maximum Available Gain (MAG) — for unconditionally stable device.
 *
 * MAG = |S₂₁/S₁₂| · (K - sqrt(K² - 1))
 *
 * This is achieved when both input and output are conjugately matched.
 * L1: MAG — the maximum gain possible from a stable two-port
 */
double maximum_available_gain(const s_params_2port_t *s);

/**
 * @brief Maximum Stable Gain (MSG) — for conditionally stable device.
 *
 * MSG = |S₂₁/S₁₂|
 *
 * When K = 1, this equals MAG.  MSG is the maximum gain achievable
 * before the device becomes unstable.
 */
double maximum_stable_gain(const s_params_2port_t *s);

/**
 * @brief Compute Γ_in (input reflection coefficient with arbitrary Γ_L).
 *
 * Γ_in = S₁₁ + S₁₂·S₂₁·Γ_L / (1 - S₂₂·Γ_L)
 *
 * L2: Loading effect on input impedance
 */
complex_double gamma_in(const s_params_2port_t *s, complex_double gamma_l);

/**
 * @brief Compute Γ_out (output reflection coefficient with arbitrary Γ_S).
 *
 * Γ_out = S₂₂ + S₁₂·S₂₁·Γ_S / (1 - S₁₁·Γ_S)
 */
complex_double gamma_out(const s_params_2port_t *s, complex_double gamma_s);

/**
 * @brief Compute simultaneous conjugate match for unconditionally stable device.
 *
 * Returns the source and load reflection coefficients that achieve
 * simultaneous conjugate match (MAG condition).
 *
 * Γ_MS = (B₁ ± sqrt(B₁² - 4|C₁|²)) / (2C₁)
 * where B₁ = 1+|S₁₁|²-|S₂₂|²-|Δ|², C₁ = S₁₁ - Δ·S₂₂*
 *
 * L5: Simultaneous conjugate match algorithm
 * @param s S-parameters of the device
 * @param gamma_ms [out] Optimal source reflection coefficient
 * @param gamma_ml [out] Optimal load reflection coefficient
 * @return 1 on success, 0 if unstable (K ≤ 1)
 */
int simultaneous_conjugate_match(const s_params_2port_t *s,
                                  complex_double *gamma_ms,
                                  complex_double *gamma_ml);

#endif /* S_PARAMETERS_H */
