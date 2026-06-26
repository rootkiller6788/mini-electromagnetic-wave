/**
 * @file power_divider.h
 * @brief Power dividers, directional couplers, and hybrids
 *
 * Power dividers and couplers are passive microwave components used for
 * power splitting and combining.  They are fundamental building blocks
 * in RF systems for applications such as:
 *   - Antenna feed networks (corporate feeds)
 *   - Balanced amplifiers
 *   - Mixers and modulators
 *   - Measurement systems (network analyzers)
 *
 * References:
 *   - D. M. Pozar, "Microwave Engineering," Ch. 7, Wiley, 2012.
 *   - E. J. Wilkinson, "An N-Way Hybrid Power Divider," IRE T-MTT, 1960.
 *   - J. Reed, G. J. Wheeler, "A Method of Analysis of Symmetrical
 *     Four-Port Networks," IRE T-MTT, 1956.
 *
 * L1: Coupler parameters (coupling, directivity, isolation)
 * L2: Even-odd mode analysis
 * L5: Wilkinson, branch-line, rat-race synthesis
 * L6: Power divider analysis problems
 */

#ifndef POWER_DIVIDER_H
#define POWER_DIVIDER_H

#include "microwave_common.h"

/* ============================================================================
 * Coupler Definitions (L1: Definitions)
 * ============================================================================ */

/**
 * @brief 4-port directional coupler S-parameter-based analysis result.
 */
typedef struct {
    double coupling_db;       /** Coupling: C = -20·log₁₀(|S₃₁|) — power from port 1 to coupled port */
    double directivity_db;    /** Directivity: D = 20·log₁₀(|S₃₁|/|S₄₁|) — isolation of coupled/isolated ports */
    double isolation_db;      /** Isolation: I = -20·log₁₀(|S₄₁|) — power leakage to isolated port */
    double insertion_loss_db; /** Insertion loss: IL = -20·log₁₀(|S₂₁|) — power from port 1 to through port */
    double return_loss_db;    /** Return loss at input port */
} coupler_params_t;

/* ============================================================================
 * Wilkinson Power Divider (L5: Algorithms)
 * ============================================================================ */

/**
 * @brief Design a 2-way Wilkinson power divider.
 *
 * The standard Wilkinson divider uses two quarter-wave (λ/4) branches
 * of characteristic impedance √2·Z₀ and a resistor R = 2Z₀ between
 * the output ports.
 *
 * At center frequency f₀:
 *   Port 1 → matched (S₁₁ = 0)
 *   Port 2 ←→ Port 3 isolated (S₂₃ = 0)
 *   Power splits equally with 0° phase difference
 *
 * L5: Wilkinson divider synthesis
 *
 * @param fc Center frequency (Hz)
 * @param Z0 System impedance (Ω, default 50)
 * @param er Relative permittivity of the substrate
 * @param Z_branch [out] Branch line impedance (Ω) = √2·Z₀
 * @param R_iso [out] Isolation resistor value (Ω) = 2·Z₀
 * @param length [out] Quarter-wave branch length (m)
 * @return 1 on success
 */
int wilkinson_divider_design(double fc, double Z0, double er,
                              double *Z_branch, double *R_iso,
                              double *length);

/**
 * @brief Compute the S-matrix of an ideal Wilkinson divider at center frequency.
 *
 * Returns the theoretical 3-port S-matrix at f₀:
 *   S₁₁ = 0, S₂₂ = 0, S₃₃ = 0
 *   S₂₁ = S₃₁ = -j/√2
 *   S₁₂ = S₁₃ = -j/√2
 *   S₂₃ = S₃₂ = 0
 *
 * L1: Ideal Wilkinson S-matrix (reference design target)
 *
 * @param s [out] Allocated 3-port S-matrix
 * @param Z0 System impedance
 * @return Pointer to s_matrix_t (caller owns), or NULL
 */
s_matrix_t *wilkinson_ideal_s_matrix(double Z0);

/**
 * @brief Compute the frequency response of a Wilkinson divider.
 *
 * Evaluates S-parameters at offset frequency f, accounting for the
 * quarter-wave sections no longer being exactly λ/4.
 *
 * L6: Frequency response analysis
 *
 * @param fc Design center frequency (Hz)
 * @param f Evaluation frequency (Hz)
 * @param Z0 System impedance
 * @param result [out] S-parameters at frequency f
 */
void wilkinson_frequency_response(double fc, double f, double Z0,
                                   s_params_2port_t *result);

/* ============================================================================
 * Branch-Line Coupler (L5: Algorithms)
 * ============================================================================ */

/**
 * @brief Design a 3 dB branch-line (quadrature) coupler.
 *
 * A 4-port device consisting of two parallel λ/4 lines
 * (characteristic impedance Z₀/√2) connected by two λ/4 shunt lines
 * (impedance Z₀/√2).
 *
 * At f₀: power splits equally (-3 dB) between ports 2 (through) and 3
 * (coupled) with 90° phase difference.  Port 4 is isolated.
 *
 * L5: Branch-line coupler synthesis
 *
 * @param fc Center frequency (Hz)
 * @param Z0 System impedance (Ω)
 * @param er Relative permittivity
 * @param Z_series [out] Series arm impedance = Z₀/√2 (Ω)
 * @param Z_shunt [out] Shunt arm impedance = Z₀/√2 (Ω)
 * @param length [out] λ/4 length (m)
 * @return 1 on success
 */
int branch_line_coupler_design(double fc, double Z0, double er,
                                double *Z_series, double *Z_shunt,
                                double *length);

/**
 * @brief Compute the S-matrix of an ideal branch-line coupler.
 *
 * L1: Ideal branch-line S-matrix
 * S₂₁ = -j/√2, S₃₁ = -1/√2, S₄₁ = 0 (at f₀)
 */
s_matrix_t *branch_line_ideal_s_matrix(double Z0);

/* ============================================================================
 * Rat-Race Coupler (L5: Algorithms)
 * ============================================================================ */

/**
 * @brief Design a rat-race (180°) hybrid coupler.
 *
 * A ring of circumference 1.5λ with four ports spaced λ/4 apart.
 * The ring has characteristic impedance Z₀·√2.
 *
 * Power at port 1 splits equally between ports 2 and 3 with 0° phase,
 * while port 4 is isolated (and vice versa for input at port 4).
 *
 * L5: Rat-race coupler synthesis
 *
 * @param fc Center frequency (Hz)
 * @param Z0 System impedance (Ω)
 * @param er Relative permittivity
 * @param Z_ring [out] Ring impedance = √2·Z₀ (Ω)
 * @param radius [out] Ring mean radius (m)
 * @param arm_length [out] λ/4 spacing between ports (m)
 * @return 1 on success
 */
int rat_race_coupler_design(double fc, double Z0, double er,
                             double *Z_ring, double *radius,
                             double *arm_length);

/* ============================================================================
 * Directional Coupler Analysis (L1: Definitions → L5: Methods)
 * ============================================================================ */

/**
 * @brief Analyze a 4-port directional coupler from its S-parameters.
 *
 * Computes coupling, directivity, isolation, insertion loss, and return loss
 * assuming port 1 is input, port 2 is through, port 3 is coupled, port 4 is isolated.
 *
 * L1: Coupler figure-of-merit definitions
 *
 * @param s 4-port S-matrix
 * @param params [out] Coupler performance parameters
 * @return 1 on success, 0 if not a 4-port
 */
int coupler_analyze(const s_matrix_t *s, coupler_params_t *params);

/**
 * @brief Compute the coupling of a coupled-line directional coupler.
 *
 * For a pair of coupled lines with even/odd mode impedances Z₀e, Z₀o:
 *
 *   C (dB) = 20·log₁₀( |(Z₀e - Z₀o)/(Z₀e + Z₀o)| )
 *
 * L2: Coupled line theory — coupler coupling from even/odd mode parameters
 *
 * @param Z0e Even-mode characteristic impedance (Ω)
 * @param Z0o Odd-mode characteristic impedance (Ω)
 * @return Coupling in dB
 */
double coupled_line_coupling_db(double Z0e, double Z0o);

/**
 * @brief Compute even/odd mode impedances from desired coupling.
 *
 * Z₀e = Z₀ · sqrt((1+10^(C/20))/(1-10^(C/20)))
 * Z₀o = Z₀ · sqrt((1-10^(C/20))/(1+10^(C/20)))
 *
 * L5: Coupled-line synthesis — determine Z₀e, Z₀o from coupling spec
 *
 * @param coupling_db Desired coupling (dB), negative for loss
 * @param Z0 System impedance (Ω)
 * @param Z0e [out] Even-mode impedance (Ω)
 * @param Z0o [out] Odd-mode impedance (Ω)
 * @return 1 on success, 0 if coupling too strong (Z₀e or Z₀o → 0)
 */
int coupled_line_z_from_coupling(double coupling_db, double Z0,
                                  double *Z0e, double *Z0o);

/* ============================================================================
 * Even-Odd Mode Analysis (L2: Core Concepts)
 * ============================================================================ */

/**
 * @brief Perform even-odd mode decomposition for a symmetric 4-port.
 *
 * Any excitation of a symmetric 4-port can be decomposed into even-mode
 * (in-phase) and odd-mode (out-of-phase) excitations of half-circuits.
 * The full response is the superposition of the two.
 *
 * L2: Even-odd mode analysis — the single most important technique
 *     for analyzing symmetric microwave structures
 *
 * @param s_even S-parameters of the even-mode half-circuit
 * @param s_odd S-parameters of the odd-mode half-circuit
 * @param result [out] Full 4-port S-matrix (4×4 flattened, size 16)
 */
void even_odd_superposition(const complex_double s_even[4],
                             const complex_double s_odd[4],
                             complex_double s_full[16]);

/**
 * @brief Compute the reflection coefficient of a quarter-wave
 * impedance transformer section under even-mode excitation.
 *
 * Γ_e = (Z₀e/Z₀ - Z₀/Z₀e) / (j·2·cot(θ) + Z₀e/Z₀ + Z₀/Z₀e)
 *
 * L2: Even-mode half-circuit analysis
 */
complex_double even_mode_reflection(double Z0e, double Z0, double theta);

/**
 * @brief Compute the reflection coefficient under odd-mode excitation.
 *
 * Γ_o = (Z₀o/Z₀ - Z₀/Z₀o) / (j·2·cot(θ) + Z₀o/Z₀ + Z₀/Z₀o)
 *
 * L2: Odd-mode half-circuit analysis
 */
complex_double odd_mode_reflection(double Z0o, double Z0, double theta);

#endif /* POWER_DIVIDER_H */
