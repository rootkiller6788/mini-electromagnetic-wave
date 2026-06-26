/**
 * @file rf_amplifier.h
 * @brief RF/Microwave amplifier design: stability, gain, noise, circles
 *
 * Microwave transistor amplifier design requires simultaneous consideration of:
 *   - Stability (avoid oscillation)
 *   - Gain (achieve required amplification)
 *   - Noise figure (minimize added noise, critical for LNAs)
 *   - Input/output VSWR (minimize mismatch loss)
 *
 * These are visualized on the Smith chart using stability circles, gain circles,
 * and noise figure circles to find the optimal source and load terminations.
 *
 * References:
 *   - G. Gonzalez, "Microwave Transistor Amplifiers: Analysis and Design,"
 *     2nd Ed., Prentice Hall, 1997.
 *   - D. M. Pozar, "Microwave Engineering," Ch. 12, Wiley, 2012.
 *   - H. T. Friis, "Noise Figure of Radio Receivers," Proc. IRE, 1944.
 *
 * L1: Gain definitions, noise figure, stability factors
 * L4: Friis noise formula for cascaded stages
 * L5: Stability/gain/noise circle computation, LNA design
 * L6: Complete amplifier design workflow
 */

#ifndef RF_AMPLIFIER_H
#define RF_AMPLIFIER_H

#include "microwave_common.h"

/* ============================================================================
 * Stability Circles (L5: Algorithms)
 * ============================================================================ */

/**
 * @brief Compute the input stability circle on the Γ_S plane.
 *
 * The input stability circle defines the boundary between stable and
 * potentially unstable source terminations.  On the Smith chart,
 * the circle defines |Γ_out| = 1.
 *
 * Center: C_S = (S₁₁ - Δ·S₂₂*) / (|S₁₁|² - |Δ|²)
 * Radius: r_S = |S₁₂·S₂₁| / (|S₁₁|² - |Δ|²)
 *
 * where Δ = S₁₁·S₂₂ - S₁₂·S₂₁
 *
 * L5: Input stability circle — determines safe Γ_S region
 *
 * @param s Device S-parameters
 * @param center [out] Complex center of the stability circle
 * @param radius [out] Radius of the stability circle
 */
void stability_circle_input(const s_params_2port_t *s,
                             complex_double *center, double *radius);

/**
 * @brief Compute the output stability circle on the Γ_L plane.
 *
 * Center: C_L = (S₂₂ - Δ·S₁₁*) / (|S₂₂|² - |Δ|²)
 * Radius: r_L = |S₁₂·S₂₁| / (|S₂₂|² - |Δ|²)
 *
 * L5: Output stability circle — determines safe Γ_L region
 */
void stability_circle_output(const s_params_2port_t *s,
                              complex_double *center, double *radius);

/**
 * @brief Test if a given Γ_S is in the stable region of the input plane.
 *
 * For unconditionally stable devices, all passive |Γ| ≤ 1 are stable.
 * For conditionally stable devices, the stable region may be inside
 * or outside the stability circle.
 *
 * L5: Stability region determination
 *
 * @return 1 if Γ_S is stable, 0 if potentially unstable
 */
int is_source_stable(const s_params_2port_t *s, complex_double gamma_s);

/**
 * @brief Test if a given Γ_L is in the stable region of the output plane.
 */
int is_load_stable(const s_params_2port_t *s, complex_double gamma_l);

/* ============================================================================
 * Gain Circles (L5: Algorithms)
 * ============================================================================ */

/**
 * @brief Compute a constant operating power gain circle on the Γ_L plane.
 *
 * For a desired gain G_P (in dB), the circle on the Γ_L Smith chart
 * where the operating power gain equals G_P.
 *
 * L5: Gain circles — visualize achievable gain vs. load termination
 *
 * @param s Device S-parameters
 * @param Gp_db Desired operating power gain (dB)
 * @param center [out] Center of the gain circle
 * @param radius [out] Radius of the gain circle
 * @return 1 if the gain is achievable (circle inside Smith chart), 0 otherwise
 */
int gain_circle_operating(const s_params_2port_t *s, double Gp_db,
                           complex_double *center, double *radius);

/**
 * @brief Compute a constant available power gain circle on the Γ_S plane.
 *
 * L5: Available gain circles — show gain vs. source termination
 */
int gain_circle_available(const s_params_2port_t *s, double Ga_db,
                           complex_double *center, double *radius);

/**
 * @brief Compute a constant transducer power gain circle.
 *
 * Parameterized by Γ_S, showing circles of constant GT on the Γ_S plane
 * for a given output termination Γ_L.
 *
 * L5: Transducer gain circles
 */
int gain_circle_transducer(const s_params_2port_t *s, double Gt_db,
                            complex_double gamma_l,
                            complex_double *center, double *radius);

/* ============================================================================
 * Noise Figure and Noise Circles (L1 → L5)
 * ============================================================================ */

/**
 * @brief Noise parameters for a two-port (transistor-level data).
 *
 * These parameters characterize the noise behavior of a transistor:
 *   - F_min: Minimum noise figure (dB), achieved at Γ_opt
 *   - Rn: Equivalent noise resistance (Ω), sensitivity of NF to mismatch
 *   - Γ_opt: Optimum source reflection coefficient for minimum noise
 */
typedef struct {
    double Fmin_db;          /** Minimum noise figure (dB) */
    double Rn;               /** Noise resistance (Ω) — NF sensitivity to source mismatch */
    complex_double gamma_opt; /** Optimum source reflection coefficient */
} noise_params_t;

/**
 * @brief Compute noise figure for a given source reflection coefficient.
 *
 * F = F_min + 4·Rn·|Γ_S - Γ_opt|² / (Z₀·(1 - |Γ_S|²)·|1 + Γ_opt|²)
 *
 * This is the fundamental noise equation for a linear two-port.
 *
 * L4: Noise figure equation — derived from the equivalent noise voltage/current
 *     sources of the two-port
 *
 * @param np Noise parameters of the device
 * @param gamma_s Source reflection coefficient
 * @param Z0 Reference impedance (Ω)
 * @return Noise figure (linear, not dB)
 */
double noise_figure_from_source(const noise_params_t *np,
                                 complex_double gamma_s, double Z0);

/**
 * @brief Compute a constant noise figure circle on the Γ_S plane.
 *
 * For a desired noise figure F_i (dB), the circle of Γ_S values that
 * achieve exactly that noise figure.
 *
 * Center: C_F = Γ_opt / (1 + N)
 * Radius: r_F = sqrt(N² + N·(1 - |Γ_opt|²)) / (1 + N)
 * where N = (F_i - F_min)·|1 + Γ_opt|² / (4·Rn/Z₀)
 *
 * L5: Noise figure circles — visualize noise vs. source matching tradeoffs
 *
 * @param np Device noise parameters
 * @param Fi_db Desired noise figure (dB, ≥ F_min)
 * @param Z0 Reference impedance (Ω)
 * @param center [out] Center of the noise circle
 * @param radius [out] Radius of the noise circle
 * @return 1 if Fi_db ≥ F_min, 0 otherwise
 */
int noise_figure_circle(const noise_params_t *np, double Fi_db, double Z0,
                         complex_double *center, double *radius);

/**
 * @brief Compute the noise measure M, which captures the tradeoff
 * between noise figure and gain.
 *
 * M = (F - 1) / (1 - 1/G)
 *
 * L5: Noise measure — useful for cascaded amplifier optimization
 */
double noise_measure(double F_linear, double G_linear);

/* ============================================================================
 * Friis Noise Formula for Cascaded Stages (L4: Fundamental Laws)
 * ============================================================================ */

/**
 * @brief Compute the total noise figure of cascaded stages.
 *
 * Friis formula (Friis, 1944):
 *   F_total = F₁ + (F₂ - 1)/G₁ + (F₃ - 1)/(G₁·G₂) + ... + (Fₙ - 1)/(G₁·G₂·...·G_{n-1})
 *
 * This shows that the first stage dominates the noise figure;
 * the contribution of later stages is divided by the gain of preceding stages.
 *
 * L4: Friis noise formula — fundamental to receiver design
 *
 * @param F Array of noise figures (linear, not dB), size n_stages
 * @param G Array of available gains (linear, not dB), size n_stages
 * @param n_stages Number of cascaded stages
 * @return Total noise figure (linear)
 */
double friis_noise_cascade(const double *F, const double *G, int n_stages);

/**
 * @brief Compute the total noise figure in dB from linear cascade.
 *
 * Convenience wrapper: NF_total(dB) = 10·log₁₀(F_total)
 */
double friis_noise_cascade_db(const double *F_linear, const double *G_linear,
                               int n_stages);

/**
 * @brief Compute the equivalent noise temperature from noise figure.
 *
 * T_e = T₀·(F - 1)   where T₀ = 290 K
 *
 * L1: Noise temperature — alternative to noise figure, common in radio astronomy
 *     and satellite communications
 */
double noise_temperature_from_nf(double F_linear);

/**
 * @brief Compute noise figure from noise temperature.
 *
 * F = 1 + T_e/T₀
 */
double nf_from_noise_temperature(double Te);

/* ============================================================================
 * LNA Design (L6: Canonical Problems)
 * ============================================================================ */

/**
 * @brief Design a low-noise amplifier by finding the optimal Γ_S
 * for minimum noise figure, constrained by stability.
 *
 * The LNA design problem:
 *   minimize F(Γ_S)
 *   subject to K(Γ_S, Γ_L) > 1 and |Γ_S| ≤ 1, |Γ_L| ≤ 1
 *
 * The unconstrained minimum is Γ_S = Γ_opt, but this may lie in
 * an unstable region for conditionally stable devices.
 *
 * L6: LNA design — the most common microwave amplifier design problem
 *
 * @param s Device S-parameters
 * @param np Device noise parameters
 * @param Z0 Reference impedance
 * @param gamma_s_opt [out] Optimal source termination
 * @param gamma_l_opt [out] Corresponding load for conjugate match at output
 * @param NF_db [out] Achieved noise figure (dB)
 * @param GT_db [out] Resulting transducer gain (dB)
 * @return 1 on success, 0 if no stable solution exists
 */
int lna_design_min_noise(const s_params_2port_t *s,
                          const noise_params_t *np, double Z0,
                          complex_double *gamma_s_opt,
                          complex_double *gamma_l_opt,
                          double *NF_db, double *GT_db);

/**
 * @brief Design for maximum gain under stability constraints.
 *
 * For unconditionally stable devices, this is the simultaneous conjugate match.
 * For conditionally stable devices, this finds the maximum stable gain point.
 *
 * L6: Maximum gain amplifier design problem
 *
 * @param s Device S-parameters
 * @param Z0 Reference impedance
 * @param gamma_s_opt [out] Optimal source termination
 * @param gamma_l_opt [out] Optimal load termination
 * @param GT_db [out] Achieved transducer gain (dB)
 * @return 1 on success
 */
int amplifier_design_max_gain(const s_params_2port_t *s, double Z0,
                               complex_double *gamma_s_opt,
                               complex_double *gamma_l_opt,
                               double *GT_db);

/* ============================================================================
 * Load-Pull (L8: Advanced Topics)
 * ============================================================================ */

/**
 * @brief Simplified load-pull analysis: compute output power vs. load.
 *
 * Given a simplified transistor model (current source with output conductance
 * and breakdown voltage), estimate Pout vs. Γ_L.
 *
 * L8: Load-pull — empirical technique to characterize power amplifier
 *     performance under large-signal conditions.  Critical for PA design
 *     where small-signal S-parameters are insufficient.
 *
 * @param Imax Maximum output current (A)
 * @param Vmax Maximum output voltage (V)
 * @param Gopt Optimal load conductance (S)
 * @param gamma_l Load reflection coefficient
 * @param Z0 Reference impedance
 * @return Output power in dBm
 */
double load_pull_pout_dbm(double Imax, double Vmax, double Gopt,
                           complex_double gamma_l, double Z0);

#endif /* RF_AMPLIFIER_H */
