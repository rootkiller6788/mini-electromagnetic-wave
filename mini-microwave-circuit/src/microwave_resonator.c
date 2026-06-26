/**
 * @file microwave_resonator.c
 * @brief Microwave resonator analysis: RLC, transmission line, coupling
 *
 * Resonators are fundamental building blocks in microwave circuits,
 * used in filters, oscillators, and frequency-selective components.
 * At microwave frequencies, resonators are typically implemented using
 * transmission line sections rather than lumped LC elements.
 *
 * Key parameters:
 *   - Resonant frequency f₀: frequency of minimum impedance (series) or
 *     maximum impedance (parallel)
 *   - Quality factor Q: 2π · (stored energy) / (energy lost per cycle)
 *   - Coupling coefficient β: characterizes how strongly the resonator
 *     is coupled to external circuits
 *
 * References:
 *   - D. M. Pozar, "Microwave Engineering," Ch. 6, Wiley, 2012.
 *   - R. E. Collin, "Foundations for Microwave Engineering," 2nd Ed., 2001.
 *   - D. Kajfez, "Q Factor," Vector Fields, 1994.
 */

#include <math.h>
#include <stdlib.h>
#include <stdio.h>
#include "../include/microstrip_line.h"
#include "../include/microwave_common.h"

/* ============================================================================
 * Lumped RLC Resonators (L1: Definitions)
 * ============================================================================ */

/**
 * @brief Resonant frequency of a series RLC circuit.
 *
 * f₀ = 1/(2π√(LC))
 *
 * At resonance, the inductive and capacitive reactances cancel,
 * leaving only the resistance R.  Impedance is minimum.
 *
 * L1: Series resonance definition
 */
double series_resonant_frequency(double L, double C) {
    if (L < 1e-30 || C < 1e-30) return INFINITY;
    return 1.0 / (2.0 * M_PI * sqrt(L * C));
}

/**
 * @brief Resonant frequency of a parallel RLC circuit.
 *
 * f₀ = 1/(2π√(LC))
 *
 * Same formula as series — at resonance, admittance is minimum
 * (impedance is maximum).
 *
 * L1: Parallel resonance definition
 */
double parallel_resonant_frequency(double L, double C) {
    if (L < 1e-30 || C < 1e-30) return INFINITY;
    return 1.0 / (2.0 * M_PI * sqrt(L * C));
}

/**
 * @brief Quality factor of a series RLC resonator.
 *
 * Q = ω₀·L/R = 1/(ω₀·R·C)
 *
 * Q represents the sharpness of resonance.  Higher Q = narrower bandwidth.
 * Q = f₀/BW (3-dB bandwidth).
 *
 * L1: Unloaded Q of series RLC
 */
double series_quality_factor(double R, double L, double C) {
    double omega0 = 2.0 * M_PI * series_resonant_frequency(L, C);
    if (R < 1e-30) return INFINITY;
    return omega0 * L / R;
}

/**
 * @brief Quality factor of a parallel RLC resonator.
 *
 * Q = ω₀·R·C = R/(ω₀·L)
 *
 * L1: Unloaded Q of parallel RLC — larger R gives higher Q
 */
double parallel_quality_factor(double R, double L, double C) {
    double omega0 = 2.0 * M_PI * parallel_resonant_frequency(L, C);
    if (R < 1e-30 || L < 1e-30) return INFINITY;
    return omega0 * R * C;
}

/**
 * @brief Bandwidth from quality factor and resonant frequency.
 *
 * BW = f₀ / Q  (3-dB bandwidth)
 *
 * L2: Resonator bandwidth
 */
double resonator_bandwidth(double f0, double Q) {
    if (Q < 1e-30) return INFINITY;
    return f0 / Q;
}

/* ============================================================================
 * Coupled Resonators (L2: Core Concepts)
 * ============================================================================ */

/**
 * @brief Compute loaded quality factor from unloaded Q and external Q.
 *
 * 1/Q_L = 1/Q₀ + 1/Q_e
 *
 * where Q₀ = unloaded Q (intrinsic losses)
 *       Q_e = external Q (coupling losses)
 *       Q_L = loaded Q (total)
 *
 * L2: Loaded Q — always less than unloaded Q
 */
double loaded_quality_factor(double Q0, double Qe) {
    if (Q0 < 1e-30 || Qe < 1e-30) return 0.0;
    return 1.0 / (1.0 / Q0 + 1.0 / Qe);
}

/**
 * @brief Coupling coefficient β = Q₀/Q_e.
 *
 * β < 1: under-coupled  (Q_L ≈ Q₀)
 * β = 1: critically coupled (Q_L = Q₀/2, maximum power transfer)
 * β > 1: over-coupled   (Q_L < Q₀/2)
 *
 * L2: Coupling coefficient — determines power transfer to resonator
 */
double coupling_coefficient(double Q0, double Qe) {
    if (Qe < 1e-30) return INFINITY;
    return Q0 / Qe;
}

/**
 * @brief External Q from coupling coefficient and unloaded Q.
 *
 * Q_e = Q₀ / β
 */
double external_q_from_coupling(double Q0, double beta) {
    if (beta < 1e-30) return INFINITY;
    return Q0 / beta;
}

/* ============================================================================
 * Transmission Line Resonators (L2: Core Concepts)
 * ============================================================================ */

/**
 * @brief Resonant frequency of a half-wavelength transmission line resonator.
 *
 * For an open-circuited λ/2 line:
 *   f₀ = c/(2L·√ε_eff)  (fundamental)
 *
 * For a short-circuited λ/2 line:
 *   same formula
 *
 * L2: Half-wave resonator — the most common distributed resonator
 *
 * @param length Physical length (m)
 * @param ereff Effective relative permittivity
 * @return Fundamental resonant frequency (Hz)
 */
double half_wave_resonant_frequency(double length, double ereff) {
    if (length < 1e-30 || ereff < 1.0) return INFINITY;
    return MICROWAVE_C0 / (2.0 * length * sqrt(ereff));
}

/**
 * @brief Resonant frequency of a quarter-wavelength transmission line resonator.
 *
 * For a short-circuited λ/4 line (or open-circuited λ/4 equivalent):
 *   f₀ = c/(4L·√ε_eff)
 *
 * L2: Quarter-wave resonator — compact alternative to λ/2
 */
double quarter_wave_resonant_frequency(double length, double ereff) {
    if (length < 1e-30 || ereff < 1.0) return INFINITY;
    return MICROWAVE_C0 / (4.0 * length * sqrt(ereff));
}

/**
 * @brief Quality factor of a λ/2 transmission line resonator.
 *
 * Q = π/(α·λ_g)  (where α is attenuation constant in Np/m)
 *
 * Alternative: Q ≈ β/(2α) for low-loss lines.
 *
 * L2: Distributed resonator Q — depends on conductor and dielectric losses
 *
 * @param freq Resonant frequency (Hz)
 * @param ereff Effective permittivity
 * @param alpha_total Total attenuation (dB/m)
 * @return Unloaded Q
 */
double half_wave_resonator_q(double freq, double ereff, double alpha_total) {
    if (alpha_total < 1e-15) return INFINITY;
    double lambda_g = MICROWAVE_C0 / (freq * sqrt(ereff));
    double alpha_np = alpha_total / 8.686; /* Convert dB/m to Np/m */
    /* Q = π/(α·λ_g) */
    if (alpha_np * lambda_g < 1e-30) return INFINITY;
    return M_PI / (alpha_np * lambda_g);
}

/* ============================================================================
 * Inter-Resonator Coupling (L5: Algorithms)
 * ============================================================================ */

/**
 * @brief Compute inter-resonator coupling coefficient from S-parameter
 * measurement of two coupled identical resonators.
 *
 * For synchronously tuned identical resonators:
 *   k = (f₂² - f₁²) / (f₂² + f₁²)
 *
 * where f₁, f₂ are the two resonant peaks observed in S₂₁
 * (the resonance splits due to coupling).
 *
 * L5: Coupling extraction from measured S₂₁
 *
 * @param f1 Lower resonant peak frequency (Hz)
 * @param f2 Upper resonant peak frequency (Hz)
 * @return Coupling coefficient k
 */
double coupling_from_split_frequencies(double f1, double f2) {
    if (f1 > f2) { double tmp = f1; f1 = f2; f2 = tmp; }
    if (f2 < 1e3) return 0.0;
    double f1_sq = f1 * f1;
    double f2_sq = f2 * f2;
    return (f2_sq - f1_sq) / (f2_sq + f1_sq);
}

/**
 * @brief External quality factor from S₂₁ measurement of a single
 * resonator at resonance.
 *
 * For a resonator in transmission:
 *   Q_e = f₀ / Δf_3dB
 * where Δf_3dB is the 3-dB bandwidth of |S₂₁|².
 *
 * Alternative formula using the group delay at resonance:
 *   Q_e = ω₀·τ_g / 2   where τ_g = -dφ/dω
 *
 * L5: External Q extraction from S-parameters
 *
 * @param f0 Resonant frequency (Hz)
 * @param bw_3dB 3-dB bandwidth of S₂₁ (Hz)
 * @return External Q_e
 */
double external_q_from_s21(double f0, double bw_3dB) {
    if (bw_3dB < 1e-30) return INFINITY;
    return f0 / bw_3dB;
}

/**
 * @brief Insertion loss of a single resonator at resonance.
 *
 * For a series resonator in shunt:
 *   |S₂₁|_dB = -20·log₁₀(1 + Q_e/Q₀)  at resonance
 *
 * L2: Resonator insertion loss — determined by Q ratio
 *
 * @param Q0 Unloaded Q
 * @param Qe External Q
 * @return |S₂₁| at resonance in dB
 */
double resonator_insertion_loss_db(double Q0, double Qe) {
    if (Q0 < 1e-30) return -INFINITY;
    double loss = 20.0 * log10(1.0 + Qe / Q0);
    return -loss;
}

/* ============================================================================
 * Microstrip Resonator Physical Design (L6: Canonical Problems)
 * ============================================================================ */

/**
 * @brief Design a microstrip half-wave resonator for a given frequency.
 *
 * Computes physical length considering fringing effects at open ends.
 * The open-end effect lengthens the resonator electrically by Δℓ at
 * each open end, so the physical length is slightly less than λ_g/2.
 *
 * L6: Microstrip resonator design — practical implementation
 *
 * @param f0 Desired resonant frequency (Hz)
 * @param er Substrate relative permittivity
 * @param h Substrate height (m)
 * @param w Microstrip width (m)
 * @param physical_length [out] Required physical length (m)
 * @param effective_length [out] Effective electrical length including fringing (m)
 * @return 1 on success
 */
int microstrip_half_wave_resonator(double f0, double er, double h, double w,
                                    double *physical_length,
                                    double *effective_length) {
    if (f0 < 1e3 || h < 1e-30) return 0;

    double ereff = microstrip_effective_er(w, h, er);
    double lambda_g = MICROWAVE_C0 / (f0 * sqrt(ereff));

    /* Open-end fringing extension (Hammerstad & Bekkadal):
     * Δℓ/h = 0.412·(εeff+0.3)/(εeff-0.258) · (W/h+0.264)/(W/h+0.8) */
    double wh = w / h;
    double delta_l_over_h = 0.412 * (ereff + 0.3) / (ereff - 0.258) *
                            (wh + 0.264) / (wh + 0.8);
    double delta_l = delta_l_over_h * h;

    /* Physical length = λ_g/2 - 2·Δℓ (two open ends) */
    *effective_length = lambda_g / 2.0;
    *physical_length = *effective_length - 2.0 * delta_l;

    if (*physical_length < 0.0) *physical_length = *effective_length * 0.9;

    return 1;
}

/**
 * @brief Design a microstrip quarter-wave resonator for a given frequency.
 *
 * One end is shorted (via), one end is open with fringing.
 *
 * L6: Quarter-wave microstrip resonator design
 */
int microstrip_quarter_wave_resonator(double f0, double er, double h, double w,
                                       double *physical_length,
                                       double *effective_length) {
    if (f0 < 1e3 || h < 1e-30) return 0;

    double ereff = microstrip_effective_er(w, h, er);
    double lambda_g = MICROWAVE_C0 / (f0 * sqrt(ereff));

    /* Only one open end contributes fringing */
    double wh = w / h;
    double delta_l_over_h = 0.412 * (ereff + 0.3) / (ereff - 0.258) *
                            (wh + 0.264) / (wh + 0.8);
    double delta_l = delta_l_over_h * h;

    *effective_length = lambda_g / 4.0;
    *physical_length = *effective_length - delta_l;

    if (*physical_length < 0.0) *physical_length = *effective_length * 0.9;

    return 1;
}
