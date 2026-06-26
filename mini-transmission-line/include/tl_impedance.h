/**
 * @file tl_impedance.h
 * @brief Impedance Transformation, Reflection, and Power Transfer on TLs
 *
 * Reference: Ulaby & Ravaioli §2.8-2.10, Pozar §2.3-2.4
 *
 * Knowledge: L1 — Z_in, Gamma, VSWR, return loss, mismatch loss
 *             L2 — impedance transformation, maximum power transfer
 *             L3 — complex arithmetic, hyperbolic functions
 *             L4 — Input impedance theorem, conjugate match theorem
 */

#ifndef TL_IMPEDANCE_H
#define TL_IMPEDANCE_H

#include "transmission_line.h"
#include <stddef.h>

/* ---- Input Impedance (full formulation) ------------------------------- */

/**
 * General input impedance (lossy line).
 *
 *   Z_in(d) = Z₀ * (Z_L + Z₀ tanh(γd)) / (Z₀ + Z_L tanh(γd))
 *
 * d = distance from load toward generator.
 */
double complex tl_Z_in_general(const TransmissionLine *tl, double d_from_load);

/**
 * Lossless input impedance (γ = jβ):
 *
 *   Z_in(d) = Z₀ * (Z_L + j Z₀ tan(βd)) / (Z₀ + j Z_L tan(βd))
 *
 * Key observation: Z_in is periodic with period λ/2.
 */
double complex tl_Z_in_lossless(double complex Z0, double complex ZL,
                                double beta, double d);

/**
 * Input impedance at quarter-wave distance (d = λ/4, βd = π/2):
 *
 *   Z_in(λ/4) = Z₀² / Z_L
 *
 * This is the impedance-inverting property of the quarter-wave transformer.
 * A short (Z_L = 0) → Z_in = ∞ (open), and vice versa.
 */
double complex tl_Z_in_quarter_wave(double complex Z0, double complex ZL);

/**
 * Input impedance at half-wave distance (d = λ/2, βd = π):
 *
 *   Z_in(λ/2) = Z_L
 *
 * The line repeats the load impedance every half-wavelength.
 */
double complex tl_Z_in_half_wave(double complex ZL);

/* ---- Reflection Coefficient ------------------------------------------- */

/**
 * Load reflection coefficient:
 *
 *   Γ_L = (Z_L − Z₀) / (Z_L + Z₀)
 *
 * Properties:
 *   Z_L = Z₀    → Γ_L = 0   (matched)
 *   Z_L = 0     → Γ_L = −1  (short, 180° phase reversal)
 *   Z_L = ∞     → Γ_L = +1  (open)
 *   Re{Z_L} ≥ 0 → |Γ_L| ≤ 1  (passive load)
 */
double complex tl_Gamma_load(double complex ZL, double complex Z0);

/**
 * Reflection coefficient at distance d from load:
 *
 *   Γ(d) = Γ_L * exp(−2γd)
 *
 * The magnitude |Γ(d)| = |Γ_L| exp(−2αd) decays toward the generator
 * for lossy lines.  Phase rotates by 2βd.
 */
double complex tl_Gamma_at_d(double complex Gamma_load, double complex gamma, double d);

/**
 * Normalised impedance from reflection coefficient:
 *
 *   z = Z / Z₀ = (1 + Γ) / (1 − Γ)
 *
 * This is the bilinear (Möbius) transformation that maps the
 * |Γ| ≤ 1 circle to the right-half Z-plane.
 */
double complex tl_Z_from_Gamma(double complex Gamma, double complex Z0);

/**
 * Reflection coefficient from normalised impedance:
 *
 *   Γ = (z − 1) / (z + 1)
 */
double complex tl_Gamma_from_Z_normalised(double complex z_norm);

/* ---- Standing Wave Metrics -------------------------------------------- */

/**
 * VSWR from |Γ|:
 *
 *   VSWR = (1 + |Γ|) / (1 − |Γ|)
 *
 * Range: 1 (matched) to ∞ (total reflection).
 */
double tl_VSWR(double Gamma_mag);

/**
 * |Γ| from VSWR:
 *
 *   |Γ| = (VSWR − 1) / (VSWR + 1)
 */
double tl_Gamma_mag_from_VSWR(double VSWR);

/**
 * Return Loss:  RL = −20 log₁₀(|Γ|)  [dB]
 *
 * Higher RL = better match.  RL → ∞ for perfect match.
 */
double tl_return_loss_dB(double Gamma_mag);

/**
 * Mismatch Loss:  ML = −10 log₁₀(1 − |Γ|²)  [dB]
 *
 * Power lost due to reflection at a single interface.
 */
double tl_mismatch_loss_dB(double Gamma_mag);

/**
 * Transmission coefficient (fraction of voltage transmitted):
 *
 *   T = 1 + Γ = 2 Z_L / (Z_L + Z₀)
 *
 * Power transmission coefficient:  T_p = 1 − |Γ|²
 */
double complex tl_transmission_coefficient(double complex Gamma);

double tl_power_transmitted_fraction(double Gamma_mag);

/* ---- Power Transfer --------------------------------------------------- */

/**
 * Power delivered to the load (time-averaged):
 *
 *   P_L = (|V₀⁺|² / 2Z₀) * (1 − |Γ|²) * exp(−2αℓ)
 *
 * where V₀⁺ is the incident wave amplitude at generator.
 */
double tl_power_delivered(double V0_plus_mag, double Z0_real,
                          double Gamma_mag, double alpha, double length);

/**
 * Maximum available power from source (conjugate match):
 *
 *   P_avs = |V_g|² / (8 Re{Z_g})
 *
 * Delivered when Z_in = Z_g* (conjugate match).
 */
double tl_power_available(double Vg_mag, double Zg_real);

/**
 * Transducer power gain:
 *
 *   G_T = P_L / P_avs
 *
 *   G_T = (4 Re{Z_g} Re{Z_L}) / |Z_g + Z_L|²  (direct connection)
 *   G_T = ... (through a two-port) — see tl_s_parameters.h
 */
double tl_transducer_gain_direct(double complex Zg, double complex ZL);

/* ---- Standing Wave Pattern -------------------------------------------- */

/**
 * Voltage standing wave pattern along line:
 *
 *   |V(z)| = |V₀⁺| * |1 + Γ(d)|
 *          = |V₀⁺| * sqrt(1 + |Γ|² + 2|Γ| cos(2βd − θ_Γ))
 *
 *   V_max = |V₀⁺| (1 + |Γ|)  at  cos(2βd − θ_Γ) = 1
 *   V_min = |V₀⁺| (1 − |Γ|)  at  cos(2βd − θ_Γ) = −1
 */
double tl_voltage_magnitude_at(double V0_plus_mag, double Gamma_mag,
                               double Gamma_phase, double beta, double d);

/**
 * Position of first voltage minimum from load (in wavelengths):
 *
 *   d_min / λ = θ_Γ / (4π) + 1/4   (if θ_Γ > 0, add λ/4 if needed)
 *
 * where θ_Γ = arg(Γ_L).
 */
double tl_first_Vmin_position_wavelength(double Gamma_phase_rad);

/**
 * Position of first voltage maximum from load (in wavelengths):
 *
 *   d_max / λ = θ_Γ / (4π)
 */
double tl_first_Vmax_position_wavelength(double Gamma_phase_rad);

/* ---- Impedance Along Line (vector) ------------------------------------ */

/**
 * Compute input impedance at N equally-spaced positions along the line.
 *
 * Complexity: O(N)
 *
 * Useful for plotting impedance transformation on Smith chart.
 */
void tl_Z_in_along_line(const TransmissionLine *tl, size_t N,
                        double complex *Z_in_out);

/**
 * Compute voltage magnitude at N equally-spaced positions.
 *
 * Complexity: O(N)
 */
void tl_V_along_line(const TransmissionLine *tl, double V0_plus_mag,
                     size_t N, double *V_mag_out);

/* ---- Shunt / Series Admittance/Impedance Addition --------------------- */

/**
 * Shunt admittance addition:  Y_total = Y_line + Y_shunt
 */
double complex tl_shunt_admittance(double complex Z_line, double complex Y_shunt);

/**
 * Series impedance addition:  Z_total = Z_line + Z_series
 */
double complex tl_series_impedance(double complex Z_line, double complex Z_series);

#endif /* TL_IMPEDANCE_H */
