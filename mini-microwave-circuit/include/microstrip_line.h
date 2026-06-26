/**
 * @file microstrip_line.h
 * @brief Microstrip, stripline, and CPW transmission line analysis & synthesis
 *
 * Planar transmission lines are the backbone of microwave integrated circuits
 * (MICs) and monolithic microwave integrated circuits (MMICs).  Understanding
 * their characteristic impedance, effective permittivity, and losses is
 * essential for practical microwave circuit design.
 *
 * The three most common planar transmission line types:
 *
 *   Microstrip:  Signal trace on top of dielectric, ground plane on bottom.
 *                Quasi-TEM mode, easy to fabricate, most widely used.
 *
 *   Stripline:   Signal trace sandwiched between two ground planes with
 *                dielectric filling.  Pure TEM mode, better isolation.
 *
 *   CPW (Coplanar Waveguide): Signal and ground on same plane.  No vias needed.
 *                Lower dispersion, easier shunt connections.
 *
 * References:
 *   - E. O. Hammerstad, "Equations for Microstrip Circuit Design," EuMC, 1975.
 *   - K. C. Gupta et al., "Microstrip Lines and Slotlines," 2nd Ed., 1996.
 *   - B. C. Wadell, "Transmission Line Design Handbook," Artech House, 1991.
 *
 * L1: Characteristic impedance, effective permittivity, attenuation
 * L2: Quasi-TEM approximation, dispersion
 * L8: Frequency-dependent effective permittivity (dispersion model)
 */

#ifndef MICROSTRIP_LINE_H
#define MICROSTRIP_LINE_H

#include "microwave_common.h"

/* ============================================================================
 * Microstrip Analysis (L2: Core Concepts)
 * ============================================================================ */

/**
 * @brief Compute microstrip effective dielectric constant (ε_eff).
 *
 * For W/h ≤ 1 (narrow strip):
 *   ε_eff = (εr+1)/2 + (εr-1)/2 · [(1+12h/W)^(-1/2) + 0.04(1-W/h)²]
 *
 * For W/h > 1 (wide strip):
 *   ε_eff = (εr+1)/2 + (εr-1)/2 · (1+12h/W)^(-1/2)
 *
 * L2: Effective permittivity — the quasi-TEM mode sees a mixture
 *     of air (above) and dielectric (below)
 *
 * Reference: Hammerstad & Jensen, 1980
 *
 * @param w Strip width (m)
 * @param h Substrate height (m)
 * @param er Relative permittivity of substrate
 * @return Effective dielectric constant (1 ≤ ε_eff ≤ εr)
 */
double microstrip_effective_er(double w, double h, double er);

/**
 * @brief Compute microstrip characteristic impedance Z₀.
 *
 * For W/h ≤ 1:
 *   Z₀ = (60/√ε_eff) · ln(8h/W + W/(4h))
 *
 * For W/h > 1:
 *   Z₀ = (120π/√ε_eff) / (W/h + 1.393 + 0.667·ln(W/h + 1.444))
 *
 * L2: Microstrip impedance formula — derived from conformal mapping
 *     of the quasi-TEM field distribution
 *
 * @param w Strip width (m)
 * @param h Substrate height (m)
 * @param er Relative permittivity
 * @return Characteristic impedance (Ω)
 */
double microstrip_impedance(double w, double h, double er);

/**
 * @brief Compute microstrip strip width for a given Z₀ (synthesis).
 *
 * Inverse of microstrip_impedance(). Uses iterative numerical solution
 * (Newton-Raphson method) for accuracy.
 *
 * For narrow strips (Z₀ > 44-2εr):
 *   W/h = 8exp(A) / (exp(2A) - 2)  where A = Z₀·√2(εr+1)/120 + (εr-1)/(εr+1)·(0.23+0.11/εr)
 *
 * For wide strips (Z₀ < 44-2εr):
 *   W/h = 2/π · (B-1-ln(2B-1) + (εr-1)/(2εr)·(ln(B-1)+0.39-0.61/εr))
 *   where B = 120π²/(2Z₀√εr)
 *
 * L2: Synthesis — design microstrip for a specific impedance
 *
 * @param Z0 Desired characteristic impedance (Ω)
 * @param h Substrate height (m)
 * @param er Relative permittivity
 * @param w [out] Required strip width (m)
 * @return 1 on success
 */
int microstrip_width_for_z(double Z0, double h, double er, double *w);

/**
 * @brief Compute microstrip guided wavelength.
 *
 * λ_g = λ₀ / √ε_eff
 *
 * @param freq Frequency (Hz)
 * @param w Strip width (m)
 * @param h Substrate height (m)
 * @param er Relative permittivity
 * @return Guided wavelength (m)
 */
double microstrip_guided_wavelength(double freq, double w, double h, double er);

/* ============================================================================
 * Microstrip Loss (L1: Definitions)
 * ============================================================================ */

/**
 * @brief Compute microstrip conductor attenuation α_c (Np/m).
 *
 * Due to finite conductivity of the metal strips and ground plane.
 * Uses Wheeler's incremental inductance rule.
 *
 * For W/h ≤ 1:
 *   α_c = 8.686 · R_s/(2π·Z₀·h) · [1-(W'/(4h))²] · [1 + h/W' + h/(π·W')·(ln(4πW/t)+t/W)]
 *
 * L1: Conductor loss — skin effect in microstrip
 *
 * @param w Strip width (m)
 * @param h Substrate height (m)
 * @param er Relative permittivity
 * @param Z0 Characteristic impedance (Ω)
 * @param sigma Conductivity (S/m, e.g., 5.8e7 for copper)
 * @param freq Frequency (Hz)
 * @return Attenuation constant (dB/m)
 */
double microstrip_conductor_loss(double w, double h, double er,
                                  double Z0, double sigma, double freq);

/**
 * @brief Compute microstrip dielectric attenuation α_d (Np/m).
 *
 * α_d = 27.3 · (εr/(εr-1)) · (ε_eff-1)/√ε_eff · tanδ/λ₀  (dB/m)
 *
 * L1: Dielectric loss — from loss tangent of substrate
 *
 * @param w Strip width (m)
 * @param h Substrate height (m)
 * @param er Relative permittivity
 * @param loss_tangent Dielectric loss tangent (tan δ, e.g., 0.001 for alumina)
 * @param freq Frequency (Hz)
 * @return Attenuation constant (dB/m)
 */
double microstrip_dielectric_loss(double w, double h, double er,
                                   double loss_tangent, double freq);

/**
 * @brief Total microstrip attenuation.
 *
 * α_total = α_c + α_d (dB/m)
 */
double microstrip_total_loss(double w, double h, double er, double Z0,
                              double sigma, double loss_tangent, double freq);

/* ============================================================================
 * Microstrip Dispersion (L8: Advanced Topics)
 * ============================================================================ */

/**
 * @brief Compute frequency-dependent effective permittivity (dispersion).
 *
 * The quasi-static ε_eff is valid at low frequencies.  At higher frequencies,
 * the fields concentrate more in the dielectric, increasing ε_eff.
 *
 * Using the Getsinger model (1973):
 *   ε_eff(f) = εr - (εr - ε_eff(0)) / (1 + G·(f/f_p)²)
 * where f_p = Z₀/(2·μ₀·h) and G is an empirical factor.
 *
 * L8: Dispersion in microstrip — critical for mm-wave design
 *
 * @param w Strip width (m)
 * @param h Substrate height (m)
 * @param er Relative permittivity
 * @param freq Frequency (Hz)
 * @return Frequency-dependent effective permittivity
 */
double microstrip_dispersion_er_eff(double w, double h, double er, double freq);

/**
 * @brief Compute frequency-dependent characteristic impedance (dispersion).
 *
 * Z₀(f) = Z₀(0) · √(ε_eff(0)/ε_eff(f)) · (ε_eff(f)-1)/(ε_eff(0)-1)
 *
 * L8: Impedance dispersion in microstrip
 */
double microstrip_dispersion_z0(double w, double h, double er,
                                 double Z0_static, double freq);

/**
 * @brief Determine the maximum usable frequency for microstrip
 * before higher-order modes appear.
 *
 * f_max ≈ c₀ / (2h·√(εr-1))  — first higher-order TM/TE surface wave
 *
 * L8: Microstrip operating frequency limits
 *
 * @param h Substrate height (m)
 * @param er Relative permittivity
 * @return Maximum frequency before higher-order mode onset (Hz)
 */
double microstrip_max_frequency(double h, double er);

/* ============================================================================
 * Stripline (L2: Core Concepts)
 * ============================================================================ */

/**
 * @brief Compute stripline characteristic impedance.
 *
 * Z₀ = (30π/√εr) · h / (W_e + 0.441h)
 * where W_e = W - δ_W and δ_W accounts for strip thickness.
 *
 * For zero-thickness approximation (t → 0):
 *   Z₀ = (30π/√εr) · h / (W + 0.441h)  for W/h > 0.35
 *   Z₀ = (60/√εr) · ln(4h/(π·W))      for W/h < 0.35
 *
 * L2: Stripline — pure TEM mode, sandwiched between ground planes
 *
 * @param w Center conductor width (m)
 * @param h Total ground-plane spacing (m)
 * @param er Dielectric constant
 * @return Characteristic impedance (Ω)
 */
double stripline_impedance(double w, double h, double er);

/**
 * @brief Compute stripline width for a given Z₀ (synthesis).
 *
 * L2: Stripline design
 */
int stripline_width_for_z(double Z0, double h, double er, double *w);

/* ============================================================================
 * Coplanar Waveguide (L2: Core Concepts)
 * ============================================================================ */

/**
 * @brief Compute CPW characteristic impedance.
 *
 * Z₀ = (30π/√ε_eff) · K(k')/K(k)
 * where K(k) is the complete elliptic integral of the first kind,
 * k = s/(s+2w), k' = √(1-k²), s = center strip width, w = slot width.
 *
 * L2: CPW — ground and signal on same plane, convenient for shunt elements
 *
 * @param s Center strip width (m)
 * @param w Slot width (m)
 * @param h Substrate height (m)
 * @param er Relative permittivity
 * @return Characteristic impedance (Ω)
 */
double cpw_impedance(double s, double w, double h, double er);

/**
 * @brief Compute CPW effective permittivity.
 *
 * ε_eff = (εr + 1)/2 · K(k')/K(k) · K(k₁)/K(k₁')
 *
 * where k₁ accounts for the finite substrate thickness.
 *
 * L2: CPW effective permittivity
 */
double cpw_effective_er(double s, double w, double h, double er);

/**
 * @brief Compute CPW slot width for a given Z₀.
 *
 * L2: CPW synthesis
 */
int cpw_slot_for_z(double Z0, double s, double h, double er, double *w);

/**
 * @brief Approximate ratio K(k)/K(k') for the complete elliptic integral.
 *
 *   K(k)/K(k') ≈ (1/π)·ln(2·(1+√k')/(1-√k'))    for 0.5 < k² ≤ 1
 *   K(k)/K(k') ≈ π / ln(2·(1+√k)/(1-√k))         for 0 ≤ k² ≤ 0.5
 *
 * L3: Elliptic integral approximation — used in CPW design
 * Reference: Hilberg (1969)
 *
 * @param k Modulus (0 < k < 1)
 * @return Ratio K(k)/K(k')
 */
double elliptic_k_ratio(double k);

#endif /* MICROSTRIP_LINE_H */
