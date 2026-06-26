/**
 * @file    multilayer.h
 * @brief   Multilayer Dielectric Structures — Transfer Matrix Method (TMM)
 *
 * References:
 *   - Macleod, "Thin-Film Optical Filters" (2010), Ch.2-4
 *   - Yeh, "Optical Waves in Layered Media" (2005)
 *   - Orfanidis, "Electromagnetic Waves and Antennas" (2016), Ch.5
 *
 * Courses: Stanford EE247, Berkeley EE117, ETH 227-0455
 *
 * Knowledge Coverage:
 *   L1 — Layer stack, transfer matrix, characteristic matrix
 *   L2 — Quarter-wave transformer, Bragg reflector, anti-reflection coating
 *   L3 — TMM cascade, eigenvalue analysis for periodic structures
 *   L5 — Multilayer design algorithms
 *   L6 — Anti-reflection coating, high-reflectivity mirror design
 *   L7 — Optical coating design
 *   L8 — Photonic bandgap structures
 */

#ifndef MULTILAYER_H
#define MULTILAYER_H

#include "plane_wave.h"
#include <complex.h>

/* ---------------------------------------------------------------------------
 * L1: Layer Definition and Transfer Matrix
 * --------------------------------------------------------------------------- */

/** A single dielectric layer */
typedef struct {
    double n;               /**< Refractive index                            */
    double thickness;       /**< Physical thickness (m)                      */
    double alpha;           /**< Absorption coefficient (Np/m), 0 for ideal  */
} DielectricLayer;

/** A complete multilayer stack with incident and exit media */
typedef struct {
    int     num_layers;     /**< Number of layers                           */
    DielectricLayer *layers;/**< Array of layers (index 0 = first from inc.) */
    double  n_incident;     /**< Refractive index of incident medium        */
    double  n_exit;         /**< Refractive index of exit medium (substrate)*/
} MultilayerStack;

/**
 * Characteristic (transfer) matrix for a single dielectric layer
 * at a given wavelength and incidence angle.
 *
 * For normal incidence:
 *   M_layer = [ cos(δ),      j·sin(δ)/γ  ]
 *             [ j·γ·sin(δ),  cos(δ)      ]
 *
 * where δ = (2π/λ)·n·d·cos(θ) is the phase thickness,
 * γ = n·η₀ for TE, γ = n·η₀/cos(θ) for TM (normal incidence: γ = n).
 *
 * Complexity: O(1) per layer
 *
 * @param layer         Layer parameters
 * @param wavelength    Free-space wavelength (m)
 * @param gamma_factor  Admittance scaling factor
 * @param m11, m12      [out] Transfer matrix elements
 * @param m21, m22      [out] Transfer matrix elements
 */
void characteristic_matrix(const DielectricLayer *layer,
                           double wavelength,
                           double gamma_factor,
                           double complex *m11, double complex *m12,
                           double complex *m21, double complex *m22);

/**
 * Cascade (multiply) two 2×2 transfer matrices.
 *   M = M_a · M_b
 *
 * @param a11..a22   First matrix elements
 * @param b11..b22   Second matrix elements
 * @param c11..c22   [out] Product matrix elements
 */
void matrix_cascade_2x2(double complex a11, double complex a12,
                        double complex a21, double complex a22,
                        double complex b11, double complex b12,
                        double complex b21, double complex b22,
                        double complex *c11, double complex *c12,
                        double complex *c21, double complex *c22);

/* ---------------------------------------------------------------------------
 * L2: Multilayer Reflection and Transmission
 * --------------------------------------------------------------------------- */

/**
 * Compute reflection and transmission coefficients for a full multilayer stack.
 *
 * The total characteristic matrix M_total = ∏ M_layer_i (from first to last),
 * then:
 *   r = (m11·γ_inc + m12·γ_inc·γ_exit - m21 - m22·γ_exit) /
 *       (m11·γ_inc + m12·γ_inc·γ_exit + m21 + m22·γ_exit)
 *   t = 2·γ_inc / (m11·γ_inc + m12·γ_inc·γ_exit + m21 + m22·γ_exit)
 *
 * R = |r|², T = (γ_exit/γ_inc)·|t|²
 *
 * Complexity: O(N) where N = number of layers
 *
 * @param stack         Multilayer stack definition
 * @param wavelength    Free-space wavelength (m)
 * @param r             [out] Complex reflection coefficient
 * @param R             [out] Power reflectance (0 to 1)
 * @param t             [out] Complex transmission coefficient
 * @param T             [out] Power transmittance (0 to 1)
 */
void multilayer_reflection_transmission(const MultilayerStack *stack,
                                        double wavelength,
                                        double complex *r, double *R,
                                        double complex *t, double *T);

/**
 * Compute reflectance spectrum over a range of wavelengths.
 *
 * @param stack         Multilayer stack
 * @param wl_start      Start wavelength (m)
 * @param wl_end        End wavelength (m)
 * @param n_points      Number of wavelength points
 * @param spectrum      [out] Reflectance at each wavelength (caller-allocated)
 */
void multilayer_spectrum(const MultilayerStack *stack,
                         double wl_start, double wl_end, int n_points,
                         double *spectrum);

/* ---------------------------------------------------------------------------
 * L5: Coating Design Algorithms
 * --------------------------------------------------------------------------- */

/**
 * Design a quarter-wave anti-reflection (AR) coating.
 *
 * Condition for zero reflection at λ₀:
 *   n_coating = √(n_inc · n_sub)
 *   d_coating = λ₀ / (4 · n_coating)
 *
 * This creates a V-coating (zero reflection at a single wavelength).
 *
 * @param n_inc         Refractive index of incident medium
 * @param n_sub         Refractive index of substrate
 * @param lambda0       Design wavelength (m)
 * @param stack         [out] Single-layer stack (must be freed by caller)
 */
MultilayerStack design_quarter_wave_ar(double n_inc, double n_sub,
                                        double lambda0);

/**
 * Design a Bragg reflector (distributed Bragg reflector, DBR).
 *
 * Alternating layers of n_H (high) and n_L (low), each λ₀/(4n) thick.
 * Stop-band center at λ₀. Reflectivity increases with number of periods.
 *
 * @param n_high        High refractive index
 * @param n_low         Low refractive index
 * @param lambda0       Design (Bragg) wavelength (m)
 * @param n_periods     Number of HL pairs
 * @param stack         [out] Bragg stack (must be freed by caller)
 */
MultilayerStack design_bragg_reflector(double n_high, double n_low,
                                        double lambda0, int n_periods,
                                        double n_inc, double n_exit);

/**
 * Design a broadband anti-reflection coating (2-layer).
 *
 * Uses two λ/4 layers to broaden the low-reflection region.
 * Approximate refractive indices:
 *   n1 = n_inc^(3/4) · n_sub^(1/4)
 *   n2 = n_inc^(1/4) · n_sub^(3/4)
 *
 * @param n_inc         Incident medium index
 * @param n_sub         Substrate index
 * @param lambda0       Center design wavelength (m)
 * @param stack         [out] Two-layer stack (must be freed by caller)
 */
MultilayerStack design_broadband_ar(double n_inc, double n_sub,
                                     double lambda0);

/* ---------------------------------------------------------------------------
 * L3: Periodic Structure Analysis
 * --------------------------------------------------------------------------- */

/**
 * Compute the Bloch wave number for an infinite periodic multilayer.
 *
 * From the transfer matrix of one period M_period:
 *   cos(K·Λ) = (m11 + m22)/2
 * where K is the Bloch wave number and Λ is the period length.
 *
 * |cos(K·Λ)| > 1 → bandgap (evanescent Bloch modes)
 * |cos(K·Λ)| ≤ 1 → passband (propagating Bloch modes)
 *
 * @param n_high    High index
 * @param n_low     Low index
 * @param d_high    High-index layer thickness (m)
 * @param d_low     Low-index layer thickness (m)
 * @param wavelength Free-space wavelength (m)
 * @param K_bloch   [out] Real or imaginary Bloch wave number (1/m)
 * @param in_bandgap [out] 1 if in bandgap, 0 if in passband
 */
void bloch_wave_number(double n_high, double n_low,
                       double d_high, double d_low,
                       double wavelength,
                       double complex *K_bloch, int *in_bandgap);

/**
 * Compute the photonic band structure (bandgap map) for a periodic stack.
 *
 * Scans wavelength and outputs bandgap indicator.
 *
 * @param n_high, n_low    Refractive indices
 * @param d_high, d_low    Layer thicknesses
 * @param wl_start         Start wavelength (m)
 * @param wl_end           End wavelength (m)
 * @param n_points         Number of wavelength points
 * @param bandgap_map      [out] 1 if bandgap at each wavelength
 */
void photonic_bandgap_map(double n_high, double n_low,
                          double d_high, double d_low,
                          double wl_start, double wl_end, int n_points,
                          int *bandgap_map);

/* ---------------------------------------------------------------------------
 * Utility Functions
 * --------------------------------------------------------------------------- */

/** Free a MultilayerStack's layer array */
void multilayer_free(MultilayerStack *stack);

/**
 * Print a human-readable description of the layer stack.
 * Useful for design verification.
 *
 * @param stack     Multilayer stack
 * @param lambda0   Reference wavelength for optical thickness reporting
 */
void multilayer_print(const MultilayerStack *stack, double lambda0);

#endif /* MULTILAYER_H */
