/**
 * @file smith_chart.h
 * @brief Smith Chart computations: impedance/admittance mapping, circles
 *
 * The Smith Chart is a graphical calculator for solving transmission line
 * and impedance matching problems.  It is the polar plot of the complex
 * reflection coefficient Γ, overlaid with constant-resistance and
 * constant-reactance circles derived from the bilinear transformation:
 *
 *   Γ = (z - 1) / (z + 1)   where z = Z/Z₀ is normalized impedance.
 *
 * Invented by Phillip H. Smith (1905–1987) at Bell Labs in 1939.
 *
 * References:
 *   - P. H. Smith, "Transmission Line Calculator," Electronics, 1939.
 *   - P. H. Smith, "Electronic Applications of the Smith Chart," 1969.
 *
 * L2: Core concepts — Smith chart as conformal mapping tool
 * L3: Mathematical structures — Möbius transformation geometry
 */

#ifndef SMITH_CHART_H
#define SMITH_CHART_H

#include "microwave_common.h"

/* ============================================================================
 * Fundamental Mappings (L2: Core Concepts — impedance ↔ reflection)
 * ============================================================================ */

/**
 * @brief Normalized impedance to reflection coefficient.
 *
 * Γ = (z_n - 1) / (z_n + 1)
 *
 * This is the defining Möbius transformation of the Smith chart.
 * Maps: z-plane right half → Γ-plane unit circle
 *   z = 0    → Γ = -1  (short circuit)
 *   z = 1    → Γ = 0   (matched load)
 *   z = ∞    → Γ = 1   (open circuit)
 *   z = jx   → Γ on unit circle reactance arc
 *
 * L2: The bilinear map that creates the Smith chart
 */
complex_double smith_z_to_gamma(complex_double z_normalized);

/**
 * @brief Normalized admittance to reflection coefficient.
 *
 * Γ = (1 - y_n) / (1 + y_n)   where y_n = Y/Y₀ = 1/z_n
 *
 * Equivalent to rotating the Smith chart 180°: admittance chart
 * is the impedance chart rotated by λ/4.
 */
complex_double smith_y_to_gamma(complex_double y_normalized);

/**
 * @brief Reflection coefficient to normalized impedance.
 *
 * z_n = (1 + Γ) / (1 - Γ)
 *
 * Inverse of the Smith chart mapping.
 */
complex_double smith_gamma_to_z(complex_double gamma);

/**
 * @brief Reflection coefficient to normalized admittance.
 *
 * y_n = (1 - Γ) / (1 + Γ)
 */
complex_double smith_gamma_to_y(complex_double gamma);

/* ============================================================================
 * Smith Chart Geometry — Constant Circles (L2: Core Concepts)
 * ============================================================================ */

/**
 * @brief Parameters of a constant-resistance circle on the Smith chart.
 *
 * For normalized resistance r:
 *   Center: (r/(r+1), 0)
 *   Radius: 1/(r+1)
 *
 * L2: The r-circle family — each passes through Γ = 1 (open circuit)
 *
 * @param r Normalized resistance (≥ 0)
 * @param center_real [out] Real part of circle center
 * @param radius [out] Circle radius (≤ 1)
 */
void smith_constant_r_circle(double r, double *center_real, double *radius);

/**
 * @brief Parameters of a constant-reactance circle on the Smith chart.
 *
 * For normalized reactance x:
 *   Center: (1, 1/x)
 *   Radius: 1/|x|
 *
 * L2: The x-circle family — each passes through Γ = 1 (open circuit)
 *
 * Note: x=0 gives the real axis (center at infinity, infinite radius degenerates
 * to a line). This implementation clips at large |x|.
 *
 * @param x Normalized reactance (can be positive or negative)
 * @param center_real [out] Real part of circle center
 * @param center_imag [out] Imaginary part of circle center
 * @param radius [out] Circle radius
 */
void smith_constant_x_circle(double x, double *center_real,
                              double *center_imag, double *radius);

/**
 * @brief Parameters of a constant-VSWR circle on the Smith chart.
 *
 * VSWR circles are concentric about the origin (Γ = 0), radius = (VSWR-1)/(VSWR+1).
 *
 * L2: VSWR circle — all impedances with the same mismatch magnitude
 *
 * @param vswr Voltage standing wave ratio (≥ 1)
 * @param radius [out] Radius of the VSWR circle
 */
void smith_constant_vswr_circle(double vswr, double *radius);

/**
 * @brief Parameters of a constant-|Γ| circle.
 *
 * Simply: center at origin, radius = |Γ|.
 *
 * @param mag_gamma Magnitude of reflection coefficient (0 to 1)
 * @param radius [out] Radius (same as input)
 */
void smith_constant_gamma_circle(double mag_gamma, double *radius);

/* ============================================================================
 * Transmission Line Transformations (L2: Core Concepts)
 * ============================================================================ */

/**
 * @brief Rotate reflection coefficient toward the generator.
 *
 * Moving toward the generator corresponds to clockwise rotation on
 * the Smith chart by 2βd = 4πd/λ radians.
 *
 * Γ(d) = Γ(0) · e^(-j2βd)
 *
 * L2: Line length transformation — fundamental for stub matching
 *
 * @param gamma_load Reflection coefficient at load
 * @param electrical_length_deg Electrical length in degrees (positive = toward generator)
 * @return Rotated reflection coefficient
 */
complex_double smith_rotate_toward_generator(complex_double gamma_load,
                                              double electrical_length_deg);

/**
 * @brief Rotate reflection coefficient toward the load.
 *
 * Counter-clockwise rotation (negative of toward-generator).
 */
complex_double smith_rotate_toward_load(complex_double gamma_load,
                                         double electrical_length_deg);

/**
 * @brief Compute impedance at distance d from load along a transmission line.
 *
 * Z(d) = Z₀ · (Z_L + j·Z₀·tan(βd)) / (Z₀ + j·Z_L·tan(βd))
 *
 * This is the lossless transmission line impedance transformation equation.
 *
 * L4: Transmission line impedance transformation (derived from Telegrapher's equations)
 *
 * @param ZL Load impedance (complex, Ω)
 * @param Z0 Characteristic impedance (Ω)
 * @param beta_d Electrical length βd (radians)
 * @return Impedance at distance d
 */
complex_double tl_impedance_at_distance(complex_double ZL, double Z0,
                                         double beta_d);

/**
 * @brief Calculate the wavelength scales on a Smith chart.
 *
 * A full revolution around the Smith chart corresponds to λ/2
 * (βd goes from 0 to 2π as d goes from 0 to λ/2).
 *
 * @param d Physical distance (m)
 * @param wavelength Wavelength (m)
 * @return Wavelengths toward generator
 */
double smith_wavelengths_toward_generator(double d, double wavelength);

/**
 * @brief Find the impedance (or admittance) at the first voltage
 * minimum or maximum from the load.
 *
 * First V_min occurs where the impedance is purely real and minimal:
 *   d_min to VSWR = 1 load is λ/4
 *
 * @param vswr The VSWR on the line
 * @param Z0 Characteristic impedance
 * @param is_voltage_max 1 for V_max location, 0 for V_min
 * @return Impedance (purely real) at V_max or V_min
 */
double smith_impedance_at_v_extremum(double vswr, double Z0, int is_voltage_max);

/* ============================================================================
 * Smith Chart Utilities (L5: Methods)
 * ============================================================================ */

/**
 * @brief Determine the frequency sensitivity of an impedance match.
 *
 * Computes the Q of a series impedance R + jX at the match point:
 *   Q = |X| / R
 *
 * Higher Q → narrower bandwidth match.
 *
 * L2: Quality factor of an impedance — bandwidth indicator
 */
double smith_impedance_quality_factor(complex_double z_normalized);

/**
 * @brief Convert a load stability circle center/radius to Smith chart
 * coordinates for visualization.
 *
 * Maps the circle center and radius from the Γ_L plane to normalized
 * coordinates on the Smith chart.
 *
 * L5: Stability circle visualization on Smith chart
 */
void smith_stability_circle_view(double center_real, double center_imag,
                                  double radius,
                                  double *chart_center_x,
                                  double *chart_center_y,
                                  double *chart_radius);

/* Additional utility functions implemented in smith_chart.c */
void smith_vswr_extrema_from_gamma(complex_double gamma, double Z0,
                                    double *z_max, double *z_min);
double smith_gamma_angle_deg(complex_double gamma);
double smith_distance_to_vmin(complex_double gamma_load, double wavelength);
int smith_series_matchable(complex_double Z1, complex_double Z2, double tolerance);
int smith_shunt_matchable(complex_double Z1, complex_double Z2, double Z0, double tolerance);

#endif /* SMITH_CHART_H */
