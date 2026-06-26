/**
 * antenna_types.h — Specific Antenna Type Definitions and Parameters
 *
 * Reference: Balanis (2016) Ch.4-15, Kraus "Antennas" (3rd Ed)
 *
 * Knowledge Coverage:
 *   L1 - Specific antenna geometry definitions
 *   L2 - Babinet's principle, complementary antennas
 *   L6 - Canonical antenna geometries (dipole, loop, patch, horn, reflector)
 */

#ifndef ANTENNA_TYPES_H
#define ANTENNA_TYPES_H

#include "antenna_theory.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * L6: Wire Dipole Antenna
 * ============================================================================ */

/**
 * L6: Half-wavelength dipole
 *
 * Total length L ≈ λ/2
 * Radiation resistance ≈ 73 ohms (in free space)
 * Directivity ≈ 2.15 dBi
 * Input impedance ≈ 73 + j42.5 ohms (resonant when slightly shorter than λ/2)
 */
typedef struct {
    double length_m;             /**< Total dipole length (m) */
    double radius_m;             /**< Wire radius (m) */
    double feed_gap_m;           /**< Gap at feed point (m) */
    double resonance_factor;     /**< Length shortening factor for resonance (typ 0.47-0.49) */
} dipole_config_t;

/**
 * L6: Monopole over ground plane
 *
 * Length ≈ λ/4
 * Radiation resistance ≈ 36.5 ohms (half of dipole)
 * Directivity ≈ 5.15 dBi (twice that of dipole, due to image)
 * Impedance = half of equivalent dipole
 */
typedef struct {
    double height_m;             /**< Monopole height (m) */
    double radius_m;             /**< Element radius (m) */
    double ground_plane_radius_m;/**< Ground plane radius (ideally > λ/2) */
} monopole_config_t;

/**
 * L6: Cylindrical dipole — general length
 *
 * Current distribution (sinusoidal approximation):
 *   I(z) = I_0 * sin[k*(L/2 - |z|)]  for 0 <= |z| <= L/2
 *
 * Far-field:
 *   E_theta = j*eta*I_0*e^(-jkr)/(2*pi*r) * [cos(kL/2*cos(theta)) - cos(kL/2)] / sin(theta)
 *
 * Radiation resistance (approximate):
 *   For L << lambda: R_rad ≈ 20*pi^2 * (L/lambda)^2
 *   For L = lambda/2: R_rad ≈ 73 ohms
 *   For L = 3*lambda/2: R_rad ≈ 105 ohms
 */
typedef struct {
    double length_m;
    double radius_m;
    double complex feed_current;  /**< I_0 at feed point */
    double resonance_length_wl;   /**< Resonant electrical length in wavelengths */
} cylindrical_dipole_t;

/* ============================================================================
 * L6: Loop Antenna
 * ============================================================================ */

/**
 * L6: Circular loop antenna
 *
 * Electrically small loop (C < λ/3):
 *   Radiation resistance: R_rad = 20*pi^2 * (C/lambda)^4 * N^2
 *   Directivity: ≈ 1.5 (1.76 dBi)
 *
 * Resonant loop (C ≈ λ):
 *   Radiation resistance: ≈ 100-200 ohms
 *   Directivity: ≈ 3.6 dBi
 */
typedef struct {
    double circumference_m;      /**< Loop circumference (m) */
    double wire_radius_m;        /**< Wire radius (m) */
    int num_turns;              /**< Number of turns N */
    double shape_factor;        /**< 1.0 for circle, others for different shapes */
} loop_config_t;

/* ============================================================================
 * L6: Microstrip Patch Antenna
 * ============================================================================ */

/**
 * L6: Rectangular microstrip patch antenna
 *
 * Design equations (Balanis Ch.14):
 *   Patch width:  W = c0/(2*f_r) * sqrt(2/(eps_r+1))
 *   Effective permittivity: eps_reff = (eps_r+1)/2 + (eps_r-1)/2 * (1+12h/W)^(-1/2)
 *   Fringing extension: Delta_L = 0.412*h * (eps_reff+0.3)*(W/h+0.264) /
 *                                   ((eps_reff-0.258)*(W/h+0.8))
 *   Patch length: L = c0/(2*f_r*sqrt(eps_reff)) - 2*Delta_L
 *
 * Typical values: directivity 5-8 dBi, bandwidth 1-5%, efficiency 70-90%
 */
typedef struct {
    double patch_width_m;        /**< Patch width W (m) */
    double patch_length_m;       /**< Patch length L (m) */
    double substrate_height_m;   /**< Substrate thickness h (m) */
    double substrate_eps_r;      /**< Substrate relative permittivity */
    double substrate_tan_delta;  /**< Substrate loss tangent */
    double ground_plane_side_m;  /**< Ground plane side length (typ > patch + 6h) */
    double feed_inset_m;         /**< Inset feed distance from edge */
} patch_rect_config_t;

/**
 * L6: Circular microstrip patch antenna
 *
 * Radius: a = F / sqrt(1 + 2h/(pi*eps_r*F) * (ln(pi*F/(2h)) + 1.7726))
 * where F = 8.791e9 / (f_r * sqrt(eps_r))
 */
typedef struct {
    double patch_radius_m;
    double substrate_height_m;
    double substrate_eps_r;
    double substrate_tan_delta;
    double ground_plane_side_m;
} patch_circular_config_t;

/* ============================================================================
 * L6: Horn Antenna (Aperture)
 * ============================================================================ */

/**
 * L6: Pyramidal horn antenna
 *
 * Optimum gain pyramidal horn (Balanis Ch.13):
 *   Aperture efficiency: ~50% (0.5)
 *   Gain: G = 4*pi*A*eps_ap / lambda^2 = 4*pi*a*b*0.5 / lambda^2
 *
 * Design constraints:
 *   Aperture phase error in E-plane: t_e = b^2 / (8*lambda*rho_e) <= 0.25
 *   Aperture phase error in H-plane: t_h = a^2 / (8*lambda*rho_h) <= 0.375
 *   where rho_e, rho_h are slant lengths
 */
typedef struct {
    double aperture_a_m;         /**< H-plane aperture width (m) */
    double aperture_b_m;         /**< E-plane aperture height (m) */
    double slant_length_e_m;     /**< Slant length in E-plane (m) */
    double slant_length_h_m;     /**< Slant length in H-plane (m) */
    double flare_angle_e_deg;    /**< E-plane flare angle (degrees) */
    double flare_angle_h_deg;    /**< H-plane flare angle (degrees) */
    double waveguide_a_m;        /**< Feed waveguide width (m) */
    double waveguide_b_m;        /**< Feed waveguide height (m) */
} horn_pyramidal_config_t;

/**
 * L6: Conical horn antenna
 */
typedef struct {
    double aperture_radius_m;
    double slant_length_m;
    double flare_angle_deg;
    double waveguide_radius_m;
} horn_conical_config_t;

/* ============================================================================
 * L6: Reflector Antenna (Parabolic)
 * ============================================================================ */

/**
 * L6: Parabolic reflector antenna
 *
 * Gain: G = (pi*D/lambda)^2 * eps_ap
 * where D = reflector diameter, eps_ap = aperture efficiency (typ 0.5-0.7)
 *
 * f/D ratio determines feed position and illumination:
 *   f/D < 0.3: deep dish, narrow feed pattern needed
 *   f/D = 0.3-0.5: common range
 *   f/D > 0.5: shallow dish, cross-pol issues
 *
 * Half-power beamwidth: HPBW ≈ 70*lambda/D (degrees)
 * First null beamwidth: FNBW ≈ 2*HPBW ≈ 140*lambda/D
 *
 * Reference: Balanis Ch.15
 */
typedef struct {
    double diameter_m;           /**< Reflector diameter D (m) */
    double focal_length_m;       /**< Focal length f (m) */
    double f_over_d;             /**< f/D ratio */
    double surface_rms_error_m;  /**< RMS surface error — affects efficiency via Ruze eqn */
    double illumination_taper_db;/**< Edge taper of feed illumination (dB, negative) */
    double spillover_efficiency; /**< Fraction of feed power intercepted by reflector */
} reflector_parabolic_config_t;

/* ============================================================================
 * L6: Helical Antenna
 * ============================================================================ */

/**
 * L6: Helical antenna (axial mode)
 *
 * Axial mode conditions (Kraus):
 *   3/4 < C/lambda < 4/3,  where C = pi*D is circumference
 *   Pitch angle: 12° <= alpha <= 14°
 *
 * Gain: G ≈ 15 * C^2 * N * S / lambda^3
 * HPBW ≈ 52 / (C/lambda * sqrt(N*S/lambda)) degrees
 * FNBW ≈ 115 / (C/lambda * sqrt(N*S/lambda)) degrees
 * Axial Ratio: AR = (2N+1)/(2N)
 *
 * Input impedance (axial mode): ~140 ohms
 */
typedef struct {
    double helix_diameter_m;     /**< Helix diameter D (m) */
    double turn_spacing_m;       /**< Spacing between turns S (m) */
    int num_turns;              /**< Number of turns N */
    double wire_radius_m;        /**< Wire radius */
    double pitch_angle_deg;      /**< Pitch angle alpha = arctan(S/(pi*D)) */
    double circumference_wl;     /**< Circumference in wavelengths C/lambda */
} helical_axial_config_t;

/* ============================================================================
 * L6: Yagi-Uda Array
 * ============================================================================ */

/**
 * L6: Yagi-Uda antenna
 *
 * Parasitic array: driven element + reflector + director(s)
 *
 * Typical design (Balanis Ch.10):
 *   Reflector: ~0.5*lambda, spaced ~0.15-0.25*lambda behind driven element
 *   Driven: ~0.45-0.49*lambda (dipole)
 *   Directors: ~0.4-0.45*lambda each, spaced ~0.15-0.4*lambda ahead
 *
 * Gain increases with number of directors (approximate):
 *   3 elements: ~7 dBi
 *   5 elements: ~10 dBi
 *   10 elements: ~13 dBi
 */
typedef struct {
    double reflector_length_m;   /**< Reflector element length */
    double driven_length_m;      /**< Driven element length */
    double *director_lengths_m;  /**< Array of director lengths */
    double reflector_spacing_m;  /**< Reflector-driven spacing */
    double *director_spacings_m; /**< Array of director spacings (cumulative from driven) */
    int num_directors;          /**< Number of director elements */
    double element_radius_m;     /**< Element radius (all elements) */
} yagi_uda_config_t;

/* ============================================================================
 * L6: Log-Periodic Dipole Array (LPDA)
 * ============================================================================ */

/**
 * L6: Log-Periodic Dipole Array
 *
 * Scale factor: tau = L_(n+1) / L_n = d_(n+1) / d_n < 1
 * Spacing factor: sigma = d_n / (2*L_n)
 *
 * Design parameters (Carrel, 1961):
 *   tau: 0.8-0.95 (higher = more elements, smoother response)
 *   sigma: 0.05-0.15
 *
 * Bandwidth determined by longest and shortest elements
 * Typical gain: 6-10 dBi over wide bandwidth (2:1 to 10:1)
 */
typedef struct {
    double scale_factor_tau;     /**< Geometric scale factor */
    double spacing_factor_sigma; /**< Relative spacing factor */
    int num_elements;           /**< Number of dipole elements */
    double *element_lengths_m;  /**< Array of element lengths */
    double *element_positions_m;/**< Array of element positions along boom */
    double boom_length_m;       /**< Total boom length */
    double apex_angle_deg;      /**< Apex half-angle */
} log_periodic_config_t;

/* ============================================================================
 * L2: Babinet's Principle — Slot Antennas
 * ============================================================================ */

/**
 * L2: Slot antenna — complementary to dipole
 *
 * Babinet's Principle (Booker's extension for EM):
 *   Z_slot * Z_dipole = eta_0^2 / 4
 *
 * For a half-wave slot in an infinite ground plane:
 *   Z_slot ≈ (377)^2 / (4 * 73) ≈ 485 ohms
 *
 * Slot radiation pattern = dipole pattern with E and H interchanged
 */
typedef struct {
    double slot_length_m;        /**< Slot length (typically λ/2) */
    double slot_width_m;         /**< Slot width */
    double ground_plane_size_m;  /**< Ground plane extent */
    double complex slot_impedance;/**< Slot input impedance */
} slot_config_t;

/**
 * L2: Complementary antenna pair — dipole + slot
 *
 * For complementary structures in infinite, planar, perfectly conducting screen:
 *   Z_dipole * Z_slot = eta_0^2 / 4
 *   Pattern_slot_H-plane = Pattern_dipole_E-plane
 *   Pattern_slot_E-plane = Pattern_dipole_H-plane
 */
typedef struct {
    cylindrical_dipole_t dipole;
    slot_config_t slot;
    double complex impedance_product; /**< Should equal eta_0^2/4 ideally */
} complementary_pair_t;

/* ============================================================================
 * L6: Notch / Ultra-Wideband (UWB) Antennas
 * ============================================================================ */

/**
 * L6: Vivaldi (tapered slot) antenna
 *
 * Traveling wave antenna with exponential taper:
 *   y(x) = ±(W/2) * e^(alpha*x)
 *
 * Wideband characteristics: 3:1 to 10:1 bandwidth
 * Directivity: 5-15 dBi depending on length
 */
typedef struct {
    double taper_rate;           /**< Exponential taper rate alpha */
    double aperture_width_m;     /**< Maximum aperture width W */
    double antenna_length_m;     /**< Total antenna length */
    double slotline_width_m;     /**< Initial slotline width */
    double substrate_eps_r;      /**< Substrate permittivity */
    double substrate_height_m;   /**< Substrate thickness */
} vivaldi_config_t;

/* ============================================================================
 * L7: Application-specific antenna configurations
 * ============================================================================ */

/** L7: GPS L1 patch antenna (1575.42 MHz) */
typedef struct {
    patch_rect_config_t patch;
    double lna_gain_db;          /**< LNA gain after antenna */
    double lna_noise_figure_db;  /**< LNA noise figure */
    int is_dual_frequency;       /**< Supports L1+L2 (1575.42 + 1227.60 MHz) */
} gps_antenna_config_t;

/** L7: 5G NR FR1 antenna element (3.5 GHz band n78) */
typedef struct {
    double frequency_ghz;
    double bandwidth_mhz;
    patch_rect_config_t element;
    int num_ports;              /**< Dual-pol typically 2 */
    double isolation_db;        /**< Port-to-port isolation */
} fiveg_antenna_element_t;

/* ============================================================================
 * L6: Canonical Antenna Analysis API
 * ============================================================================ */

int dipole_halfwave_analyze(double frequency_hz, double wire_radius_m,
                             dipole_config_t *config,
                             radiation_pattern_t *pattern_estimate);

void dipole_farfield_pattern(const double *theta_rad, size_t n,
                              double length_m, double k, double r,
                              double i0, double *pattern_out);

double dipole_radiation_resistance(double length_m, double frequency_hz);

int loop_antenna_analyze(const loop_config_t *config, double frequency_hz,
                          radiation_pattern_t *result);

void loop_farfield_pattern(const double *theta_rad, size_t n,
                            double circumference_m, double k, double r,
                            double i0, int num_turns, double *pattern_out);

int patch_rectangular_design(double freq_hz, double eps_r,
                              double height_m, double tan_delta,
                              patch_rect_config_t *config);

double patch_gain_estimate(const patch_rect_config_t *config, double freq_hz);

int horn_pyramidal_analyze(const horn_pyramidal_config_t *config,
                            double freq_hz, radiation_pattern_t *result);

int reflector_parabolic_analyze(const reflector_parabolic_config_t *config,
                                 double freq_hz, radiation_pattern_t *result);

int helical_axial_analyze(const helical_axial_config_t *config,
                           double freq_hz, radiation_pattern_t *result);

int yagi_uda_analyze(const yagi_uda_config_t *config,
                      double freq_hz, radiation_pattern_t *result);

#ifdef __cplusplus
}
#endif

#endif /* ANTENNA_TYPES_H */
