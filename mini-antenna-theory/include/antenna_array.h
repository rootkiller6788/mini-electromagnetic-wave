/**
 * antenna_array.h — Antenna Array Theory and Beamforming
 *
 * Reference: Balanis (2016) Ch.6, Mailloux "Phased Array Antenna Handbook" (2nd Ed)
 *
 * Knowledge Coverage:
 *   L1 - Array factor, element spacing, grating lobes
 *   L2 - Pattern multiplication principle
 *   L4 - Array theory fundamentals
 *   L5 - Array synthesis algorithms (uniform, binomial, Dolph-Chebyshev, Taylor)
 *   L6 - Linear and planar array configurations
 *   L8 - Phased array beam steering
 */

#ifndef ANTENNA_ARRAY_H
#define ANTENNA_ARRAY_H

#include "antenna_theory.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * L1: Array Element and Array Factor
 * ============================================================================ */

/**
 * L1: Individual array element descriptor
 */
typedef struct {
    vec3_t position;              /**< Element position in 3D (meters) */
    double complex excitation;    /**< Complex excitation (amplitude and phase) */
    double element_gain_dbi;      /**< Element gain in isolation */
    radiation_pattern_t *element_pattern; /**< Element radiation pattern (NULL = isotropic) */
} array_element_t;

/**
 * L1: Array factor descriptor
 *
 * Array Factor: AF(theta, phi) = sum_{n=1}^{N} w_n * e^(j*k*r_n · a_r)
 * where w_n = complex excitation, r_n = position vector, a_r = unit vector in observation direction
 *
 * Total Pattern: E_total = AF * E_element (Pattern Multiplication)
 */
typedef struct {
    size_t num_elements;          /**< Number of elements N */
    array_element_t *elements;    /**< Array of element descriptors */
    double frequency_hz;         /**< Operating frequency */
    double wavenumber_k;         /**< Wave number 2*pi/lambda */
    double element_spacing_m;    /**< Nominal element spacing (for uniform linear arrays) */
} array_factor_t;

/* ============================================================================
 * L6: Linear Array Geometry
 * ============================================================================ */

typedef enum {
    ARRAY_BROADSIDE,    /**< Main beam perpendicular to array axis (theta=90°) */
    ARRAY_END_FIRE,     /**< Main beam along array axis (theta=0° or 180°) */
    ARRAY_PHASED_SCAN,  /**< Main beam electronically scanned to angle theta_0 */
    ARRAY_HANSEN_WOODYARD /**< Increased directivity end-fire condition */
} array_beam_type_t;

typedef struct {
    size_t num_elements;
    double spacing_m;              /**< Element spacing d (m) */
    double spacing_wl;            /**< Element spacing in wavelengths d/lambda */
    array_beam_type_t beam_type;
    double scan_angle_rad;        /**< Desired beam pointing angle from array axis */
    double *amplitudes;           /**< Amplitude weights (size N) */
    double *phases_rad;           /**< Phase weights (size N) */
    array_factor_t af;            /**< Computed array factor */
} linear_array_t;

/* ============================================================================
 * L6: Planar Array Geometry
 * ============================================================================ */

typedef struct {
    size_t nx;                     /**< Number of elements in x-direction */
    size_t ny;                     /**< Number of elements in y-direction */
    double dx_m;                   /**< Element spacing in x (m) */
    double dy_m;                   /**< Element spacing in y (m) */
    double **amplitude_matrix;     /**< Amplitude weights [nx][ny] */
    double **phase_matrix_rad;     /**< Phase weights [nx][ny] */
    double scan_theta_rad;         /**< Beam scan theta angle */
    double scan_phi_rad;           /**< Beam scan phi angle */
    double frequency_hz;
} planar_array_t;

/* ============================================================================
 * L5: Array Synthesis Methods
 * ============================================================================ */

/**
 * L5: Uniform amplitude distribution
 *
 * All elements have equal amplitude.
 * SLL ≈ -13.3 dB (first sidelobe)
 * HPBW ≈ 0.886 * lambda/(N*d) (radians, broadside)
 * Directivity ≈ 2*N*d/lambda (for d=lambda/2, broadside)
 */
typedef struct {
    size_t num_elements;
    double *weights;              /**< Array of uniform weights = 1/N */
} uniform_weights_t;

/**
 * L5: Binomial array distribution
 *
 * Weights follow binomial coefficients: w_n = C(N-1, n)
 * Produces NO sidelobes (theoretical)
 * But: wider beamwidth and lower directivity than uniform
 *
 * HPBW approx: 1.06 * lambda/(N*d) (vs 0.886 for uniform)
 */
typedef struct {
    size_t num_elements;
    double *weights;
} binomial_weights_t;

/**
 * L5: Dolph-Chebyshev array distribution
 *
 * Produces constant sidelobe level (all sidelobes equal amplitude)
 * Optimum: minimum beamwidth for given SLL, or minimum SLL for given beamwidth
 *
 * Computation via Chebyshev polynomials:
 *   T_m(x) = cosh(m * arccosh(x))  for |x| > 1
 *   T_m(x) = cos(m * arccos(x))    for |x| <= 1
 *
 * Mapping: x = x_0 * cos(u/2), where u = k*d*sin(theta)
 *          x_0 = cosh(arccosh(R)/m), R = 10^(-SLL_dB/20)
 */
typedef struct {
    size_t num_elements;
    double sidelobe_level_db;     /**< Desired SLL in dB (typically -20 to -60) */
    double *weights;              /**< Computed Chebyshev weights */
    double beam_broadening_factor; /**< Beamwidth increase relative to uniform */
} chebyshev_weights_t;

/**
 * L5: Taylor line source distribution (one-parameter)
 *
 * Produces decaying sidelobes beyond a specified number of equal-level inner sidelobes
 * More practical than Chebyshev (realizable, lower Q)
 *
 * Parameter n_bar: number of equal-level sidelobes on each side of main beam
 * SLL_dB: sidelobe level of the n_bar inner sidelobes
 *
 * Reference: Taylor, T.T. "Design of Line-Source Antennas" (1955)
 */
typedef struct {
    size_t num_elements;
    double sidelobe_level_db;
    int n_bar;                    /**< Number of equal-level inner sidelobes */
    double *weights;
} taylor_weights_t;

/* ============================================================================
 * L5: Array Synthesis Algorithm API
 * ============================================================================ */

/**
 * L5: Compute array factor for a linear array
 *
 * AF(theta) = sum_{n=0}^{N-1} a_n * e^(j*(n*k*d*cos(theta) + beta_n))
 *
 * @param array     Linear array configuration
 * @param theta_rad Array of theta angles (radians)
 * @param n_angles  Number of angles
 * @param af_db_out Output array factor magnitude in dB
 * @param af_linear Output array factor magnitude in linear scale
 */
void linear_array_af_compute(const linear_array_t *array,
                              const double *theta_rad, size_t n_angles,
                              double *af_db_out, double *af_linear);

/**
 * L5: Compute array factor for a planar array
 *
 * AF(theta, phi) = sum_{m=0}^{Nx-1} sum_{n=0}^{Ny-1}
 *                  a_mn * e^(j*k*(m*dx*sin_theta*cos_phi + n*dy*sin_theta*sin_phi))
 *
 * @param array     Planar array configuration
 * @param theta_rad Theta angles
 * @param phi_rad   Phi angles
 * @param n_theta   Number of theta points
 * @param n_phi     Number of phi points
 * @param af_db_out Output AF in dB, size n_theta*n_phi
 */
void planar_array_af_compute(const planar_array_t *array,
                              const double *theta_rad, const double *phi_rad,
                              size_t n_theta, size_t n_phi,
                              double *af_db_out);

/**
 * L5: Design uniform amplitude weights
 *
 * @param n     Number of elements
 * @param weights Output array of size n
 */
void array_weights_uniform(size_t n, double *weights);

/**
 * L5: Design binomial amplitude weights
 *
 * w_k = C(n-1, k) / 2^(n-1) (normalized)
 *
 * @param n       Number of elements
 * @param weights Output array of size n
 */
void array_weights_binomial(size_t n, double *weights);

/**
 * L5: Design Dolph-Chebyshev amplitude weights
 *
 * Algorithm (Stegen's method):
 * 1. Compute R = 10^(-SLL_dB/20)
 * 2. Compute x_0 = cosh(arccosh(R) / (N-1))
 * 3. Find roots of Chebyshev polynomial
 * 4. Compute polynomial coefficients = array weights
 *
 * Complexity: O(N^2)
 *
 * @param n        Number of elements
 * @param sll_db   Desired sidelobe level (dB, negative, e.g., -30)
 * @param weights  Output amplitude weights (size n, normalized)
 * @return 0 on success, -1 on error (e.g., n < 2)
 */
int array_weights_chebyshev(size_t n, double sll_db, double *weights);

/**
 * L5: Design Taylor one-parameter amplitude weights
 *
 * @param n        Number of elements
 * @param sll_db   Desired inner sidelobe level (dB)
 * @param n_bar    Number of equal-level inner sidelobes (>= 2)
 * @param weights  Output amplitude weights
 * @return 0 on success, -1 on error
 */
int array_weights_taylor(size_t n, double sll_db, int n_bar, double *weights);

/**
 * L5: Compute excitation phases for beam steering
 *
 * For a uniformly spaced linear array to steer to angle theta_0 (from array axis):
 *   beta_n = -n * k * d * cos(theta_0)
 *
 * @param n             Number of elements
 * @param spacing_m     Element spacing (m)
 * @param wavenumber_k  Wave number
 * @param theta_0_rad   Desired beam pointing angle from array axis
 * @param phases_rad    Output phase array
 */
void array_steering_phases(size_t n, double spacing_m, double wavenumber_k,
                            double theta_0_rad, double *phases_rad);

/**
 * L2: Pattern multiplication — combine element pattern with array factor
 *
 * E_total(theta, phi) = AF(theta, phi) * E_element(theta, phi)
 *
 * @param af_linear         Array factor (linear magnitude)
 * @param element_pattern   Element pattern (linear magnitude)
 * @param n                 Number of angular points
 * @param total_pattern     Output total pattern (linear magnitude)
 */
void array_pattern_multiplication(const double *af_linear,
                                   const double *element_pattern,
                                   size_t n,
                                   double *total_pattern);

/**
 * L5: Compute grating lobe positions
 *
 * Grating lobes occur when: k*d*(cos(theta_gl) - cos(theta_0)) = ±2*pi*m
 * First grating lobe: cos(theta_gl) = cos(theta_0) ± lambda/d
 *
 * For broadside (theta_0 = 90°): theta_gl = arccos(± lambda/d)
 * Grating lobe free condition: d < lambda for all scan angles
 *                              d < lambda/2 for ±90° scan
 *
 * @param spacing_wl    Element spacing in wavelengths
 * @param scan_angle_rad Scan angle from array axis
 * @param grating_angles Output: up to 4 grating lobe angles (radians)
 * @return Number of grating lobes found
 */
int array_grating_lobes(double spacing_wl, double scan_angle_rad,
                         double *grating_angles);

/**
 * L5: Compute array directivity using element-by-element mutual coupling approach
 *
 * D = |sum w_n|^2 / (sum_m sum_n w_m* w_n * sinc(k*r_mn))
 *
 * Where sinc(x) = sin(x)/x, r_mn = distance between elements m and n
 *
 * @param positions    Array of element positions (size N)
 * @param excitations  Array of complex excitations (size N)
 * @param n            Number of elements
 * @param wavenumber_k Wave number
 * @return Array directivity (linear)
 */
double array_directivity_compute(const vec3_t *positions,
                                  const double complex *excitations,
                                  size_t n, double wavenumber_k);

/**
 * L5: Compute half-power beamwidth for a uniform linear array
 *
 * Broadside: HPBW ≈ 0.886 * lambda / (N*d)  (radians) for large N
 * End-fire:  HPBW ≈ 2 * sqrt(0.886 * lambda / (N*d))
 *
 * @param n          Number of elements
 * @param spacing_wl Element spacing in wavelengths
 * @param beam_type  Array beam type
 * @param scan_angle_rad Scan angle from broadside
 * @return HPBW in radians
 */
double array_hpbw_compute(size_t n, double spacing_wl,
                           array_beam_type_t beam_type, double scan_angle_rad);

/**
 * L8: Compute beam squint with frequency (phased array)
 *
 * For a phased array with fixed phase shifters:
 *   sin(theta(f)) = (f_0/f) * sin(theta_0)
 *
 * Beam squint at offset frequency delta_f:
 *   delta_theta ≈ - (delta_f/f_0) * tan(theta_0)
 *
 * @param f0_hz          Design frequency (Hz)
 * @param delta_f_hz     Frequency offset (Hz)
 * @param theta_0_rad    Design scan angle
 * @return Beam pointing error due to squint (radians)
 */
double array_beam_squint(double f0_hz, double delta_f_hz, double theta_0_rad);

#ifdef __cplusplus
}
#endif

#endif /* ANTENNA_ARRAY_H */
