/**
 * antenna_math.h — Mathematical Structures for Antenna Analysis
 *
 * Reference: Balanis (2016) App.A-D, Harrington "Time-Harmonic EM Fields" (1961)
 *
 * Knowledge Coverage:
 *   L3 - Fourier transform for aperture analysis, spherical harmonics
 *   L5 - Numerical integration methods for antenna parameters
 */

#ifndef ANTENNA_MATH_H
#define ANTENNA_MATH_H

#include "antenna_theory.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * L3: Fourier Transform for Aperture Analysis
 * ============================================================================ */

/**
 * L3: 1D aperture field to far-field pattern (Fourier transform relationship)
 *
 * Far-field pattern is the Fourier transform of the aperture distribution:
 *   E(theta) = ∫_{-a/2}^{a/2} E_ap(x') * e^(j*k*sin(theta)*x') dx'
 *
 * For uniform aperture: E(theta) = E_0 * a * sinc(k*a*sin(theta)/2)
 * For cosine-tapered: narrower beam, lower sidelobes
 *
 * @param aperture_field  Sampled aperture field distribution
 * @param x_positions     x-coordinates (m)
 * @param n_aperture      Number of aperture samples
 * @param k               Wave number
 * @param theta_rad       Array of observation angles (radians)
 * @param n_theta         Number of observation angles
 * @param pattern_out     Output: far-field pattern magnitude
 */
void aperture_ft_1d(const double complex *aperture_field,
                     const double *x_positions, size_t n_aperture,
                     double k,
                     const double *theta_rad, size_t n_theta,
                     double *pattern_out);

/**
 * L3: 2D aperture field to far-field pattern
 *
 * E(theta, phi) ∝ ∫∫ E_ap(x', y') * e^(j*k*(x'*u + y'*v)) dx' dy'
 * where u = sin(theta)*cos(phi), v = sin(theta)*sin(phi)
 *
 * @param aperture_field  2D array of sampled aperture field [nx][ny]
 * @param x_positions     x-coordinates (m), size nx
 * @param y_positions     y-coordinates (m), size ny
 * @param nx              x sample count
 * @param ny              y sample count
 * @param k               Wave number
 * @param theta_rad       Observation theta angles, size n_angles
 * @param phi_rad         Observation phi angles, size n_angles
 * @param n_angles        Number of observation angles
 * @param pattern_out     Output: far-field pattern magnitude
 */
void aperture_ft_2d(const double complex *aperture_field,
                     const double *x_positions, size_t nx,
                     const double *y_positions, size_t ny,
                     double k,
                     const double *theta_rad, const double *phi_rad,
                     size_t n_angles,
                     double *pattern_out);

/**
 * L5: Common aperture distributions and their pattern characteristics
 *
 * Uniform:       E(x) = 1,          HPBW≈0.886*lambda/a, SLL≈-13.3 dB
 * Cosine:        E(x) = cos(pi*x/a), HPBW≈1.2*lambda/a,  SLL≈-23 dB
 * Cosine^2:      E(x) = cos^2(pi*x/a), HPBW≈1.45*lambda/a, SLL≈-32 dB
 * Triangular:    E(x) = 1-2|x|/a,  HPBW≈1.28*lambda/a, SLL≈-26.5 dB
 * Taylor:        Designed for specific SLL and n_bar
 */
typedef enum {
    AP_UNIFORM,
    AP_COSINE,
    AP_COSINE_SQUARED,
    AP_TRIANGULAR,
    AP_CHEBYSHEV,
    AP_TAYLOR,
    AP_GAUSSIAN,
    AP_CUSTOM
} aperture_taper_t;

/**
 * L5: Generate aperture distribution for given taper type
 *
 * @param taper       Taper type
 * @param x_norm      Normalized x positions ∈ [-0.5, 0.5]
 * @param n           Number of samples
 * @param sll_db      Sidelobe level in dB (for Chebyshev/Taylor only)
 * @param amplitude   Output amplitude distribution
 */
void aperture_taper_generate(aperture_taper_t taper,
                              const double *x_norm, size_t n,
                              double sll_db,
                              double *amplitude);

/* ============================================================================
 * L5: Numerical Integration Methods for Antenna Analysis
 * ============================================================================ */

/**
 * L5: Simpson's 1/3 rule integration over a 1D array
 *
 * ∫_a^b f(x) dx ≈ (h/3) * [f_0 + 4*f_1 + 2*f_2 + 4*f_3 + ... + f_n]
 * where h = (b-a)/n, n must be even.
 *
 * Error: O(h^4) for smooth functions
 *
 * @param y   Function values sampled at uniform intervals
 * @param h   Step size
 * @param n   Number of intervals (must be even)
 * @return Integral value
 */
double math_simpson_integrate(const double *y, double h, size_t n);

/**
 * L5: 2D Simpson integration over rectangular grid
 *
 * @param f         Function values [nx][ny], row-major
 * @param dx        x step size
 * @param dy        y step size
 * @param nx        Number of x intervals (must be even)
 * @param ny        Number of y intervals (must be even)
 * @return Double integral value
 */
double math_simpson_2d(const double *f, double dx, double dy,
                        size_t nx, size_t ny);

/**
 * L5: Numerical integration of radiation integrals using Gaussian quadrature
 *
 * ∫_a^b f(x) dx ≈ sum_{i=1}^{N} w_i * f(x_i)
 *
 * Gauss-Legendre quadrature of order N:
 *   x_i = roots of Legendre polynomial P_N(x)
 *   w_i = 2 / ((1-x_i^2) * [P_N'(x_i)]^2)
 *
 * @param f       Function values at quadrature nodes
 * @param weights Gauss-Legendre weights
 * @param n       Number of quadrature points
 * @return Integral
 */
double math_gauss_legendre(const double *f, const double *weights, size_t n);

/**
 * L5: Get Gauss-Legendre quadrature nodes and weights for interval [-1, 1]
 *
 * Pre-computed for N = 2, 4, 8, 16, 32.
 *
 * @param n         Number of points (supported: 2,4,8,16,32)
 * @param nodes     Output: quadrature nodes (size n)
 * @param weights   Output: quadrature weights (size n)
 * @return 0 on success, -1 if n not supported
 */
int math_gauss_legendre_nodes(size_t n, double *nodes, double *weights);

/**
 * L5: Trapezoidal integration over 1D (for quick estimates)
 *
 * ∫_a^b f(x) dx ≈ h * (f_0/2 + f_1 + f_2 + ... + f_{n-1} + f_n/2)
 *
 * @param y  Function values at n+1 points
 * @param x  x-coordinates (n+1 points, uniformly spaced)
 * @param n  Number of interval points
 * @return Integral
 */
double math_trapezoidal(const double *y, const double *x, size_t n);

/* ============================================================================
 * L3: Coordinate Transformations for Antenna Analysis
 * ============================================================================ */

/**
 * L3: Spherical to Cartesian conversion
 *
 * x = r * sin(theta) * cos(phi)
 * y = r * sin(theta) * sin(phi)
 * z = r * cos(theta)
 */
void math_spherical_to_cartesian(double r, double theta, double phi,
                                  double *x, double *y, double *z);

/**
 * L3: Cartesian to Spherical conversion
 *
 * r     = sqrt(x^2 + y^2 + z^2)
 * theta = arccos(z / r)
 * phi   = arctan2(y, x)
 */
void math_cartesian_to_spherical(double x, double y, double z,
                                  double *r, double *theta, double *phi);

/**
 * L3: Rotate a radiation pattern frame by Euler angles (alpha, beta, gamma)
 *
 * Used for calculating patterns of antennas in arbitrary orientations.
 * Rotation sequence: Z(alpha) -> Y'(beta) -> Z''(gamma)
 *
 * @param pattern_theta  Input pattern sampled at (theta_i)
 * @param pattern_phi    Input pattern sampled at (phi_i)
 * @param n_theta        Number of theta samples
 * @param n_phi          Number of phi samples
 * @param alpha_rad      First Euler angle (rotation about z)
 * @param beta_rad       Second Euler angle (rotation about new y)
 * @param gamma_rad      Third Euler angle (rotation about new z)
 * @param rotated_theta  Output: rotated pattern
 */
void math_pattern_rotate(const double *pattern_theta, const double *pattern_phi,
                          size_t n_theta, size_t n_phi,
                          double alpha_rad, double beta_rad, double gamma_rad,
                          double *rotated_theta, double *rotated_phi);

/**
 * L3: Vector rotation by Euler angles
 *
 * @param v         Input vector
 * @param alpha_rad Euler angle 1
 * @param beta_rad  Euler angle 2
 * @param gamma_rad Euler angle 3
 * @return Rotated vector
 */
vec3_t math_vec3_rotate(const vec3_t *v, double alpha_rad, double beta_rad,
                         double gamma_rad);

/* ============================================================================
 * L3: Special Functions for Antenna Theory
 * ============================================================================ */

/**
 * L3: Compute Bessel function J_0(x) using series expansion
 *
 * J_0(x) = sum_{k=0}^{oo} (-1)^k * (x/2)^{2k} / (k!)^2
 *
 * Used in circular aperture analysis and loop antenna radiation patterns.
 *
 * @param x  Argument
 * @return J_0(x)
 */
double math_bessel_j0(double x);

/**
 * L3: Compute Bessel function J_1(x) using series expansion
 *
 * J_1(x) = (x/2) * sum_{k=0}^{oo} (-1)^k * (x/2)^{2k} / (k! * (k+1)!)
 *
 * Used in circular aperture far-field pattern:
 *   E(theta) ∝ 2*J_1(k*a*sin(theta)) / (k*a*sin(theta))
 *
 * @param x  Argument
 * @return J_1(x)
 */
double math_bessel_j1(double x);

/**
 * L3: sinc function: sinc(x) = sin(x)/x, with sinc(0) = 1
 *
 * Appears in uniform aperture/array patterns:
 *   E(theta) ∝ sinc(k*a*sin(theta)/2)
 */
double math_sinc(double x);

/**
 * L3: Complex exponential with magnitude and phase
 *
 * Converts magnitude/phase to complex number: z = mag * e^(j*phase_rad)
 */
double complex math_phasor(double magnitude, double phase_rad);

/**
 * L5: dB to linear conversion
 */
double math_db_to_linear(double db);

/**
 * L5: Linear to dB conversion
 */
double math_linear_to_db(double linear);

/**
 * L3: Cross product of two 3D vectors
 */
vec3_t math_vec3_cross(const vec3_t *a, const vec3_t *b);

/**
 * L3: Dot product of two 3D vectors
 */
double math_vec3_dot(const vec3_t *a, const vec3_t *b);

/**
 * L3: Magnitude of a 3D vector
 */
double math_vec3_mag(const vec3_t *v);

/**
 * L3: Unit vector in direction of v
 */
vec3_t math_vec3_unit(const vec3_t *v);

/**
 * L3: Add two 3D vectors
 */
vec3_t math_vec3_add(const vec3_t *a, const vec3_t *b);

/**
 * L3: Subtract two 3D vectors: a - b
 */
vec3_t math_vec3_sub(const vec3_t *a, const vec3_t *b);

/**
 * L3: Scale a 3D vector
 */
vec3_t math_vec3_scale(const vec3_t *v, double s);

/**
 * L3: Distance between two 3D points
 */
double math_vec3_distance(const vec3_t *a, const vec3_t *b);

/**
 * L3: Unit vector pointing from a to b
 */
vec3_t math_vec3_direction(const vec3_t *from, const vec3_t *to);

#ifdef __cplusplus
}
#endif

#endif /* ANTENNA_MATH_H */
