/**
 * antenna_arrays.c — Antenna Array Synthesis and Beamforming
 *
 * Implements: array factor computation, uniform/binomial/Chebyshev/Taylor
 * weight synthesis, beam steering, grating lobe analysis, pattern multiplication.
 *
 * Knowledge: L1, L2, L5, L6, L8
 *
 * Reference: Balanis (2016) Ch.6, Mailloux "Phased Array Antenna Handbook"
 */

#include "antenna_array.h"
#include <stdlib.h>
#include <string.h>

/* Forward declaration */
static double modified_bessel_i0(double x);

/* ============================================================================
 * L5: Linear Array Factor Computation
 *
 * AF(theta) = sum_{n=0}^{N-1} a_n * e^{j*(n*k*d*cos(theta) + beta_n)}
 * ============================================================================ */

void linear_array_af_compute(const linear_array_t *array,
                              const double *theta_rad, size_t n_angles,
                              double *af_db_out, double *af_linear)
{
    if (!array || !theta_rad || !af_db_out || !af_linear || n_angles == 0)
        return;

    double k = array->af.wavenumber_k;
    double d = array->spacing_m;
    size_t N = array->num_elements;

    for (size_t a = 0; a < n_angles; a++) {
        double cos_theta = cos(theta_rad[a]);
        double complex af = 0.0 + 0.0*I;

        for (size_t n = 0; n < N; n++) {
            double amp = array->amplitudes ? array->amplitudes[n] : 1.0;
            double phase = array->phases_rad ? array->phases_rad[n] : 0.0;
            double arg = n * k * d * cos_theta + phase;
            af += amp * (cos(arg) + I * sin(arg));
        }

        double mag = cabs(af);
        af_linear[a] = mag;
        af_db_out[a] = (mag > 1e-30) ? 20.0 * log10(mag) : -300.0;
    }
}

/* ============================================================================
 * L5: Planar Array Factor
 *
 * AF(theta, phi) = sum_{m=0}^{Nx-1} sum_{n=0}^{Ny-1}
 *                  a_{mn} * e^{j*k*(m*dx*u + n*dy*v + phase_{mn})}
 * ============================================================================ */

void planar_array_af_compute(const planar_array_t *array,
                              const double *theta_rad, const double *phi_rad,
                              size_t n_theta, size_t n_phi,
                              double *af_db_out)
{
    if (!array || !theta_rad || !phi_rad || !af_db_out
        || n_theta == 0 || n_phi == 0) return;

    double k = 2.0 * M_PI * array->frequency_hz / ANTENNA_C0;

    for (size_t it = 0; it < n_theta; it++) {
        double sin_theta = sin(theta_rad[it]);
        for (size_t ip = 0; ip < n_phi; ip++) {
            double u = sin_theta * cos(phi_rad[ip]);
            double v = sin_theta * sin(phi_rad[ip]);
            double complex af = 0.0 + 0.0*I;

            for (size_t m = 0; m < array->nx; m++) {
                for (size_t n = 0; n < array->ny; n++) {
                    double amp = array->amplitude_matrix
                                 ? array->amplitude_matrix[m][n] : 1.0;
                    double ph = array->phase_matrix_rad
                                ? array->phase_matrix_rad[m][n] : 0.0;
                    double arg = k * (m * array->dx_m * u + n * array->dy_m * v) + ph;
                    af += amp * (cos(arg) + I * sin(arg));
                }
            }

            size_t idx = it * n_phi + ip;
            double mag = cabs(af);
            af_db_out[idx] = (mag > 1e-30) ? 20.0 * log10(mag) : -300.0;
        }
    }
}

/* ============================================================================
 * L5: Weight Synthesis Methods
 * ============================================================================ */

void array_weights_uniform(size_t n, double *weights)
{
    if (!weights || n == 0) return;
    double w = 1.0 / (double)n;
    for (size_t i = 0; i < n; i++) weights[i] = w;
}

void array_weights_binomial(size_t n, double *weights)
{
    if (!weights || n == 0) return;

    /* Binomial coefficients via Pascal's triangle */
    /* w_k = C(n-1, k) / 2^{n-1} */

    /* Use dynamic programming for binomial coefficients */
    double *binom = (double *)malloc(n * sizeof(double));
    if (!binom) return;

    /* Compute C(n-1, k) for k=0..n-1 */
    binom[0] = 1.0;
    for (size_t k = 1; k < n; k++) {
        binom[k] = binom[k-1] * (double)(n - k) / (double)k;
    }

    double sum = 0.0;
    for (size_t i = 0; i < n; i++) sum += binom[i];

    if (sum > 0.0) {
        for (size_t i = 0; i < n; i++) weights[i] = binom[i] / sum;
    }

    free(binom);
}

/* ============================================================================
 * L5: Dolph-Chebyshev Weight Synthesis
 *
 * Steps:
 * 1. R = 10^{-SLL_dB/20}  (voltage ratio)
 * 2. x_0 = cosh(arccosh(R) / (N-1))
 * 3. Roots: u_i = ±cos((2i-1)*pi/(2*(N-1)))  for i=1..N-1
 *    mapped to: psi_i = 2*arccos(u_i/x_0)
 * 4. Polynomial matching to find weights
 *
 * For odd N: weights are symmetric, w_{-n} = w_n
 * For even N: similar with half-element offset
 *
 * Reference: Stegen, R.J. "Excitation Coefficients and Beamwidths
 *             of Tschebyscheff Arrays" (1953)
 * ============================================================================ */

int array_weights_chebyshev(size_t n, double sll_db, double *weights)
{
    if (!weights || n < 2) return -1;

    /* Ensure sll_db is negative */
    if (sll_db > 0.0) sll_db = -sll_db;

    double R = pow(10.0, -sll_db / 20.0);
    double M = (double)(n - 1);

    /* x_0 = cosh(arccosh(R) / M) */
    double x0 = cosh(acosh(R) / M);

    /* For each root of Chebyshev polynomial T_M(x), map to psi,
       then build the polynomial whose roots are on the Schelkunoff circle */
    size_t n_roots = n - 1;
    double *psi_roots = (double *)malloc(n_roots * sizeof(double));
    if (!psi_roots) return -1;

    for (size_t i = 0; i < n_roots; i++) {
        double u = cos((2.0*i + 1.0) * M_PI / (2.0 * M));
        /* Root in psi plane: psi_i = 2 * arccos(u / x0) */
        if (fabs(u / x0) <= 1.0) {
            psi_roots[i] = 2.0 * acos(u / x0);
        } else {
            psi_roots[i] = 0.0; /* Won't happen for valid Chebyshev design */
        }
    }

    /* Convert roots {psi_i} to polynomial coefficients = weights */
    /* We use the fact that:
       AF(psi) = prod_{i} (cos(psi) - cos(psi_i))
               = sum_{m} w_m * cos(m*psi)
       The w_m are the array excitation coefficients.

       Implement via iterative polynomial multiplication. */

    /* Start with constant polynomial: P(z) = 1 */
    size_t degree = n_roots;
    double *poly = (double *)calloc(degree + 1, sizeof(double));
    if (!poly) { free(psi_roots); return -1; }
    poly[0] = 1.0;

    for (size_t i = 0; i < n_roots; i++) {
        double root_cos = cos(psi_roots[i] / 2.0);

        /* Multiply current polynomial by (x - cos(psi_i/2)) */
        /* Working backwards to avoid overwriting */
        for (size_t j = degree; j > 0; j--) {
            poly[j] = poly[j] - root_cos * poly[j-1];
        }
        /* The x^0 coefficient becomes -root_cos * old_poly[0] */
        poly[0] = -root_cos * poly[0];
    }

    /* Polynomial coefficients are proportional to excitation weights.
       For odd N, weights are symmetric: w[(N-1)/2 ± m] = coeff[m]
       Normalize so that edge elements have reasonable values. */

    /* Extract symmetric weights from polynomial coefficients */
    size_t M_half = n / 2;
    for (size_t m = 0; m < M_half; m++) {
        weights[m] = fabs(poly[degree - m]);
        weights[n - 1 - m] = weights[m];
    }

    /* For odd N, center weight = poly[0] */
    if (n % 2 == 1) {
        weights[n / 2] = fabs(poly[0]);
    }

    /* Normalize to unit sum */
    double w_sum = 0.0;
    for (size_t i = 0; i < n; i++) w_sum += weights[i];
    if (w_sum > 0.0) {
        for (size_t i = 0; i < n; i++) weights[i] /= w_sum;
    }

    free(poly);
    free(psi_roots);
    return 0;
}

/* ============================================================================
 * L5: Taylor One-Parameter Weight Synthesis
 *
 * Taylor distribution produces a pattern where the first n_bar sidelobes
 * on each side have equal level SLL_dB, and subsequent sidelobes decay.
 *
 * Weights: w_n = J_0(j * pi * B * sqrt(1 - (2n/N)^2))
 * where B is related to SLL: SLL = -20*log10(cosh(pi*B))
 *
 * Reference: Taylor, T.T. "Design of Line-Source Antennas for Narrow
 *             Beamwidth and Low Side Lobes" (1955)
 * ============================================================================ */

int array_weights_taylor(size_t n, double sll_db, int n_bar, double *weights)
{
    if (!weights || n < 3 || n_bar < 2) return -1;
    if (sll_db > 0.0) sll_db = -sll_db;

    /* Compute B from SLL: SLL_dB = -20*log10(cosh(pi*B)) */
    double R = pow(10.0, -sll_db / 20.0);
    double B = acosh(R) / M_PI;

    /* Taylor aperture distribution samples */
    double *aperture = (double *)malloc(n * sizeof(double));
    if (!aperture) return -1;

    for (size_t i = 0; i < n; i++) {
        double xi = ((double)i - (double)(n-1)/2.0) / ((double)(n-1)/2.0);
        /* xi in [-1, 1] */
        double arg = M_PI * B * sqrt(1.0 - xi*xi);
        if (arg < 0.0) arg = 0.0;
        /* I_0 is the modified Bessel function of the first kind */
        aperture[i] = modified_bessel_i0(arg);
    }

    /* Normalize */
    double a_max = aperture[0];
    for (size_t i = 1; i < n; i++) {
        if (aperture[i] > a_max) a_max = aperture[i];
    }
    double sum = 0.0;
    for (size_t i = 0; i < n; i++) {
        if (a_max > 1e-30) aperture[i] /= a_max;
        sum += aperture[i];
    }
    for (size_t i = 0; i < n; i++) {
        weights[i] = (sum > 0.0) ? aperture[i] / sum : 1.0 / (double)n;
    }

    free(aperture);
    return 0;
}

/* Modified Bessel function I_0(x) — series expansion */
static double modified_bessel_i0(double x)
{
    double sum = 1.0;
    double term = 1.0;
    double x_over_2_sq = (x * x) / 4.0;

    for (int k = 1; k < 50; k++) {
        term *= x_over_2_sq / ((double)k * (double)k);
        sum += term;
        if (term < 1e-15 * sum) break;
    }
    return sum;
}

/* ============================================================================
 * L5: Beam Steering Phase Computation
 * ============================================================================ */

void array_steering_phases(size_t n, double spacing_m, double wavenumber_k,
                            double theta_0_rad, double *phases_rad)
{
    if (!phases_rad || n == 0) return;

    double cos_theta0 = cos(theta_0_rad);
    for (size_t i = 0; i < n; i++) {
        phases_rad[i] = -(double)i * wavenumber_k * spacing_m * cos_theta0;
    }
}

/* ============================================================================
 * L2: Pattern Multiplication
 * ============================================================================ */

void array_pattern_multiplication(const double *af_linear,
                                   const double *element_pattern,
                                   size_t n,
                                   double *total_pattern)
{
    if (!af_linear || !element_pattern || !total_pattern || n == 0) return;
    for (size_t i = 0; i < n; i++) {
        total_pattern[i] = af_linear[i] * element_pattern[i];
    }
}

/* ============================================================================
 * L6: Grating Lobe Analysis
 *
 * Grating lobe condition: k*d*(cos(theta_gl) - cos(theta_0)) = ±2*pi*m
 *
 * For broadside: cos(theta_gl) = ± lambda/d
 * For general scan: cos(theta_gl) = cos(theta_0) ± m*lambda/d
 * ============================================================================ */

int array_grating_lobes(double spacing_wl, double scan_angle_rad,
                         double *grating_angles)
{
    if (!grating_angles || spacing_wl <= 0.0) return 0;

    int count = 0;
    double cos_scan = cos(scan_angle_rad);

    /* Check m = ±1, ±2 */
    for (int m = 1; m <= 2; m++) {
        for (int sign = -1; sign <= 1; sign += 2) {
            if (sign == 0) continue;
            double cos_gl = cos_scan + sign * (double)m / spacing_wl;

            if (fabs(cos_gl) <= 1.0 && count < 4) {
                grating_angles[count] = acos(cos_gl);
                count++;
            }
        }
    }

    return count;
}

/* ============================================================================
 * L5: Array Directivity (Element-by-Element)
 *
 * D = |sum w_n|^2 / sum_m sum_n w_m* w_n * sinc(k * r_mn)
 * ============================================================================ */

double array_directivity_compute(const vec3_t *positions,
                                  const double complex *excitations,
                                  size_t n, double wavenumber_k)
{
    if (!positions || !excitations || n == 0) return -1.0;

    /* Numerator: |sum w_n|^2 */
    double complex sum_w = 0.0 + 0.0*I;
    for (size_t i = 0; i < n; i++) {
        sum_w += excitations[i];
    }
    double numerator = cabs(sum_w) * cabs(sum_w);

    /* Denominator: sum_m sum_n w_m* w_n * sinc(k*r_mn) */
    double denominator = 0.0;
    for (size_t m = 0; m < n; m++) {
        for (size_t k_idx = 0; k_idx < n; k_idx++) {
            double dx = positions[m].x - positions[k_idx].x;
            double dy = positions[m].y - positions[k_idx].y;
            double dz = positions[m].z - positions[k_idx].z;
            double r_mn = sqrt(dx*dx + dy*dy + dz*dz);
            double kr = wavenumber_k * r_mn;
            double sinc_val = (kr < 1e-10) ? 1.0 : sin(kr) / kr;
            double complex prod = conj(excitations[m]) * excitations[k_idx];
            denominator += creal(prod) * sinc_val;
        }
    }

    if (denominator <= 0.0) return -1.0;
    return numerator / denominator;
}

/* ============================================================================
 * L5: HPBW for Uniform Linear Array
 * ============================================================================ */

double array_hpbw_compute(size_t n, double spacing_wl,
                           array_beam_type_t beam_type, double scan_angle_rad)
{
    if (n < 2 || spacing_wl <= 0.0) return -1.0;

    double L_lambda = (double)(n - 1) * spacing_wl; /* Array length in wavelengths */

    switch (beam_type) {
    case ARRAY_BROADSIDE:
        /* HPBW ≈ 0.886 * lambda / (N*d) radians for large N */
        return 0.886 / (double)n / spacing_wl;
    case ARRAY_END_FIRE:
        /* HPBW ≈ 2 * sqrt(0.886 * lambda / (N*d)) */
        return 2.0 * sqrt(0.886 / (double)n / spacing_wl);
    case ARRAY_PHASED_SCAN:
        /* HPBW increases as 1/cos(theta_0) for scanned arrays */
        {
            double cos_scan = cos(scan_angle_rad);
            if (fabs(cos_scan) < 0.01) return M_PI; /* Edge of visible region */
            return 0.886 / ((double)n * spacing_wl * cos_scan);
        }
    case ARRAY_HANSEN_WOODYARD:
        /* Hansen-Woodyard end-fire has narrower beam */
        return 1.79 * sqrt(1.0 / (double)n / spacing_wl);
    default:
        return -1.0;
    }

    (void)L_lambda; /* Used in more precise formulas */
}

/* ============================================================================
 * L8: Beam Squint (Frequency-dependent beam pointing error)
 *
 * For fixed-phase time-delay-less arrays:
 *   sin(theta(f)) = (f_0/f) * sin(theta_0)
 *
 * Beam squint: delta_theta ≈ -(delta_f/f_0) * tan(theta_0)
 * ============================================================================ */

double array_beam_squint(double f0_hz, double delta_f_hz, double theta_0_rad)
{
    if (f0_hz <= 0.0) return 0.0;

    double f_new = f0_hz + delta_f_hz;
    double sin_theta_new = (f0_hz / f_new) * sin(theta_0_rad);

    /* Clamp to valid range */
    if (sin_theta_new > 1.0) sin_theta_new = 1.0;
    if (sin_theta_new < -1.0) sin_theta_new = -1.0;

    double theta_new = asin(sin_theta_new);
    return theta_new - theta_0_rad;
}
