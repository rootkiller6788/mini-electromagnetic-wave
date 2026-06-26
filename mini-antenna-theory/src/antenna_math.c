/**
 * antenna_math.c — Mathematical Utility Functions for Antenna Analysis
 *
 * Implements: integration methods, special functions, coordinate transforms,
 * vector operations, Fourier aperture analysis.
 *
 * Knowledge: L3, L5
 */

#include "antenna_math.h"
#include <stdlib.h>
#include <float.h>

/* ============================================================================
 * L3: 1D Aperture Fourier Transform
 *
 * E_far(theta) = ∫ E_ap(x) * e^{j*k*sin(theta)*x} dx
 *
 * Implementation: direct summation with trapezoidal rule
 * ============================================================================ */

void aperture_ft_1d(const double complex *aperture_field,
                     const double *x_positions, size_t n_aperture,
                     double k,
                     const double *theta_rad, size_t n_theta,
                     double *pattern_out)
{
    if (!aperture_field || !x_positions || !theta_rad || !pattern_out
        || n_aperture < 2 || n_theta == 0) return;

    double dx = (x_positions[n_aperture-1] - x_positions[0]) / (double)(n_aperture - 1);

    for (size_t t = 0; t < n_theta; t++) {
        double sin_theta = sin(theta_rad[t]);
        double complex sum = 0.0 + 0.0*I;

        for (size_t i = 0; i < n_aperture; i++) {
            double phase = k * sin_theta * x_positions[i];
            double complex ejk = cos(phase) + I * sin(phase);
            double w = (i == 0 || i == n_aperture-1) ? 0.5 : 1.0;
            sum += aperture_field[i] * ejk * w * dx;
        }
        pattern_out[t] = cabs(sum);
    }
}

void aperture_ft_2d(const double complex *aperture_field,
                     const double *x_positions, size_t nx,
                     const double *y_positions, size_t ny,
                     double k,
                     const double *theta_rad, const double *phi_rad,
                     size_t n_angles,
                     double *pattern_out)
{
    if (!aperture_field || !x_positions || !y_positions
        || !theta_rad || !phi_rad || !pattern_out
        || nx < 2 || ny < 2 || n_angles == 0) return;

    double dx = (x_positions[nx-1] - x_positions[0]) / (double)(nx - 1);
    double dy = (y_positions[ny-1] - y_positions[0]) / (double)(ny - 1);

    for (size_t a = 0; a < n_angles; a++) {
        double u = sin(theta_rad[a]) * cos(phi_rad[a]);
        double v = sin(theta_rad[a]) * sin(phi_rad[a]);
        double complex sum = 0.0 + 0.0*I;

        for (size_t ix = 0; ix < nx; ix++) {
            double wx = (ix == 0 || ix == nx-1) ? 0.5 : 1.0;
            for (size_t iy = 0; iy < ny; iy++) {
                double wy = (iy == 0 || iy == ny-1) ? 0.5 : 1.0;
                double phase = k * (x_positions[ix] * u + y_positions[iy] * v);
                double complex ejk = cos(phase) + I * sin(phase);
                sum += aperture_field[ix * ny + iy] * ejk * wx * wy * dx * dy;
            }
        }
        pattern_out[a] = cabs(sum);
    }
}

void aperture_taper_generate(aperture_taper_t taper,
                              const double *x_norm, size_t n,
                              double sll_db,
                              double *amplitude)
{
    if (!x_norm || !amplitude || n == 0) return;

    switch (taper) {
    case AP_UNIFORM:
        for (size_t i = 0; i < n; i++) amplitude[i] = 1.0;
        break;
    case AP_COSINE:
        for (size_t i = 0; i < n; i++)
            amplitude[i] = cos(M_PI * x_norm[i]);
        break;
    case AP_COSINE_SQUARED:
        for (size_t i = 0; i < n; i++) {
            double c = cos(M_PI * x_norm[i]);
            amplitude[i] = c * c;
        }
        break;
    case AP_TRIANGULAR:
        for (size_t i = 0; i < n; i++)
            amplitude[i] = 1.0 - 2.0 * fabs(x_norm[i]);
        break;
    case AP_GAUSSIAN:
        /* Gaussian taper: exp(-alpha * x^2), alpha set for -20 dB edge */
        {
            double alpha = -log(0.1); /* -20 dB at edge */
            for (size_t i = 0; i < n; i++)
                amplitude[i] = exp(-alpha * x_norm[i] * x_norm[i] * 4.0);
        }
        break;
    case AP_CHEBYSHEV:
        /* Simple Chebyshev taper approximation using polynomial */
        {
            if (sll_db > 0.0) sll_db = -sll_db; /* ensure negative */
            double R = pow(10.0, -sll_db / 20.0);
            double x0 = cosh(acosh(R) / (double)(n - 1));
            for (size_t i = 0; i < n; i++) {
                double xn = x0 * cos(M_PI * x_norm[i]);
                if (fabs(xn) <= 1.0)
                    amplitude[i] = fabs(cos((n - 1) * acos(xn)));
                else
                    amplitude[i] = fabs(cosh((n - 1) * acosh(xn)));
            }
        }
        break;
    default:
        for (size_t i = 0; i < n; i++) amplitude[i] = 1.0;
        break;
    }
}

/* ============================================================================
 * L5: Numerical Integration — Simpson, Trapezoidal, Gauss-Legendre
 * ============================================================================ */

double math_simpson_integrate(const double *y, double h, size_t n)
{
    if (!y || n < 2 || n % 2 != 0) return NAN;

    double sum = y[0] + y[n];
    for (size_t i = 1; i < n; i++) {
        sum += y[i] * ((i % 2 == 0) ? 2.0 : 4.0);
    }
    return sum * h / 3.0;
}

double math_simpson_2d(const double *f, double dx, double dy,
                        size_t nx, size_t ny)
{
    if (!f || nx < 2 || nx % 2 != 0 || ny < 2 || ny % 2 != 0) return NAN;

    /* Integrate with Simpson in y for each x row, then Simpson in x */
    double *row_integrals = (double *)malloc((nx + 1) * sizeof(double));
    if (!row_integrals) return NAN;

    for (size_t ix = 0; ix <= nx; ix++) {
        double sum = f[ix * (ny + 1)] + f[ix * (ny + 1) + ny];
        for (size_t iy = 1; iy < ny; iy++) {
            sum += f[ix * (ny + 1) + iy] * ((iy % 2 == 0) ? 2.0 : 4.0);
        }
        row_integrals[ix] = sum * dy / 3.0;
    }

    double total = row_integrals[0] + row_integrals[nx];
    for (size_t ix = 1; ix < nx; ix++) {
        total += row_integrals[ix] * ((ix % 2 == 0) ? 2.0 : 4.0);
    }
    total *= dx / 3.0;

    free(row_integrals);
    return total;
}

double math_gauss_legendre(const double *f, const double *weights, size_t n)
{
    if (!f || !weights || n == 0) return NAN;
    double sum = 0.0;
    for (size_t i = 0; i < n; i++) sum += f[i] * weights[i];
    return sum;
}

int math_gauss_legendre_nodes(size_t n, double *nodes, double *weights)
{
    if (!nodes || !weights) return -1;

    /* Pre-computed nodes and weights for N=4 (sufficient for many antenna integrals) */
    static const double n4_nodes[4] = {
        -0.8611363115940526, -0.3399810435848563,
         0.3399810435848563,  0.8611363115940526
    };
    static const double n4_weights[4] = {
        0.3478548451374538, 0.6521451548625461,
        0.6521451548625461, 0.3478548451374538
    };

    /* N=8 */
    static const double n8_nodes[8] = {
        -0.9602898564975363, -0.7966664774136267, -0.5255324099163290,
        -0.1834346424956498,  0.1834346424956498,  0.5255324099163290,
         0.7966664774136267,  0.9602898564975363
    };
    static const double n8_weights[8] = {
        0.1012285362903763, 0.2223810344533745, 0.3137066458778873,
        0.3626837833783620, 0.3626837833783620, 0.3137066458778873,
        0.2223810344533745, 0.1012285362903763
    };

    /* N=16 */
    static const double n16_nodes[16] = {
        -0.9894009349916499, -0.9445750230732326, -0.8656312023878318,
        -0.7554044083550030, -0.6178762444026438, -0.4580167776572274,
        -0.2816035507792589, -0.0950125098376374,  0.0950125098376374,
         0.2816035507792589,  0.4580167776572274,  0.6178762444026438,
         0.7554044083550030,  0.8656312023878318,  0.9445750230732326,
         0.9894009349916499
    };
    static const double n16_weights[16] = {
        0.0271524594117541, 0.0622535239386479, 0.0951585116824928,
        0.1246289712555339, 0.1495959888165767, 0.1691565193950025,
        0.1826034150449236, 0.1894506104550685, 0.1894506104550685,
        0.1826034150449236, 0.1691565193950025, 0.1495959888165767,
        0.1246289712555339, 0.0951585116824928, 0.0622535239386479,
        0.0271524594117541
    };

    const double *src_nodes = NULL;
    const double *src_weights = NULL;

    switch (n) {
    case 4:  src_nodes = n4_nodes; src_weights = n4_weights; break;
    case 8:  src_nodes = n8_nodes; src_weights = n8_weights; break;
    case 16: src_nodes = n16_nodes; src_weights = n16_weights; break;
    default: return -1;
    }

    for (size_t i = 0; i < n; i++) {
        nodes[i] = src_nodes[i];
        weights[i] = src_weights[i];
    }
    return 0;
}

double math_trapezoidal(const double *y, const double *x, size_t n)
{
    if (!y || !x || n < 2) return NAN;

    double sum = 0.0;
    for (size_t i = 0; i < n - 1; i++) {
        sum += (y[i] + y[i+1]) * (x[i+1] - x[i]) / 2.0;
    }
    return sum;
}

/* ============================================================================
 * L3: Coordinate transformations
 * ============================================================================ */

void math_spherical_to_cartesian(double r, double theta, double phi,
                                  double *x, double *y, double *z)
{
    if (!x || !y || !z) return;
    double sin_theta = sin(theta);
    *x = r * sin_theta * cos(phi);
    *y = r * sin_theta * sin(phi);
    *z = r * cos(theta);
}

void math_cartesian_to_spherical(double x, double y, double z,
                                  double *r, double *theta, double *phi)
{
    if (!r || !theta || !phi) return;
    *r = sqrt(x*x + y*y + z*z);
    *theta = (*r > 1e-30) ? acos(z / *r) : 0.0;
    *phi = atan2(y, x);
}

/* ============================================================================
 * L3: Pattern rotation via Euler angles (Z-Y-Z convention)
 * ============================================================================ */

void math_pattern_rotate(const double *pattern_theta, const double *pattern_phi,
                          size_t n_theta, size_t n_phi,
                          double alpha_rad, double beta_rad, double gamma_rad,
                          double *rotated_theta, double *rotated_phi)
{
    if (!pattern_theta || !pattern_phi || !rotated_theta || !rotated_phi
        || n_theta < 2 || n_phi < 2) return;

    /* For each (theta, phi), find the corresponding pre-rotation direction,
       look up (interpolate) the pattern value, and assign to output.
       This is a simplified nearest-neighbor implementation. */

    for (size_t i = 0; i < n_theta; i++) {
        double theta = M_PI * (double)i / (double)(n_theta - 1);
        for (size_t j = 0; j < n_phi; j++) {
            double phi = 2.0 * M_PI * (double)j / (double)(n_phi - 1);

            /* Convert to cartesian unit vector */
            vec3_t dir;
            dir.x = sin(theta) * cos(phi);
            dir.y = sin(theta) * sin(phi);
            dir.z = cos(theta);

            /* Apply inverse rotation to find source direction */
            /* R^{-1} = R_z(-gamma) * R_y(-beta) * R_z(-alpha) */
            vec3_t src = math_vec3_rotate(&dir, -gamma_rad, -beta_rad, -alpha_rad);

            double src_theta, src_phi;
            math_cartesian_to_spherical(src.x, src.y, src.z,
                                         &(double){0}, &src_theta, &src_phi);

            /* Nearest-neighbor lookup */
            size_t si = (size_t)(src_theta / M_PI * (double)(n_theta - 1) + 0.5);
            size_t sj = (size_t)((src_phi + M_PI) / (2.0*M_PI) * (double)(n_phi - 1) + 0.5);
            if (si >= n_theta) si = n_theta - 1;
            if (sj >= n_phi) sj = n_phi - 1;

            size_t out_idx = i * n_phi + j;
            size_t src_idx = si * n_phi + sj;
            rotated_theta[out_idx] = pattern_theta[src_idx];
            rotated_phi[out_idx] = pattern_phi[src_idx];
        }
    }
}

vec3_t math_vec3_rotate(const vec3_t *v, double alpha_rad, double beta_rad,
                         double gamma_rad)
{
    vec3_t result = {0, 0, 0};
    if (!v) return result;

    double ca = cos(alpha_rad), sa = sin(alpha_rad);
    double cb = cos(beta_rad),  sb = sin(beta_rad);
    double cg = cos(gamma_rad), sg = sin(gamma_rad);

    /* R = R_z(alpha) * R_y(beta) * R_z(gamma) */
    /* Full 3x3 rotation matrix elements */
    double r11 = ca*cb*cg - sa*sg;
    double r12 = -ca*cb*sg - sa*cg;
    double r13 = ca*sb;
    double r21 = sa*cb*cg + ca*sg;
    double r22 = -sa*cb*sg + ca*cg;
    double r23 = sa*sb;
    double r31 = -sb*cg;
    double r32 = sb*sg;
    double r33 = cb;

    result.x = r11 * v->x + r12 * v->y + r13 * v->z;
    result.y = r21 * v->x + r22 * v->y + r23 * v->z;
    result.z = r31 * v->x + r32 * v->y + r33 * v->z;

    return result;
}

/* ============================================================================
 * L3: Special Functions for Antenna Theory
 * ============================================================================ */

double math_bessel_j0(double x)
{
    /* Series expansion: J_0(x) = sum_{k=0}^{oo} (-1)^k * (x/2)^{2k} / (k!)^2 */
    double sum = 0.0;
    double term = 1.0;
    double x_over_2_sq = (x * x) / 4.0;

    for (int k = 0; k < 50; k++) {
        sum += term;
        term *= -x_over_2_sq / ((double)(k + 1) * (double)(k + 1));
        if (fabs(term) < 1e-15 * fabs(sum)) break;
    }
    return sum;
}

double math_bessel_j1(double x)
{
    /* J_1(x) = (x/2) * sum_{k=0}^{oo} (-1)^k * (x/2)^{2k} / (k! * (k+1)!) */
    double sum = 0.0;
    double term = 1.0;  /* First term: 1/(0! * 1!) */
    double x_over_2_sq = (x * x) / 4.0;

    for (int k = 0; k < 50; k++) {
        sum += term;
        term *= -x_over_2_sq / ((double)(k + 1) * (double)(k + 2));
        if (fabs(term) < 1e-15 * fabs(sum)) break;
    }
    return (x / 2.0) * sum;
}

double math_sinc(double x)
{
    if (fabs(x) < 1e-10) return 1.0;
    return sin(x) / x;
}

double complex math_phasor(double magnitude, double phase_rad)
{
    return magnitude * (cos(phase_rad) + I * sin(phase_rad));
}

double math_db_to_linear(double db)
{
    return pow(10.0, db / 10.0);
}

double math_linear_to_db(double linear)
{
    if (linear <= 0.0) return -INFINITY;
    return 10.0 * log10(linear);
}

/* ============================================================================
 * L3: Vector operations
 * ============================================================================ */

vec3_t math_vec3_cross(const vec3_t *a, const vec3_t *b)
{
    vec3_t result = {0, 0, 0};
    if (!a || !b) return result;
    result.x = a->y * b->z - a->z * b->y;
    result.y = a->z * b->x - a->x * b->z;
    result.z = a->x * b->y - a->y * b->x;
    return result;
}

double math_vec3_dot(const vec3_t *a, const vec3_t *b)
{
    if (!a || !b) return 0.0;
    return a->x * b->x + a->y * b->y + a->z * b->z;
}

double math_vec3_mag(const vec3_t *v)
{
    if (!v) return 0.0;
    return sqrt(v->x * v->x + v->y * v->y + v->z * v->z);
}

vec3_t math_vec3_unit(const vec3_t *v)
{
    vec3_t result = {0, 0, 0};
    if (!v) return result;
    double mag = math_vec3_mag(v);
    if (mag < 1e-30) return result;
    result.x = v->x / mag;
    result.y = v->y / mag;
    result.z = v->z / mag;
    return result;
}

vec3_t math_vec3_add(const vec3_t *a, const vec3_t *b)
{
    vec3_t result = {0, 0, 0};
    if (!a || !b) return result;
    result.x = a->x + b->x;
    result.y = a->y + b->y;
    result.z = a->z + b->z;
    return result;
}

vec3_t math_vec3_sub(const vec3_t *a, const vec3_t *b)
{
    vec3_t result = {0, 0, 0};
    if (!a || !b) return result;
    result.x = a->x - b->x;
    result.y = a->y - b->y;
    result.z = a->z - b->z;
    return result;
}

vec3_t math_vec3_scale(const vec3_t *v, double s)
{
    vec3_t result = {0, 0, 0};
    if (!v) return result;
    result.x = v->x * s;
    result.y = v->y * s;
    result.z = v->z * s;
    return result;
}

double math_vec3_distance(const vec3_t *a, const vec3_t *b)
{
    if (!a || !b) return -1.0;
    double dx = a->x - b->x;
    double dy = a->y - b->y;
    double dz = a->z - b->z;
    return sqrt(dx*dx + dy*dy + dz*dz);
}

vec3_t math_vec3_direction(const vec3_t *from, const vec3_t *to)
{
    vec3_t result = {0, 0, 0};
    if (!from || !to) return result;
    vec3_t diff = math_vec3_sub(to, from);
    return math_vec3_unit(&diff);
}
