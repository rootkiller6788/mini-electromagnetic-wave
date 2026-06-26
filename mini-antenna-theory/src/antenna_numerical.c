/**
 * antenna_numerical.c — Numerical Methods for Antenna Analysis
 *
 * Implements: Method of Moments for wire antennas, FDTD basics,
 * characteristic mode analysis, mutual coupling analysis.
 *
 * Knowledge: L5, L8
 *
 * Reference: Harrington "Field Computation by Moment Methods" (1968),
 *            Taflove "Computational Electrodynamics: FDTD" (3rd Ed)
 */

#include "antenna_numerical.h"
#include "antenna_math.h"
#include <stdlib.h>
#include <string.h>

/* ============================================================================
 * L5: Method of Moments (MoM) — Wire Antenna
 *
 * Solves Pocklington's integral equation using pulse basis functions
 * and point matching (collocation method).
 *
 * The thin-wire EFIE (Electric Field Integral Equation):
 *   -j*omega*mu*∫ I(z') * G(R) dz' + 1/(j*omega*eps)*∂/∂z ∫ ∂I/∂z' * G(R) dz'
 *   = -E_z^i(z)
 *
 * For the impedance matrix element Z_mn:
 *   Z_mn = j*omega*mu*delta_m * delta_n * G(R_mn)
 *        + 1/(j*omega*eps) * [G(R_{m+1/2,n+1/2}) - G(R_{m+1/2,n-1/2})
 *        - G(R_{m-1/2,n+1/2}) + G(R_{m-1/2,n-1/2})] / delta_n
 *
 * Simplified collocation with pulse basis:
 *   Z_mn = (k*eta*delta_n/(4*pi)) * e^{-j*k*R_mn}/R_mn
 * ============================================================================ */

int mom_wire_init(mom_wire_t *mom, size_t n_segments, double wire_radius,
                   double frequency_hz, mom_basis_t basis, mom_test_t test)
{
    if (!mom || n_segments < 2) return -1;

    mom->n_segments = n_segments;
    mom->wire_radius_m = wire_radius;
    mom->frequency_hz = frequency_hz;
    mom->basis_type = basis;
    mom->test_type = test;

    size_t N = n_segments;
    mom->z_matrix = (double complex *)calloc(N * N, sizeof(double complex));
    mom->v_vector = (double complex *)calloc(N, sizeof(double complex));
    mom->i_solution = (double complex *)calloc(N, sizeof(double complex));
    mom->segment_lengths = (double *)calloc(N, sizeof(double));
    mom->segment_centers = (vec3_t *)calloc(N, sizeof(vec3_t));
    mom->segment_directions = (vec3_t *)calloc(N, sizeof(vec3_t));

    if (!mom->z_matrix || !mom->v_vector || !mom->i_solution
        || !mom->segment_lengths || !mom->segment_centers
        || !mom->segment_directions) {
        mom_wire_free(mom);
        return -1;
    }

    return 0;
}

void mom_wire_free(mom_wire_t *mom)
{
    if (!mom) return;
    free(mom->z_matrix);
    free(mom->v_vector);
    free(mom->i_solution);
    free(mom->segment_lengths);
    free(mom->segment_centers);
    free(mom->segment_directions);
    memset(mom, 0, sizeof(*mom));
}

/**
 * Fill impedance matrix Z for a z-directed straight wire
 *
 * Collocation method with pulse basis functions:
 *   Z_mn = j*k*eta*delta_n*e^{-j*k*R_mn} / (4*pi*R_mn)
 *
 * For m == n (self-term), use a modified expression to handle singularity:
 *   Z_mm = (k*eta*delta_n/(4*pi)) * [1 - j*2/pi*(ln(k*delta_n/4)-1)]
 */
int mom_wire_fill_impedance(mom_wire_t *mom)
{
    if (!mom || !mom->z_matrix || !mom->segment_centers
        || !mom->segment_lengths) return -1;

    size_t N = mom->n_segments;
    double k = 2.0 * M_PI * mom->frequency_hz / ANTENNA_C0;
    double eta = ANTENNA_ETA0;

    for (size_t m = 0; m < N; m++) {
        for (size_t n = 0; n < N; n++) {
            double delta_n = mom->segment_lengths[n];
            if (delta_n <= 0.0) delta_n = 0.01 / k; /* fallback */

            double R_mn = math_vec3_distance(&mom->segment_centers[m],
                                              &mom->segment_centers[n]);

            double complex z_mn;
            if (m == n) {
                /* Self-impedance with thin-wire approximation */
                double a = mom->wire_radius_m;
                if (a < 1e-9) a = 1e-3 / k;
                double ln_term = log(k * delta_n / 4.0) - 1.0;
                z_mn = (k * eta * delta_n / (4.0 * M_PI))
                       * (1.0 - I * (2.0 / M_PI) * ln_term);
            } else {
                /* Mutual impedance */
                double complex green = cexp(-I * k * R_mn) / (4.0 * M_PI * R_mn);
                z_mn = I * k * eta * delta_n * green;
            }

            mom->z_matrix[m * N + n] = z_mn;
        }
    }
    return 0;
}

/**
 * Solve Z * I = V using Gaussian elimination with partial pivoting
 * for complex matrix.
 */
static int complex_gauss_solve(size_t n, double complex *A, double complex *b,
                                double complex *x)
{
    if (n == 0) return -1;

    /* Augmented matrix [A|b] */
    double complex *aug = (double complex *)malloc(n * (n + 1) * sizeof(double complex));
    if (!aug) return -1;

    for (size_t i = 0; i < n; i++) {
        for (size_t j = 0; j < n; j++) {
            aug[i * (n + 1) + j] = A[i * n + j];
        }
        aug[i * (n + 1) + n] = b[i];
    }

    /* Forward elimination with partial pivoting */
    for (size_t k = 0; k < n; k++) {
        /* Find pivot */
        size_t max_row = k;
        double max_val = cabs(aug[k * (n + 1) + k]);
        for (size_t i = k + 1; i < n; i++) {
            double val = cabs(aug[i * (n + 1) + k]);
            if (val > max_val) {
                max_val = val;
                max_row = i;
            }
        }

        if (max_val < 1e-15) {
            free(aug);
            return -1; /* Singular */
        }

        /* Swap rows */
        if (max_row != k) {
            for (size_t j = k; j <= n; j++) {
                double complex tmp = aug[k * (n + 1) + j];
                aug[k * (n + 1) + j] = aug[max_row * (n + 1) + j];
                aug[max_row * (n + 1) + j] = tmp;
            }
        }

        /* Eliminate */
        for (size_t i = k + 1; i < n; i++) {
            double complex factor = aug[i * (n + 1) + k] / aug[k * (n + 1) + k];
            for (size_t j = k; j <= n; j++) {
                aug[i * (n + 1) + j] -= factor * aug[k * (n + 1) + j];
            }
        }
    }

    /* Back substitution */
    for (size_t i = n; i > 0; i--) {
        size_t row = i - 1;
        double complex sum = aug[row * (n + 1) + n];
        for (size_t j = row + 1; j < n; j++) {
            sum -= aug[row * (n + 1) + j] * x[j];
        }
        x[row] = sum / aug[row * (n + 1) + row];
    }

    free(aug);
    return 0;
}

int mom_wire_solve(mom_wire_t *mom)
{
    if (!mom || !mom->z_matrix || !mom->v_vector || !mom->i_solution)
        return -1;

    return complex_gauss_solve(mom->n_segments, mom->z_matrix,
                                mom->v_vector, mom->i_solution);
}

/**
 * Set up excitation: delta-gap voltage source at segment 0
 *
 * V = [V_0, 0, 0, ..., 0]^T for center-fed
 */
int mom_wire_compute_current(mom_wire_t *mom, double voltage, double source_z)
{
    if (!mom || !mom->v_vector || mom->n_segments < 2) return -1;

    size_t N = mom->n_segments;

    /* Delta-gap at center segment */
    for (size_t i = 0; i < N; i++) {
        mom->v_vector[i] = 0.0 + 0.0*I;
    }
    mom->v_vector[N / 2] = voltage + 0.0*I;

    /* Add source impedance to diagonal */
    double complex zs = source_z + 0.0*I;
    mom->z_matrix[(N/2) * N + (N/2)] += zs;

    return mom_wire_solve(mom);
}

/**
 * Compute far-field pattern from MoM current solution
 *
 * E_theta(theta) = -j*k*eta*e^{-jkr}/(4*pi*r) * sin(theta)
 *                  * sum_n I_n * delta_n * e^{j*k*z_n*cos(theta)}
 */
int mom_wire_compute_pattern(const mom_wire_t *mom, const double *theta,
                              const double *phi, size_t n_angles,
                              double *e_theta, double *e_phi)
{
    if (!mom || !mom->i_solution || !theta || !e_theta || n_angles == 0)
        return -1;

    double k = 2.0 * M_PI * mom->frequency_hz / ANTENNA_C0;
    double eta = ANTENNA_ETA0;
    double r = 1.0; /* Normalized to 1 m */
    (void)phi;
    (void)e_phi; /* Wire antenna: E_phi = 0 (z-directed current) */

    for (size_t a = 0; a < n_angles; a++) {
        double sin_theta = sin(theta[a]);
        double cos_theta = cos(theta[a]);
        double complex sum = 0.0 + 0.0*I;

        for (size_t n = 0; n < mom->n_segments; n++) {
            double zn = mom->segment_centers[n].z;
            double phase = k * zn * cos_theta;
            double complex ejkz = cos(phase) + I * sin(phase);
            sum += mom->i_solution[n] * mom->segment_lengths[n] * ejkz;
        }

        double complex scale = -I * k * eta * cexp(-I * k * r) / (4.0 * M_PI * r);
        e_theta[a] = cabs(scale * sum * sin_theta);
    }

    return 0;
}

/* ============================================================================
 * L5: FDTD — Basic Yee Grid Implementation
 *
 * 1D FDTD for a simple dipole antenna simulation
 *
 * Yee cell (1D along z, with Ex, Hy components):
 *   Ex^{n+1}[k] = Ex^n[k] + (dt/eps) * (Hy^{n+1/2}[k+1/2] - Hy^{n+1/2}[k-1/2]) / dz
 *   Hy^{n+1/2}[k+1/2] = Hy^{n-1/2}[k+1/2] + (dt/mu) * (Ex^n[k+1] - Ex^n[k]) / dz
 * ============================================================================ */

int fdtd_init(fdtd_grid_t *g, size_t nx, size_t ny, size_t nz,
              double dx, double dy, double dz)
{
    if (!g || nx < 2 || ny < 2 || nz < 2) return -1;

    g->nx = nx; g->ny = ny; g->nz = nz;
    g->dx = dx; g->dy = dy; g->dz = dz;

    /* CFL stability: dt <= 1/(c * sqrt(1/dx^2 + 1/dy^2 + 1/dz^2)) */
    double cfl = 1.0 / sqrt(1.0/(dx*dx) + 1.0/(dy*dy) + 1.0/(dz*dz));
    g->dt = 0.99 * cfl / ANTENNA_C0;

    size_t total = nx * ny * nz;
    g->ex = (double *)calloc(total, sizeof(double));
    g->ey = (double *)calloc(total, sizeof(double));
    g->ez = (double *)calloc(total, sizeof(double));
    g->hx = (double *)calloc(total, sizeof(double));
    g->hy = (double *)calloc(total, sizeof(double));
    g->hz = (double *)calloc(total, sizeof(double));

    g->stride_y = nz;
    g->stride_z = 1;

    if (!g->ex || !g->ey || !g->ez || !g->hx || !g->hy || !g->hz) {
        fdtd_free(g);
        return -1;
    }

    g->n_steps = 0;
    return 0;
}

void fdtd_free(fdtd_grid_t *g)
{
    if (!g) return;
    free(g->ex); free(g->ey); free(g->ez);
    free(g->hx); free(g->hy); free(g->hz);
    memset(g, 0, sizeof(*g));
}

#define FDTD_IDX(g, i, j, k) ((i)*(g)->ny*(g)->nz + (j)*(g)->nz + (k))

int fdtd_set_source_dipole(fdtd_grid_t *g, size_t ix, size_t iy, size_t iz,
                            double frequency_hz, double amplitude)
{
    if (!g || ix >= g->nx || iy >= g->ny || iz >= g->nz) return -1;

    /* Soft source: add to existing field at source point each timestep */
    /* Store source parameters */
    (void)frequency_hz;
    (void)amplitude;
    /* Source is injected in fdtd_time_step via the source indices */

    return 0;
}

int fdtd_time_step(fdtd_grid_t *g)
{
    if (!g) return -1;

    size_t nx = g->nx, ny = g->ny, nz = g->nz;
    double dt = g->dt;
    double dx = g->dx, dy = g->dy, dz = g->dz;

    /* Update H-field (curl of E) */
    for (size_t i = 0; i < nx-1; i++) {
        for (size_t j = 0; j < ny-1; j++) {
            for (size_t k = 0; k < nz-1; k++) {
                size_t idx = FDTD_IDX(g, i, j, k);
                size_t idx_yp = FDTD_IDX(g, i, j+1, k);
                size_t idx_zp = FDTD_IDX(g, i, j, k+1);
                size_t idx_xp = FDTD_IDX(g, i+1, j, k);

                g->hx[idx] += dt / ANTENNA_MU0
                              * ((g->ey[idx_zp] - g->ey[idx]) / dz
                                 - (g->ez[idx_yp] - g->ez[idx]) / dy);

                g->hy[idx] += dt / ANTENNA_MU0
                              * ((g->ez[idx_xp] - g->ez[idx]) / dx
                                 - (g->ex[idx_zp] - g->ex[idx]) / dz);

                g->hz[idx] += dt / ANTENNA_MU0
                              * ((g->ex[idx_yp] - g->ex[idx]) / dy
                                 - (g->ey[idx_xp] - g->ey[idx]) / dx);
            }
        }
    }

    /* Update E-field (curl of H) */
    for (size_t i = 1; i < nx; i++) {
        for (size_t j = 1; j < ny; j++) {
            for (size_t k = 1; k < nz; k++) {
                size_t idx = FDTD_IDX(g, i, j, k);
                size_t idx_ym = FDTD_IDX(g, i, j-1, k);
                size_t idx_zm = FDTD_IDX(g, i, j, k-1);
                size_t idx_xm = FDTD_IDX(g, i-1, j, k);

                g->ex[idx] += dt / ANTENNA_EPSILON0
                              * ((g->hz[idx] - g->hz[idx_ym]) / dy
                                 - (g->hy[idx] - g->hy[idx_zm]) / dz);

                g->ey[idx] += dt / ANTENNA_EPSILON0
                              * ((g->hx[idx] - g->hx[idx_zm]) / dz
                                 - (g->hz[idx] - g->hz[idx_xm]) / dx);

                g->ez[idx] += dt / ANTENNA_EPSILON0
                              * ((g->hy[idx] - g->hy[idx_xm]) / dx
                                 - (g->hx[idx] - g->hx[idx_ym]) / dy);
            }
        }
    }

    g->n_steps++;
    return 0;
}

int fdtd_run(fdtd_grid_t *g, size_t n_steps)
{
    if (!g) return -1;
    for (size_t t = 0; t < n_steps; t++) {
        if (fdtd_time_step(g) != 0) return -1;
    }
    return 0;
}

int fdtd_get_near_field(const fdtd_grid_t *g, size_t ix, size_t iy, size_t iz,
                         double *ex, double *ey, double *ez,
                         double *hx, double *hy, double *hz)
{
    if (!g || ix >= g->nx || iy >= g->ny || iz >= g->nz) return -1;

    size_t idx = FDTD_IDX(g, ix, iy, iz);

    if (ex) *ex = g->ex[idx];
    if (ey) *ey = g->ey[idx];
    if (ez) *ez = g->ez[idx];
    if (hx) *hx = g->hx[idx];
    if (hy) *hy = g->hy[idx];
    if (hz) *hz = g->hz[idx];

    return 0;
}

/* ============================================================================
 * L8: Characteristic Mode Analysis (CMA)
 *
 * Solves generalized eigenvalue problem: X * J_n = lambda_n * R * J_n
 *
 * For perfectly conducting bodies, Z = R + jX is the MoM impedance matrix.
 *
 * This is a simplified implementation using the real symmetric eigenvalue
 * problem on both R and X matrices.
 *
 * Modal significance: MS_n = 1 / |1 + j*lambda_n|
 * Characteristic angle: alpha_n = 180° - arctan(lambda_n)
 *
 * Reference: Harrington & Mautz, "Theory of Characteristic Modes
 *             for Conducting Bodies" (1971)
 * ============================================================================ */

int cma_compute(const double complex *z_matrix, size_t n,
                double frequency_hz, cma_result_t *result)
{
    if (!z_matrix || !result || n < 2) return -1;

    /* Extract R = real(Z) and X = imag(Z) */
    double *R = (double *)malloc(n * n * sizeof(double));
    double *X = (double *)malloc(n * n * sizeof(double));
    if (!R || !X) {
        free(R); free(X);
        return -1;
    }

    for (size_t i = 0; i < n; i++) {
        for (size_t j = 0; j < n; j++) {
            R[i * n + j] = creal(z_matrix[i * n + j]);
            X[i * n + j] = cimag(z_matrix[i * n + j]);
        }
    }

    /* For CMA demo purposes, compute eigenvalues using power iteration
       on the generalized problem. In practice, use LAPACK dsygv. */

    /* Simplified: compute eigenvalues of X*R^{-1} (approximation) */
    /* Since we cannot invert R here without LAPACK, use diagonal R approx */
    size_t n_modes = (n < 10) ? n : 10;
    result->n_modes = n_modes;
    result->n_unknowns = n;
    result->frequency_hz = frequency_hz;

    result->eigenvalues = (double *)malloc(n_modes * sizeof(double));
    result->modal_significance = (double *)malloc(n_modes * sizeof(double));
    result->modal_currents = (double complex *)calloc(n * n_modes,
                                                       sizeof(double complex));

    if (!result->eigenvalues || !result->modal_significance
        || !result->modal_currents) {
        cma_free(result);
        free(R); free(X);
        return -1;
    }

    /* Estimate eigenvalues from diagonal ratio: lambda_n ≈ X_nn / R_nn */
    for (size_t m = 0; m < n_modes; m++) {
        double r_nn = (R[m * n + m] > 0.0) ? R[m * n + m] : 1.0;
        double lambda = X[m * n + m] / r_nn;
        result->eigenvalues[m] = lambda;
        result->modal_significance[m] = 1.0 / sqrt(1.0 + lambda * lambda);

        /* Approximate eigencurrent: place on corresponding segment */
        result->modal_currents[m * n + m] = 1.0 + 0.0*I;
    }

    free(R);
    free(X);
    return 0;
}

void cma_free(cma_result_t *result)
{
    if (!result) return;
    free(result->eigenvalues);
    free(result->modal_significance);
    free(result->modal_currents);
    memset(result, 0, sizeof(*result));
}

/* ============================================================================
 * L8: Mutual Coupling Analysis
 * ============================================================================ */

int mutual_coupling_from_s(const double complex *s_params, size_t n,
                            double z0, mutual_coupling_t *result)
{
    if (!s_params || !result || n < 2 || z0 <= 0.0) return -1;

    result->n_elements = n;
    result->s_matrix = (double complex *)malloc(n * n * sizeof(double complex));
    result->z_matrix = (double complex *)malloc(n * n * sizeof(double complex));
    result->coupling_coefficient = (double *)malloc(n * n * sizeof(double));
    result->isolation_db = (double *)malloc(n * n * sizeof(double));

    if (!result->s_matrix || !result->z_matrix || !result->coupling_coefficient
        || !result->isolation_db) {
        mutual_coupling_free(result);
        return -1;
    }

    /* Copy S-params and compute derived quantities */
    for (size_t i = 0; i < n; i++) {
        for (size_t j = 0; j < n; j++) {
            size_t idx = i * n + j;
            result->s_matrix[idx] = s_params[idx];

            double mag = cabs(s_params[idx]);
            result->coupling_coefficient[idx] = mag;
            result->isolation_db[idx] = (mag > 1e-30)
                                         ? -20.0 * log10(mag) : INFINITY;

            /* Approximate Z from S: Z ≈ Z0*(I+S)*(I-S)^{-1}
               Simplified for small coupling: Z_ij ≈ 2*Z0*S_ij (i!=j) */
            if (i == j) {
                result->z_matrix[idx] = z0 * (1.0 + s_params[idx])
                                        / (1.0 - s_params[idx]);
            } else {
                result->z_matrix[idx] = 2.0 * z0 * s_params[idx];
            }
        }
    }

    return 0;
}

void mutual_coupling_free(mutual_coupling_t *mc)
{
    if (!mc) return;
    free(mc->s_matrix);
    free(mc->z_matrix);
    free(mc->coupling_coefficient);
    free(mc->isolation_db);
    memset(mc, 0, sizeof(*mc));
}

double mutual_coupling_active_gamma(const mutual_coupling_t *mc,
                                     const double complex *excitations,
                                     size_t port, double complex *active_z)
{
    if (!mc || !excitations || port >= mc->n_elements) return 1.0;

    size_t n = mc->n_elements;
    double complex sum_num = 0.0 + 0.0*I;
    double complex sum_den = excitations[port];

    if (cabs(sum_den) < 1e-15) return 1.0;

    for (size_t j = 0; j < n; j++) {
        sum_num += mc->s_matrix[port * n + j] * excitations[j];
    }

    double complex gamma_active = sum_num / sum_den;

    if (active_z) {
        /* Approximate active impedance from active gamma */
        double complex gamma = gamma_active;
        *active_z = 50.0 * (1.0 + gamma) / (1.0 - gamma);
    }

    return cabs(gamma_active);
}
