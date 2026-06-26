/**
 * @file    boundary_value.c
 * @brief   Boundary value problem solutions — separation of variables,
 *          eigenfunction expansion, canonical problems.
 *
 * @details Implements analytical and semi-analytical solutions to boundary
 *          value problems in electrostatics:
 *          - Separation of variables in Cartesian, cylindrical, spherical coords
 *          - Fourier sine series for boundary data
 *          - Bessel function evaluation (J₀, J₁, Y₀)
 *          - Canonical: sphere in uniform field, dielectric sphere
 *          - Mean value theorem verification
 *
 * Knowledge covered:
 *   L3: Separation of variables, Fourier series, Bessel functions
 *   L4: Uniqueness theorem, mean value theorem
 *   L5: Eigenfunction expansion
 *   L6: Sphere in uniform field, dielectric sphere
 *
 * Reference: Jackson (1999), Ch.2-4
 *            Strauss (2008), Ch.6
 *            Abramowitz & Stegun, "Handbook of Mathematical Functions" (1964)
 */

#include "boundary_value.h"
#include "multipole.h"     /* for legendre_P */
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ─── L3: Fourier Sine Coefficients ───────────────────────────────────────── */

void fourier_sine_coefficients(const double *f, size_t N, double L,
                                size_t n_terms, double *b_n)
{
    if (!f || !b_n || N < 2 || L <= 0.0) return;

    double dx = L / (double)(N - 1);

    for (size_t n = 0; n < n_terms; n++) {
        double sum = 0.0;
        for (size_t i = 0; i < N; i++) {
            double x = (double)i * dx;
            double w = (i == 0 || i == N - 1) ? 0.5 : 1.0;  /* trapezoidal */
            sum += w * f[i] * sin(M_PI * (double)(n + 1) * x / L);
        }
        b_n[n] = 2.0 * sum * dx / L;
    }
}

/* ─── L3: Laplace in 2D Rectangular Region ─────────────────────────────────── */

int bvp_laplace_rectangular_2d(ScalarField2D *field,
                                const double *bottom,
                                const double *top,
                                const double *left,
                                const double *right,
                                size_t n_terms)
{
    if (!field || !field->values) return -1;
    if (field->nx < 3 || field->ny < 3) return -1;

    size_t nx = field->nx, ny = field->ny;
    double Lx = field->dx * (double)(nx - 1);
    double Ly = field->dy * (double)(ny - 1);

    /* For a rectangular domain, the solution is:
       V(x,y) = Σ C_n·sin(nπx/Lx)·sinh(nπy/Lx)/sinh(nπLy/Lx)
              + Σ D_n·sin(nπx/Lx)·sinh(nπ(Ly-y)/Lx)/sinh(nπLy/Lx) */

    /* Compute Fourier coefficients for bottom and top boundaries */
    double *C_n = (double*)malloc(n_terms * sizeof(double));
    double *D_n = (double*)malloc(n_terms * sizeof(double));
    if (!C_n || !D_n) {
        free(C_n); free(D_n);
        return -1;
    }

    /* Bottom boundary: f_bottom(x) → D_n (from sinh(nπ(Ly-y)/Lx) terms,
       at y=0, sinh(nπLy/Lx) → amplitude D_n) */
    fourier_sine_coefficients(bottom, nx, Lx, n_terms, D_n);

    /* Top boundary: f_top(x) → C_n */
    fourier_sine_coefficients(top, nx, Lx, n_terms, C_n);

    /* Evaluate sum at each grid point */
    for (size_t j = 0; j < ny; j++) {
        double y = (double)j * field->dy;
        for (size_t i = 0; i < nx; i++) {
            double x = (double)i * field->dx;
            size_t idx = i + j * nx;
            double sum = 0.0;

            for (size_t n = 0; n < n_terms; n++) {
                double k_n = M_PI * (double)(n + 1) / Lx;
                double sin_val = sin(k_n * x);
                double sinh_inv = 1.0 / sinh(k_n * Ly);

                /* Contribution from top (C_n) and bottom (D_n) */
                double term_top = C_n[n] * sin_val * sinh(k_n * y) * sinh_inv;
                double term_bottom = D_n[n] * sin_val * sinh(k_n * (Ly - y)) * sinh_inv;

                sum += term_top + term_bottom;
            }

            field->values[idx] = sum;
        }
    }

    /* Apply left/right boundary corrections (these edges should be satisfied
       by the Fourier series, but numerical truncation may leave small errors) */
    for (size_t j = 0; j < ny; j++) {
        field->values[0 + j * nx] = (left ? left[j] : field->values[0 + j * nx]);
        field->values[(nx - 1) + j * nx] = (right ? right[j] : field->values[(nx - 1) + j * nx]);
    }

    free(C_n);
    free(D_n);
    return 0;
}

/* ─── L3: Bessel Functions ────────────────────────────────────────────────── */

double bessel_J0(double x)
{
    /* Series expansion: J₀(x) = Σ_{k=0}^∞ (-1)^k·(x/2)^{2k} / (k!)² */
    if (fabs(x) < 1e-10) return 1.0;

    double sum = 0.0;
    double term = 1.0;
    double x2 = (x / 2.0) * (x / 2.0);

    for (int k = 0; k < 50; k++) {
        sum += term;
        term *= -x2 / ((double)(k + 1) * (double)(k + 1));
        if (fabs(term) < 1e-16 * fabs(sum)) break;
    }
    return sum;
}

double bessel_J1(double x)
{
    /* Series: J₁(x) = (x/2)·Σ_{k=0}^∞ (-1)^k·(x/2)^{2k} / [k!·(k+1)!] */
    if (fabs(x) < 1e-10) return 0.0;

    double sum = 0.0;
    double term = 1.0;
    double x2 = (x / 2.0) * (x / 2.0);

    for (int k = 0; k < 50; k++) {
        term = (k == 0) ? 1.0 : term * (-x2) / ((double)k * (double)(k + 1));
        sum += term;
        if (k > 0 && fabs(term) < 1e-16 * fabs(sum)) break;
    }
    return (x / 2.0) * sum;
}

double bessel_Y0(double x)
{
    /* Y₀(x) ≈ (2/π)·[ln(x/2) + γ]·J₀(x) - (2/π)·Σ_{k=0} H_k·term_k */
    if (x <= 0.0) return -INFINITY;

    if (x < 3.0) {
        /* Small x expansion */
        double gamma = 0.5772156649015328606;  /* Euler-Mascheroni constant */
        double J0x = bessel_J0(x);

        double sum = 0.0;
        double x2 = (x / 2.0) * (x / 2.0);
        double term = 1.0;
        double Hk = 0.0;  /* harmonic numbers */

        for (int k = 0; k < 30; k++) {
            if (k > 0) {
                Hk += 1.0 / (double)k;
                term *= -x2 / ((double)k * (double)k);
            }
            sum += Hk * term;
            if (k > 0 && fabs(term) < 1e-15) break;
        }

        return (2.0 / M_PI) * (log(x / 2.0) + gamma) * J0x - (2.0 / M_PI) * sum;
    } else {
        /* Asymptotic form for large x: Y₀(x) ~ √(2/πx)·sin(x - π/4) */
        double a0 = 1.0;
        double a1 = -0.125;

        double theta = x - M_PI / 4.0;
        double sqrt_factor = sqrt(2.0 / (M_PI * x));
        return sqrt_factor * (a0 * sin(theta) + a1 * cos(theta) / x);
    }
}

/* ─── L3: Laplace in Cylindrical Coordinates ──────────────────────────────── */

int bvp_laplace_cylindrical_symmetric(ScalarField2D *field_2d,
                                       size_t n_terms)
{
    if (!field_2d || !field_2d->values) return -1;
    if (field_2d->nx < 3 || field_2d->ny < 3) return -1;

    /* For a cylindrical problem with azimuthal symmetry:
       V(ρ,z) = Σ_{n=1} [A_n·e^{k_n z} + B_n·e^{-k_n z}]·J₀(k_n ρ)

       The specific coefficients depend on the boundary conditions
       at z = 0 and z = z_max. This function initializes a sample
       solution for a cylindrical capacitor geometry. */

    size_t n_rho = field_2d->nx;  /* x-axis maps to ρ */
    size_t n_z = field_2d->ny;    /* y-axis maps to z */

    /* For demonstration: set a mode solution with J₀(kρ)·sinh(kz) */
    for (size_t j = 0; j < n_z; j++) {
        double z = (double)j * field_2d->dy;
        for (size_t i = 0; i < n_rho; i++) {
            double rho = (double)i * field_2d->dx + 1e-6;
            size_t idx = i + j * n_rho;
            double sum = 0.0;

            /* Sum over modes */
            for (size_t n = 0; n < n_terms; n++) {
                double k_n = (double)(n + 1) * M_PI / field_2d->dy;
                double J0 = bessel_J0(k_n * rho);
                sum += J0 * sinh(k_n * z) / (double)(n + 1);
            }

            field_2d->values[idx] = sum;
        }
    }

    return 0;
}

/* ─── L3: Laplace in Spherical Coordinates ────────────────────────────────── */

void bvp_laplace_spherical_symmetric(const double *r_values,
                                      const double *theta_values,
                                      size_t Nr, size_t Nt,
                                      const double *A_coeffs,
                                      const double *B_coeffs,
                                      size_t n_terms,
                                      double *V)
{
    if (!r_values || !theta_values || !V) return;
    if (Nr == 0 || Nt == 0 || n_terms == 0) return;

    for (size_t ir = 0; ir < Nr; ir++) {
        double r = r_values[ir];
        for (size_t it = 0; it < Nt; it++) {
            double theta = theta_values[it];
            double sum = 0.0;
            double cos_theta = cos(theta);

            for (size_t ell = 0; ell < n_terms; ell++) {
                double P_ell = legendre_P((int)ell, cos_theta);
                double A = A_coeffs ? A_coeffs[ell] : 0.0;
                double B = B_coeffs ? B_coeffs[ell] : 0.0;

                /* V(r,θ) = Σ [A_ℓ·r^ℓ + B_ℓ·r^{-(ℓ+1)}]·P_ℓ(cos θ) */
                sum += (A * pow(r, (double)ell) + B * pow(r, -((double)ell + 1.0))) * P_ell;
            }

            V[ir + it * Nr] = sum;
        }
    }
}

/* ─── L6: Sphere in Uniform Electric Field ────────────────────────────────── */

double sphere_in_uniform_field_potential(double radius, double E0,
                                          double epsilon_r,
                                          double r, double theta)
{
    (void)epsilon_r;  /* not needed for grounded conductor in vacuum */
    if (radius <= 0.0 || r < radius) return 0.0;

    /* V(r,θ) = -E₀·r·cos θ + E₀·a³·cos θ / r²  (grounded sphere) */
    double cos_theta = cos(theta);
    double dipole_term = radius * radius * radius * cos_theta / (r * r);
    double uniform_term = r * cos_theta;

    return -E0 * uniform_term + E0 * dipole_term;
}

ElectricField sphere_in_uniform_field_E(double radius, double E0,
                                         double r, double theta)
{
    ElectricField E;
    memset(&E, 0, sizeof(E));

    if (radius <= 0.0 || r < radius) return E;

    double cos_theta = cos(theta);
    double sin_theta = sin(theta);
    double a3_r3 = pow(radius / r, 3.0);

    /* E_r(r,θ) = E₀·cos θ · (1 + 2a³/r³)
       E_θ(r,θ) = -E₀·sin θ · (1 - a³/r³) */
    double Er = E0 * cos_theta * (1.0 + 2.0 * a3_r3);
    double Etheta = -E0 * sin_theta * (1.0 - a3_r3);

    /* Convert spherical components to Cartesian:
       E_x = E_r·sin θ·cos φ + E_θ·cos θ·cos φ
       E_y = E_r·sin θ·sin φ + E_θ·cos θ·sin φ
       E_z = E_r·cos θ - E_θ·sin θ
       (Assume φ = 0 for azimuthal symmetry) */
    E.vector.x = Er * sin_theta + Etheta * cos_theta;
    E.vector.y = 0.0;  /* φ = 0 */
    E.vector.z = Er * cos_theta - Etheta * sin_theta;

    E.magnitude = sqrt(Er * Er + Etheta * Etheta);
    E.unit_direction = vec3_unit(E.vector);

    return E;
}

/* ─── L6: Dielectric Sphere in Uniform Field ──────────────────────────────── */

double dielectric_sphere_field_factor(double radius,
                                       double epsilon_in,
                                       double epsilon_out,
                                       double E0,
                                       int inside)
{
    (void)radius;   /* factor is independent of radius */
    if (epsilon_in <= 0.0 || epsilon_out <= 0.0) return 0.0;

    if (inside) {
        /* Internal field: E_in = 3·ε_out/(ε_in + 2·ε_out) · E₀ */
        return 3.0 * epsilon_out / (epsilon_in + 2.0 * epsilon_out);
    } else {
        /* External field enhancement at the sphere surface is related
           to the induced dipole moment. Return the dipole moment factor:
           p_factor = (ε_in - ε_out)/(ε_in + 2·ε_out) · a³·E₀ */
        (void)E0;
        return (epsilon_in - epsilon_out) / (epsilon_in + 2.0 * epsilon_out);
    }
}

/* ─── L2: Mean Value Theorem Check ────────────────────────────────────────── */

double mean_value_theorem_check(const ScalarField3D *field_3d,
                                 Vec3 center, int radius)
{
    if (!field_3d || !field_3d->values) return -1.0;
    if (radius <= 0) return -1.0;

    size_t cx = (size_t)center.x;
    size_t cy = (size_t)center.y;
    size_t cz = (size_t)center.z;

    if (cx >= field_3d->nx || cy >= field_3d->ny || cz >= field_3d->nz)
        return -1.0;

    double center_val = field_3d->values[cx + cy * field_3d->nx
                                         + cz * field_3d->nx * field_3d->ny];

    /* Average over a cubic shell approximating a sphere */
    double sum = 0.0;
    size_t count = 0;
    int r = radius;

    for (int di = -r; di <= r; di++) {
        for (int dj = -r; dj <= r; dj++) {
            for (int dk = -r; dk <= r; dk++) {
                double dist = sqrt((double)(di * di + dj * dj + dk * dk));
                if (fabs(dist - (double)r) < 1.0) {
                    int nx_i = (int)cx + di;
                    int ny_i = (int)cy + dj;
                    int nz_i = (int)cz + dk;
                    if (nx_i >= 0 && nx_i < (int)field_3d->nx &&
                        ny_i >= 0 && ny_i < (int)field_3d->ny &&
                        nz_i >= 0 && nz_i < (int)field_3d->nz) {
                        sum += field_3d->values[(size_t)nx_i
                               + (size_t)ny_i * field_3d->nx
                               + (size_t)nz_i * field_3d->nx * field_3d->ny];
                        count++;
                    }
                }
            }
        }
    }

    if (count == 0) return -1.0;
    return fabs(center_val - sum / (double)count);
}

/* ─── L5: Laplacian Eigenvalues / Eigenfunctions ──────────────────────────── */

double* laplacian_eigenvalues_2d(double Lx, double Ly,
                                  size_t m_max, size_t n_max)
{
    if (Lx <= 0.0 || Ly <= 0.0 || m_max == 0 || n_max == 0) return NULL;

    double *lambda = (double*)malloc(m_max * n_max * sizeof(double));
    if (!lambda) return NULL;

    for (size_t m = 0; m < m_max; m++) {
        for (size_t n = 0; n < n_max; n++) {
            double km = M_PI * (double)(m + 1) / Lx;
            double kn = M_PI * (double)(n + 1) / Ly;
            lambda[m + n * m_max] = km * km + kn * kn;
        }
    }
    return lambda;
}

double laplacian_eigenfunction_2d(size_t m, size_t n,
                                   double x, double y,
                                   double Lx, double Ly)
{
    if (Lx <= 0.0 || Ly <= 0.0) return 0.0;
    if (x < 0.0 || x > Lx || y < 0.0 || y > Ly) return 0.0;

    return sin(M_PI * (double)(m + 1) * x / Lx)
         * sin(M_PI * (double)(n + 1) * y / Ly);
}
