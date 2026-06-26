/**
 * @file    green_functions.c
 * @brief   Green's functions for static field problems — free-space,
 *          Dirichlet, Neumann, reciprocity theorem, convolution.
 *
 * @details Implements the Green's function formalism for solving Poisson's
 *          equation in electrostatics:
 *          - 3D and 2D free-space Green's functions
 *          - Dirichlet Green's functions for sphere and half-space
 *          - Neumann Green's function for half-space
 *          - Reciprocity theorem verification
 *          - Green's function convolution for potential and field
 *
 * Knowledge covered:
 *   L3: Green's function definition, Dirac delta, convolution
 *   L4: Reciprocity theorem
 *   L5: Green's function for canonical geometries
 *   L6: Dirichlet and Neumann boundary value problems
 *
 * Reference: Jackson (1999), Ch.1-3
 *            Duffy (2015)
 */

#include "green_functions.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ─── L3: 3D Free-Space Green's Function ──────────────────────────────────── */

double green_function_3d_free(Vec3 r, Vec3 r_prime)
{
    double dist = vec3_distance(r, r_prime);
    if (dist < 1e-20) return 1e20;  /* singular at r = r', return large value */

    return 1.0 / (4.0 * M_PI * EPSILON_0 * dist);
}

/* ─── L3: 2D Free-Space Green's Function ──────────────────────────────────── */

double green_function_2d_free(Vec3 rho, Vec3 rho_prime, double L0)
{
    /* Use x,y components only */
    double dx = rho.x - rho_prime.x;
    double dy = rho.y - rho_prime.y;
    double dist = sqrt(dx * dx + dy * dy);

    if (dist < 1e-20) {
        /* Regularized: G(0) = -ln(ε/L₀)/(2πε₀) where ε is a small cutoff */
        return -log(1e-10 / L0) / (2.0 * M_PI * EPSILON_0);
    }

    if (L0 <= 0.0) L0 = 1.0;  /* default reference length */
    return -log(dist / L0) / (2.0 * M_PI * EPSILON_0);
}

/* ─── L3: Gradient of 3D Free-Space Green's Function ──────────────────────── */

Vec3 green_function_3d_gradient(Vec3 r, Vec3 r_prime)
{
    Vec3 grad = {0.0, 0.0, 0.0};
    double dx = r.x - r_prime.x;
    double dy = r.y - r_prime.y;
    double dz = r.z - r_prime.z;
    double dist = sqrt(dx * dx + dy * dy + dz * dz);

    if (dist < 1e-20) return grad;

    double factor = -1.0 / (4.0 * M_PI * EPSILON_0 * dist * dist * dist);
    grad.x = factor * dx;
    grad.y = factor * dy;
    grad.z = factor * dz;

    return grad;
}

/* ─── L6: Dirichlet Green's Function — Grounded Sphere ────────────────────── */

double green_function_dirichlet_sphere(Vec3 r, Vec3 r_prime,
                                        double sphere_radius)
{
    if (sphere_radius <= 0.0) return 0.0;

    double rp_mag = vec3_magnitude(r_prime);

    /* Direct term: 1/(4πε₀)·1/|r - r'| */
    double direct = 1.0 / vec3_distance(r, r_prime);

    /* Image term: -(a/r') / |r - (a²/r'²)·r'| */
    Vec3 image_pos = vec3_scale(r_prime, sphere_radius * sphere_radius
                                / (rp_mag * rp_mag));
    double image_dist = vec3_distance(r, image_pos);

    double image = -(sphere_radius / rp_mag) / image_dist;

    return (direct + image) / (4.0 * M_PI * EPSILON_0);
}

double green_function_dirichlet_sphere_normal(Vec3 r, Vec3 r_prime,
                                               double sphere_radius)
{
    /* ∂G_D/∂n' at |r'| = a, where n' points inward toward sphere center
       (outward from the exterior region).

       For the Dirichlet Green's function of a sphere:
       ∂G_D/∂n'|_{r'=a} = -(r² - a²)/(4πε₀·a·|r - r'|³)

       where r = |r|, a = sphere_radius.
    */
    double r_mag = vec3_magnitude(r);
    double a = sphere_radius;
    double dist = vec3_distance(r, r_prime);

    if (dist < 1e-20) return 0.0;

    double numerator = -(r_mag * r_mag - a * a);
    double denominator = 4.0 * M_PI * EPSILON_0 * a * dist * dist * dist;

    return numerator / denominator;
}

/* ─── L6: Dirichlet Green's Function — Grounded Half-Plane ────────────────── */

double green_function_dirichlet_plane(Vec3 r, Vec3 r_prime)
{
    /* G_D(r, r') = (1/4πε₀)·[1/|r - r'| - 1/|r - r''|]
       where r'' = (x', y', -z') */

    double direct = 1.0 / vec3_distance(r, r_prime);

    Vec3 image_pt = {r_prime.x, r_prime.y, -r_prime.z};
    double image = 1.0 / vec3_distance(r, image_pt);

    return (direct - image) / (4.0 * M_PI * EPSILON_0);
}

/* ─── L6: Neumann Green's Function — Half-Space ───────────────────────────── */

double green_function_neumann_plane(Vec3 r, Vec3 r_prime)
{
    /* G_N(r, r') = (1/4πε₀)·[1/|r - r'| + 1/|r - r''|]
       Same sign for image (Neumann → ∂G/∂n = 0) */

    double direct = 1.0 / vec3_distance(r, r_prime);

    Vec3 image_pt = {r_prime.x, r_prime.y, -r_prime.z};
    double image = 1.0 / vec3_distance(r, image_pt);

    return (direct + image) / (4.0 * M_PI * EPSILON_0);
}

/* ─── L4: Reciprocity Theorem ─────────────────────────────────────────────── */

double reciprocity_theorem_check(const PointCharge *charges1, size_t N1,
                                  const PointCharge *charges2, size_t N2,
                                  double epsilon_r)
{
    if (!charges1 || !charges2 || N1 == 0 || N2 == 0 || epsilon_r <= 0.0)
        return -1.0;

    double factor = 1.0 / (4.0 * M_PI * EPSILON_0 * epsilon_r);

    /* ∫ ρ₁·V₂ d³r = Σ_i q1_i · V₂(r1_i)
       V₂(r) = Σ_j q2_j / (4πε₀·|r - r2_j|) */
    double integral1 = 0.0;
    for (size_t i = 0; i < N1; i++) {
        double V2_at_i = 0.0;
        for (size_t j = 0; j < N2; j++) {
            double r_ij = vec3_distance(charges1[i].position,
                                         charges2[j].position);
            if (r_ij < 1e-20) continue;
            V2_at_i += charges2[j].charge / r_ij;
        }
        integral1 += charges1[i].charge * V2_at_i;
    }
    integral1 *= factor;

    /* ∫ ρ₂·V₁ d³r = Σ_j q2_j · V₁(r2_j) */
    double integral2 = 0.0;
    for (size_t j = 0; j < N2; j++) {
        double V1_at_j = 0.0;
        for (size_t i = 0; i < N1; i++) {
            double r_ji = vec3_distance(charges2[j].position,
                                         charges1[i].position);
            if (r_ji < 1e-20) continue;
            V1_at_j += charges1[i].charge / r_ji;
        }
        integral2 += charges2[j].charge * V1_at_j;
    }
    integral2 *= factor;

    return fabs(integral1 - integral2);
}

/* ─── L3: Green's Function Convolution ────────────────────────────────────── */

void green_convolution_3d(const ChargeDistribution *dist,
                           double epsilon_r,
                           double *V)
{
    if (!dist || !dist->rho || !V || epsilon_r <= 0.0) return;
    if (dist->nx == 0 || dist->ny == 0 || dist->nz == 0) return;

    double dV_cell = dist->dx * dist->dy * dist->dz;
    double factor = 1.0 / (4.0 * M_PI * EPSILON_0 * epsilon_r);

    size_t total = dist->nx * dist->ny * dist->nz;

    for (size_t ip = 0; ip < total; ip++) {
        /* Field point coordinates */
        size_t iz = ip / (dist->nx * dist->ny);
        size_t iy = (ip - iz * dist->nx * dist->ny) / dist->nx;
        size_t ix = ip - iz * dist->nx * dist->ny - iy * dist->nx;

        double xf = dist->origin.x + (ix + 0.5) * dist->dx;
        double yf = dist->origin.y + (iy + 0.5) * dist->dy;
        double zf = dist->origin.z + (iz + 0.5) * dist->dz;

        double sum = 0.0;

        for (size_t jp = 0; jp < total; jp++) {
            size_t jz = jp / (dist->nx * dist->ny);
            size_t jy = (jp - jz * dist->nx * dist->ny) / dist->nx;
            size_t jx = jp - jz * dist->nx * dist->ny - jy * dist->nx;

            double rho_val = dist->rho[jp];
            if (fabs(rho_val) < 1e-30) continue;

            double xs = dist->origin.x + (jx + 0.5) * dist->dx;
            double ys = dist->origin.y + (jy + 0.5) * dist->dy;
            double zs = dist->origin.z + (jz + 0.5) * dist->dz;

            double dx = xf - xs;
            double dy = yf - ys;
            double dz = zf - zs;
            double r = sqrt(dx * dx + dy * dy + dz * dz);
            if (r < 1e-20) continue;

            sum += rho_val * dV_cell / r;
        }

        V[ip] = factor * sum;
    }
}

void green_field_evaluation(const ChargeDistribution *dist,
                             const Vec3 *field_pts, size_t M,
                             double epsilon_r,
                             ElectricField *E_out)
{
    if (!dist || !dist->rho || !field_pts || !E_out || epsilon_r <= 0.0)
        return;

    double dV = dist->dx * dist->dy * dist->dz;
    double factor = 1.0 / (4.0 * M_PI * EPSILON_0 * epsilon_r);

    for (size_t m = 0; m < M; m++) {
        Vec3 fp = field_pts[m];
        Vec3 E_sum = {0.0, 0.0, 0.0};

        for (size_t iz = 0; iz < dist->nz; iz++) {
            double zs = dist->origin.z + (iz + 0.5) * dist->dz;
            for (size_t iy = 0; iy < dist->ny; iy++) {
                double ys = dist->origin.y + (iy + 0.5) * dist->dy;
                for (size_t ix = 0; ix < dist->nx; ix++) {
                    double xs = dist->origin.x + (ix + 0.5) * dist->dx;
                    size_t idx = ix + iy * dist->nx + iz * dist->nx * dist->ny;
                    double rho_val = dist->rho[idx];
                    if (fabs(rho_val) < 1e-30) continue;

                    double dx = fp.x - xs;
                    double dy = fp.y - ys;
                    double dz = fp.z - zs;
                    double r = sqrt(dx * dx + dy * dy + dz * dz);
                    if (r < 1e-20) continue;

                    /* E contribution = factor · ρ·dV · r̂ / r² */
                    double contrib = factor * rho_val * dV / (r * r * r);
                    E_sum.x += contrib * dx;
                    E_sum.y += contrib * dy;
                    E_sum.z += contrib * dz;
                }
            }
        }

        E_out[m].vector = E_sum;
        E_out[m].magnitude = vec3_magnitude(E_sum);
        E_out[m].unit_direction = vec3_unit(E_sum);
    }
}
