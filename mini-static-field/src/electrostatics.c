/**
 * @file    electrostatics.c
 * @brief   Electrostatics implementations — Coulomb, Gauss, method of images,
 *          capacitance, energy, boundary value problems.
 *
 * @details Complete implementation of electrostatic theory covering:
 *          - Coulomb's law for point, volume, and surface charges
 *          - Gauss's law verification
 *          - Method of images for plane and sphere
 *          - Capacitance of canonical geometries
 *          - Electrostatic energy and forces
 *          - Finite difference solution of Laplace/Poisson equations
 *
 * Knowledge covered:
 *   L1: E, V, D, ε, C, charge density types
 *   L2: Superposition, image charges, boundary conditions
 *   L3: Green's function (1/r kernel), Poisson/Laplace equations
 *   L4: Coulomb's law, Gauss's law, uniqueness theorem
 *   L5: Relaxation methods (Jacobi, Gauss-Seidel, SOR)
 *   L6: Point charge above plane, spherical capacitor, dipole field
 *
 * Reference: Ulaby & Ravaioli (2015), Ch.3-4
 *            Jackson (1999), Ch.1-2
 *            Griffiths (2017), Ch.2-3
 */

#include "electrostatics.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ─── Internal Helpers ────────────────────────────────────────────────────── */

static double coulomb_factor(double epsilon_r) {
    /* 1 / (4π·ε₀·ε_r) */
    double denom = 4.0 * M_PI * EPSILON_0 * epsilon_r;
    return (denom > 1e-30) ? (1.0 / denom) : 0.0;
}

/* ─── L4: Coulomb's Law — Single Point Charge ──────────────────────────────── */

ElectricField coulomb_field_point(const PointCharge *charge,
                                   Vec3 field_pt,
                                   double epsilon_r)
{
    ElectricField E;
    memset(&E, 0, sizeof(E));

    if (!charge || epsilon_r <= 0.0) return E;

    double dx = field_pt.x - charge->position.x;
    double dy = field_pt.y - charge->position.y;
    double dz = field_pt.z - charge->position.z;
    double r = sqrt(dx * dx + dy * dy + dz * dz);

    if (r < 1e-20) {
        /* Field diverges at the charge location; return zero as safe default */
        return E;
    }

    double kq_r3 = coulomb_factor(epsilon_r) * charge->charge / (r * r * r);
    E.vector.x = kq_r3 * dx;
    E.vector.y = kq_r3 * dy;
    E.vector.z = kq_r3 * dz;
    E.magnitude = fabs(kq_r3) * r;  /* = |kq|/r² */
    E.unit_direction = vec3_unit(E.vector);

    return E;
}

double coulomb_potential_point(const PointCharge *charge,
                                Vec3 field_pt,
                                double epsilon_r)
{
    if (!charge || epsilon_r <= 0.0) return 0.0;

    double r = vec3_distance(field_pt, charge->position);
    if (r < 1e-20) return 0.0;  /* avoid infinity */

    return coulomb_factor(epsilon_r) * charge->charge / r;
}

/* ─── L2: Superposition — Multiple Point Charges ──────────────────────────── */

ElectricField coulomb_field_multi(const PointCharge *charges,
                                   size_t N,
                                   Vec3 field_pt,
                                   double epsilon_r)
{
    ElectricField E;
    memset(&E, 0, sizeof(E));

    if (!charges || N == 0 || epsilon_r <= 0.0) return E;

    double factor = coulomb_factor(epsilon_r);

    for (size_t i = 0; i < N; i++) {
        double dx = field_pt.x - charges[i].position.x;
        double dy = field_pt.y - charges[i].position.y;
        double dz = field_pt.z - charges[i].position.z;
        double r = sqrt(dx * dx + dy * dy + dz * dz);
        if (r < 1e-20) continue;

        double q_r3 = charges[i].charge / (r * r * r);
        E.vector.x += factor * q_r3 * dx;
        E.vector.y += factor * q_r3 * dy;
        E.vector.z += factor * q_r3 * dz;
    }

    E.magnitude = vec3_magnitude(E.vector);
    E.unit_direction = vec3_unit(E.vector);
    return E;
}

double coulomb_potential_multi(const PointCharge *charges,
                                size_t N,
                                Vec3 field_pt,
                                double epsilon_r)
{
    if (!charges || N == 0 || epsilon_r <= 0.0) return 0.0;

    double V = 0.0;
    double factor = coulomb_factor(epsilon_r);

    for (size_t i = 0; i < N; i++) {
        double r = vec3_distance(field_pt, charges[i].position);
        if (r < 1e-20) continue;
        V += factor * charges[i].charge / r;
    }
    return V;
}

/* ─── Volume Charge Distribution ──────────────────────────────────────────── */

ElectricField coulomb_field_volume(const ChargeDistribution *dist,
                                    Vec3 field_pt,
                                    double epsilon_r)
{
    ElectricField E;
    memset(&E, 0, sizeof(E));

    if (!dist || !dist->rho || epsilon_r <= 0.0) return E;
    if (dist->nx == 0 || dist->ny == 0 || dist->nz == 0) return E;

    double factor = coulomb_factor(epsilon_r);
    double dV = dist->dx * dist->dy * dist->dz;

    for (size_t iz = 0; iz < dist->nz; iz++) {
        double z_src = dist->origin.z + (iz + 0.5) * dist->dz;
        for (size_t iy = 0; iy < dist->ny; iy++) {
            double y_src = dist->origin.y + (iy + 0.5) * dist->dy;
            for (size_t ix = 0; ix < dist->nx; ix++) {
                double x_src = dist->origin.x + (ix + 0.5) * dist->dx;
                size_t idx = ix + iy * dist->nx + iz * dist->nx * dist->ny;
                double rho_val = dist->rho[idx];
                if (fabs(rho_val) < 1e-30) continue;

                double dx = field_pt.x - x_src;
                double dy = field_pt.y - y_src;
                double dz = field_pt.z - z_src;
                double r = sqrt(dx * dx + dy * dy + dz * dz);
                if (r < 1e-20) continue;

                double contrib = factor * rho_val * dV / (r * r * r);
                E.vector.x += contrib * dx;
                E.vector.y += contrib * dy;
                E.vector.z += contrib * dz;
            }
        }
    }

    E.magnitude = vec3_magnitude(E.vector);
    E.unit_direction = vec3_unit(E.vector);
    return E;
}

double coulomb_potential_volume(const ChargeDistribution *dist,
                                 Vec3 field_pt,
                                 double epsilon_r)
{
    if (!dist || !dist->rho || epsilon_r <= 0.0) return 0.0;
    if (dist->nx == 0 || dist->ny == 0 || dist->nz == 0) return 0.0;

    double V = 0.0;
    double factor = coulomb_factor(epsilon_r);
    double dV = dist->dx * dist->dy * dist->dz;

    for (size_t iz = 0; iz < dist->nz; iz++) {
        double z_src = dist->origin.z + (iz + 0.5) * dist->dz;
        for (size_t iy = 0; iy < dist->ny; iy++) {
            double y_src = dist->origin.y + (iy + 0.5) * dist->dy;
            for (size_t ix = 0; ix < dist->nx; ix++) {
                double x_src = dist->origin.x + (ix + 0.5) * dist->dx;
                size_t idx = ix + iy * dist->nx + iz * dist->nx * dist->ny;
                double rho_val = dist->rho[idx];
                if (fabs(rho_val) < 1e-30) continue;

                double r = vec3_distance(field_pt,
                    (Vec3){x_src, y_src, z_src});
                if (r < 1e-20) continue;

                V += factor * rho_val * dV / r;
            }
        }
    }
    return V;
}

/* ─── L2: Electric Dipole ─────────────────────────────────────────────────── */

ElectricField dipole_field(const ElectricDipole *dipole,
                            Vec3 field_pt,
                            double epsilon_r)
{
    ElectricField E;
    memset(&E, 0, sizeof(E));

    if (!dipole || epsilon_r <= 0.0) return E;

    double dx = field_pt.x - dipole->position.x;
    double dy = field_pt.y - dipole->position.y;
    double dz = field_pt.z - dipole->position.z;
    double r = sqrt(dx * dx + dy * dy + dz * dz);

    if (r < 1e-20) return E;

    Vec3 r_vec = {dx, dy, dz};
    Vec3 r_hat = vec3_scale(r_vec, 1.0 / r);
    double p_dot_r = vec3_dot(dipole->moment, r_hat);

    /* E = (1/4πε)·[3(p·r̂)r̂ - p] / r³ */
    double factor = coulomb_factor(epsilon_r) / (r * r * r);

    E.vector.x = factor * (3.0 * p_dot_r * r_hat.x - dipole->moment.x);
    E.vector.y = factor * (3.0 * p_dot_r * r_hat.y - dipole->moment.y);
    E.vector.z = factor * (3.0 * p_dot_r * r_hat.z - dipole->moment.z);

    E.magnitude = vec3_magnitude(E.vector);
    E.unit_direction = vec3_unit(E.vector);
    return E;
}

double dipole_potential(const ElectricDipole *dipole,
                         Vec3 field_pt,
                         double epsilon_r)
{
    if (!dipole || epsilon_r <= 0.0) return 0.0;

    double dx = field_pt.x - dipole->position.x;
    double dy = field_pt.y - dipole->position.y;
    double dz = field_pt.z - dipole->position.z;
    double r = sqrt(dx * dx + dy * dy + dz * dz);

    if (r < 1e-20) return 0.0;

    Vec3 r_vec = {dx, dy, dz};
    Vec3 r_hat = vec3_scale(r_vec, 1.0 / r);
    double p_dot_r = vec3_dot(dipole->moment, r_hat);

    return coulomb_factor(epsilon_r) * p_dot_r / (r * r);
}

Vec3 dipole_torque(const ElectricDipole *dipole, const ElectricField *E_ext)
{
    Vec3 zero = {0.0, 0.0, 0.0};
    if (!dipole || !E_ext) return zero;
    return vec3_cross(dipole->moment, E_ext->vector);
}

double dipole_energy(const ElectricDipole *dipole, const ElectricField *E_ext)
{
    if (!dipole || !E_ext) return 0.0;
    return -vec3_dot(dipole->moment, E_ext->vector);
}

/* ─── L4: Gauss's Law Verification ────────────────────────────────────────── */

double gauss_law_check_sphere(const PointCharge *charge,
                               double radius,
                               double epsilon_r,
                               size_t num_samples)
{
    if (!charge || radius <= 0.0 || epsilon_r <= 0.0 || num_samples < 6)
        return -1.0;

    /* Sample the sphere surface evenly in (θ, φ) using Fibonacci lattice */
    double total_flux = 0.0;
    Vec3 center = charge->position;
    double golden_ratio = (1.0 + sqrt(5.0)) / 2.0;

    for (size_t i = 0; i < num_samples; i++) {
        /* Map i to spherical coordinates on sphere */
        double theta = acos(1.0 - 2.0 * ((double)i + 0.5) / (double)num_samples);
        double phi = 2.0 * M_PI * (double)i / golden_ratio;
        phi = fmod(phi, 2.0 * M_PI);

        /* Surface point */
        Vec3 surf_pt;
        surf_pt.x = center.x + radius * sin(theta) * cos(phi);
        surf_pt.y = center.y + radius * sin(theta) * sin(phi);
        surf_pt.z = center.z + radius * cos(theta);

        /* Electric field at this point (same as Coulomb) */
        ElectricField E = coulomb_field_point(charge, surf_pt, epsilon_r);

        /* D = ε₀·ε_r · E */
        double D_mag = EPSILON_0 * epsilon_r * E.magnitude;

        /* Normal component: D·r̂ (radial outward). D is radial for a central charge */
        Vec3 r_vec = vec3_from_to(center, surf_pt);
        Vec3 r_hat = vec3_unit(r_vec);
        double Dn = D_mag;  /* D is radial */
        /* Check sign: D should point outward if q>0, inward if q<0 */
        double dot_check = vec3_dot(E.vector, r_hat);
        if (dot_check < 0.0) Dn = -Dn;

        /* dA = 4πr²/N (area of each patch, approximate) */
        double dA = 4.0 * M_PI * radius * radius / (double)num_samples;
        total_flux += Dn * dA;
    }

    return fabs(total_flux - charge->charge);
}

double total_charge_volume(const ChargeDistribution *dist)
{
    if (!dist || !dist->rho) return 0.0;

    double Q = 0.0;
    double dV = dist->dx * dist->dy * dist->dz;

    for (size_t iz = 0; iz < dist->nz; iz++) {
        for (size_t iy = 0; iy < dist->ny; iy++) {
            for (size_t ix = 0; ix < dist->nx; ix++) {
                size_t idx = ix + iy * dist->nx + iz * dist->nx * dist->ny;
                Q += dist->rho[idx] * dV;
            }
        }
    }
    return Q;
}

/* ─── L6: Method of Images — Grounded Conducting Plane ───────────────────── */

ElectricField method_of_images_plane(const PointCharge *charge,
                                      const BoundaryPlane *plane,
                                      Vec3 field_pt,
                                      double epsilon_r)
{
    ElectricField E;
    memset(&E, 0, sizeof(E));

    if (!charge || !plane || epsilon_r <= 0.0) return E;

    /* Check field point is in valid half-space (above plane) */
    Vec3 to_pt = vec3_from_to(plane->point, field_pt);
    if (vec3_dot(to_pt, plane->normal) < -1e-12) {
        /* Field point below grounded plane → E = 0 */
        return E;
    }

    /* Real charge contribution */
    E = coulomb_field_point(charge, field_pt, epsilon_r);

    /* Image charge: reflect position across the plane */
    /* Distance from charge to plane along normal */
    Vec3 charge_offset = vec3_from_to(plane->point, charge->position);
    double dist_along_normal = vec3_dot(charge_offset, plane->normal);

    /* Image position: r_image = r_charge - 2·d·n̂ */
    PointCharge image;
    image.position.x = charge->position.x - 2.0 * dist_along_normal * plane->normal.x;
    image.position.y = charge->position.y - 2.0 * dist_along_normal * plane->normal.y;
    image.position.z = charge->position.z - 2.0 * dist_along_normal * plane->normal.z;
    image.charge = -charge->charge;  /* opposite sign for grounded conductor */

    ElectricField E_img = coulomb_field_point(&image, field_pt, epsilon_r);

    E.vector = vec3_add(E.vector, E_img.vector);
    E.magnitude = vec3_magnitude(E.vector);
    E.unit_direction = vec3_unit(E.vector);

    return E;
}

double induced_surface_charge_plane(const PointCharge *charge,
                                     const BoundaryPlane *plane,
                                     double rho,
                                     double epsilon_r)
{
    if (!charge || !plane || epsilon_r <= 0.0) return 0.0;

    /* Distance from charge to plane along normal */
    Vec3 charge_offset = vec3_from_to(plane->point, charge->position);
    double h = fabs(vec3_dot(charge_offset, plane->normal));

    if (h < 1e-20) return 0.0;

    /* σ(ρ) = -q·h / [2π·(ρ² + h²)^(3/2)] */
    double denom = 2.0 * M_PI * pow(rho * rho + h * h, 1.5);
    if (denom < 1e-30) return 0.0;

    return -charge->charge * h / denom;
}

/* ─── L6: Method of Images — Grounded Conducting Sphere ──────────────────── */

ElectricField method_of_images_sphere(const PointCharge *charge,
                                       const BoundarySphere *sphere,
                                       Vec3 field_pt,
                                       double epsilon_r)
{
    ElectricField E;
    memset(&E, 0, sizeof(E));

    if (!charge || !sphere || epsilon_r <= 0.0) return E;
    if (sphere->radius <= 0.0) return E;

    /* Distance of charge from sphere center */
    double d = vec3_distance(charge->position, sphere->center);
    if (d <= sphere->radius + 1e-12) {
        /* Charge must be outside the sphere */
        return E;
    }

    /* Check field point is outside sphere */
    double r_field = vec3_distance(field_pt, sphere->center);
    if (r_field < sphere->radius - 1e-12) return E;

    /* Image charge: q' = -q·a/d, at distance a²/d from center along same radial line */
    double a = sphere->radius;
    double q_prime = -charge->charge * a / d;
    double d_prime = a * a / d;

    /* Direction from sphere center to real charge */
    Vec3 dir = vec3_from_to(sphere->center, charge->position);
    Vec3 dir_unit = vec3_unit(dir);

    /* Image charge position */
    PointCharge image;
    image.position.x = sphere->center.x + d_prime * dir_unit.x;
    image.position.y = sphere->center.y + d_prime * dir_unit.y;
    image.position.z = sphere->center.z + d_prime * dir_unit.z;
    image.charge = q_prime;

    /* Also need a charge at the sphere center for total charge neutrality
       if sphere is isolated but grounded: q_center = -q' = q·a/d */
    PointCharge center_charge;
    center_charge.position = sphere->center;
    center_charge.charge = charge->charge * a / d;  /* for grounded sphere: total charge is -q' */

    /* Superposition of real + image + center charge */
    ElectricField E_real = coulomb_field_point(charge, field_pt, epsilon_r);
    ElectricField E_img = coulomb_field_point(&image, field_pt, epsilon_r);
    ElectricField E_center = coulomb_field_point(&center_charge, field_pt, epsilon_r);

    E.vector = vec3_add(vec3_add(E_real.vector, E_img.vector), E_center.vector);
    E.magnitude = vec3_magnitude(E.vector);
    E.unit_direction = vec3_unit(E.vector);

    return E;
}

/* ─── L6: Capacitance of Canonical Geometries ─────────────────────────────── */

double capacitance_parallel_plate(double area, double separation,
                                   double epsilon_r)
{
    if (area <= 0.0 || separation <= 0.0 || epsilon_r <= 0.0) return 0.0;
    return EPSILON_0 * epsilon_r * area / separation;
}

double capacitance_coaxial(double inner_radius, double outer_radius,
                            double length, double epsilon_r)
{
    if (inner_radius <= 0.0 || outer_radius <= inner_radius ||
        length <= 0.0 || epsilon_r <= 0.0) return 0.0;
    return 2.0 * M_PI * EPSILON_0 * epsilon_r * length / log(outer_radius / inner_radius);
}

double capacitance_spherical(double inner_radius, double outer_radius,
                              double epsilon_r)
{
    if (inner_radius <= 0.0 || outer_radius <= inner_radius || epsilon_r <= 0.0)
        return 0.0;
    return 4.0 * M_PI * EPSILON_0 * epsilon_r * inner_radius * outer_radius
           / (outer_radius - inner_radius);
}

double capacitance_isolated_sphere(double radius, double epsilon_r)
{
    if (radius <= 0.0 || epsilon_r <= 0.0) return 0.0;
    return 4.0 * M_PI * EPSILON_0 * epsilon_r * radius;
}

double capacitance_parallel_plate_fringing(double area, double separation,
                                            double epsilon_r)
{
    if (area <= 0.0 || separation <= 0.0 || epsilon_r <= 0.0) return 0.0;

    double C_ideal = capacitance_parallel_plate(area, separation, epsilon_r);
    double W = sqrt(area);  /* characteristic width */

    /* Palmer's fringing correction for square plates:
       C_eff/C_ideal ≈ 1 + (2d/πW)·[1 + ln(2πW/d)] */
    double ratio = separation / W;
    double correction = 1.0 + (2.0 * ratio / M_PI) * (1.0 + log(2.0 * M_PI / ratio));

    return C_ideal * correction;
}

/* ─── L3: Electrostatic Energy ────────────────────────────────────────────── */

double electrostatic_energy_capacitor(double capacitance, double voltage)
{
    if (capacitance <= 0.0) return 0.0;
    return 0.5 * capacitance * voltage * voltage;
}

double electrostatic_energy_density(const ElectricField *E, double epsilon_r)
{
    if (!E || epsilon_r <= 0.0) return 0.0;
    return 0.5 * EPSILON_0 * epsilon_r * E->magnitude * E->magnitude;
}

double electrostatic_energy_charges(const PointCharge *charges,
                                     size_t N, double epsilon_r)
{
    if (!charges || N < 2 || epsilon_r <= 0.0) return 0.0;

    double W = 0.0;
    double factor = coulomb_factor(epsilon_r);

    for (size_t i = 0; i < N; i++) {
        for (size_t j = i + 1; j < N; j++) {
            double r = vec3_distance(charges[i].position, charges[j].position);
            if (r < 1e-20) continue;
            W += factor * charges[i].charge * charges[j].charge / r;
        }
    }
    return W;
}

/* ─── L5: Boundary Value Problems — Finite Difference ─────────────────────── */

void bvp_set_dirichlet_boundary(ScalarField2D *field,
                                 double left_v, double right_v,
                                 double bottom_v, double top_v)
{
    if (!field || !field->values) return;
    size_t nx = field->nx, ny = field->ny;
    if (nx == 0 || ny == 0) return;

    /* Left edge (x=0) */
    for (size_t j = 0; j < ny; j++) {
        field->values[0 + j * nx] = left_v;
    }
    /* Right edge (x=x_max) */
    for (size_t j = 0; j < ny; j++) {
        field->values[(nx - 1) + j * nx] = right_v;
    }
    /* Bottom edge (y=0) */
    for (size_t i = 0; i < nx; i++) {
        field->values[i + 0 * nx] = bottom_v;
    }
    /* Top edge (y=y_max) */
    for (size_t i = 0; i < nx; i++) {
        field->values[i + (ny - 1) * nx] = top_v;
    }
}

void bvp_set_source_term(ScalarField2D *field,
                          const ScalarField2D *rho,
                          double epsilon_r)
{
    if (!field || !rho || !field->values || !rho->values) return;
    if (field->nx != rho->nx || field->ny != rho->ny) return;
    if (epsilon_r <= 0.0) return;

    double factor = -1.0 / (EPSILON_0 * epsilon_r);
    size_t total = field->nx * field->ny;
    for (size_t i = 0; i < total; i++) {
        field->values[i] = rho->values[i] * factor;
    }
}

double bvp_jacobi_step(const ScalarField2D *current, ScalarField2D *next)
{
    if (!current || !next || !current->values || !next->values) return 0.0;
    if (current->nx != next->nx || current->ny != next->ny) return 0.0;

    size_t nx = current->nx, ny = current->ny;
    if (nx < 3 || ny < 3) return 0.0;

    double max_change = 0.0;

    for (size_t j = 1; j < ny - 1; j++) {
        for (size_t i = 1; i < nx - 1; i++) {
            size_t idx = i + j * nx;
            double new_val = 0.25 * (current->values[(i+1) + j*nx] +
                                     current->values[(i-1) + j*nx] +
                                     current->values[i + (j+1)*nx] +
                                     current->values[i + (j-1)*nx]);
            next->values[idx] = new_val;
            double change = fabs(new_val - current->values[idx]);
            if (change > max_change) max_change = change;
        }
    }

    /* Copy boundary values */
    for (size_t j = 0; j < ny; j++) {
        next->values[0 + j*nx] = current->values[0 + j*nx];
        next->values[(nx-1) + j*nx] = current->values[(nx-1) + j*nx];
    }
    for (size_t i = 0; i < nx; i++) {
        next->values[i + 0*nx] = current->values[i + 0*nx];
        next->values[i + (ny-1)*nx] = current->values[i + (ny-1)*nx];
    }

    return max_change;
}

double bvp_gauss_seidel_step(ScalarField2D *field)
{
    if (!field || !field->values) return 0.0;
    size_t nx = field->nx, ny = field->ny;
    if (nx < 3 || ny < 3) return 0.0;

    double max_change = 0.0;

    for (size_t j = 1; j < ny - 1; j++) {
        for (size_t i = 1; i < nx - 1; i++) {
            size_t idx = i + j * nx;
            double old_val = field->values[idx];
            /* Use already-updated neighbors (Gauss-Seidel) */
            double new_val = 0.25 * (field->values[(i+1) + j*nx] +
                                     field->values[(i-1) + j*nx] +
                                     field->values[i + (j+1)*nx] +
                                     field->values[i + (j-1)*nx]);
            field->values[idx] = new_val;
            double change = fabs(new_val - old_val);
            if (change > max_change) max_change = change;
        }
    }

    return max_change;
}

size_t bvp_solve_sor(ScalarField2D *field, double omega,
                      size_t max_iters, double tolerance)
{
    if (!field || !field->values) return 0;
    size_t nx = field->nx, ny = field->ny;
    if (nx < 3 || ny < 3) return 0;

    size_t iter;
    for (iter = 0; iter < max_iters; iter++) {
        double max_change = 0.0;

        for (size_t j = 1; j < ny - 1; j++) {
            for (size_t i = 1; i < nx - 1; i++) {
                size_t idx = i + j * nx;
                double old_val = field->values[idx];
                double gs_val = 0.25 * (field->values[(i+1) + j*nx] +
                                        field->values[(i-1) + j*nx] +
                                        field->values[i + (j+1)*nx] +
                                        field->values[i + (j-1)*nx]);
                /* SOR: V_new = (1-ω)·V_old + ω·V_GS */
                double new_val = (1.0 - omega) * old_val + omega * gs_val;
                field->values[idx] = new_val;
                double change = fabs(new_val - old_val);
                if (change > max_change) max_change = change;
            }
        }

        if (max_change < tolerance) break;
    }

    return iter + 1;
}

size_t bvp_solve_poisson_sor(ScalarField2D *field,
                              const ScalarField2D *rho,
                              double epsilon_r,
                              double omega,
                              size_t max_iters,
                              double tolerance)
{
    if (!field || !rho || !field->values || !rho->values) return 0;
    size_t nx = field->nx, ny = field->ny;
    if (nx < 3 || ny < 3 || epsilon_r <= 0.0) return 0;

    double dx = field->dx, dy = field->dy;
    double h2_rho_factor = dx * dy / (4.0 * EPSILON_0 * epsilon_r);

    size_t iter;
    for (iter = 0; iter < max_iters; iter++) {
        double max_change = 0.0;

        for (size_t j = 1; j < ny - 1; j++) {
            for (size_t i = 1; i < nx - 1; i++) {
                size_t idx = i + j * nx;
                double old_val = field->values[idx];
                /* Poisson SOR: V_new = (1-ω)·V_old +
                   ω/4·(V_E + V_W + V_N + V_S + h²·ρ/ε) */
                double neighbor_sum = field->values[(i+1) + j*nx] +
                                      field->values[(i-1) + j*nx] +
                                      field->values[i + (j+1)*nx] +
                                      field->values[i + (j-1)*nx];
                double source = rho->values[idx] * h2_rho_factor;
                double gs_val = 0.25 * (neighbor_sum + source);
                double new_val = (1.0 - omega) * old_val + omega * gs_val;
                field->values[idx] = new_val;
                double change = fabs(new_val - old_val);
                if (change > max_change) max_change = change;
            }
        }

        if (max_change < tolerance) break;
    }

    return iter + 1;
}

void bvp_compute_electric_field(const ScalarField2D *potential,
                                 VectorField2D *E_field)
{
    if (!potential || !E_field || !potential->values || !E_field->vectors)
        return;
    scalar_field_gradient_2d(potential, E_field);

    /* E = -∇V */
    size_t total = potential->nx * potential->ny;
    for (size_t i = 0; i < total; i++) {
        E_field->vectors[i].x = -E_field->vectors[i].x;
        E_field->vectors[i].y = -E_field->vectors[i].y;
        E_field->vectors[i].z = -E_field->vectors[i].z;
    }
}

/* ─── L4: Uniqueness Verification ──────────────────────────────────────────── */

double uniqueness_verify(const ScalarField2D *sol1, const ScalarField2D *sol2)
{
    if (!sol1 || !sol2 || !sol1->values || !sol2->values) return -1.0;
    if (sol1->nx != sol2->nx || sol1->ny != sol2->ny) return -1.0;

    double max_diff = 0.0;
    size_t total = sol1->nx * sol1->ny;
    for (size_t i = 0; i < total; i++) {
        double diff = fabs(sol1->values[i] - sol2->values[i]);
        if (diff > max_diff) max_diff = diff;
    }
    return max_diff;
}

/* ─── Electrostatic Force ──────────────────────────────────────────────────── */

Vec3 coulomb_force(const PointCharge *q1, const PointCharge *q2,
                    double epsilon_r)
{
    Vec3 zero = {0.0, 0.0, 0.0};
    if (!q1 || !q2 || epsilon_r <= 0.0) return zero;

    double dx = q1->position.x - q2->position.x;
    double dy = q1->position.y - q2->position.y;
    double dz = q1->position.z - q2->position.z;
    double r = sqrt(dx * dx + dy * dy + dz * dz);

    if (r < 1e-20) return zero;

    double factor = coulomb_factor(epsilon_r) * q1->charge * q2->charge / (r * r * r);
    Vec3 F;
    F.x = factor * dx;
    F.y = factor * dy;
    F.z = factor * dz;
    return F;
}

Vec3 coulomb_force_multi(const PointCharge *test_charge,
                          const PointCharge *sources,
                          size_t N, double epsilon_r)
{
    Vec3 total_force = {0.0, 0.0, 0.0};
    if (!test_charge || !sources || N == 0 || epsilon_r <= 0.0)
        return total_force;

    for (size_t i = 0; i < N; i++) {
        Vec3 Fi = coulomb_force(test_charge, &sources[i], epsilon_r);
        total_force = vec3_add(total_force, Fi);
    }
    return total_force;
}
