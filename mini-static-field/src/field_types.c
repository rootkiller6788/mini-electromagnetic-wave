/**
 * @file    field_types.c
 * @brief   Core type implementations — vector operations, coordinate transforms,
 *          grid field memory management, and field arithmetic.
 *
 * @details Implements the fundamental mathematical operations on 3D vectors,
 *          coordinate system transformations (Cartesian ↔ spherical ↔ cylindrical),
 *          and memory management for scalar/vector field grids.
 *
 * Knowledge covered:
 *   L1: 3D vector operations (add, sub, scale, dot, cross, magnitude, unit)
 *   L3: Coordinate transformations, vector calculus operators
 *
 * Reference: Ulaby & Ravaioli (2015), Appendix A
 *            Arfken & Weber, "Mathematical Methods for Physicists" (2005), Ch.1-2
 */

#include "field_types.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ─── Safe Memory Allocation ──────────────────────────────────────────────── */

static void* safe_calloc(size_t n, size_t sz) {
    void *p = calloc(n, sz);
    if (!p && n > 0 && sz > 0) {
        fprintf(stderr, "field_types: calloc(%zu, %zu) failed\n", n, sz);
        abort();
    }
    return p;
}

/* ─── L3: Coordinate Transformations ──────────────────────────────────────── */

SphVec3 cartesian_to_spherical(Vec3 v)
{
    SphVec3 s;
    s.r = sqrt(v.x * v.x + v.y * v.y + v.z * v.z);
    if (s.r < 1e-20) {
        s.theta = 0.0;
        s.phi = 0.0;
    } else {
        s.theta = acos(v.z / s.r);
        s.phi = atan2(v.y, v.x);
    }
    return s;
}

Vec3 spherical_to_cartesian(SphVec3 v)
{
    Vec3 c;
    double sin_theta = sin(v.theta);
    c.x = v.r * sin_theta * cos(v.phi);
    c.y = v.r * sin_theta * sin(v.phi);
    c.z = v.r * cos(v.theta);
    return c;
}

CylVec3 cartesian_to_cylindrical(Vec3 v)
{
    CylVec3 c;
    c.rho = sqrt(v.x * v.x + v.y * v.y);
    c.phi = atan2(v.y, v.x);
    c.z = v.z;
    return c;
}

Vec3 cylindrical_to_cartesian(CylVec3 v)
{
    Vec3 c;
    c.x = v.rho * cos(v.phi);
    c.y = v.rho * sin(v.phi);
    c.z = v.z;
    return c;
}

/* ─── L1-L3: 3D Vector Operations ─────────────────────────────────────────── */

Vec3 vec3_add(Vec3 a, Vec3 b)
{
    Vec3 r;
    r.x = a.x + b.x;
    r.y = a.y + b.y;
    r.z = a.z + b.z;
    return r;
}

Vec3 vec3_sub(Vec3 a, Vec3 b)
{
    Vec3 r;
    r.x = a.x - b.x;
    r.y = a.y - b.y;
    r.z = a.z - b.z;
    return r;
}

Vec3 vec3_scale(Vec3 v, double s)
{
    Vec3 r;
    r.x = v.x * s;
    r.y = v.y * s;
    r.z = v.z * s;
    return r;
}

double vec3_dot(Vec3 a, Vec3 b)
{
    return a.x * b.x + a.y * b.y + a.z * b.z;
}

Vec3 vec3_cross(Vec3 a, Vec3 b)
{
    Vec3 r;
    r.x = a.y * b.z - a.z * b.y;
    r.y = a.z * b.x - a.x * b.z;
    r.z = a.x * b.y - a.y * b.x;
    return r;
}

double vec3_magnitude(Vec3 v)
{
    return sqrt(v.x * v.x + v.y * v.y + v.z * v.z);
}

Vec3 vec3_unit(Vec3 v)
{
    double mag = vec3_magnitude(v);
    Vec3 u = {0.0, 0.0, 0.0};
    if (mag > 1e-20) {
        u.x = v.x / mag;
        u.y = v.y / mag;
        u.z = v.z / mag;
    }
    return u;
}

double vec3_distance(Vec3 a, Vec3 b)
{
    double dx = a.x - b.x;
    double dy = a.y - b.y;
    double dz = a.z - b.z;
    return sqrt(dx * dx + dy * dy + dz * dz);
}

Vec3 vec3_from_to(Vec3 from, Vec3 to)
{
    Vec3 r;
    r.x = to.x - from.x;
    r.y = to.y - from.y;
    r.z = to.z - from.z;
    return r;
}

/* ─── L3: Vector Calculus on 2D Grid ──────────────────────────────────────── */

void scalar_field_gradient_2d(const ScalarField2D *field, VectorField2D *grad)
{
    if (!field || !grad || !field->values || !grad->vectors) return;
    if (field->nx != grad->nx || field->ny != grad->ny) return;
    if (field->nx < 3 || field->ny < 3) return;

    size_t nx = field->nx, ny = field->ny;
    double dx = field->dx, dy = field->dy;
    double inv_2dx = 0.5 / dx;
    double inv_2dy = 0.5 / dy;

    for (size_t j = 0; j < ny; j++) {
        for (size_t i = 0; i < nx; i++) {
            size_t idx = i + j * nx;
            /* Interior points: central difference */
            if (i > 0 && i < nx - 1 && j > 0 && j < ny - 1) {
                double dfdx = (field->values[(i+1) + j*nx] -
                               field->values[(i-1) + j*nx]) * inv_2dx;
                double dfdy = (field->values[i + (j+1)*nx] -
                               field->values[i + (j-1)*nx]) * inv_2dy;
                grad->vectors[idx].x = dfdx;
                grad->vectors[idx].y = dfdy;
                grad->vectors[idx].z = 0.0;
            } else {
                /* Boundary points: one-sided difference */
                if (i == 0 && nx > 1) {
                    grad->vectors[idx].x =
                        (field->values[1 + j*nx] - field->values[0 + j*nx]) / dx;
                } else if (i == nx - 1 && nx > 1) {
                    grad->vectors[idx].x =
                        (field->values[(nx-1) + j*nx] - field->values[(nx-2) + j*nx]) / dx;
                } else {
                    grad->vectors[idx].x = 0.0;
                }
                if (j == 0 && ny > 1) {
                    grad->vectors[idx].y =
                        (field->values[i + 1*nx] - field->values[i + 0*nx]) / dy;
                } else if (j == ny - 1 && ny > 1) {
                    grad->vectors[idx].y =
                        (field->values[i + (ny-1)*nx] - field->values[i + (ny-2)*nx]) / dy;
                } else {
                    grad->vectors[idx].y = 0.0;
                }
                grad->vectors[idx].z = 0.0;
            }
        }
    }
}

void vector_field_divergence_2d(const VectorField2D *field, ScalarField2D *divergence)
{
    if (!field || !divergence || !field->vectors || !divergence->values) return;
    if (field->nx != divergence->nx || field->ny != divergence->ny) return;
    if (field->nx < 3 || field->ny < 3) return;

    size_t nx = field->nx, ny = field->ny;
    double inv_2dx = 0.5 / field->dx;
    double inv_2dy = 0.5 / field->dy;

    for (size_t j = 1; j < ny - 1; j++) {
        for (size_t i = 1; i < nx - 1; i++) {
            size_t idx = i + j * nx;
            double dFxdx = (field->vectors[(i+1) + j*nx].x -
                            field->vectors[(i-1) + j*nx].x) * inv_2dx;
            double dFydy = (field->vectors[i + (j+1)*nx].y -
                            field->vectors[i + (j-1)*nx].y) * inv_2dy;
            divergence->values[idx] = dFxdx + dFydy;
        }
    }
    /* Set boundary divergence to zero */
    for (size_t j = 0; j < ny; j++) {
        divergence->values[0 + j*nx] = 0.0;
        divergence->values[(nx-1) + j*nx] = 0.0;
    }
    for (size_t i = 0; i < nx; i++) {
        divergence->values[i + 0*nx] = 0.0;
        divergence->values[i + (ny-1)*nx] = 0.0;
    }
}

void scalar_field_laplacian_2d(const ScalarField2D *field, ScalarField2D *laplacian)
{
    if (!field || !laplacian || !field->values || !laplacian->values) return;
    if (field->nx != laplacian->nx || field->ny != laplacian->ny) return;
    if (field->nx < 3 || field->ny < 3) return;

    size_t nx = field->nx, ny = field->ny;
    double dx = field->dx, dy = field->dy;
    double inv_dx2 = 1.0 / (dx * dx);
    double inv_dy2 = 1.0 / (dy * dy);

    for (size_t j = 1; j < ny - 1; j++) {
        for (size_t i = 1; i < nx - 1; i++) {
            size_t idx = i + j * nx;
            double d2fdx2 = (field->values[(i+1) + j*nx]
                             - 2.0 * field->values[i + j*nx]
                             + field->values[(i-1) + j*nx]) * inv_dx2;
            double d2fdy2 = (field->values[i + (j+1)*nx]
                             - 2.0 * field->values[i + j*nx]
                             + field->values[i + (j-1)*nx]) * inv_dy2;
            laplacian->values[idx] = d2fdx2 + d2fdy2;
        }
    }
    /* Boundary: set to zero (not meaningful without boundary data) */
    for (size_t j = 0; j < ny; j++) {
        laplacian->values[0 + j*nx] = 0.0;
        laplacian->values[(nx-1) + j*nx] = 0.0;
    }
    for (size_t i = 0; i < nx; i++) {
        laplacian->values[i + 0*nx] = 0.0;
        laplacian->values[i + (ny-1)*nx] = 0.0;
    }
}

/* ─── Memory Management for Grid Fields ───────────────────────────────────── */

void scalar_field2d_alloc(ScalarField2D *field, size_t nx, size_t ny)
{
    if (!field) return;
    memset(field, 0, sizeof(*field));
    field->nx = nx;
    field->ny = ny;
    field->values = (double*)safe_calloc(nx * ny, sizeof(double));
}

void scalar_field2d_free(ScalarField2D *field)
{
    if (field && field->values) {
        free(field->values);
        field->values = NULL;
        field->nx = field->ny = 0;
    }
}

void vector_field2d_alloc(VectorField2D *field, size_t nx, size_t ny)
{
    if (!field) return;
    memset(field, 0, sizeof(*field));
    field->nx = nx;
    field->ny = ny;
    field->vectors = (Vec3*)safe_calloc(nx * ny, sizeof(Vec3));
}

void vector_field2d_free(VectorField2D *field)
{
    if (field && field->vectors) {
        free(field->vectors);
        field->vectors = NULL;
        field->nx = field->ny = 0;
    }
}

void scalar_field3d_alloc(ScalarField3D *field, size_t nx, size_t ny, size_t nz)
{
    if (!field) return;
    memset(field, 0, sizeof(*field));
    field->nx = nx;
    field->ny = ny;
    field->nz = nz;
    field->values = (double*)safe_calloc(nx * ny * nz, sizeof(double));
}

void scalar_field3d_free(ScalarField3D *field)
{
    if (field && field->values) {
        free(field->values);
        field->values = NULL;
        field->nx = field->ny = field->nz = 0;
    }
}
