#ifndef MAXWELL_FIELD_H
#define MAXWELL_FIELD_H
/**
 * @file maxwell_field.h
 * @brief Vector calculus and field operations (L2-L3: Core Concepts & Math Structures)
 *
 * Implements all fundamental vector operations and field calculus needed
 * for Maxwell's equations: gradient, divergence, curl, Laplacian, and
 * integral forms (Gauss, Stokes theorems) in discrete form.
 *
 * Nine-School Mapping:
 *   MIT 6.630 ? vector calculus for EM
 *   Berkeley EE117 ? differential operators, integral forms
 *   Tsinghua EM ? gradient/divergence/curl in three coordinate systems
 *
 * Reference: Ulaby & Ravaioli (2015) Ch.3; Griffiths, Intro to Electrodynamics (2017)
 */

#include "maxwell_defs.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * L2: 3D Vector Construction and Basic Operations
 * ============================================================================ */

/** Create a 3D vector from components */
maxwell_vec3_t maxwell_vec3_make(double x, double y, double z);

/** Create a complex 3D vector from components */
maxwell_cvec3_t maxwell_cvec3_make(double complex x, double complex y, double complex z);

/** Zero vector */
maxwell_vec3_t maxwell_vec3_zero(void);

/** Zero complex vector */
maxwell_cvec3_t maxwell_cvec3_zero(void);

/* ============================================================================
 * L2: Vector Arithmetic ? 11 independent operations
 * ============================================================================ */

/** Vector addition: c = a + b */
maxwell_vec3_t maxwell_vec3_add(maxwell_vec3_t a, maxwell_vec3_t b);

/** Vector subtraction: c = a - b */
maxwell_vec3_t maxwell_vec3_sub(maxwell_vec3_t a, maxwell_vec3_t b);

/** Scalar multiplication: c = s * v */
maxwell_vec3_t maxwell_vec3_scale(double s, maxwell_vec3_t v);

/** Dot product: a ? b = a_x b_x + a_y b_y + a_z b_z */
double maxwell_vec3_dot(maxwell_vec3_t a, maxwell_vec3_t b);

/** Cross product: c = a ? b ? right-hand rule */
maxwell_vec3_t maxwell_vec3_cross(maxwell_vec3_t a, maxwell_vec3_t b);

/** Vector magnitude: |v| = sqrt(v?v) ? Euclidean norm L2 */
double maxwell_vec3_norm(maxwell_vec3_t v);

/** Squared magnitude: |v|? = v?v ? avoids sqrt for efficiency */
double maxwell_vec3_norm_sq(maxwell_vec3_t v);

/** Unit vector: v_hat = v / |v| ? returns zero vector if |v| = 0 */
maxwell_vec3_t maxwell_vec3_unit(maxwell_vec3_t v);

/** Angle between two vectors [rad]: ? = acos((a?b)/(|a||b|)) */
double maxwell_vec3_angle(maxwell_vec3_t a, maxwell_vec3_t b);

/** Vector triple product: a ? (b ? c) = b(a?c) - c(a?b) ? BAC-CAB rule */
maxwell_vec3_t maxwell_vec3_triple(maxwell_vec3_t a, maxwell_vec3_t b, maxwell_vec3_t c);

/** Scalar triple product: a ? (b ? c) ? volume of parallelepiped */
double maxwell_vec3_scalar_triple(maxwell_vec3_t a, maxwell_vec3_t b, maxwell_vec3_t c);

/* ============================================================================
 * L2: Complex Vector Operations
 * ============================================================================ */

/** Complex vector addition */
maxwell_cvec3_t maxwell_cvec3_add(maxwell_cvec3_t a, maxwell_cvec3_t b);

/** Complex vector scale */
maxwell_cvec3_t maxwell_cvec3_scale(double complex s, maxwell_cvec3_t v);

/** Complex vector dot product (no conjugation): a?b = ? a_i b_i */
double complex maxwell_cvec3_dot(maxwell_cvec3_t a, maxwell_cvec3_t b);

/** Hermitian inner product: a??b = ? conj(a_i) b_i */
double complex maxwell_cvec3_hdot(maxwell_cvec3_t a, maxwell_cvec3_t b);

/** Complex vector cross product */
maxwell_cvec3_t maxwell_cvec3_cross(maxwell_cvec3_t a, maxwell_cvec3_t b);

/** Complex vector magnitude (real): |v| = sqrt(? |v_i|?) */
double maxwell_cvec3_norm(maxwell_cvec3_t v);

/** Complex vector magnitude squared: ? |v_i|? */
double maxwell_cvec3_norm_sq(maxwell_cvec3_t v);

/* ============================================================================
 * L2: Differential Operators ? Discrete Approximations
 * ============================================================================ */

/**
 * @brief Compute gradient of a scalar field: ?f = [?f/?x, ?f/?y, ?f/?z]
 *
 * Uses central difference: ?f(x)/?x ? (f(x+?x) - f(x-?x)) / (2?x)
 *
 * @param field  Scalar field values on a uniform 3D grid [nx*ny*nz]
 * @param nx,ny,nz  Grid dimensions
 * @param dx,dy,dz  Grid spacing
 * @param ix,iy,iz  Grid index where gradient is evaluated
 * @param[out] grad  Result gradient vector
 * @return MAXWELL_OK on success, error code otherwise
 */
maxwell_error_t maxwell_gradient(const double *field,
    int nx, int ny, int nz, double dx, double dy, double dz,
    int ix, int iy, int iz, maxwell_vec3_t *grad);

/**
 * @brief Compute divergence of a vector field: ??F = ?F_x/?x + ?F_y/?y + ?F_z/?z
 *
 * Central difference on each component.
 */
maxwell_error_t maxwell_divergence(const maxwell_vec3_t *field,
    int nx, int ny, int nz, double dx, double dy, double dz,
    int ix, int iy, int iz, double *div);

/**
 * @brief Compute curl of a vector field: ??F = [?F_z/?y-?F_y/?z, ?F_x/?z-?F_z/?x, ?F_y/?x-?F_x/?y]
 *
 * Central difference.
 */
maxwell_error_t maxwell_curl(const maxwell_vec3_t *field,
    int nx, int ny, int nz, double dx, double dy, double dz,
    int ix, int iy, int iz, maxwell_vec3_t *curl);

/**
 * @brief Compute scalar Laplacian: ??f = ??f/?x? + ??f/?y? + ??f/?z?
 *
 * Second-order central difference approximation.
 */
maxwell_error_t maxwell_laplacian_scalar(const double *field,
    int nx, int ny, int nz, double dx, double dy, double dz,
    int ix, int iy, int iz, double *laplacian);

/**
 * @brief Compute vector Laplacian: ??F = [??F_x, ??F_y, ??F_z]
 */
maxwell_error_t maxwell_laplacian_vector(const maxwell_vec3_t *field,
    int nx, int ny, int nz, double dx, double dy, double dz,
    int ix, int iy, int iz, maxwell_vec3_t *laplacian);

/**
 * @brief Identity: ??(?f) = 0 ? curl of gradient is zero
 *
 * Numerically computes both sides to verify the identity within tolerance.
 * This is a fundamental test for any vector calculus implementation.
 *
 * @return diff L2 norm of the computed curl-of-gradient
 */
double maxwell_verify_curl_grad_zero(const double *scalar_field,
    int nx, int ny, int nz, double dx, double dy, double dz,
    int ix, int iy, int iz);

/**
 * @brief Identity: ??(??F) = 0 ? divergence of curl is zero
 *
 * @return abs value of computed divergence-of-curl
 */
double maxwell_verify_div_curl_zero(const maxwell_vec3_t *vec_field,
    int nx, int ny, int nz, double dx, double dy, double dz,
    int ix, int iy, int iz);

/**
 * @brief Identity: ??(??F) = ?(??F) - ??F ? curl of curl identity
 *
 * Verifies the vector Laplacian identity known as the "curl-curl identity".
 *
 * @return ||??(??F) - [?(??F) - ??F]||_2
 */
double maxwell_verify_curl_curl_identity(const maxwell_vec3_t *vec_field,
    int nx, int ny, int nz, double dx, double dy, double dz,
    int ix, int iy, int iz);

/* ============================================================================
 * L3: Integral Form Approximations
 * ============================================================================ */

/**
 * @brief Gauss flux integral: ? = ?_S D?dS ? flux through closed surface
 *
 * Computes net flux through the 6 faces of a cuboid cell (discrete Gauss theorem).
 *
 * @param D  Electric flux density field on grid [nx*ny*nz]
 * @param cell_ix,iy,iz  Grid cell index
 * @return Net flux through cell faces [C]
 */
double maxwell_flux_gauss(const maxwell_vec3_t *D,
    int nx, int ny, int nz, double dx, double dy, double dz,
    int ix, int iy, int iz);

/**
 * @brief Circulation line integral: ?_C E?dl ? EMF around closed loop
 *
 * Computes circulation around a rectangular loop in the grid (discrete Stokes).
 *
 * @param E  Electric field on grid
 * @param axis  'x', 'y', or 'z' ? loop normal direction
 * @return Circulation / EMF [V]
 */
double maxwell_circulation(const maxwell_vec3_t *E,
    int nx, int ny, int nz, double dx, double dy, double dz,
    int ix, int iy, int iz, char axis);

/* ============================================================================
 * L3: Coordinate Transformations
 * ============================================================================ */

/**
 * @brief Cartesian to Cylindrical: (x,y,z) ? (?, ?, z)
 *
 * ? = sqrt(x? + y?), ? = atan2(y, x), z = z
 */
void maxwell_cartesian_to_cylindrical(double x, double y, double z,
    double *rho, double *phi, double *zp);

/**
 * @brief Cylindrical to Cartesian: (?, ?, z) ? (x, y, z)
 */
void maxwell_cylindrical_to_cartesian(double rho, double phi, double z,
    double *x, double *y, double *zp);

/**
 * @brief Cartesian to Spherical: (x,y,z) ? (r, ?, ?)
 *
 * r = sqrt(x?+y?+z?), ? = acos(z/r), ? = atan2(y,x)
 */
void maxwell_cartesian_to_spherical(double x, double y, double z,
    double *r, double *theta, double *phi);

/**
 * @brief Spherical to Cartesian: (r, ?, ?) ? (x, y, z)
 */
void maxwell_spherical_to_cartesian(double r, double theta, double phi,
    double *x, double *y, double *z);

/**
 * @brief Transform a vector from Cartesian to Cylindrical basis
 *
 * [A_?]   [ cos ?  sin ?  0 ] [A_x]
 * [A_?] = [-sin ?  cos ?  0 ] [A_y]
 * [A_z]   [   0      0    1 ] [A_z]
 */
maxwell_vec3_t maxwell_vec3_cart_to_cyl(maxwell_vec3_t v_cart, double phi);

/**
 * @brief Transform a vector from Cylindrical to Cartesian basis
 */
maxwell_vec3_t maxwell_vec3_cyl_to_cart(maxwell_vec3_t v_cyl, double phi);

/**
 * @brief Transform a vector from Cartesian to Spherical basis
 *
 * [A_r  ]   [sin?cos?  sin?sin?  cos?] [A_x]
 * [A_?  ] = [cos?cos?  cos?sin? -sin?] [A_y]
 * [A_?  ]   [  -sin?       cos?     0 ] [A_z]
 */
maxwell_vec3_t maxwell_vec3_cart_to_sph(maxwell_vec3_t v_cart,
    double theta, double phi);

/**
 * @brief Transform a vector from Spherical to Cartesian basis
 */
maxwell_vec3_t maxwell_vec3_sph_to_cart(maxwell_vec3_t v_sph,
    double theta, double phi);

#ifdef __cplusplus
}
#endif

#endif /* MAXWELL_FIELD_H */
