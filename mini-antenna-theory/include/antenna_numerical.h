/**
 * antenna_numerical.h — Numerical Methods for Antenna Analysis
 *
 * Reference: Harrington "Field Computation by Moment Methods" (1968),
 *            Taflove "Computational Electrodynamics: FDTD" (3rd Ed)
 *            Balanis (2016) Ch.8
 *
 * Knowledge Coverage:
 *   L5 - Method of Moments (MoM) for wire antennas
 *   L5 - FDTD method for antenna simulation
 *   L5 - Finite Element Method basics
 *   L8 - Characteristic mode analysis
 */

#ifndef ANTENNA_NUMERICAL_H
#define ANTENNA_NUMERICAL_H

#include "antenna_theory.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * L5: Method of Moments (MoM) — Wire Antennas
 * ============================================================================ */

typedef enum {
    MOM_BASIS_PULSE,        /* Pulse (piecewise constant) basis */
    MOM_BASIS_TRIANGLE,     /* Triangular (rooftop) basis */
    MOM_BASIS_SINUSOIDAL,   /* Piecewise sinusoidal basis */
    MOM_BASIS_RWG            /* Rao-Wilton-Glisson (for surfaces) */
} mom_basis_t;

typedef enum {
    MOM_TEST_POINT,         /* Point matching (collocation) */
    MOM_TEST_PULSE,         /* Pulse testing (Galerkin with pulse) */
    MOM_TEST_GALERKIN       /* Galerkin (same as basis) */
} mom_test_t;

typedef struct {
    size_t n_segments;          /* Number of wire segments N */
    double wire_radius_m;       /* Wire radius */
    double *segment_lengths;    /* Length of each segment (m) */
    vec3_t *segment_centers;    /* Center position of each segment */
    vec3_t *segment_directions; /* Unit direction vector of each segment */
    double frequency_hz;
    mom_basis_t basis_type;
    mom_test_t test_type;
    double complex *z_matrix;   /* N×N impedance matrix (row-major) */
    double complex *v_vector;   /* N excitation vector */
    double complex *i_solution; /* N current solution vector */
} mom_wire_t;

int mom_wire_init(mom_wire_t *mom, size_t n_segments, double wire_radius,
                  double frequency_hz, mom_basis_t basis, mom_test_t test);
void mom_wire_free(mom_wire_t *mom);
int mom_wire_fill_impedance(mom_wire_t *mom);
int mom_wire_solve(mom_wire_t *mom);
int mom_wire_compute_current(mom_wire_t *mom, double voltage, double source_z);
int mom_wire_compute_pattern(const mom_wire_t *mom, const double *theta,
                              const double *phi, size_t n_angles,
                              double *e_theta, double *e_phi);

/* ============================================================================
 * L5: Finite-Difference Time-Domain (FDTD) — Basics
 * ============================================================================ */

typedef struct {
    size_t nx, ny, nz;          /* Grid dimensions */
    double dx, dy, dz;          /* Grid spacing (m) */
    double dt;                  /* Time step (s) */
    size_t n_steps;             /* Number of time steps */
    double *ex, *ey, *ez;       /* E-field components */
    double *hx, *hy, *hz;       /* H-field components */
    size_t stride_y, stride_z;  /* Memory layout strides */
} fdtd_grid_t;

int fdtd_init(fdtd_grid_t *g, size_t nx, size_t ny, size_t nz,
              double dx, double dy, double dz);
void fdtd_free(fdtd_grid_t *g);
int fdtd_set_source_dipole(fdtd_grid_t *g, size_t ix, size_t iy, size_t iz,
                            double frequency_hz, double amplitude);
int fdtd_time_step(fdtd_grid_t *g);
int fdtd_run(fdtd_grid_t *g, size_t n_steps);
int fdtd_get_near_field(const fdtd_grid_t *g, size_t ix, size_t iy, size_t iz,
                         double *ex, double *ey, double *ez,
                         double *hx, double *hy, double *hz);

/* ============================================================================
 * L8: Characteristic Mode Analysis (CMA)
 * ============================================================================ */

typedef struct {
    size_t n_modes;
    double *eigenvalues;         /* lambda_n: real, characterizes mode significance */
    double *modal_significance;  /* MS_n = 1/|1+j*lambda_n| */
    double complex *modal_currents; /* N×n_modes eigencurrents */
    size_t n_unknowns;
    double frequency_hz;
} cma_result_t;

/**
 * Characteristic mode analysis computes eigenvalues and eigencurrents from
 * the generalized eigenvalue problem: X*J_n = lambda_n * R*J_n
 * where Z = R + jX is the MoM impedance matrix.
 *
 * MS_n = 1/|1 + j*lambda_n|  (modal significance, 0-1)
 * CA_n = 180 - arctan(lambda_n) (characteristic angle, degrees)
 *
 * Modes with MS_n close to 1 are resonant/radiating well
 */
int cma_compute(const double complex *z_matrix, size_t n,
                double frequency_hz, cma_result_t *result);
void cma_free(cma_result_t *result);

/* ============================================================================
 * L8: Mutual Coupling Analysis
 * ============================================================================ */

typedef struct {
    size_t n_elements;
    double complex *s_matrix;     /* N×N S-parameter matrix */
    double complex *z_matrix;     /* N×N Z-parameter matrix */
    double *coupling_coefficient; /* |S_ij| between element pairs */
    double *isolation_db;         /* -20*log10(|S_ij|) */
} mutual_coupling_t;

int mutual_coupling_from_s(const double complex *s_params, size_t n,
                            double z0, mutual_coupling_t *result);
void mutual_coupling_free(mutual_coupling_t *mc);
double mutual_coupling_active_gamma(const mutual_coupling_t *mc,
                                     const double complex *excitations,
                                     size_t port, double complex *active_z);

/**
 * Calculate the active reflection coefficient for element n in an array:
 * Gamma_active_n = sum_m S_nm * (a_m / a_n)
 *
 * This accounts for mutual coupling effects in the array environment.
 */

#ifdef __cplusplus
}
#endif
#endif /* ANTENNA_NUMERICAL_H */
