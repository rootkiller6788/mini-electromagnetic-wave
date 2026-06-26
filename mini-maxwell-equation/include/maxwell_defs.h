#ifndef MAXWELL_DEFS_H
#define MAXWELL_DEFS_H
/**
 * @file maxwell_defs.h
 * @brief Core type definitions for Maxwell's equations (L1: Definitions)
 *
 * Nine-School Mapping:
 *   MIT 6.630 EM Waves ? field representations, constitutive parameters
 *   Stanford EE247 Optical ? complex permittivity, phasors
 *   Berkeley EE117 EM ? vector fields, boundary value problems
 *   Illinois ECE 451 EM ? general electromagnetic field theory
 *   Michigan EECS 411 Microwave ? microwave frequency parameters
 *   Georgia Tech ECE 6350 EM ? computational EM data types
 *   TU Munich High-Frequency Eng ? high-frequency material parameters
 *   ETH 227-0455 EM ? precise EM definitions
 *   Tsinghua EM Fields ? Chinese EE EM foundations
 *
 * Reference: Ulaby & Ravaioli, Fundamentals of Applied Electromagnetics (2015)
 *            Balanis, Advanced Engineering Electromagnetics (2012)
 *            Jackson, Classical Electrodynamics (1999)
 */

#include <stddef.h>
#include <complex.h>

/* ============================================================================
 * L1: Physical Constants
 * ============================================================================ */

/** Speed of light in vacuum [m/s] ? CODATA 2018 */
#define MAXWELL_C0          2.99792458e8

/** Vacuum permittivity eps0 [F/m] */
#define MAXWELL_EPSILON0    8.8541878128e-12

/** Vacuum permeability mu0 [H/m] = 4pi * 10^-7 */
#define MAXWELL_MU0         1.25663706212e-6

/** Impedance of free space eta0 = sqrt(mu0/eps0) ~ 377 [ohm] */
#define MAXWELL_ETA0        376.730313668

/** Planck constant h [J*s] */
#define MAXWELL_PLANCK      6.62607015e-34

/** Elementary charge e [C] */
#define MAXWELL_E_CHARGE    1.602176634e-19

/** Electron rest mass m_e [kg] */
#define MAXWELL_ELECTRON_MASS 9.10938356e-31

/** Boltzmann constant k_B [J/K] */
#define MAXWELL_BOLTZMANN   1.380649e-23

/* ============================================================================
 * L1: Coordinate System Types
 * ============================================================================ */

/** Supported 3D coordinate systems */
typedef enum {
    MAXWELL_CS_CARTESIAN   = 0,
    MAXWELL_CS_CYLINDRICAL = 1,
    MAXWELL_CS_SPHERICAL   = 2
} maxwell_coord_system_t;

/* ============================================================================
 * L1: Field Component Types
 * ============================================================================ */

/** Electromagnetic field types */
typedef enum {
    MWFIELD_E = 0,
    MWFIELD_D = 1,
    MWFIELD_B = 2,
    MWFIELD_H = 3,
    MWFIELD_J = 4,
    MWFIELD_P = 5
} maxwell_field_type_t;

/* ============================================================================
 * L1: The Four Maxwell Equations ? Identifier Enum
 * ============================================================================ */

typedef enum {
    MAXWELL_EQ_GAUSS_ELECTRIC   = 0,
    MAXWELL_EQ_GAUSS_MAGNETIC   = 1,
    MAXWELL_EQ_FARADAY          = 2,
    MAXWELL_EQ_AMPERE_MAXWELL   = 3
} maxwell_equation_id_t;

/* ============================================================================
 * L1: Boundary Condition Types
 * ============================================================================ */

typedef enum {
    MAXWELL_BC_PEC       = 0,
    MAXWELL_BC_PMC       = 1,
    MAXWELL_BC_DIELECTRIC = 2,
    MAXWELL_BC_IMPEDANCE  = 3,
    MAXWELL_BC_RADIATION  = 4,
    MAXWELL_BC_PERIODIC   = 5,
    MAXWELL_BC_PML        = 6
} maxwell_bc_type_t;

/* ============================================================================
 * L1: Wave Polarization Types
 * ============================================================================ */

typedef enum {
    MAXWELL_POL_LINEAR_X    = 0,
    MAXWELL_POL_LINEAR_Y    = 1,
    MAXWELL_POL_LINEAR_45   = 2,
    MAXWELL_POL_CIRCULAR_RH = 3,
    MAXWELL_POL_CIRCULAR_LH = 4,
    MAXWELL_POL_ELLIPTICAL  = 5,
    MAXWELL_POL_TE          = 6,
    MAXWELL_POL_TM          = 7,
    MAXWELL_POL_TEM         = 8
} maxwell_polarization_t;

/* ============================================================================
 * L1: Material Model Types
 * ============================================================================ */

typedef enum {
    MAXWELL_MAT_SIMPLE      = 0,
    MAXWELL_MAT_LOSSY_DIELECTRIC = 1,
    MAXWELL_MAT_DISPERSIVE  = 2,
    MAXWELL_MAT_ANISOTROPIC = 3,
    MAXWELL_MAT_DRUDE       = 4,
    MAXWELL_MAT_LORENTZ     = 5,
    MAXWELL_MAT_DEBYE       = 6,
    MAXWELL_MAT_PLASMA      = 7,
    MAXWELL_MAT_GYROTROPIC  = 8
} maxwell_material_model_t;

/* ============================================================================
 * L1: Waveguide Mode Types
 * ============================================================================ */

typedef enum {
    MAXWELL_MODE_TEM  = 0,
    MAXWELL_MODE_TE   = 1,
    MAXWELL_MODE_TM   = 2,
    MAXWELL_MODE_HYBRID = 3
} maxwell_mode_type_t;

/* ============================================================================
 * L1: Solver Type Enum
 * ============================================================================ */

typedef enum {
    MAXWELL_SOLVER_ANALYTICAL  = 0,
    MAXWELL_SOLVER_FDTD        = 1,
    MAXWELL_SOLVER_FDFD        = 2,
    MAXWELL_SOLVER_FEM         = 3,
    MAXWELL_SOLVER_MOM         = 4,
    MAXWELL_SOLVER_MODE_MATCH  = 5,
    MAXWELL_SOLVER_TLM         = 6,
    MAXWELL_SOLVER_GO          = 7,
    MAXWELL_SOLVER_PO          = 8
} maxwell_solver_type_t;

/* ============================================================================
 * L1: Error Codes
 * ============================================================================ */

typedef enum {
    MAXWELL_OK                 = 0,
    MAXWELL_ERR_NULL_PTR       = -1,
    MAXWELL_ERR_INVALID_ARG    = -2,
    MAXWELL_ERR_DOMAIN         = -3,
    MAXWELL_ERR_SINGULAR       = -4,
    MAXWELL_ERR_DIVERGE        = -5,
    MAXWELL_ERR_NO_CONVERGE    = -6,
    MAXWELL_ERR_MEMORY         = -7,
    MAXWELL_ERR_INDEX_RANGE    = -8,
    MAXWELL_ERR_CURL_NOT_ZERO  = -9,
    MAXWELL_ERR_ENERGY_GROW    = -10,
    MAXWELL_ERR_CFL_VIOLATION  = -11,
    MAXWELL_ERR_EVANESCENT     = -12,
    MAXWELL_ERR_NOT_IMPLEMENTED = -99
} maxwell_error_t;

/* ============================================================================
 * L1: Core Data Structures ? 3D Vector
 * ============================================================================ */

typedef struct {
    double x;
    double y;
    double z;
} maxwell_vec3_t;

typedef struct {
    double complex x;
    double complex y;
    double complex z;
} maxwell_cvec3_t;

/* ============================================================================
 * L1: Electromagnetic Material Parameters
 * ============================================================================ */

typedef struct {
    double epsilon;
    double mu;
    double sigma;
    double epsilon_r;
    double mu_r;
    double loss_tangent;
    double breakdown_field;
} maxwell_material_t;

typedef struct {
    double epsilon_inf;
    double delta_epsilon;
    double tau;
    double omega_0;
    double gamma_damping;
    double plasma_freq;
    int num_poles;
} maxwell_dispersive_mat_t;

/* ============================================================================
 * L1: Field State ? Full EM Field at a Point
 * ============================================================================ */

typedef struct {
    maxwell_vec3_t E;
    maxwell_vec3_t D;
    maxwell_vec3_t B;
    maxwell_vec3_t H;
    maxwell_vec3_t J;
    double         rho;
} maxwell_field_t;

typedef struct {
    maxwell_cvec3_t E;
    maxwell_cvec3_t D;
    maxwell_cvec3_t B;
    maxwell_cvec3_t H;
    maxwell_cvec3_t J;
    double complex  rho;
} maxwell_field_phasor_t;

/* ============================================================================
 * L1: Plane Wave Descriptor
 * ============================================================================ */

typedef struct {
    double frequency;
    double angular_freq;
    maxwell_vec3_t k_vector;
    maxwell_cvec3_t E0;
    maxwell_polarization_t polarization;
    double wave_impedance;
    double phase_velocity;
    double wavelength;
    double alpha;
    double beta;
} maxwell_plane_wave_t;

/* ============================================================================
 * L1: Antenna / Radiator Parameters
 * ============================================================================ */

typedef struct {
    double length;
    double frequency;
    maxwell_cvec3_t current;
    maxwell_vec3_t position;
    maxwell_vec3_t orientation;
} maxwell_hertzian_dipole_t;

typedef struct {
    int n_theta;
    int n_phi;
    double *E_theta;
    double *E_phi;
    double directivity;
    double gain;
    double radiation_efficiency;
    double radiated_power;
} maxwell_radiation_pattern_t;

/* ============================================================================
 * L1: Scattering Parameters (S-Parameters)
 * ============================================================================ */

typedef struct {
    int n_ports;
    double frequency;
    double complex *S;
    double z0;
} maxwell_sparams_t;

/* ============================================================================
 * L1: FDTD Grid Descriptor (L5: Yee algorithm)
 * ============================================================================ */

typedef struct {
    int nx, ny, nz;
    double dx, dy, dz;
    double dt;
    double *Ex, *Ey, *Ez;
    double *Hx, *Hy, *Hz;
    double *epsilon;
    double *mu;
    double *sigma_e;
    double *sigma_m;
    double t;
    int time_step;
    maxwell_bc_type_t bc_xmin, bc_xmax;
    maxwell_bc_type_t bc_ymin, bc_ymax;
    maxwell_bc_type_t bc_zmin, bc_zmax;
} maxwell_fdtd_grid_t;

/* ============================================================================
 * L1: Waveguide Descriptor
 * ============================================================================ */

typedef struct {
    double a;
    double b;
    double length;
    maxwell_material_t fill;
    maxwell_mode_type_t mode;
    int m_index;
    int n_index;
    double fc;
    double kc;
    double beta_guide;
    double lambda_guide;
    double z_wave;
    double alpha_c;
    double alpha_d;
} maxwell_rect_waveguide_t;

/* ============================================================================
 * L1: Fresnel Coefficients Descriptor
 * ============================================================================ */

typedef struct {
    double n1;
    double n2;
    double theta_i;
    double theta_t;
    double theta_c;
    double brewster_angle;
    double r_te;
    double t_te;
    double r_tm;
    double t_tm;
    double R_te;
    double T_te;
    double R_tm;
    double T_tm;
} maxwell_fresnel_t;

/* ============================================================================
 * L1: Poynting Vector and Energy Quantities
 * ============================================================================ */

typedef struct {
    maxwell_vec3_t S;
    maxwell_cvec3_t S_avg;
    double energy_electric;
    double energy_magnetic;
    double energy_total;
    double power_density;
    double power_flow;
} maxwell_poynting_t;

/* ============================================================================
 * L1: Result/Return Structures
 * ============================================================================ */

typedef struct {
    maxwell_vec3_t E_r;
    maxwell_vec3_t E_t;
    maxwell_vec3_t H_r;
    maxwell_vec3_t H_t;
    double power_reflected;
    double power_transmitted;
    double phase_shift_r;
    double phase_shift_t;
} maxwell_reflection_t;

typedef struct {
    maxwell_vec3_t E;
    maxwell_vec3_t D;
    maxwell_vec3_t B;
    maxwell_vec3_t H;
    double potential_V;
    maxwell_vec3_t potential_A;
} maxwell_static_solution_t;

/* ============================================================================
 * L4: Maxwell Equation Residual ? Verification Structure
 * ============================================================================ */

typedef struct {
    double res_gauss_e;
    double res_gauss_m;
    maxwell_vec3_t res_faraday;
    maxwell_vec3_t res_ampere;
} maxwell_residual_t;

/* ============================================================================
 * Utility macros
 * ============================================================================ */

#define MAXWELL_DEG2RAD(d)  ((d) * 0.017453292519943295)
#define MAXWELL_RAD2DEG(r)  ((r) * 57.295779513082323)
#define MAXWELL_SQ(x)       ((x) * (x))
#define MAXWELL_ABS(x)      ((x) < 0 ? -(x) : (x))
#define MAXWELL_EPS         1e-12
#define MAXWELL_IS_ZERO(x)  (MAXWELL_ABS(x) < MAXWELL_EPS)

#endif /* MAXWELL_DEFS_H */
