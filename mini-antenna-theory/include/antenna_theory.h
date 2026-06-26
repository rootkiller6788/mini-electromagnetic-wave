/**
 * antenna_theory.h ? Antenna Theory: Core Definitions and Fundamental Parameters
 *
 * Reference: Balanis, C.A. "Antenna Theory: Analysis and Design" (4th Ed, 2016)
 *            Ulaby, F.T. & Ravaioli, U. "Fundamentals of Applied Electromagnetics" (2015)
 *
 * Knowledge Coverage:
 *   L1 - Definitions: gain, directivity, efficiency, impedance, VSWR, polarization,
 *        radiation pattern, beamwidth, effective aperture, radiation resistance
 *   L2 - Core Concepts: reciprocity, near/far field regions, antenna noise temperature
 *
 * MIT 6.630 EM Waves ? Stanford EE359 Wireless ? Berkeley EE117 EM
 * Illinois ECE 451 EM ? Michigan EECS 411 Microwave ? Georgia Tech ECE 6350 EM
 * TU Munich High-Frequency Engineering ? ETH 227-0455 EM ? Tsinghua ???
 */

#ifndef ANTENNA_THEORY_H
#define ANTENNA_THEORY_H

#include <stddef.h>
#define _USE_MATH_DEFINES
#include <math.h>
#include <complex.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * L1: Physical Constants
 * ============================================================================ */

/** Speed of light in vacuum (m/s) ? CODATA 2018 */
#define ANTENNA_C0      299792458.0

/** Permeability of free space (H/m) */
#define ANTENNA_MU0     1.25663706212e-6

/** Permittivity of free space (F/m) */
#define ANTENNA_EPSILON0 8.8541878128e-12

/** Impedance of free space (ohms) ? eta_0 = sqrt(mu0/epsilon0) */
#define ANTENNA_ETA0    376.730313668

/** Boltzmann constant (J/K) */
#define ANTENNA_KB      1.380649e-23

/* ============================================================================
 * L1: Coordinate System ? 3D vector for EM field quantities
 * ============================================================================ */

/** Real-valued 3D vector for spatial coordinates and field components */
typedef struct {
    double x, y, z;
} vec3_t;

/** Complex-valued 3D vector for phasor field representations */
typedef struct {
    double complex x, y, z;
} cvec3_t;

/* ============================================================================
 * L1: Polarization Types (IEEE Std 145-2013)
 * ============================================================================ */

typedef enum {
    POL_LINEAR_X,
    POL_LINEAR_Y,
    POL_LINEAR_SLANT,
    POL_CIRCULAR_RHCP,
    POL_CIRCULAR_LHCP,
    POL_ELLIPTICAL_RHEP,
    POL_ELLIPTICAL_LHEP,
    POL_DUAL_LINEAR,
    POL_DUAL_CIRCULAR
} polarization_type_t;

/**
 * L1: Polarization state descriptor
 *
 * Axial Ratio (AR): |E_major| / |E_minor|, AR=1 for circular, AR->inf for linear
 * Tilt angle tau: orientation of the major axis
 * Sense: RH or LH (IEEE: clockwise is RHCP looking in direction of propagation)
 */
typedef struct {
    polarization_type_t type;
    double axial_ratio;
    double tilt_angle_rad;
    double phase_diff_rad;
} polarization_t;

/* ============================================================================
 * L1: Radiation Pattern (IEEE Std 149-1979)
 * ============================================================================ */

typedef enum {
    PATTERN_E_PLANE,
    PATTERN_H_PLANE,
    PATTERN_ELEVATION,
    PATTERN_AZIMUTH
} pattern_plane_t;

typedef struct {
    pattern_plane_t plane;
    double fixed_angle_rad;
    size_t num_points;
    double *theta_rad;
    double *phi_rad;
    double *pattern_db;
    double *pattern_linear;
} pattern_cut_t;

typedef struct {
    double directivity_dbi;
    double gain_dbi;
    double efficiency;
    double hpdb_e_plane_deg;
    double hpdb_h_plane_deg;
    double fNBW_e_plane_deg;
    double fNBW_h_plane_deg;
    double sidelobe_level_db;
    double front_to_back_db;
    polarization_t polarization;
    size_t num_cuts;
    pattern_cut_t *cuts;
} radiation_pattern_t;

/* ============================================================================
 * L1: Antenna Core Types
 * ============================================================================ */

typedef struct {
    double complex zin;
    double z0;
    double complex gamma;
    double vswr;
    double return_loss_db;
} antenna_impedance_t;

typedef struct {
    double e_r;
    double e_c;
    double e_d;
    double e_cd;
    double e_0;
} antenna_efficiency_t;

typedef struct {
    double r_near_field_reactive;
    double r_near_field_radiating;
    double r_far_field;
    double frequency_hz;
    double max_dimension_m;
} field_regions_t;

typedef enum {
    ANT_WIRE_DIPOLE,
    ANT_WIRE_MONOPOLE,
    ANT_WIRE_LOOP,
    ANT_WIRE_HELICAL,
    ANT_WIRE_YAGI_UDA,
    ANT_WIRE_LOG_PERIODIC,
    ANT_APERTURE_HORN,
    ANT_APERTURE_SLOT,
    ANT_APERTURE_REFLECTOR,
    ANT_APERTURE_LENS,
    ANT_MICROSTRIP_PATCH,
    ANT_MICROSTRIP_SLOT,
    ANT_MICROSTRIP_PIFA,
    ANT_TRAVELING_WAVE,
    ANT_ARRAY_LINEAR,
    ANT_ARRAY_PLANAR,
    ANT_ARRAY_CONFORMAL
} antenna_type_t;

typedef struct {
    antenna_type_t type;
    double center_frequency_hz;
    double wavelength_m;
    double max_dimension_m;
    antenna_impedance_t impedance;
    antenna_efficiency_t efficiency;
    field_regions_t field_regions;
    radiation_pattern_t *pattern;
    char *name;
} antenna_t;

/* ============================================================================
 * L1: Core API ? Antenna parameter computation
 * ============================================================================ */

/** lambda = c0 / f */
double antenna_wavelength(double frequency_hz);

/** k = 2*pi / lambda = 2*pi*f / c0 */
double antenna_wavenumber(double frequency_hz);

/** D = 4*pi * U_max / P_rad via numerical integration */
double antenna_directivity_compute(const double *theta, const double *phi,
                                    const double *u_pattern,
                                    size_t n_theta, size_t n_phi);

/** D_dBi = 10 * log10(D_linear) */
double antenna_directivity_to_dbi(double directivity_linear);

/** D_linear = 10^(D_dBi / 10) */
double antenna_dbi_to_linear(double directivity_dbi);

/** G = e_0 * D */
double antenna_gain_compute(double directivity_linear, double efficiency);

/** HPBW: angular distance between -3 dB points around main beam */
double antenna_hpbw_compute(const double *angles_deg, const double *pattern_db, size_t n);

/** FNBW: angular distance between first nulls */
double antenna_fnbw_compute(const double *angles_deg, const double *pattern_db, size_t n);

/** SLL: maximum sidelobe level relative to main beam (dB) */
double antenna_sll_compute(const double *angles_deg, const double *pattern_db, size_t n);

/** R_rad = 2 * P_rad / |I_0|^2 */
double antenna_radiation_resistance(double p_radiated, double i_feed);

/** A_e = (lambda^2 / 4*pi) * G */
double antenna_effective_aperture(double gain_linear, double wavelength_m);

/** epsilon_ap = A_e / A_p */
double antenna_aperture_efficiency(double ae, double ap);

/** Gamma = (Z_in - Z_0) / (Z_in + Z_0) */
double complex antenna_gamma_compute(double complex zin, double z0);

/** VSWR = (1 + |Gamma|) / (1 - |Gamma|) */
double antenna_vswr_compute(double gamma_mag);

/** RL = -20 log10(|Gamma|) dB */
double antenna_return_loss_db(double gamma_mag);

/** Compute fractional and absolute bandwidth from band edges */
void antenna_bandwidth_compute(double f_lower, double f_upper, double f_center,
                                double *bw_frac, double *bw_abs);

/** Compute field region boundaries */
field_regions_t antenna_field_regions(double freq_hz, double dimension);

/** AR = |E_major| / |E_minor| from complex E_x, E_y */
double antenna_axial_ratio(double complex ex, double complex ey);

/** Full polarization state determination */
void antenna_polarization_determine(double complex ex, double complex ey,
                                     polarization_t *pol);

/** Reciprocity check: |Z12 - Z21| < tol */
int antenna_check_reciprocity(double complex z12, double complex z21, double tol);

/** Normalize pattern to 0 dB peak */
void antenna_pattern_normalize(const double *pattern_linear, size_t n,
                                double *pattern_db_out);

/** PLF = |rho_i ? rho_a|^2 */
double antenna_plf_compute(const polarization_t *pol_tx, const polarization_t *pol_rx,
                            double angle_between_linear_rad);

/** T_A = eta_rad * T_sky + (1-eta_rad) * T_0 */
double antenna_noise_temperature(double radiation_efficiency,
                                  double sky_temp_k, double physical_temp_k);

/** P_n = k_B * T_A * B */
double antenna_noise_power(double temp_k, double bandwidth_hz);

#ifdef __cplusplus
}
#endif

#endif /* ANTENNA_THEORY_H */
