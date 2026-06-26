/**
 * antenna_radiation.h — Electromagnetic Radiation from Antennas
 *
 * Reference: Balanis (2016) Ch.3-4, Ulaby (2015) Ch.8-9
 *
 * Knowledge Coverage:
 *   L3 - Vector potentials (A, F), Helmholtz equation, Green's function
 *   L4 - Poynting theorem, radiated power, energy conservation
 *   L5 - Numerical integration of radiation integrals
 */

#ifndef ANTENNA_RADIATION_H
#define ANTENNA_RADIATION_H

#include "antenna_theory.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * L3: Vector Potentials
 * ============================================================================ */

/**
 * L3: Magnetic vector potential A (due to electric current J)
 *
 * A(r) = (mu/4*pi) * ∫∫∫ J(r') * e^(-j*k*R) / R  dV'
 * where R = |r - r'|
 *
 * Far-field approximation (Fraunhofer):
 *   A(r) ≈ (mu/4*pi) * e^(-j*k*r)/r * ∫∫∫ J(r') * e^(j*k*r_hat·r') dV'
 *
 * Electric field from A:
 *   E = -j*omega*A - j*(1/(omega*mu*eps))*grad(div A)
 *   Far-field: E_theta = -j*omega*A_theta, E_phi = -j*omega*A_phi
 */
typedef struct {
    cvec3_t value;               /**< Vector potential A at observation point (Wb/m) */
    vec3_t observation_point;    /**< Observation point r (m) */
    double frequency_hz;        /**< Frequency */
} mag_vector_potential_t;

/**
 * L3: Electric vector potential F (due to magnetic current M)
 *
 * F(r) = (eps/4*pi) * ∫∫∫ M(r') * e^(-j*k*R) / R  dV'
 *
 * Magnetic field from F:
 *   H = -j*omega*F - j*(1/(omega*mu*eps))*grad(div F)
 *   Far-field: H_theta = -j*omega*F_theta, H_phi = -j*omega*F_phi
 *
 * Used primarily for aperture antennas via equivalence principle
 */
typedef struct {
    cvec3_t value;
    vec3_t observation_point;
    double frequency_hz;
} elec_vector_potential_t;

/**
 * L3: Green's function for free space
 *
 * G(r, r') = e^(-j*k*R) / (4*pi*R)
 * where R = |r - r'|
 *
 * This is the scalar free-space Green's function satisfying:
 *   (nabla^2 + k^2) * G(r, r') = -delta(r - r')
 */
typedef struct {
    double complex value;        /**< G(r, r') */
    vec3_t source_point_rp;     /**< r' */
    vec3_t observation_point_r; /**< r */
    double distance_R;          /**< R = |r - r'| */
    double wavenumber_k;
} greens_function_t;

/* ============================================================================
 * L3: Helmholtz Equation Solutions
 * ============================================================================ */

/**
 * L3: Compute scalar free-space Green's function
 *
 * G(R) = e^(-j*k*R) / (4*pi*R)
 *
 * For R = 0, returns NAN (singularity at source)
 *
 * @param R  Distance from source (m)
 * @param k  Wave number
 * @return G(R)
 */
double complex radiation_greens_scalar(double R, double k);

/**
 * L3: Vector potential of an ideal (Hertzian) dipole
 *
 * For a z-directed infinitesimal dipole of length dl with current I_0:
 *   A_z = (mu*I_0*dl/4*pi) * e^(-j*k*r)/r
 *
 * @param i0       Current magnitude
 * @param dl       Dipole length (m)
 * @param r        Observation distance (m)
 * @param k        Wave number
 * @param theta_rad Observation angle from z-axis
 * @return A_z at observation point
 */
double complex radiation_hertzian_dipole_A(double i0, double dl, double r,
                                            double k, double theta_rad);

/**
 * L3: Far-field of Hertzian dipole
 *
 * E_theta = j * eta * k * I_0 * dl * sin(theta) * e^(-j*k*r) / (4*pi*r)
 * E_phi = 0, E_r ≈ 0 (in far field)
 * H_phi = E_theta / eta
 *
 * @param i0        Current (A)
 * @param dl        Length (m)
 * @param r         Distance (m)
 * @param k         Wave number
 * @param eta       Intrinsic impedance of medium
 * @param theta_rad Angle from z-axis
 * @param e_theta   Output: complex E_theta
 * @param h_phi     Output: complex H_phi
 */
void radiation_hertzian_dipole_farfield(double i0, double dl, double r,
                                         double k, double eta, double theta_rad,
                                         double complex *e_theta,
                                         double complex *h_phi);

/**
 * L3: Compute radiated power by integrating Poynting vector over sphere
 *
 * P_rad = 0.5 * Re{ ∫∫ E×H* · r_hat * r^2 * sin(theta) d(theta) d(phi) }
 *
 * Numerical integration using trapezoidal rule over theta (0 to pi) and phi (0 to 2*pi)
 *
 * @param e_theta   Array of E_theta values (size n_theta * n_phi)
 * @param e_phi     Array of E_phi values
 * @param h_theta   Array of H_theta values
 * @param h_phi     Array of H_phi values
 * @param theta     Array of theta angles (radians)
 * @param phi       Array of phi angles (radians)
 * @param n_theta   Number of theta samples
 * @param n_phi     Number of phi samples
 * @param r         Observation sphere radius (m)
 * @return Total radiated power (W)
 */
double radiation_power_compute(const double complex *e_theta,
                                const double complex *e_phi,
                                const double complex *h_theta,
                                const double complex *h_phi,
                                const double *theta, const double *phi,
                                size_t n_theta, size_t n_phi, double r);

/**
 * L3: Radiation intensity
 *
 * U(theta, phi) = r^2 * |S| = r^2 * 0.5 * Re{E × H*}
 *              = r^2 / (2*eta) * (|E_theta|^2 + |E_phi|^2)
 *
 * @param e_theta   Complex E_theta
 * @param e_phi     Complex E_phi
 * @param r         Distance (m)
 * @param eta       Intrinsic impedance
 * @return Radiation intensity (W/sr)
 */
double radiation_intensity(double complex e_theta, double complex e_phi,
                            double r, double eta);

/* ============================================================================
 * L3: Spherical Wave Functions
 * ============================================================================ */

/**
 * L3: Spherical Hankel function of the second kind, order n
 *
 * h_n^(2)(x) = j_n(x) - j*y_n(x)
 *
 * Represents outward traveling spherical waves: e^(-j*k*r)/r behavior
 *
 * Low-order explicit forms:
 *   h_0^(2)(x) = j * e^(-jx) / x
 *   h_1^(2)(x) = e^(-jx) * (1 - j/x) / x
 *   h_2^(2)(x) = j * e^(-jx) * (1 - 3*j/x - 3/x^2) / x
 *
 * @param order  n (0, 1, 2)
 * @param x      Argument (real, k*r)
 * @return h_n^(2)(x)
 */
double complex radiation_spherical_hankel_h2(int order, double x);

/**
 * L3: Associated Legendre polynomial P_n^m(cos(theta))
 *
 * Used in spherical wave expansion of antenna patterns:
 *   E(r, theta, phi) = sum_{n,m} [a_nm * M_nm + b_nm * N_nm]
 *
 * @param n  Degree (0, 1, 2, ...)
 * @param m  Order (0 <= m <= n)
 * @param x  cos(theta) ∈ [-1, 1]
 * @return P_n^m(x)
 */
double radiation_legendre_pnm(int n, int m, double x);

/* ============================================================================
 * L4: Poynting Vector and Energy
 * ============================================================================ */

/**
 * L4: Complex Poynting vector
 *
 * S = 0.5 * E × H*
 *
 * Time-averaged power density: <S> = Re{S} (W/m^2)
 * Reactive power density: Im{S} (VAr/m^2)
 *
 * @param e  Complex E-field vector (V/m)
 * @param h  Complex H-field vector (A/m)
 * @param s_complex Output: Complex Poynting vector (W/m^2)
 */
void radiation_poynting_vector(const cvec3_t *e, const cvec3_t *h,
                                cvec3_t *s_complex);

/**
 * L4: Time-averaged power density magnitude
 *
 * |S_avg| = 0.5 * Re{E × H*}
 *
 * @param e  Complex E-field vector
 * @param h  Complex H-field vector
 * @return |S_avg| (W/m^2)
 */
double radiation_power_density(const cvec3_t *e, const cvec3_t *h);

/**
 * L4: Power radiated through surface S (numerical integration)
 *
 * P = ∫∫_S Re{S} · n_hat dS
 *
 * @param e_samples  E-field samples on surface
 * @param h_samples  H-field samples on surface
 * @param normals    Surface normal vectors
 * @param areas      Surface element areas
 * @param n          Number of surface elements
 * @return Total power through surface (W)
 */
double radiation_power_through_surface(const cvec3_t *e_samples,
                                        const cvec3_t *h_samples,
                                        const vec3_t *normals,
                                        const double *areas,
                                        size_t n);

/* ============================================================================
 * L3: Near-field to Far-field Transformation
 * ============================================================================ */

/**
 * L3: Transform near-field data to far-field pattern via Fourier transform
 *
 * This implements the planar near-field to far-field (NFFFT) transformation:
 *
 * Far-field: E(r) = j*k*cos(theta) * e^(-j*k*r) / (2*pi*r) *
 *                   ∫∫ E_a(x',y') * e^(j*k*(x'*sin_theta*cos_phi + y'*sin_theta*sin_phi)) dx' dy'
 *
 * Uses 2D FFT approach on sampled near-field data.
 *
 * @param nearfield_ex  Sampled near-field E_x on planar grid (size Nx*Ny)
 * @param nearfield_ey  Sampled near-field E_y
 * @param nx            Number of x samples
 * @param ny            Number of y samples
 * @param dx            x-sampling interval (m)
 * @param dy            y-sampling interval (m)
 * @param freq_hz       Frequency
 * @param theta_rad     Array of far-field theta angles
 * @param phi_rad       Array of far-field phi angles
 * @param n_angles      Number of far-field angles
 * @param ff_e_theta    Output: far-field E_theta
 * @param ff_e_phi      Output: far-field E_phi
 * @return 0 on success, -1 on error
 */
int radiation_nf_to_ff(const double complex *nearfield_ex,
                        const double complex *nearfield_ey,
                        size_t nx, size_t ny,
                        double dx, double dy,
                        double freq_hz,
                        const double *theta_rad, const double *phi_rad,
                        size_t n_angles,
                        double complex *ff_e_theta,
                        double complex *ff_e_phi);

/* ============================================================================
 * L5: Current Distribution on Wire Antennas
 * ============================================================================ */

/**
 * L5: Sinusoidal current distribution on a center-fed dipole
 *
 * I(z) = I_0 * sin[k*(L/2 - |z|)]   for -L/2 <= z <= L/2, z != 0
 *
 * This is the classical approximation. Actual distribution requires
 * solving Hallen's or Pocklington's integral equation.
 *
 * @param z_positions    Array of z positions along dipole (m)
 * @param n              Number of points
 * @param length_m       Total dipole length L (m)
 * @param i0             Feed point current (A)
 * @param k              Wave number
 * @param current_out    Output current at each z
 */
void radiation_dipole_current_sinusoidal(const double *z_positions, size_t n,
                                          double length_m, double i0, double k,
                                          double complex *current_out);

/**
 * L5: Improved King-Middleton current distribution (includes second-order effects)
 *
 * Accounts for finite wire radius through expansion parameter:
 *   Psi = ln(L/a) - 2  (where a is wire radius)
 */
void radiation_dipole_current_king(const double *z_positions, size_t n,
                                    double length_m, double wire_radius_m,
                                    double i0, double k,
                                    double complex *current_out);

/* ============================================================================
 * L4: Friis Transmission Equation
 * ============================================================================ */

/**
 * L4: Friis transmission equation — received power in free space
 *
 * P_r = P_t * G_t * G_r * (lambda / (4*pi*R))^2
 *
 * In dB:
 * P_r(dBm) = P_t(dBm) + G_t(dBi) + G_r(dBi) + 20*log10(lambda/(4*pi*R))
 *
 * @param pt_watts       Transmitted power (W)
 * @param gt_linear      Transmit antenna gain (linear)
 * @param gr_linear      Receive antenna gain (linear)
 * @param wavelength_m   Wavelength (m)
 * @param distance_m     Distance between antennas (m)
 * @return Received power (W)
 */
double friis_received_power(double pt_watts, double gt_linear, double gr_linear,
                             double wavelength_m, double distance_m);

/**
 * L4: Free-space path loss
 *
 * FSPL = (4*pi*R/lambda)^2
 * FSPL_dB = 20*log10(4*pi*R/lambda) = 20*log10(R) + 20*log10(f) + 32.45 (R in m, f in MHz)
 *
 * @param distance_m    Distance (m)
 * @param wavelength_m  Wavelength (m)
 * @return FSPL in dB
 */
double friis_path_loss_db(double distance_m, double wavelength_m);

/**
 * L4: Radar range equation
 *
 * P_r = P_t * G_t * G_r * lambda^2 * sigma / ((4*pi)^3 * R^4)
 *
 * where sigma = radar cross section (RCS) of target
 *
 * @param pt_watts      Transmitted power (W)
 * @param gt_linear     Tx gain
 * @param gr_linear     Rx gain (same antenna if monostatic)
 * @param wavelength_m  Wavelength
 * @param rcs_m2        Radar cross section (m^2)
 * @param distance_m    Target distance (m)
 * @return Received power (W)
 */
double radar_range_power(double pt_watts, double gt_linear, double gr_linear,
                          double wavelength_m, double rcs_m2, double distance_m);

/**
 * L4: Maximum radar range
 *
 * R_max = (P_t * G_t * G_r * lambda^2 * sigma / ((4*pi)^3 * P_min))^(1/4)
 *
 * @param pt_watts       Transmitted power (W)
 * @param gt_linear      Tx gain
 * @param gr_linear      Rx gain
 * @param wavelength_m   Wavelength
 * @param rcs_m2         Target RCS (m^2)
 * @param pmin_watts     Minimum detectable signal (W)
 * @return Maximum range (m)
 */
double radar_max_range(double pt_watts, double gt_linear, double gr_linear,
                        double wavelength_m, double rcs_m2, double pmin_watts);

#ifdef __cplusplus
}
#endif

#endif /* ANTENNA_RADIATION_H */
