#ifndef MAXWELL_SOURCES_H
#define MAXWELL_SOURCES_H
/**
 * @file maxwell_sources.h
 * @brief EM source distributions, boundary conditions, and Poynting theorem (L4, L6-L7)
 *
 * Implements charge/current source distributions, electromagnetic boundary
 * conditions at material interfaces, Poynting's theorem verification,
 * and EM energy/power computations.
 *
 * Nine-School Mapping:
 *   MIT 6.630 ? boundary value problems, Poynting theorem
 *   Berkeley EE117 ? EM energy/power, boundary conditions
 *   Michigan EECS 411 ? microwave power flow
 *
 * Reference: Ulaby & Ravaioli (2015) Ch.4,7; Jackson (1999) Ch.6;
 *            Harrington (1961) Ch.3
 */

#include "maxwell_defs.h"
#include "maxwell_field.h"
#include "maxwell_wave.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * L4: Constitutive Relations ? Material Response
 * ============================================================================ */

/**
 * @brief Compute D from E: D = ??E
 *
 * For isotropic media, D is parallel to E with magnitude scaled by ?.
 * Constitutive relation for electric fields in matter.
 */
maxwell_vec3_t maxwell_d_from_e(maxwell_vec3_t E, double epsilon);

/**
 * @brief Compute E from D: E = D/?
 */
maxwell_vec3_t maxwell_e_from_d(maxwell_vec3_t D, double epsilon);

/**
 * @brief Compute B from H: B = ??H
 *
 * Constitutive relation for magnetic fields in matter.
 */
maxwell_vec3_t maxwell_b_from_h(maxwell_vec3_t H, double mu);

/**
 * @brief Compute H from B: H = B/?
 */
maxwell_vec3_t maxwell_h_from_b(maxwell_vec3_t B, double mu);

/**
 * @brief Compute conduction current from E: J_c = ??E (Ohm's law at a point)
 */
maxwell_vec3_t maxwell_j_from_e(maxwell_vec3_t E, double sigma);

/**
 * @brief Compute displacement current density: J_d = ?D/?t = ???E/?t
 *
 * For time-harmonic fields: J_d = j??E
 */
maxwell_cvec3_t maxwell_displacement_current(maxwell_cvec3_t E,
    double angular_freq, double epsilon);

/**
 * @brief Initialize material parameters from relative values
 *
 * ? = ?_r???,  ? = ?_r???,  tan? = ?/(???) approx
 */
maxwell_material_t maxwell_material_init(double epsilon_r, double mu_r,
    double sigma, double breakdown_field);

/**
 * @brief Initialize free space material
 */
maxwell_material_t maxwell_material_free_space(void);

/**
 * @brief Compute plasma frequency ?_p from electron density
 */
double maxwell_plasma_frequency(double electron_density);

/* ============================================================================
 * L4: Charge and Current Source Models
 * ============================================================================ */

/**
 * @brief Electric field from a point charge (Coulomb's law)
 *
 * E(r) = (q / (4??)) ? (r - r') / |r - r'|?
 *
 * @param q    Point charge [C]
 * @param r_q  Charge position [m]
 * @param r    Observation point [m]
 * @param epsilon  Permittivity of medium [F/m]
 * @return E field at observation point [V/m]
 */
maxwell_vec3_t maxwell_point_charge_E(double q, maxwell_vec3_t r_q,
    maxwell_vec3_t r, double epsilon);

/**
 * @brief Electric scalar potential from a point charge
 *
 * ?(r) = q / (4??|r - r'|)
 */
double maxwell_point_charge_potential(double q, maxwell_vec3_t r_q,
    maxwell_vec3_t r, double epsilon);

/**
 * @brief Electric field from an electric dipole (two opposite charges ?q separated by d)
 *
 * E(r) = (1/(4??)) ? (3(p?hat{r})hat{r} - p) / r?
 *
 * where p = q?d is the dipole moment vector.
 *
 * @param p  Dipole moment vector [C?m]
 * @param r_pos  Dipole center position [m]
 * @param r  Observation point [m]
 * @param epsilon  Permittivity [F/m]
 * @return E field [V/m]
 */
maxwell_vec3_t maxwell_electric_dipole_E(maxwell_vec3_t p, maxwell_vec3_t r_pos,
    maxwell_vec3_t r, double epsilon);

/**
 * @brief Magnetic field from a steady line current (Biot-Savart law)
 *
 * B(r) = (?I/(4?)) ? ? dl' ? (r - r')/|r - r'|?
 *
 * For an infinite straight wire along z-axis:
 *   B(r) = (?I/(2??)) ? hat{?}
 *
 * @param I       Current [A]
 * @param r_wire  Point on wire [m] (wire extends along z-axis)
 * @param r       Observation point [m]
 * @param mu      Permeability [H/m]
 * @return B field [T]
 */
maxwell_vec3_t maxwell_infinite_wire_B(double current, maxwell_vec3_t r_wire,
    maxwell_vec3_t r, double mu);

/**
 * @brief Magnetic field on axis of a circular current loop
 *
 * B_z(z) = (?I a?) / (2(a? + z?)^(3/2))
 *
 * @param I     Current [A]
 * @param a     Loop radius [m]
 * @param z     Axial distance from loop center [m]
 * @param mu    Permeability [H/m]
 * @return B field magnitude along axis [T]
 */
double maxwell_circular_loop_B_axis(double current, double a, double z, double mu);

/**
 * @brief Magnetic vector potential A for a current-carrying wire segment
 *
 * A(r) = (?/(4?)) ? ? J(r')/|r - r'| dV'
 *
 * For time-varying fields, this generalizes to the retarded potential.
 */
maxwell_vec3_t maxwell_vector_potential_wire(maxwell_vec3_t J,
    maxwell_vec3_t r_src, double length, maxwell_vec3_t r, double mu);

/* ============================================================================
 * L4: Boundary Conditions at Material Interfaces
 * ============================================================================ */

/**
 * @brief Apply boundary conditions for tangential E field
 *
 * At a dielectric interface:
 *   hat{n} ? (E? - E?) = 0  ?  E?t = E?t
 *
 * Tangential E is continuous across any interface.
 */
maxwell_error_t maxwell_bc_tangential_E(maxwell_vec3_t E1, maxwell_vec3_t E2,
    maxwell_vec3_t normal, maxwell_vec3_t *E2_corrected,
    maxwell_vec3_t *E1_corrected);

/**
 * @brief Apply boundary conditions for tangential H field
 *
 * hat{n} ? (H? - H?) = J_s  (surface current)
 *
 * For dielectric (no surface current): H?t = H?t
 * For PEC: hat{n} ? H = J_s (H tangential at PEC surface determines surface current)
 */
maxwell_error_t maxwell_bc_tangential_H(maxwell_vec3_t H1, maxwell_vec3_t H2,
    maxwell_vec3_t normal, maxwell_vec3_t J_surface,
    maxwell_vec3_t *H2_corrected, maxwell_vec3_t *H1_corrected);

/**
 * @brief Apply boundary conditions for normal D field
 *
 * hat{n} ? (D? - D?) = ?_s  (surface charge density)
 *
 * For no surface charge: D?n = D?n (normal D is continuous)
 */
maxwell_error_t maxwell_bc_normal_D(maxwell_vec3_t D1, maxwell_vec3_t D2,
    maxwell_vec3_t normal, double rho_surface);

/**
 * @brief Apply boundary conditions for normal B field
 *
 * hat{n} ? (B? - B?) = 0  ?  B?n = B?n
 *
 * Normal B is always continuous (no magnetic monopoles).
 */
maxwell_error_t maxwell_bc_normal_B(maxwell_vec3_t B1, maxwell_vec3_t B2,
    maxwell_vec3_t normal);

/**
 * @brief Compute surface current on a PEC boundary
 *
 * J_s = hat{n} ? H  (at the PEC surface)
 *
 * Used for Method of Moments (MoM) formulations.
 */
maxwell_vec3_t maxwell_surface_current_pec(maxwell_vec3_t H_tangential,
    maxwell_vec3_t normal);

/**
 * @brief Compute induced surface charge on a PEC boundary
 *
 * ?_s = hat{n} ? D = ? ? hat{n} ? E
 */
double maxwell_surface_charge_pec(maxwell_vec3_t E_normal,
    maxwell_vec3_t normal, double epsilon);

/* ============================================================================
 * L4: Poynting's Theorem and EM Power
 * ============================================================================ */

/**
 * @brief Compute instantaneous Poynting vector: S = E ? H [W/m?]
 *
 * Represents instantaneous power flow per unit area.
 */
maxwell_vec3_t maxwell_poynting_instant(maxwell_vec3_t E, maxwell_vec3_t H);

/**
 * @brief Compute time-average Poynting vector: S_avg = ? Re{E ? H*} [W/m?]
 *
 * For time-harmonic fields with e^{j?t} convention.
 */
maxwell_cvec3_t maxwell_poynting_average(maxwell_cvec3_t E, maxwell_cvec3_t H);

/**
 * @brief Compute electric energy density: u_e = ? ?|E|? [J/m?]
 */
double maxwell_energy_density_electric(maxwell_vec3_t E, double epsilon);

/**
 * @brief Compute magnetic energy density: u_m = ? ?|H|? [J/m?]
 */
double maxwell_energy_density_magnetic(maxwell_vec3_t H, double mu);

/**
 * @brief Compute total EM energy density: u = u_e + u_m [J/m?]
 */
double maxwell_energy_density_total(maxwell_vec3_t E, maxwell_vec3_t H,
    double epsilon, double mu);

/**
 * @brief Compute ohmic power loss density: p_loss = J?E = ?|E|? [W/m?]
 *
 * Joule heating per unit volume.
 */
double maxwell_power_loss_density(maxwell_vec3_t E, double sigma);

/**
 * @brief Compute power flow through a surface element dA = dA?hat{n}
 *
 * P = ?_S S?dA  ?  for uniform S on flat area A:
 * P = (S?hat{n}) ? A
 */
double maxwell_power_through_surface(maxwell_vec3_t S,
    maxwell_vec3_t normal, double area);

/**
 * @brief Verify Poynting's theorem for a given field configuration
 *
 * Checks: -?u/?t = ??S + J?E
 * (rate of energy decrease = power outflow + ohmic dissipation)
 *
 * For time-harmonic fields (complex Poynting theorem):
 *   -? ? J*?E dV = ? ?(E?H*)?dS + 2j? ? (??|H|? - ??|E|?) dV
 *
 * @param[out] residual  LHS - RHS norm, should be ~0 for valid fields
 */
maxwell_error_t maxwell_verify_poynting_theorem(maxwell_field_t *field,
    maxwell_material_t mat, double *residual);

/**
 * @brief Compute electromagnetic force via Maxwell stress tensor
 *
 * The i-th component of EM force on a charge distribution enclosed by surface S:
 *   F_i = ?_S T_ij ? n_j dS
 *
 * where the Maxwell stress tensor is:
 *   T_ij = ?(E_i E_j - ??_ij|E|?) + (1/?)(B_i B_j - ??_ij|B|?)
 */
maxwell_error_t maxwell_stress_tensor(maxwell_vec3_t E, maxwell_vec3_t B,
    double epsilon, double mu, double T[3][3]);

/* ============================================================================
 * L6: Wave Impedance and Admittance
 * ============================================================================ */

/**
 * @brief Wave impedance of a uniform plane wave in medium
 *
 * Z_w = E/H = ? for TEM waves in unbounded medium
 */
double maxwell_wave_impedance(maxwell_material_t mat);

/**
 * @brief Input impedance of a short-circuited transmission line
 *
 * Z_in_sc = jZ? tan(?l)
 *
 * Useful for stub matching and resonant circuit design.
 */
double complex maxwell_input_impedance_sc(double z0, double beta,
    double length, double alpha);

/**
 * @brief Input impedance of an open-circuited transmission line
 *
 * Z_in_oc = -jZ? cot(?l)
 */
double complex maxwell_input_impedance_oc(double z0, double beta,
    double length, double alpha);

/**
 * @brief Reflection coefficient from load impedance
 *
 * ? = (Z_L - Z?) / (Z_L + Z?)
 */
double complex maxwell_reflection_coefficient_from_load(double complex ZL,
    double Z0);

/* ============================================================================
 * L7: Application ? Link Budget and Free-Space Path Loss
 * ============================================================================ */

/**
 * @brief Compute free-space path loss (Friis transmission equation)
 *
 * P_r = P_t ? G_t ? G_r ? (?/(4?R))?
 *
 * FSPL [dB] = 20log??(4?R/?) = 32.45 + 20log??(f_MHz) + 20log??(R_km)
 *
 * @param pt  Transmit power [W]
 * @param gt  Transmit antenna gain (linear)
 * @param gr  Receive antenna gain (linear)
 * @param frequency  Frequency [Hz]
 * @param distance   Distance R [m]
 * @return Received power [W]
 */
double maxwell_friis_received_power(double pt, double gt, double gr,
    double frequency, double distance);

/**
 * @brief Compute free-space path loss in dB
 *
 * FSPL_dB = 20log??(4?R/?)
 */
double maxwell_free_space_path_loss_db(double frequency, double distance);

/* ============================================================================
 * L7: Application ? Antenna Near-Field / Far-Field Boundary
 * ============================================================================ */

/**
 * @brief Compute Fraunhofer far-field distance
 *
 * R_ff = 2D?/?
 *
 * where D is the largest antenna dimension.
 * Beyond R_ff, the radiation pattern is essentially independent of distance.
 */
double maxwell_fraunhofer_distance(double max_dimension, double wavelength);

/**
 * @brief Compute reactive near-field boundary
 *
 * R_nf = 0.62??(D?/?)
 */
double maxwell_reactive_near_field_distance(double max_dimension,
    double wavelength);

/* ============================================================================
 * L8: Anisotropic and Gyrotropic Media
 * ============================================================================ */

/**
 * @brief Compute permittivity tensor for magnetized plasma (Appleton-Hartree)
 *
 * For a cold magnetized plasma with DC magnetic field B? along z:
 *   [?] = ?? [ S   -jD   0 ]
 *              [ jD   S    0 ]
 *              [ 0    0    P ]
 *
 * where S, D, P are the Stix parameters.
 *
 * @param omega        Operating angular frequency [rad/s]
 * @param omega_p      Plasma frequency [rad/s]
 * @param omega_c      Electron cyclotron frequency = eB?/m [rad/s]
 * @param[out] S,D,P   Stix parameters
 */
maxwell_error_t maxwell_stix_parameters(double omega, double omega_p,
    double omega_c, double *S, double *D, double *P);

/**
 * @brief Compute Faraday rotation angle for wave in magnetized plasma
 *
 * ?_F = (?/2c) ? (n_R - n_L) ? L
 *
 * where n_R and n_L are refractive indices for R-wave and L-wave.
 * Faraday rotation is used in radio astronomy and GPS ionospheric correction.
 */
double maxwell_faraday_rotation(double omega, double omega_p,
    double omega_c, double path_length);

/* ============================================================================
 * Analytical Solutions (from maxwell_analytical.c)
 * ============================================================================ */

double maxwell_parallel_plate_capacitance(double area, double separation, double epsilon);
double maxwell_fringing_correction_factor(double radius, double separation);
double maxwell_spherical_capacitance(double r_inner, double r_outer, double epsilon);
double maxwell_coaxial_capacitance(double r_inner, double r_outer, double length, double epsilon);
double maxwell_solenoid_inductance(double N_turns, double area, double length, double mu);
double maxwell_toroid_inductance(double N_turns, double r_major, double r_minor, double mu);
void maxwell_rectangular_cavity_resonance(double a, double b, double d,
    int m, int n, int p, maxwell_material_t fill, double *f_res, double *Q_factor);
double maxwell_rayleigh_scattering_cross_section(double radius, double lambda,
    double eps_r_particle, double eps_r_medium);
double maxwell_mie_size_parameter(double radius, double lambda);
double maxwell_quarter_wave_impedance(double z0, double zL);
double maxwell_rcs_sphere_optical(double radius);
double maxwell_rcs_flat_plate(double area, double lambda);
double maxwell_ionospheric_critical_frequency(double electron_density);
double maxwell_goubau_line_impedance(double conductor_radius, double coating_radius,
    double eps_r_coating, double frequency);

#ifdef __cplusplus
}
#endif

#endif /* MAXWELL_SOURCES_H */
