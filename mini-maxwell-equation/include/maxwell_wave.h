#ifndef MAXWELL_WAVE_H
#define MAXWELL_WAVE_H
/**
 * @file maxwell_wave.h
 * @brief Plane wave solutions and propagation (L4-L6: Laws, Algorithms, Canonical Problems)
 *
 * Implements plane wave solutions to Maxwell's equations in lossless,
 * lossy, and dispersive media. Covers all canonical wave propagation
 * phenomena: reflection, refraction, dispersion, polarization.
 *
 * Nine-School Mapping:
 *   MIT 6.630 ? uniform plane waves, wave equation, reflection/transmission
 *   Stanford EE359 ? wireless channel wave propagation
 *   Michigan EECS 411 ? microwave wave propagation
 *   Tsinghua EM ? plane waves in various media
 *
 * Reference: Ulaby & Ravaioli (2015) Ch.7-8; Balanis (2012) Ch.2-5;
 *            Pozar, Microwave Engineering (2012)
 */

#include "maxwell_defs.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * L4: Wave Equation and Fundamental Parameters
 * ============================================================================ */

/**
 * @brief Compute wave number k = ??(??) = ?/c [rad/m]
 *
 * In free space: k? = 2?/?? = ?/c?
 * In material:  k  = k???(?_r??_r)
 */
double maxwell_wave_number(double angular_freq, maxwell_material_t mat);

/**
 * @brief Compute intrinsic impedance ? = ?(?/?) [?]
 *
 * Free space: ?? = 377 ?
 * Lossless dielectric: ? = ????(?_r/?_r)
 * Lossy: ?_c = ?(?/(? - j?/?)) ? complex
 */
double maxwell_intrinsic_impedance(maxwell_material_t mat);

/**
 * @brief Compute complex intrinsic impedance for lossy media
 *
 * ?_c = ?(j?? / (? + j??))
 */
double complex maxwell_complex_impedance(double angular_freq, maxwell_material_t mat);

/**
 * @brief Compute phase velocity v_p = ?/k = 1/?(??) [m/s]
 */
double maxwell_phase_velocity(maxwell_material_t mat);

/**
 * @brief Compute group velocity v_g = d?/dk [m/s]
 *
 * For nondispersive media: v_g = v_p
 * For waveguide: v_g = c??(1 - (f_c/f)?)
 */
double maxwell_group_velocity(double angular_freq, maxwell_material_t mat,
    double dk_domega);

/**
 * @brief Compute wavelength ? = 2?/k = v_p/f [m]
 */
double maxwell_wavelength(double frequency, maxwell_material_t mat);

/**
 * @brief Compute refractive index n = c?/v_p = ?(?_r??_r)
 */
double maxwell_refractive_index(maxwell_material_t mat);

/* ============================================================================
 * L4: Attenuation and Loss
 * ============================================================================ */

/**
 * @brief Compute attenuation constant ? for a lossy medium [Np/m]
 *
 * For good dielectric (? ? ??):
 *   ? ? (?/2)??(?/?)
 *
 * For good conductor (? ? ??):
 *   ? ? ?(?f??)
 *
 * @param angular_freq  ? [rad/s]
 * @param mat  Material parameters
 * @return ? [Np/m]
 */
double maxwell_attenuation_constant(double angular_freq, maxwell_material_t mat);

/**
 * @brief Compute skin depth ? = 1/? [m]
 *
 * Skin depth is the distance over which field amplitude decays by factor 1/e.
 * For copper at 1 GHz: ? ? 2 ?m
 */
double maxwell_skin_depth(double angular_freq, maxwell_material_t mat);

/**
 * @brief Compute complex propagation constant ? = ? + j?
 *
 * ?? = j??(? + j??)
 */
double complex maxwell_propagation_constant(double angular_freq, maxwell_material_t mat);

/**
 * @brief Loss tangent tan ? = ?/(??) = ?''/?'
 *
 * Good dielectric: tan ? ? 1
 * Good conductor:  tan ? ? 1
 */
double maxwell_loss_tangent(double angular_freq, maxwell_material_t mat);

/* ============================================================================
 * L5: Uniform Plane Wave Solutions
 * ============================================================================ */

/**
 * @brief Create a uniform plane wave descriptor
 *
 * Given frequency, E-field amplitude, propagation direction, and material,
 * computes all derived wave parameters (k, ?, ?, v_p, polarization).
 *
 * H field is obtained from: H = (1/?) hat{k} ? E
 *
 * @param frequency  f [Hz]
 * @param E0         Complex E-field amplitude [V/m]
 * @param k_dir      Unit vector in propagation direction
 * @param mat        Medium material parameters
 * @param[out] wave  Resulting plane wave descriptor
 * @return MAXWELL_OK on success
 */
maxwell_error_t maxwell_plane_wave_create(double frequency,
    maxwell_cvec3_t E0, maxwell_vec3_t k_dir, maxwell_material_t mat,
    maxwell_plane_wave_t *wave);

/**
 * @brief Evaluate E field of a plane wave at position r
 *
 * E(r) = E? ? exp(-jk?r)
 * For lossy media: k = ? - j? (complex), so amplitude decays with distance.
 *
 * @param wave  Plane wave descriptor
 * @param r     Observation point [m]
 * @return E(r) complex phasor
 */
maxwell_cvec3_t maxwell_plane_wave_E_at(maxwell_plane_wave_t *wave,
    maxwell_vec3_t r);

/**
 * @brief Evaluate H field of a plane wave at position r
 *
 * H(r) = (1/?_c) hat{k} ? E(r)
 */
maxwell_cvec3_t maxwell_plane_wave_H_at(maxwell_plane_wave_t *wave,
    maxwell_vec3_t r);

/**
 * @brief Evaluate instantaneous (time-domain) E field
 *
 * E(r,t) = Re{E? ? e^{j(?t - k?r)}}
 *        = |E?| cos(?t - ??r + ??) ? e^{-??r}
 *
 * @param wave  Plane wave descriptor
 * @param r     Observation point [m]
 * @param t     Time [s]
 * @return Instantaneous real E field vector
 */
maxwell_vec3_t maxwell_plane_wave_E_instant(maxwell_plane_wave_t *wave,
    maxwell_vec3_t r, double t);

/**
 * @brief Evaluate instantaneous H field
 */
maxwell_vec3_t maxwell_plane_wave_H_instant(maxwell_plane_wave_t *wave,
    maxwell_vec3_t r, double t);

/**
 * @brief Compute time-average Poynting vector magnitude for a plane wave
 *
 * S_avg = ? Re{E ? H*} = ?|E?|?/? ? e^{-2?z} [W/m?]
 */
double maxwell_plane_wave_power_density(maxwell_plane_wave_t *wave);

/* ============================================================================
 * L5: Polarization Analysis
 * ============================================================================ */

/**
 * @brief Determine polarization state from E-field components
 *
 * Analyzes E_x and E_y phasors (assuming propagation in +z direction)
 * to determine the polarization type.
 *
 * @param Ex  x-component of E field phasor
 * @param Ey  y-component of E field phasor
 * @return Polarization type enum
 */
maxwell_polarization_t maxwell_determine_polarization(double complex Ex,
    double complex Ey);

/**
 * @brief Compute axial ratio for elliptical polarization
 *
 * AR = E_major / E_minor (?1)
 * Linear: AR ? ?
 * Circular: AR = 1
 */
double maxwell_axial_ratio(double complex Ex, double complex Ey);

/**
 * @brief Compute polarization tilt angle ? [rad]
 *
 * The tilt angle of the polarization ellipse major axis relative to x-axis.
 */
double maxwell_polarization_tilt(double complex Ex, double complex Ey);

/**
 * @brief Generate circularly polarized E-field from linear components
 *
 * RHC: E = E? (x_hat - j?y_hat) / ?2  ? rotates clockwise looking into +z
 * LHC: E = E? (x_hat + j?y_hat) / ?2  ? rotates counter-clockwise
 */
maxwell_cvec3_t maxwell_circular_polarization(double amplitude,
    maxwell_polarization_t handedness);

/**
 * @brief Compute polarization mismatch loss factor
 *
 * PLF = |\hat{?}_tx ? \hat{?}_rx*|?
 *
 * For identical polarization: PLF = 1 (0 dB loss)
 * For orthogonal linear: PLF = 0 (complete loss)
 * For RHCP vs LHCP: PLF = 0 (complete loss)
 */
double maxwell_polarization_loss_factor(maxwell_cvec3_t E_tx,
    maxwell_cvec3_t E_rx);

/* ============================================================================
 * L6: Reflection and Transmission at Planar Interface
 * ============================================================================ */

/**
 * @brief Compute Fresnel coefficients for dielectric-dielectric interface
 *
 * Normal incidence (?_i = 0):
 *   ? = (?? - ??) / (?? + ??)
 *   ? = 2?? / (?? + ??)
 *
 * Oblique incidence ? TE polarization (E perpendicular to plane of incidence):
 *   ?_TE = (??cos?_i - ??cos?_t) / (??cos?_i + ??cos?_t)
 *   ?_TE = 2??cos?_i / (??cos?_i + ??cos?_t)
 *
 * Oblique incidence ? TM polarization (E parallel to plane of incidence):
 *   ?_TM = (??cos?_t - ??cos?_i) / (??cos?_t + ??cos?_i)
 *   ?_TM = 2??cos?_i / (??cos?_t + ??cos?_i)
 *
 * Snell's law: n? sin(?_i) = n? sin(?_t)
 *
 * @param n1  Refractive index of medium 1 (incident side)
 * @param n2  Refractive index of medium 2 (transmitted side)
 * @param eta1 Intrinsic impedance of medium 1 [?]
 * @param eta2 Intrinsic impedance of medium 2 [?]
 * @param theta_i Incident angle [rad]
 * @param[out] fresnel Result with reflection/transmission coefficients
 * @return MAXWELL_OK on success
 */
maxwell_error_t maxwell_fresnel_coefficients(double n1, double n2,
    double eta1, double eta2, double theta_i, maxwell_fresnel_t *fresnel);

/**
 * @brief Compute reflection coefficient at normal incidence (specialized fast path)
 */
double maxwell_normal_reflection_coefficient(maxwell_material_t mat1,
    maxwell_material_t mat2);

/**
 * @brief Compute transmission coefficient at normal incidence
 */
double maxwell_normal_transmission_coefficient(maxwell_material_t mat1,
    maxwell_material_t mat2);

/**
 * @brief Compute Brewster angle ?_B = atan(n?/n?) [rad]
 *
 * At the Brewster angle, TM reflection coefficient ?_TM = 0.
 * Only TM polarization has a Brewster angle; TE does not.
 */
double maxwell_brewster_angle(double n1, double n2);

/**
 * @brief Compute critical angle for total internal reflection
 *
 * ?_c = asin(n?/n?), requires n? > n?
 * For ?_i > ?_c, |?| = 1 and the transmitted wave is evanescent.
 */
double maxwell_critical_angle(double n1, double n2);

/**
 * @brief Compute full reflection/transmission field vectors at an interface
 *
 * Given incident plane wave and interface parameters, computes reflected
 * and transmitted E and H fields using Fresnel coefficients.
 */
maxwell_error_t maxwell_reflection_solve(maxwell_plane_wave_t *incident,
    double n1, double n2, double theta_i,
    maxwell_reflection_t *result);

/**
 * @brief Compute standing wave ratio (SWR) from reflection coefficient
 *
 * SWR = (1 + |?|) / (1 - |?|)
 *
 * Matched: |?| = 0 ? SWR = 1
 * Total reflection: |?| = 1 ? SWR ? ?
 */
double maxwell_standing_wave_ratio(double reflection_coeff_mag);

/* ============================================================================
 * L6: Wave Propagation in Dispersive Media (L8 Advanced)
 * ============================================================================ */

/**
 * @brief Compute Debye model complex permittivity
 *
 * ?(?) = ?? + ?? / (1 + j??)
 *
 * Applies to polar liquids (e.g., water). The relaxation time ? characterizes
 * the molecular reorientation dynamics.
 */
double complex maxwell_permittivity_debye(double angular_freq,
    maxwell_dispersive_mat_t *dp);

/**
 * @brief Compute Lorentz model complex permittivity
 *
 * ?(?) = ?? + ?????? / (??? - ?? + j??)
 *
 * Models bound electron resonances in dielectrics (Lorentz oscillator).
 */
double complex maxwell_permittivity_lorentz(double angular_freq,
    maxwell_dispersive_mat_t *dp);

/**
 * @brief Compute Drude model complex permittivity for metals
 *
 * ?(?) = ?? (1 - ?_p? / (?? - j??))
 *
 * Free electron gas model. For frequencies ? < ?_p, ?' < 0 (metal-like).
 * Plasma frequency ?_p = ?(N?e?/(???m_e))
 */
double complex maxwell_permittivity_drude(double angular_freq,
    double plasma_freq, double gamma);

/**
 * @brief Compute plasma frequency for a given electron density
 *
 * ?_p = ?(N_e ? e? / (?? ? m_e))
 *
 * @param electron_density  N_e [m??]
 * @return ?_p [rad/s]
 */
double maxwell_plasma_frequency(double electron_density);

/**
 * @brief Compute group velocity dispersion (GVD) parameter
 *
 * GVD = ?? = d??/d?? [s?/m]
 *
 * Determines pulse broadening in optical fibers:
 * Normal dispersion (?? > 0): red travels faster than blue
 * Anomalous dispersion (?? < 0): blue travels faster than red
 */
double maxwell_gvd_parameter(double angular_freq, maxwell_dispersive_mat_t *dp);

#ifdef __cplusplus
}
#endif

#endif /* MAXWELL_WAVE_H */
