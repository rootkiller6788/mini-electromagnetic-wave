/**
 * @file maxwell_wave.c
 * @brief Plane wave solutions and wave propagation (L4-L6, L8)
 *
 * Implements plane wave solutions of Maxwell's equations:
 * - Wave parameters (k, eta, phase/group velocity, wavelength)
 * - Attenuation, skin depth, complex propagation constant
 * - Uniform plane wave field evaluation (time-harmonic and instantaneous)
 * - Polarization analysis (linear, circular, elliptical)
 * - Fresnel reflection/transmission coefficients
 * - Dispersive media (Debye, Lorentz, Drude)
 *
 * Reference: Ulaby & Ravaioli (2015) Ch.7-8; Balanis (2012) Ch.2-5;
 *            Pozar, Microwave Engineering (2012); Jackson (1999)
 * Nine-School: MIT 6.630, Stanford EE359, Michigan EECS 411, Tsinghua EM
 */

#include "maxwell_wave.h"
#include "maxwell_field.h"
#include <math.h>
#include <string.h>

/* ============================================================================
 * L4: Wave Equation and Fundamental Parameters
 * ============================================================================ */

double maxwell_wave_number(double angular_freq, maxwell_material_t mat)
{
    /* k = omega * sqrt(mu*epsilon) = omega / v_p [rad/m]
     * Phase accumulated per unit length along propagation direction. */
    return angular_freq * sqrt(mat.mu * mat.epsilon);
}

double maxwell_intrinsic_impedance(maxwell_material_t mat)
{
    /* eta = sqrt(mu/epsilon) [Ohm]
     * Ratio of E to H field magnitudes for a uniform plane wave.
     * Free space: eta_0 ~ 377 Ohm */
    if (mat.epsilon <= 0.0) return MAXWELL_ETA0;
    return sqrt(mat.mu / mat.epsilon);
}

double complex maxwell_complex_impedance(double angular_freq, maxwell_material_t mat)
{
    /* For lossy media: eta_c = sqrt(j*w*mu / (sigma + j*w*epsilon))
     *
     * In a good conductor (sigma >> w*epsilon):
     *   eta_c ~ (1+j) * sqrt(w*mu/(2*sigma))  -- magnitude is small, phase ~45 degrees
     *
     * In a good dielectric (sigma << w*epsilon):
     *   eta_c ~ sqrt(mu/epsilon) = eta (real)
     */
    double complex num = I * angular_freq * mat.mu;
    double complex den = mat.sigma + I * angular_freq * mat.epsilon;
    return csqrt(num / den);
}

double maxwell_phase_velocity(maxwell_material_t mat)
{
    /* v_p = 1/sqrt(mu*epsilon) = c_0/sqrt(mu_r*epsilon_r) [m/s]
     * Speed at which constant-phase points travel. */
    return 1.0 / sqrt(mat.mu * mat.epsilon);
}

double maxwell_group_velocity(double angular_freq, maxwell_material_t mat,
    double dk_domega)
{
    (void)angular_freq; (void)mat; /* may be used in future dispersive enhancements */
    /* v_g = d(omega)/dk = 1/(dk/domega) [m/s]
     *
     * For non-dispersive media: v_g = v_p = 1/sqrt(mu*epsilon)
     * For waveguide above cutoff: v_g = c * sqrt(1 - (fc/f)^2) < c
     * For anomalous dispersion: v_g can exceed c (but signal velocity doesn't)
     *
     * If dk_domega is not directly available, default to v_p. */
    if (dk_domega > 0.0) return 1.0 / dk_domega;
    return maxwell_phase_velocity(mat);
}

double maxwell_wavelength(double frequency, maxwell_material_t mat)
{
    /* lambda = v_p / f = 2*pi/k [m]
     * Spatial period of the wave. */
    if (frequency <= 0.0) return 0.0;
    return maxwell_phase_velocity(mat) / frequency;
}

double maxwell_refractive_index(maxwell_material_t mat)
{
    /* n = c_0 / v_p = sqrt(epsilon_r * mu_r)
     * For non-magnetic materials (mu_r ~ 1): n ~ sqrt(epsilon_r) */
    return MAXWELL_C0 / maxwell_phase_velocity(mat);
}

/* ============================================================================
 * L4: Attenuation and Loss in Lossy Media
 * ============================================================================ */

double maxwell_attenuation_constant(double angular_freq, maxwell_material_t mat)
{
    /* alpha = attenuation constant [Np/m]
     *
     * Derived from complex propagation constant gamma = alpha + j*beta
     * where gamma^2 = j*w*mu*(sigma + j*w*epsilon).
     *
     * Full expression:
     *   alpha = w * sqrt(mu*epsilon/2 * (sqrt(1 + (sigma/(w*epsilon))^2) - 1))
     *
     * Good dielectric approximation (sigma << w*epsilon):
     *   alpha ~ (sigma/2) * sqrt(mu/epsilon)
     *
     * Good conductor approximation (sigma >> w*epsilon):
     *   alpha ~ sqrt(pi*f*mu*sigma) = 1/delta_skin
     */
    double we = angular_freq * mat.epsilon;
    if (we <= 0.0 && mat.sigma <= 0.0) return 0.0;

    if (mat.sigma < 1e-12) return 0.0; /* effectively lossless */

    double ratio = mat.sigma / we;
    /* Use the exact expression avoiding overflow */
    double term = sqrt(1.0 + ratio * ratio);
    return angular_freq * sqrt(mat.mu * mat.epsilon / 2.0 * (term - 1.0));
}

double maxwell_skin_depth(double angular_freq, maxwell_material_t mat)
{
    /* Skin depth delta = 1/alpha = sqrt(2/(w*mu*sigma)) for good conductors
     * The distance over which field amplitude decays by factor e^(-1).
     *
     * Copper at 1 GHz: delta ~ 2.1 um
     * Copper at 60 Hz:  delta ~ 8.5 mm
     * Sea water at 1 MHz: delta ~ 0.25 m
     */
    double alpha = maxwell_attenuation_constant(angular_freq, mat);
    if (alpha < 1e-15) return 1e15; /* effectively infinite */
    return 1.0 / alpha;
}

double complex maxwell_propagation_constant(double angular_freq, maxwell_material_t mat)
{
    /* gamma = alpha + j*beta = j*w*sqrt(mu*epsilon_c)
     * where epsilon_c = epsilon - j*sigma/w is the complex permittivity.
     *
     * gamma^2 = j*w*mu*(sigma + j*w*epsilon) = -w^2*mu*epsilon + j*w*mu*sigma
     *
     * The real part gamma yields:
     *   E(z) = E_0 * exp(-alpha*z) * exp(-j*beta*z)
     */
    double complex eps_c = mat.epsilon - I * mat.sigma / angular_freq;
    double complex k = angular_freq * csqrt(mat.mu * eps_c);
    /* gamma = j*k in e^(-j*k*z) convention -> gamma = alpha + j*beta */
    return I * k; /* alpha = Re(gamma), beta = Im(gamma) */
}

double maxwell_loss_tangent(double angular_freq, maxwell_material_t mat)
{
    /* tan(delta) = sigma/(w*epsilon) = epsilon''/epsilon'
     * Characterizes energy loss per cycle.
     *
     * Good dielectric: tan(delta) << 1 (e.g., teflon ~ 0.0002)
     * Lossy dielectric: tan(delta) ~ 0.01-0.1 (e.g., FR-4 ~ 0.02)
     * Good conductor: tan(delta) >> 1 (e.g., copper ~ 10^8 at 1 GHz)
     */
    double we = angular_freq * mat.epsilon;
    if (we < 1e-20) return 1e20;
    return mat.sigma / we;
}


/* ============================================================================
 * L5: Uniform Plane Wave Creation and Field Evaluation
 * ============================================================================ */

maxwell_error_t maxwell_plane_wave_create(double frequency,
    maxwell_cvec3_t E0, maxwell_vec3_t k_dir, maxwell_material_t mat,
    maxwell_plane_wave_t *wave)
{
    if (!wave) return MAXWELL_ERR_NULL_PTR;
    if (frequency <= 0.0) return MAXWELL_ERR_INVALID_ARG;

    double omega = 2.0 * 3.14159265358979323846 * frequency;
    double k_mag = maxwell_wave_number(omega, mat);
    maxwell_vec3_t k_unit = maxwell_vec3_unit(k_dir);

    wave->frequency = frequency;
    wave->angular_freq = omega;
    wave->k_vector = maxwell_vec3_scale(k_mag, k_unit);
    wave->E0 = E0;
    wave->wave_impedance = maxwell_intrinsic_impedance(mat);
    wave->phase_velocity = maxwell_phase_velocity(mat);
    wave->wavelength = maxwell_wavelength(frequency, mat);
    wave->alpha = maxwell_attenuation_constant(omega, mat);
    wave->beta = k_mag;
    wave->polarization = maxwell_determine_polarization(E0.x, E0.y);

    return MAXWELL_OK;
}

maxwell_cvec3_t maxwell_plane_wave_E_at(maxwell_plane_wave_t *wave, maxwell_vec3_t r)
{
    /* E(r) = E_0 * exp(-j*k.r) = E_0 * exp(-alpha*(k_hat.r)) * exp(-j*beta*(k_hat.r))
     *
     * For lossless media (alpha=0): E(r) = E_0 * exp(-j*k.r) ? pure phase shift
     * For lossy media (alpha>0): amplitude decays exponentially with distance.
     */
    if (!wave) return maxwell_cvec3_zero();
    double k_dot_r = maxwell_vec3_dot(wave->k_vector, r);
    double complex phase = cexp(-I * k_dot_r);
    /* For lossy media, incorporate alpha */
    if (wave->alpha > 0.0) {
        double dist = maxwell_vec3_norm(r);
        phase *= exp(-wave->alpha * dist);
    }
    return maxwell_cvec3_scale(phase, wave->E0);
}

maxwell_cvec3_t maxwell_plane_wave_H_at(maxwell_plane_wave_t *wave, maxwell_vec3_t r)
{
    /* H(r) = (1/eta) * k_hat x E(r)
     *
     * For TEM plane waves, E, H, and k form a right-handed orthogonal triad:
     *   E is perpendicular to k (div E = 0 in source-free region)
     *   H is perpendicular to both k and E
     *   k_hat x E propagates power in the k_hat direction
     */
    if (!wave) return maxwell_cvec3_zero();
    maxwell_cvec3_t E_r = maxwell_plane_wave_E_at(wave, r);
    maxwell_vec3_t k_hat = maxwell_vec3_unit(wave->k_vector);
    /* k_hat x E ? cross product of a real vector with a complex vector */
    maxwell_cvec3_t k_hat_c = maxwell_cvec3_make(k_hat.x, k_hat.y, k_hat.z);
    maxwell_cvec3_t cross = maxwell_cvec3_cross(k_hat_c, E_r);
    return maxwell_cvec3_scale(1.0 / wave->wave_impedance, cross);
}

maxwell_vec3_t maxwell_plane_wave_E_instant(maxwell_plane_wave_t *wave,
    maxwell_vec3_t r, double t)
{
    /* Instantaneous field: E(r,t) = Re{E_0 * exp(j*(w*t - k.r))}
     *
     * This converts the phasor representation back to the time domain.
     * The e^(j*w*t) convention means the physical field rotates
     * counter-clockwise in the complex plane.
     */
    if (!wave) return maxwell_vec3_zero();
    double k_dot_r = maxwell_vec3_dot(wave->k_vector, r);
    double phase = wave->angular_freq * t - k_dot_r;
    double amp_x = creal(wave->E0.x * cexp(I * phase));
    double amp_y = creal(wave->E0.y * cexp(I * phase));
    double amp_z = creal(wave->E0.z * cexp(I * phase));
    return maxwell_vec3_make(amp_x, amp_y, amp_z);
}

maxwell_vec3_t maxwell_plane_wave_H_instant(maxwell_plane_wave_t *wave,
    maxwell_vec3_t r, double t)
{
    if (!wave) return maxwell_vec3_zero();
    maxwell_vec3_t E_inst = maxwell_plane_wave_E_instant(wave, r, t);
    maxwell_vec3_t k_hat = maxwell_vec3_unit(wave->k_vector);
    maxwell_vec3_t cross = maxwell_vec3_cross(k_hat, E_inst);
    return maxwell_vec3_scale(1.0 / wave->wave_impedance, cross);
}

double maxwell_plane_wave_power_density(maxwell_plane_wave_t *wave)
{
    /* Time-average Poynting vector magnitude:
     *   S_avg = (1/2) * Re{E x H*} = (1/2) * |E_0|^2 / eta  [W/m^2]
     *
     * For a plane wave propagating in the +z direction:
     *   E x H* points in the +z direction
     *   |E x H*| = |E| * |H| = |E|^2 / eta (since E and H are orthogonal)
     */
    if (!wave) return 0.0;
    double E0_sq = maxwell_cvec3_norm_sq(wave->E0);
    return 0.5 * E0_sq / wave->wave_impedance;
}

/* ============================================================================
 * L5: Polarization Analysis
 * ============================================================================ */

maxwell_polarization_t maxwell_determine_polarization(double complex Ex, double complex Ey)
{
    /* Determine polarization state by analyzing the relative
     * magnitude and phase of Ex and Ey components.
     *
     * Let Ex = |Ex|*exp(j*phi_x), Ey = |Ey|*exp(j*phi_y)
     * Delta = phi_y - phi_x
     *
     * Linear: Delta = 0 or pi (Ey/Ex is real)
     * Circular: |Ex| = |Ey| and Delta = +/- pi/2
     * Elliptical: everything else
     */
    double ax = cabs(Ex), ay = cabs(Ey);
    if (ax < MAXWELL_EPS && ay < MAXWELL_EPS) return MAXWELL_POL_LINEAR_X;
    if (ax < MAXWELL_EPS) return MAXWELL_POL_LINEAR_Y;
    if (ay < MAXWELL_EPS) return MAXWELL_POL_LINEAR_X;

    double delta = carg(Ey) - carg(Ex);
    /* Normalize delta to [-pi, pi] */
    while (delta > 3.14159265359) delta -= 2.0 * 3.14159265359;
    while (delta < -3.14159265359) delta += 2.0 * 3.14159265359;

    double ratio = ay / ax;
    /* Linear polarization check */
    if (fabs(delta) < 0.001 || fabs(fabs(delta) - 3.14159265359) < 0.001) {
        if (fabs(ratio - 1.0) < 0.01) return MAXWELL_POL_LINEAR_45;
        return MAXWELL_POL_LINEAR_X;
    }
    /* Circular polarization check */
    if (fabs(ratio - 1.0) < 0.01 && fabs(fabs(delta) - 1.57079632679) < 0.01) {
        return (delta > 0) ? MAXWELL_POL_CIRCULAR_LH : MAXWELL_POL_CIRCULAR_RH;
    }
    return MAXWELL_POL_ELLIPTICAL;
}

double maxwell_axial_ratio(double complex Ex, double complex Ey)
{
    /* Axial ratio AR = major_axis / minor_axis (>= 1)
     *
     * For linear polarization: AR -> infinity (return large number)
     * For circular polarization: AR = 1
     * For elliptical: AR > 1
     */
    double ax = cabs(Ex), ay = cabs(Ey);
    double delta = carg(Ey) - carg(Ex);

    double ar_num = sqrt(ax*ax + ay*ay +
        sqrt(ax*ax*ax*ax + ay*ay*ay*ay + 2.0*ax*ax*ay*ay*cos(2.0*delta)));
    double ar_den = sqrt(ax*ax + ay*ay -
        sqrt(ax*ax*ax*ax + ay*ay*ay*ay + 2.0*ax*ax*ay*ay*cos(2.0*delta)));

    if (ar_den < 1e-15) return 1e15; /* linear */
    return ar_num / ar_den;
}

double maxwell_polarization_tilt(double complex Ex, double complex Ey)
{
    /* Tilt angle tau of the polarization ellipse [rad]
     * tau = 0.5 * atan2(2*|Ex|*|Ey|*cos(delta), |Ex|^2 - |Ey|^2) */
    double ax = cabs(Ex), ay = cabs(Ey);
    double delta = carg(Ey) - carg(Ex);
    return 0.5 * atan2(2.0 * ax * ay * cos(delta), ax*ax - ay*ay);
}

maxwell_cvec3_t maxwell_circular_polarization(double amplitude,
    maxwell_polarization_t handedness)
{
    /* Generate circularly polarized E field (propagation in +z)
     *
     * RHC (right-hand circular): E = A*(x_hat - j*y_hat)/sqrt(2)
     *   - Rotates CW when viewed by an observer facing the incoming wave
     *   - IEEE definition: thumb in propagation direction, fingers curl
     *     in direction of E rotation
     *
     * LHC (left-hand circular): E = A*(x_hat + j*y_hat)/sqrt(2)
     */
    double A = amplitude / 1.41421356237; /* A/sqrt(2) */
    if (handedness == MAXWELL_POL_CIRCULAR_RH) {
        return maxwell_cvec3_make(A, -I * A, 0.0);
    } else {
        return maxwell_cvec3_make(A, I * A, 0.0);
    }
}

double maxwell_polarization_loss_factor(maxwell_cvec3_t E_tx, maxwell_cvec3_t E_rx)
{
    /* Polarization Loss Factor (PLF) = |rho_tx^* . rho_rx|^2
     *
     * where rho is the complex unit polarization vector.
     * PLF = 1: perfect match (no polarization loss)
     * PLF = 0: orthogonal polarizations (complete loss, theoretically)
     * PLF = 0.5: circular to linear (3 dB loss)
     */
    maxwell_vec3_t rho_tx_real = maxwell_vec3_make(creal(E_tx.x), creal(E_tx.y), creal(E_tx.z));
    maxwell_vec3_t rho_rx_real = maxwell_vec3_make(creal(E_rx.x), creal(E_rx.y), creal(E_rx.z));
    double nt = maxwell_vec3_norm(rho_tx_real);
    double nr = maxwell_vec3_norm(rho_rx_real);
    if (nt < MAXWELL_EPS || nr < MAXWELL_EPS) return 0.0;
    rho_tx_real = maxwell_vec3_scale(1.0/nt, rho_tx_real);
    rho_rx_real = maxwell_vec3_scale(1.0/nr, rho_rx_real);
    double dot = maxwell_vec3_dot(rho_tx_real, rho_rx_real);
    return dot * dot;
}


/* ============================================================================
 * L6: Fresnel Reflection and Transmission at Planar Interfaces
 *
 * Snell's law:  n1*sin(theta_i) = n2*sin(theta_t)
 * Critical angle: theta_c = asin(n2/n1) for n1 > n2
 * Brewster angle: theta_B = atan(n2/n1) (TM only)
 * ============================================================================ */

maxwell_error_t maxwell_fresnel_coefficients(double n1, double n2,
    double eta1, double eta2, double theta_i, maxwell_fresnel_t *fresnel)
{
    if (!fresnel) return MAXWELL_ERR_NULL_PTR;
    if (n1 <= 0.0 || n2 <= 0.0) return MAXWELL_ERR_INVALID_ARG;

    memset(fresnel, 0, sizeof(*fresnel));
    fresnel->n1 = n1; fresnel->n2 = n2;
    fresnel->theta_i = theta_i;

    /* Snell's law: n1*sin(theta_i) = n2*sin(theta_t) */
    double sin_i = sin(theta_i);
    double sin_t = (n1 / n2) * sin_i;

    /* Check for total internal reflection */
    if (sin_t > 1.0) {
        /* Beyond critical angle ? evanescent transmission
         * cos(theta_t) = -j*sqrt(sin_t^2 - 1) */
        fresnel->theta_t = 1.57079632679; /* pi/2 */
        fresnel->theta_c = asin(n2 / n1);
        fresnel->brewster_angle = atan(n2 / n1);
        /* |reflection| = 1 for both TE and TM */
        fresnel->r_te = 1.0; fresnel->R_te = 1.0;
        fresnel->r_tm = -1.0; fresnel->R_tm = 1.0;
        fresnel->t_te = 0.0; fresnel->T_te = 0.0;
        fresnel->t_tm = 0.0; fresnel->T_tm = 0.0;
        return MAXWELL_OK;
    }

    fresnel->theta_t = asin(sin_t);
    double cos_i = cos(theta_i);
    double cos_t = cos(fresnel->theta_t);

    /* TE (s-polarized): E perpendicular to plane of incidence
     *   Gamma_TE = (eta2*cos_i - eta1*cos_t) / (eta2*cos_i + eta1*cos_t)
     *   tau_TE   = 2*eta2*cos_i / (eta2*cos_i + eta1*cos_t)
     */
    double den_te = eta2 * cos_i + eta1 * cos_t;
    if (fabs(den_te) > 1e-15) {
        fresnel->r_te = (eta2 * cos_i - eta1 * cos_t) / den_te;
        fresnel->t_te = 2.0 * eta2 * cos_i / den_te;
    }

    /* TM (p-polarized): E parallel to plane of incidence
     *   Gamma_TM = (eta2*cos_t - eta1*cos_i) / (eta2*cos_t + eta1*cos_i)
     *   tau_TM   = 2*eta2*cos_i / (eta2*cos_t + eta1*cos_i)
     *
     * Note: TM reflection goes to zero at Brewster angle.
     */
    double den_tm = eta2 * cos_t + eta1 * cos_i;
    if (fabs(den_tm) > 1e-15) {
        fresnel->r_tm = (eta2 * cos_t - eta1 * cos_i) / den_tm;
        fresnel->t_tm = 2.0 * eta2 * cos_i / den_tm;
    }

    /* Reflectance R = |r|^2 */
    fresnel->R_te = fresnel->r_te * fresnel->r_te;
    fresnel->R_tm = fresnel->r_tm * fresnel->r_tm;

    /* Transmittance T = (n2*cos_t)/(n1*cos_i) * |t|^2 */
    double factor = (n2 * cos_t) / (n1 * cos_i);
    fresnel->T_te = factor * fresnel->t_te * fresnel->t_te;
    fresnel->T_tm = factor * fresnel->t_tm * fresnel->t_tm;

    /* Critical and Brewster angles */
    fresnel->theta_c = (n1 > n2) ? asin(n2 / n1) : 1.57079632679;
    fresnel->brewster_angle = atan(n2 / n1);

    return MAXWELL_OK;
}

double maxwell_normal_reflection_coefficient(maxwell_material_t mat1, maxwell_material_t mat2)
{
    /* Normal incidence: Gamma = (eta2 - eta1) / (eta2 + eta1)
     *
     * Special cases:
     *   eta2 = eta1 (matched) -> Gamma = 0 (no reflection)
     *   eta2 >> eta1 (dielectric to conductor) -> Gamma ~ 1 (total reflection)
     *   eta2 << eta1 (conductor to dielectric) -> Gamma ~ -1 (phase reversal)
     */
    double eta1 = maxwell_intrinsic_impedance(mat1);
    double eta2 = maxwell_intrinsic_impedance(mat2);
    return (eta2 - eta1) / (eta2 + eta1);
}

double maxwell_normal_transmission_coefficient(maxwell_material_t mat1, maxwell_material_t mat2)
{
    /* Normal incidence: tau = 2*eta2 / (eta2 + eta1) */
    double eta1 = maxwell_intrinsic_impedance(mat1);
    double eta2 = maxwell_intrinsic_impedance(mat2);
    return 2.0 * eta2 / (eta2 + eta1);
}

double maxwell_brewster_angle(double n1, double n2)
{
    /* Brewster angle: theta_B = atan(n2/n1)
     * At this angle, TM-polarized reflection coefficient = 0.
     * Only TM polarization has a Brewster angle (TE does not).
     * Applications: Brewster windows in lasers, polarizing beam splitters. */
    return atan(n2 / n1);
}

double maxwell_critical_angle(double n1, double n2)
{
    /* Critical angle for total internal reflection:
     * theta_c = asin(n2/n1), valid only when n1 > n2.
     * For theta_i > theta_c, transmission becomes evanescent. */
    if (n1 <= n2) return 1.57079632679; /* no TIR, return pi/2 */
    return asin(n2 / n1);
}

maxwell_error_t maxwell_reflection_solve(maxwell_plane_wave_t *incident,
    double n1, double n2, double theta_i, maxwell_reflection_t *result)
{
    if (!incident || !result) return MAXWELL_ERR_NULL_PTR;
    memset(result, 0, sizeof(*result));

    maxwell_material_t mat1, mat2;
    /* Derive materials from refractive indices */
    mat1.epsilon = MAXWELL_EPSILON0 * n1 * n1;
    mat1.mu = MAXWELL_MU0; mat1.sigma = 0.0;
    mat2.epsilon = MAXWELL_EPSILON0 * n2 * n2;
    mat2.mu = MAXWELL_MU0; mat2.sigma = 0.0;

    double eta1 = maxwell_intrinsic_impedance(mat1);
    double eta2 = maxwell_intrinsic_impedance(mat2);

    maxwell_fresnel_t fresnel;
    maxwell_fresnel_coefficients(n1, n2, eta1, eta2, theta_i, &fresnel);

    /* Reflected E = r * incident E0 */
    result->E_r.x = fresnel.r_te * creal(incident->E0.x);
    result->E_r.y = fresnel.r_te * creal(incident->E0.y);
    result->E_r.z = fresnel.r_tm * creal(incident->E0.z);
    result->power_reflected = (fresnel.R_te + fresnel.R_tm) / 2.0;
    result->power_transmitted = 1.0 - result->power_reflected;
    result->phase_shift_r = atan2(0.0, fresnel.r_te);

    return MAXWELL_OK;
}

double maxwell_standing_wave_ratio(double abs_gamma)
{
    /* SWR = (1 + |Gamma|) / (1 - |Gamma|)
     *
     * SWR = 1: perfectly matched (no standing wave)
     * SWR = infinity: total reflection
     *
     * In practice: SWR < 1.5 is good, SWR < 2.0 is acceptable. */
    if (abs_gamma >= 1.0 - 1e-15) return 1e15;
    return (1.0 + abs_gamma) / (1.0 - abs_gamma);
}

/* ============================================================================
 * L8: Dispersive Media Models
 * ============================================================================ */

double complex maxwell_permittivity_debye(double angular_freq, maxwell_dispersive_mat_t *dp)
{
    /* Debye relaxation: epsilon(w) = epsilon_inf + delta_eps / (1 + j*w*tau)
     *
     * Models polar dielectrics with a single relaxation time.
     * Example: Debye model for water with tau ~ 8 ps at 20 C.
     *
     * Real part: epsilon' = epsilon_inf + delta_eps / (1 + w^2*tau^2)
     * Imag part: epsilon''= delta_eps * w * tau / (1 + w^2*tau^2)
     */
    if (!dp) return MAXWELL_EPSILON0;
    return dp->epsilon_inf + dp->delta_epsilon / (1.0 + I * angular_freq * dp->tau);
}

double complex maxwell_permittivity_lorentz(double angular_freq, maxwell_dispersive_mat_t *dp)
{
    /* Lorentz oscillator: epsilon(w) = eps_inf + delta_eps*w0^2/(w0^2 - w^2 + j*w*gamma)
     *
     * Models bound electron resonances (e.g., in glasses, semiconductors).
     * The resonance frequency w0 corresponds to the natural oscillation
     * frequency of bound electrons.
     *
     * Near resonance (w ~ w0), epsilon'' peaks (absorption maximum).
     * Away from resonance, epsilon' follows the normal dispersion curve.
     */
    if (!dp) return MAXWELL_EPSILON0;
    double w2 = angular_freq * angular_freq;
    double w02 = dp->omega_0 * dp->omega_0;
    return dp->epsilon_inf + dp->delta_epsilon * w02 /
           (w02 - w2 + I * angular_freq * dp->gamma_damping);
}

double complex maxwell_permittivity_drude(double angular_freq,
    double plasma_freq, double gamma)
{
    /* Drude free-electron model: epsilon(w) = eps_0*(1 - w_p^2/(w^2 - j*w*gamma))
     *
     * For metals at optical frequencies:
     *   - For w < w_p: epsilon' < 0 (reflective, metal-like)
     *   - For w > w_p: epsilon' > 0 (transparent, dielectric-like)
     *   - gamma is the collision frequency (~1/tau, electron relaxation time)
     *
     * For noble metals:
     *   - Gold: w_p ~ 1.37e16 rad/s (lambda_p ~ 138 nm), gamma ~ 1.06e14 rad/s
     *   - Silver: w_p ~ 1.39e16 rad/s (lambda_p ~ 136 nm), gamma ~ 3.2e13 rad/s
     */
    double w2 = angular_freq * angular_freq;
    double wp2 = plasma_freq * plasma_freq;
    double complex denom = w2 - I * angular_freq * gamma;
    return MAXWELL_EPSILON0 * (1.0 - wp2 / denom);
}

double maxwell_plasma_frequency(double electron_density)
{
    /* Plasma frequency: w_p = sqrt(N_e * e^2 / (eps_0 * m_e))
     *
     * This is the natural frequency of collective electron oscillations
     * (plasmons) in a free electron gas.
     *
     * @param electron_density N_e [m^-3]
     *
     * Examples:
     *   - Ionosphere: N_e ~ 10^11-10^12 m^-3 -> f_p ~ 3-10 MHz
     *   - Metals: N_e ~ 10^28-10^29 m^-3 -> f_p ~ 10^15-10^16 Hz (UV)
     *   - Doped semiconductors: N_e ~ 10^18-10^24 m^-3 -> f_p ~ THz range
     */
    return sqrt(electron_density * MAXWELL_E_CHARGE * MAXWELL_E_CHARGE /
                (MAXWELL_EPSILON0 * MAXWELL_ELECTRON_MASS));
}

double maxwell_gvd_parameter(double angular_freq, maxwell_dispersive_mat_t *dp)
{
    /* Group Velocity Dispersion (GVD): beta_2 = d^2(beta)/d(omega)^2 [s^2/m]
     *
     * Determines pulse broadening in dispersive media:
     *   Normal dispersion (beta_2 > 0): longer wavelengths travel faster
     *   Anomalous dispersion (beta_2 < 0): shorter wavelengths travel faster
     *
     * For a Lorentz medium near resonance:
     *   beta_2 changes sign at the zero-dispersion wavelength.
     *
     * This is a numerical approximation using finite differences:
     *   beta_2 ~ [beta(w+dw) - 2*beta(w) + beta(w-dw)] / dw^2
     */
    if (!dp) return 0.0;
    double dw = angular_freq * 0.001;
    if (dw < 1.0) dw = 1.0;

    double complex eps_m = maxwell_permittivity_lorentz(angular_freq - dw, dp);
    double complex eps_0 = maxwell_permittivity_lorentz(angular_freq, dp);
    double complex eps_p = maxwell_permittivity_lorentz(angular_freq + dw, dp);

    /* beta = omega * sqrt(mu_0 * Re(epsilon)) / c (approximate) */
    double beta_m = (angular_freq-dw) * sqrt(MAXWELL_MU0 * creal(eps_m));
    double beta_0 = angular_freq * sqrt(MAXWELL_MU0 * creal(eps_0));
    double beta_p = (angular_freq+dw) * sqrt(MAXWELL_MU0 * creal(eps_p));

    return (beta_p - 2.0 * beta_0 + beta_m) / (dw * dw);
}
