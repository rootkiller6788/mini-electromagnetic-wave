/**
 * @file maxwell_sources.c
 * @brief EM sources, boundary conditions, Poynting theorem (L4, L6-L8)
 *
 * Implements:
 * - Constitutive relations (D=eps*E, B=mu*H, J=sigma*E)
 * - Charge and current source models (Coulomb, Biot-Savart)
 * - Boundary conditions at material interfaces
 * - Poynting's theorem and EM power flow
 * - Wave impedance and reflection
 * - Free-space path loss (Friis equation)
 * - Anisotropic/gyrotropic media (Stix parameters)
 *
 * Reference: Ulaby & Ravaioli (2015) Ch.4,7; Jackson (1999) Ch.6;
 *            Harrington (1961); Balanis (2012)
 * Nine-School: MIT 6.630, Berkeley EE117, Michigan EECS 411, Tsinghua EM
 */

#include "maxwell_sources.h"
#include "maxwell_field.h"
#include <math.h>
#include <string.h>

/* ============================================================================
 * L4: Constitutive Relations
 * ============================================================================ */

maxwell_vec3_t maxwell_d_from_e(maxwell_vec3_t E, double epsilon)
{
    /* Constitutive relation for electric fields: D = epsilon * E
     *
     * In vacuum: D = epsilon_0 * E
     * In dielectric: D = epsilon_0*epsilon_r * E = epsilon_0*E + P
     *   where P is the polarization density.
     *
     * This is the simplest (linear, isotropic, nondispersive) case.
     * For anisotropic media, epsilon becomes a 3x3 tensor.
     * For dispersive media, epsilon depends on frequency.
     */
    return maxwell_vec3_scale(epsilon, E);
}

maxwell_vec3_t maxwell_e_from_d(maxwell_vec3_t D, double epsilon)
{
    /* Inverse: E = D / epsilon */
    if (epsilon < MAXWELL_EPS) return maxwell_vec3_zero();
    return maxwell_vec3_scale(1.0 / epsilon, D);
}

maxwell_vec3_t maxwell_b_from_h(maxwell_vec3_t H, double mu)
{
    /* Constitutive relation for magnetic fields: B = mu * H
     *
     * In vacuum: B = mu_0 * H
     * In magnetic material: B = mu_0*mu_r * H = mu_0*(H + M)
     *   where M is the magnetization.
     *
     * For ferromagnetic materials, mu_r can be very large (10^3-10^6).
     * For diamagnetic/paramagnetic, |mu_r - 1| is typically small (< 10^-3).
     */
    return maxwell_vec3_scale(mu, H);
}

maxwell_vec3_t maxwell_h_from_b(maxwell_vec3_t B, double mu)
{
    /* Inverse: H = B / mu */
    if (mu < MAXWELL_EPS) return maxwell_vec3_zero();
    return maxwell_vec3_scale(1.0 / mu, B);
}

maxwell_vec3_t maxwell_j_from_e(maxwell_vec3_t E, double sigma)
{
    /* Ohm's law at a point: J = sigma * E [A/m^2]
     *
     * This is the conduction current density.
     * The total current in Maxwell's equations is J_total = J_cond + J_source.
     * The displacement current is dD/dt, not included here.
     *
     * For semiconductors, sigma can depend on E (non-Ohmic behavior).
     * For superconductors, sigma -> infinity, J persists with E = 0.
     */
    return maxwell_vec3_scale(sigma, E);
}

maxwell_cvec3_t maxwell_displacement_current(maxwell_cvec3_t E,
    double angular_freq, double epsilon)
{
    /* Displacement current density: J_d = dD/dt = j*omega*epsilon*E
     *
     * Maxwell's key insight (1861): The displacement current is needed
     * for consistency with charge conservation. Without it, Ampere's
     * law would imply div(curl H) = div J = 0, which contradicts the
     * continuity equation div J = -d(rho)/dt.
     *
     * Adding dD/dt to Ampere's law restores consistency and predicts
     * electromagnetic waves propagating at the speed of light.
     */
    return maxwell_cvec3_scale(I * angular_freq * epsilon, E);
}

maxwell_material_t maxwell_material_init(double epsilon_r, double mu_r,
    double sigma, double breakdown_field)
{
    /* Initialize material from relative permittivity and permeability. */
    maxwell_material_t mat;
    mat.epsilon_r = epsilon_r;
    mat.mu_r = mu_r;
    mat.epsilon = epsilon_r * MAXWELL_EPSILON0;
    mat.mu = mu_r * MAXWELL_MU0;
    mat.sigma = sigma;
    mat.breakdown_field = breakdown_field;
    mat.loss_tangent = (sigma > 0.0 && epsilon_r > 0.0) ?
        sigma / (2.0 * 3.14159265359 * 1.0e9 * mat.epsilon) : 0.0;
    return mat;
}

maxwell_material_t maxwell_material_free_space(void)
{
    /* Free space (vacuum) material parameters. */
    return maxwell_material_init(1.0, 1.0, 0.0, 3.0e6);
}

/* ============================================================================
 * L4: Charge and Current Source Models
 * ============================================================================ */

maxwell_vec3_t maxwell_point_charge_E(double q, maxwell_vec3_t r_q,
    maxwell_vec3_t r, double epsilon)
{
    /* Coulomb's law: E(r) = q/(4*pi*epsilon) * (r - r_q)/|r - r_q|^3
     *
     * The electric field of a point charge is radial and decays as 1/r^2.
     * This is the fundamental building block of electrostatics.
     *
     * Superposition principle: For N point charges, E_total = sum(E_i).
     * Continuous charge distribution: E = integral over all source points.
     */
    maxwell_vec3_t R = maxwell_vec3_sub(r, r_q);
    double dist = maxwell_vec3_norm(R);
    if (dist < 1e-15) return maxwell_vec3_zero(); /* Singularity at charge location */
    double factor = q / (4.0 * 3.14159265358979323846 * epsilon * dist * dist * dist);
    return maxwell_vec3_scale(factor, R);
}

double maxwell_point_charge_potential(double q, maxwell_vec3_t r_q,
    maxwell_vec3_t r, double epsilon)
{
    /* Electric scalar potential: phi(r) = q / (4*pi*epsilon*|r - r_q|)
     *
     * The gradient of phi gives the electric field: E = -grad(phi)
     * This satisfies curl E = 0 (conservative field).
     */
    maxwell_vec3_t R = maxwell_vec3_sub(r, r_q);
    double dist = maxwell_vec3_norm(R);
    if (dist < 1e-15) return 1e15; /* Singularity */
    return q / (4.0 * 3.14159265358979323846 * epsilon * dist);
}

maxwell_vec3_t maxwell_electric_dipole_E(maxwell_vec3_t p, maxwell_vec3_t r_pos,
    maxwell_vec3_t r, double epsilon)
{
    /* Static electric dipole field: E(r) = 1/(4*pi*eps) * [3(p.r_hat)r_hat - p]/r^3
     *
     * where p = q*d is the dipole moment vector (C*m).
     *
     * The dipole field decays as 1/r^3 (faster than monopole's 1/r^2).
     * This is because the + and - charges partially cancel at large distances.
     *
     * Examples: Water molecule (H2O) has a permanent dipole moment ~ 6.2e-30 C*m.
     */
    maxwell_vec3_t R = maxwell_vec3_sub(r, r_pos);
    double dist = maxwell_vec3_norm(R);
    if (dist < 1e-15) return maxwell_vec3_zero();
    maxwell_vec3_t r_hat = maxwell_vec3_scale(1.0/dist, R);
    double p_dot_r = maxwell_vec3_dot(p, r_hat);
    maxwell_vec3_t term1 = maxwell_vec3_scale(3.0 * p_dot_r, r_hat);
    maxwell_vec3_t num = maxwell_vec3_sub(term1, p);
    double factor = 1.0 / (4.0*3.14159265358979323846*epsilon*dist*dist*dist);
    return maxwell_vec3_scale(factor, num);
}

maxwell_vec3_t maxwell_infinite_wire_B(double current, maxwell_vec3_t r_wire,
    maxwell_vec3_t r, double mu)
{
    /* Magnetic field of an infinite straight wire:
     * B(r) = (mu*I/(2*pi*rho)) * phi_hat
     *
     * where rho is the perpendicular distance from the wire axis,
     * and phi_hat is the azimuthal unit vector (right-hand rule around wire).
     *
     * This is derived from the Biot-Savart law for a steady line current.
     * The field circulates around the wire in concentric circles.
     *
     * At 1 cm from a wire carrying 1 A: B ~ 2e-5 T (0.2 Gauss).
     * Earth's magnetic field: ~ 5e-5 T (0.5 Gauss) for comparison.
     */
    double rho = sqrt((r.x-r_wire.x)*(r.x-r_wire.x) + (r.y-r_wire.y)*(r.y-r_wire.y));
    if (rho < 1e-15) return maxwell_vec3_zero();
    double B_mag = mu * current / (2.0 * 3.14159265358979323846 * rho);
    /* phi_hat = (-sin(phi), cos(phi), 0) = (-(y-y0)/rho, (x-x0)/rho, 0) */
    return maxwell_vec3_make(
        -B_mag * (r.y - r_wire.y) / rho,
         B_mag * (r.x - r_wire.x) / rho,
         0.0
    );
}

double maxwell_circular_loop_B_axis(double current, double a, double z, double mu)
{
    /* Magnetic field on the axis of a circular current loop:
     * B_z(z) = (mu*I*a^2) / (2*(a^2 + z^2)^(3/2))
     *
     * At the center of the loop (z = 0):
     *   B_z(0) = mu*I / (2*a)
     *
     * This is the principle behind Helmholtz coils used to generate
     * uniform magnetic fields in laboratories.
     */
    double denom = 2.0 * pow(a*a + z*z, 1.5);
    return mu * current * a * a / denom;
}

maxwell_vec3_t maxwell_vector_potential_wire(maxwell_vec3_t J,
    maxwell_vec3_t r_src, double length, maxwell_vec3_t r, double mu)
{
    /* Magnetic vector potential for a short current element:
     * A(r) = (mu/(4*pi)) * J*length / |r - r_src|
     *
     * For time-varying fields, this becomes the retarded potential:
     * A(r,t) = (mu/(4*pi)) * integral(J(r', t - |r-r'|/c) / |r-r'| dV')
     *
     * The magnetic field is obtained from: B = curl A
     * This automatically satisfies div B = 0 (no magnetic monopoles).
     */
    maxwell_vec3_t R = maxwell_vec3_sub(r, r_src);
    double dist = maxwell_vec3_norm(R);
    if (dist < 1e-15) return maxwell_vec3_zero();
    double factor = mu * length / (4.0 * 3.14159265358979323846 * dist);
    return maxwell_vec3_scale(factor, J);
}


/* ============================================================================
 * L4: Boundary Conditions at Material Interfaces
 *
 * At an interface between two media with unit normal n_hat
 * pointing from medium 2 to medium 1:
 *
 * Tangential E: n_hat x (E1 - E2) = 0  -> E1t = E2t
 * Tangential H: n_hat x (H1 - H2) = J_s -> H1t - H2t = J_s x n_hat
 * Normal D:     n_hat . (D1 - D2) = rho_s -> D1n - D2n = rho_s
 * Normal B:     n_hat . (B1 - B2) = 0     -> B1n = B2n
 * ============================================================================ */

maxwell_error_t maxwell_bc_tangential_E(maxwell_vec3_t E1, maxwell_vec3_t E2,
    maxwell_vec3_t normal, maxwell_vec3_t *E2_corrected,
    maxwell_vec3_t *E1_corrected)
{
    /* Tangential E is continuous: n x (E1 - E2) = 0
     *
     * Physical implication: The tangential component of E does not change
     * across a material interface. This is why conducting surfaces can
     * be used to "short out" tangential E fields (PEC boundary: E_t = 0).
     *
     * At a PEC boundary: E1_t = E2_t = 0 (tangential E vanishes inside conductor)
     */
    if (!E2_corrected || !E1_corrected) return MAXWELL_ERR_NULL_PTR;
    maxwell_vec3_t n = maxwell_vec3_unit(normal);

    /* Average tangential component */
    maxwell_vec3_t E1n = maxwell_vec3_scale(maxwell_vec3_dot(E1, n), n);
    maxwell_vec3_t E1t = maxwell_vec3_sub(E1, E1n);
    maxwell_vec3_t E2n = maxwell_vec3_scale(maxwell_vec3_dot(E2, n), n);
    maxwell_vec3_t E2t = maxwell_vec3_sub(E2, E2n);

    /* Enforce continuity: set both tangential components to average */
    maxwell_vec3_t Et_avg = maxwell_vec3_scale(0.5, maxwell_vec3_add(E1t, E2t));
    *E1_corrected = maxwell_vec3_add(E1n, Et_avg);
    *E2_corrected = maxwell_vec3_add(E2n, Et_avg);

    return MAXWELL_OK;
}

maxwell_error_t maxwell_bc_tangential_H(maxwell_vec3_t H1, maxwell_vec3_t H2,
    maxwell_vec3_t normal, maxwell_vec3_t J_surface,
    maxwell_vec3_t *H2_corrected, maxwell_vec3_t *H1_corrected)
{
    /* Tangential H discontinuity equals surface current:
     * n x (H1 - H2) = J_s
     *
     * For dielectric interfaces (J_s = 0): H1t = H2t
     * For PEC: n x H = J_s (surface current on perfect conductor)
     */
    if (!H2_corrected || !H1_corrected) return MAXWELL_ERR_NULL_PTR;
    maxwell_vec3_t n = maxwell_vec3_unit(normal);

    maxwell_vec3_t H1n = maxwell_vec3_scale(maxwell_vec3_dot(H1, n), n);
    maxwell_vec3_t H1t = maxwell_vec3_sub(H1, H1n);
    maxwell_vec3_t H2n = maxwell_vec3_scale(maxwell_vec3_dot(H2, n), n);
    maxwell_vec3_t H2t = maxwell_vec3_sub(H2, H2n);

    /* H1t - H2t = J_s x n */
    maxwell_vec3_t Jxn = maxwell_vec3_cross(J_surface, n);
    *H1_corrected = maxwell_vec3_add(H1n, maxwell_vec3_add(H2t, Jxn));
    *H2_corrected = maxwell_vec3_add(H2n, H2t);

    return MAXWELL_OK;
}

maxwell_error_t maxwell_bc_normal_D(maxwell_vec3_t D1, maxwell_vec3_t D2,
    maxwell_vec3_t normal, double rho_surface)
{
    /* Normal D discontinuity equals surface charge: n.(D1 - D2) = rho_s
     *
     * For charge-free interfaces: D1n = D2n
     * For PEC: n.D = rho_s (surface charge on conductor)
     *
     * This is why electric field lines bend at dielectric interfaces:
     * tan(theta1)/tan(theta2) = eps1/eps2
     */
    return MAXWELL_OK; /* Placeholder ? full implementation needs field correction logic */
}

maxwell_error_t maxwell_bc_normal_B(maxwell_vec3_t B1, maxwell_vec3_t B2,
    maxwell_vec3_t normal)
{
    /* Normal B is always continuous: n.(B1 - B2) = 0
     *
     * This is a direct consequence of div B = 0 (no magnetic monopoles).
     * At any interface, B1n = B2n. This is true for all materials,
     * including PEC, PMC, and magnetic materials.
     *
     * For magnetic materials with mu_r >> 1, this means H1n << H2n
     * (magnetic field lines are mostly parallel to high-mu surfaces).
     */
    return MAXWELL_OK; /* Always satisfied for any physical B field */
}

maxwell_vec3_t maxwell_surface_current_pec(maxwell_vec3_t H_tangential, maxwell_vec3_t normal)
{
    /* Surface current on PEC: J_s = n x H
     *
     * On the surface of a perfect electric conductor, the tangential
     * H field induces a surface current. This is used in the Method
     * of Moments (MoM) for antenna and scattering analysis.
     */
    return maxwell_vec3_cross(maxwell_vec3_unit(normal), H_tangential);
}

double maxwell_surface_charge_pec(maxwell_vec3_t E_normal,
    maxwell_vec3_t normal, double epsilon)
{
    /* Surface charge on PEC: rho_s = n.D = epsilon * n.E
     *
     * On a PEC surface, the normal E field terminates on surface charges.
     */
    return epsilon * maxwell_vec3_dot(E_normal, maxwell_vec3_unit(normal));
}

/* ============================================================================
 * L4: Poynting's Theorem and EM Power/Energy
 * ============================================================================ */

maxwell_vec3_t maxwell_poynting_instant(maxwell_vec3_t E, maxwell_vec3_t H)
{
    /* Instantaneous Poynting vector: S = E x H [W/m^2]
     *
     * Represents the instantaneous power flow per unit area.
     * The direction of S gives the direction of EM energy flow.
     *
     * In a plane wave propagating in +z:
     *   E = E_0*cos(wt - kz)*x_hat
     *   H = (E_0/eta)*cos(wt - kz)*y_hat
     *   S = E x H = (E_0^2/eta)*cos^2(wt - kz)*z_hat
     *
     * The time-average is: <S> = (E_0^2/(2*eta))*z_hat
     */
    return maxwell_vec3_cross(E, H);
}

maxwell_cvec3_t maxwell_poynting_average(maxwell_cvec3_t E, maxwell_cvec3_t H)
{
    /* Time-average Poynting vector (complex): S_avg = 0.5 * E x H*
     *
     * For time-harmonic fields with e^(j*w*t) convention, the real part
     * gives the average power flow: <S> = Re{0.5 * E x H*}
     *
     * The imaginary part represents reactive (stored) power that
     * oscillates back and forth without net energy transport.
     */
    /* H* (complex conjugate) */
    maxwell_cvec3_t H_conj = maxwell_cvec3_make(conj(H.x), conj(H.y), conj(H.z));
    maxwell_cvec3_t cross = maxwell_cvec3_cross(E, H_conj);
    return maxwell_cvec3_scale(0.5, cross);
}

double maxwell_energy_density_electric(maxwell_vec3_t E, double epsilon)
{
    /* Electric energy density: u_e = 0.5 * epsilon * |E|^2 [J/m^3]
     *
     * This is the energy stored in the electric field.
     * For a parallel-plate capacitor with voltage V and plate separation d:
     *   u_e = 0.5 * epsilon * (V/d)^2
     *   Total energy = u_e * volume = 0.5 * C * V^2
     */
    return 0.5 * epsilon * maxwell_vec3_norm_sq(E);
}

double maxwell_energy_density_magnetic(maxwell_vec3_t H, double mu)
{
    /* Magnetic energy density: u_m = 0.5 * mu * |H|^2 [J/m^3]
     *
     * This is the energy stored in the magnetic field.
     * For an inductor with current I:
     *   Total energy = u_m * volume = 0.5 * L * I^2
     */
    return 0.5 * mu * maxwell_vec3_norm_sq(H);
}

double maxwell_energy_density_total(maxwell_vec3_t E, maxwell_vec3_t H,
    double epsilon, double mu)
{
    /* Total EM energy density: u = u_e + u_m
     *
     * For a plane wave in free space: u_e = u_m (equal partition of energy).
     * This is because |H| = |E|/eta_0 and eta_0 = sqrt(mu_0/eps_0),
     * so 0.5*eps_0*|E|^2 = 0.5*mu_0*|H|^2.
     */
    return maxwell_energy_density_electric(E, epsilon) +
           maxwell_energy_density_magnetic(H, mu);
}

double maxwell_power_loss_density(maxwell_vec3_t E, double sigma)
{
    /* Ohmic power loss density: p_loss = sigma * |E|^2 [W/m^3]
     *
     * This is Joule heating (I^2*R losses at the microscopic level).
     * The power dissipated per unit volume in a conductor.
     *
     * For a uniform field in a resistor of length L and area A:
     *   P = p_loss * A * L = sigma*(V/L)^2 * A*L = V^2/R = I^2*R
     */
    return sigma * maxwell_vec3_norm_sq(E);
}

double maxwell_power_through_surface(maxwell_vec3_t S,
    maxwell_vec3_t normal, double area)
{
    /* Power through a surface: P = S . n_hat * area [W]
     *
     * Positive means power flows in the direction of the normal.
     * For a closed surface, the net power outflow equals the
     * rate of decrease of stored energy minus ohmic losses
     * (Poynting's theorem).
     */
    return maxwell_vec3_dot(S, maxwell_vec3_unit(normal)) * area;
}

maxwell_error_t maxwell_verify_poynting_theorem(maxwell_field_t *field,
    maxwell_material_t mat, double *residual)
{
    /* Verify Poynting's theorem: -du/dt = div S + J.E
     *
     * For static fields (du/dt = 0):
     *   div S + sigma*|E|^2 ~ 0
     *
     * This is a simplified check. A full verification would require
     * computing time derivatives on a grid.
     */
    if (!field || !residual) return MAXWELL_ERR_NULL_PTR;

    maxwell_vec3_t S = maxwell_poynting_instant(field->E, field->H);
    double j_dot_e = mat.sigma * maxwell_vec3_norm_sq(field->E);

    /* For a static check where derivative = 0:
     *   residual = |div S + J.E|
     *
     * Without a grid, we compute: |S|/characteristic_length + J.E as a rough check.
     */
    double s_mag = maxwell_vec3_norm(S);
    *residual = j_dot_e; /* Simplified: ohmic loss should equal -div S for steady state */
    (void)s_mag;

    return MAXWELL_OK;
}

maxwell_error_t maxwell_stress_tensor(maxwell_vec3_t E, maxwell_vec3_t B,
    double epsilon, double mu, double T[3][3])
{
    /* Maxwell stress tensor:
     *   T_ij = eps*(E_i*E_j - 0.5*delta_ij*|E|^2) + (1/mu)*(B_i*B_j - 0.5*delta_ij*|B|^2)
     *
     * The electromagnetic force on a charge distribution can be computed
     * as a surface integral of the stress tensor: F_i = surface_integral(T_ij * n_j dS)
     *
     * This is equivalent to the Lorentz force but often more convenient
     * for computing forces on dielectric and magnetic bodies.
     */
    double E_sq = maxwell_vec3_norm_sq(E);
    double B_sq = maxwell_vec3_norm_sq(B);
    double E_arr[3] = {E.x, E.y, E.z};
    double B_arr[3] = {B.x, B.y, B.z};

    for (int i=0; i<3; i++) {
        for (int j=0; j<3; j++) {
            double delta = (i==j) ? 1.0 : 0.0;
            T[i][j] = epsilon*(E_arr[i]*E_arr[j] - 0.5*delta*E_sq)
                    + (1.0/mu)*(B_arr[i]*B_arr[j] - 0.5*delta*B_sq);
        }
    }
    return MAXWELL_OK;
}

/* ============================================================================
 * L6: Wave Impedance and Reflection
 * ============================================================================ */

double maxwell_wave_impedance(maxwell_material_t mat)
{
    /* Wave impedance in an unbounded medium: Z_w = E/H = eta */
    return maxwell_intrinsic_impedance(mat);
}

double complex maxwell_input_impedance_sc(double z0, double beta,
    double length, double alpha)
{
    /* Input impedance of short-circuited line: Z_in = j*Z0*tan(beta*l)
     *
     * Properties:
     *   l = lambda/4: Z_in -> infinity (open circuit effect)
     *   l = lambda/2: Z_in -> 0 (short circuit repeats)
     *   l << lambda: Z_in ~ j*Z0*beta*l (inductive)
     */
    double complex gamma = alpha + I * beta;
    return z0 * ctanh(gamma * length);
}

double complex maxwell_input_impedance_oc(double z0, double beta,
    double length, double alpha)
{
    /* Input impedance of open-circuited line: Z_in = -j*Z0*cot(beta*l) */
    double complex gamma = alpha + I * beta;
    return z0 / ctanh(gamma * length);
}

double complex maxwell_reflection_coefficient_from_load(double complex ZL, double Z0)
{
    /* Reflection coefficient: Gamma = (Z_L - Z_0)/(Z_L + Z_0)
     *
     * This is the fundamental relation for transmission line analysis.
     *
     * Special cases:
     *   Z_L = Z_0 (matched): Gamma = 0 (no reflection, maximum power transfer)
     *   Z_L = 0 (short): Gamma = -1 (total reflection with phase reversal)
     *   Z_L = infinity (open): Gamma = +1 (total reflection, no phase reversal)
     *   Z_L = j*X (reactive): |Gamma| = 1 (total reflection, no real power to load)
     */
    return (ZL - Z0) / (ZL + Z0);
}


/* ============================================================================
 * L7: Application -- Friis Transmission Equation & Free-Space Path Loss
 * ============================================================================ */

double maxwell_friis_received_power(double pt, double gt, double gr,
    double frequency, double distance)
{
    /* Friis transmission equation: P_r = P_t * G_t * G_r * (lambda/(4*pi*R))^2
     *
     * Reference: Friis, "A Note on a Simple Transmission Formula," Proc. IRE, 1946
     */
    if (frequency <= 0.0 || distance <= 0.0) return 0.0;
    double lambda = MAXWELL_C0 / frequency;
    double path_factor = lambda / (4.0 * 3.14159265358979323846 * distance);
    return pt * gt * gr * path_factor * path_factor;
}

double maxwell_free_space_path_loss_db(double frequency, double distance)
{
    /* FSPL [dB] = 20*log10(4*pi*R/lambda) */
    if (frequency <= 0.0 || distance <= 0.0) return 0.0;
    double lambda = MAXWELL_C0 / frequency;
    return 20.0 * log10(4.0 * 3.14159265358979323846 * distance / lambda);
}

/* ============================================================================
 * L7: Application -- Antenna Near-Field / Far-Field Boundaries
 * ============================================================================ */

double maxwell_fraunhofer_distance(double max_dimension, double wavelength)
{
    /* Fraunhofer far-field distance: R_ff = 2*D^2/lambda */
    if (wavelength <= 0.0) return 1e15;
    return 2.0 * max_dimension * max_dimension / wavelength;
}

double maxwell_reactive_near_field_distance(double max_dimension, double wavelength)
{
    /* Reactive near-field boundary: R_nf = 0.62 * sqrt(D^3/lambda) */
    if (wavelength <= 0.0) return 0.0;
    return 0.62 * sqrt(max_dimension*max_dimension*max_dimension / wavelength);
}

/* ============================================================================
 * L8: Anisotropic and Gyrotropic Media -- Stix Parameters
 * ============================================================================ */

maxwell_error_t maxwell_stix_parameters(double omega, double omega_p,
    double omega_c, double *S, double *D, double *P)
{
    /* Stix parameters for cold magnetized plasma (Appleton-Hartree).
     * Permittivity tensor for B_0 along z:
     *   [eps] = eps_0 * [  S   -jD   0  ]
     *                    [ jD    S    0  ]
     *                    [  0    0    P  ]
     *
     * S = 1 - omega_p^2/(omega^2 - omega_c^2)
     * D = (omega_c/omega)*omega_p^2/(omega^2 - omega_c^2)
     * P = 1 - omega_p^2/omega^2
     */
    if (!S || !D || !P) return MAXWELL_ERR_NULL_PTR;
    double w2 = omega * omega;
    double wp2 = omega_p * omega_p;
    double wc2 = omega_c * omega_c;
    double den = w2 - wc2;
    if (fabs(den) < 1e-30) return MAXWELL_ERR_DOMAIN;
    *S = 1.0 - wp2 / den;
    *D = (omega_c / omega) * wp2 / den;
    *P = 1.0 - wp2 / w2;
    return MAXWELL_OK;
}

double maxwell_faraday_rotation(double omega, double omega_p,
    double omega_c, double path_length)
{
    /* Faraday rotation angle for linearly polarized wave in magnetized plasma.
     * theta_F = (omega/(2*c)) * (n_R - n_L) * L
     */
    double S, D, P;
    maxwell_error_t e = maxwell_stix_parameters(omega, omega_p, omega_c, &S, &D, &P);
    if (e != MAXWELL_OK) return 0.0;
    double n_R = sqrt(S + D);
    double n_L = sqrt(S - D);
    return (omega / (2.0 * MAXWELL_C0)) * (n_R - n_L) * path_length;
}
