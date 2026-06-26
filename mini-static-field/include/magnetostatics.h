/**
 * @file    magnetostatics.h
 * @brief   Magnetostatics — Biot-Savart Law, Ampère's Law, Inductance
 *
 * @details Core magnetostatic field computations covering L1-L6 knowledge:
 *          - Biot-Savart law for current elements and loops
 *          - Ampère's circuital law in integral and differential forms
 *          - Magnetic vector potential A
 *          - Magnetic flux Φ and inductance L
 *          - Magnetic dipole and multipole expansion
 *          - Force and torque in magnetic fields
 *          - Magnetic materials (diamagnetic, paramagnetic, ferromagnetic)
 *
 * Knowledge Mapping:
 *   L1: B, H, A vector potential, μ, inductance, magnetic dipole moment
 *   L2: Superposition for B, magnetic circuits, magnetic energy
 *   L3: ∇×B = μ₀J (Ampère), ∇·B = 0, Biot-Savart integral
 *   L4: Ampère's law, Biot-Savart law, Gauss's law for magnetism
 *   L5: Numerical B-field computation, inductance extraction
 *   L6: Current loop, solenoid, toroid, coaxial cable inductance
 *
 * Reference: Ulaby & Ravaioli (2015), Ch.5
 *            Jackson (1999), Ch.5
 *            Griffiths (2017), Ch.5-6
 */

#ifndef MAGNETOSTATICS_H
#define MAGNETOSTATICS_H

#include "field_types.h"

/* ─── L4: Biot-Savart Law ─────────────────────────────────────────────────── */

/**
 * @brief Compute magnetic flux density B at a field point due to a current
 *        element I·dℓ using the Biot-Savart law.
 *
 *        Biot-Savart Law (differential form):
 *        dB = (μ₀·μ_r / 4π) · (I·dℓ × r̂) / r²
 *
 *        where r = r_field - r_source, r̂ = r/|r|.
 *
 * @param elem       Current element I·dℓ
 * @param field_pt   Field evaluation point
 * @param mu_r       Relative permeability of medium
 * @return           Differential magnetic flux density dB [T]
 *
 * Complexity: O(1)
 */
MagneticFluxDensity  biot_savart_element(const CurrentElement *elem,
                                          Vec3 field_pt,
                                          double mu_r);

/**
 * @brief Compute magnetic flux density B due to a complete current-carrying
 *        wire segment (finite straight wire) using integrated Biot-Savart.
 *
 *        For a straight wire from r₁ to r₂ carrying current I:
 *        B = (μ₀·μ_r·I / 4πρ) · (cos α₁ - cos α₂) · φ̂
 *
 *        where ρ is perpendicular distance from wire, α₁, α₂ are the
 *        angles from the field point to the wire ends.
 *
 * @param start      Wire start point [m]
 * @param end        Wire end point [m]
 * @param current    Current I [A]
 * @param field_pt   Field evaluation point
 * @param mu_r       Relative permeability
 * @return           Magnetic flux density B [T]
 */
MagneticFluxDensity  biot_savart_wire(Vec3 start, Vec3 end, double current,
                                       Vec3 field_pt, double mu_r);

/**
 * @brief Compute magnetic flux density B on the axis of a circular current loop.
 *
 *        For a loop of radius a in the xy-plane (normal = ẑ), on the z-axis:
 *        B_z(z) = (μ₀·μ_r·I·a²) / [2·(a² + z²)^(3/2)]
 *
 *        This is an exact analytical result (no approximation).
 *
 * @param loop       Circular current loop
 * @param field_pt   Field evaluation point (can be off-axis)
 * @param mu_r       Relative permeability
 * @return           Magnetic flux density B [T]
 */
MagneticFluxDensity  biot_savart_loop_axis(const CircularLoop *loop,
                                            Vec3 field_pt,
                                            double mu_r);

/**
 * @brief Compute magnetic flux density B at any point due to a circular
 *        current loop using numerical integration of Biot-Savart.
 *
 *        Discretizes the loop into N segments and sums their contributions.
 *
 * @param loop       Circular current loop
 * @param field_pt   Field evaluation point (arbitrary)
 * @param mu_r       Relative permeability
 * @param segments   Number of discretization segments
 * @return           Magnetic flux density B [T]
 *
 * Complexity: O(segments)
 */
MagneticFluxDensity  biot_savart_loop_full(const CircularLoop *loop,
                                            Vec3 field_pt,
                                            double mu_r,
                                            size_t segments);

/**
 * @brief Compute magnetic vector potential A at a field point due to a
 *        current element.
 *
 *        A(r) = (μ₀·μ_r / 4π) · (I·dℓ) / |r - r'|
 *
 *        B = ∇ × A
 *
 * @param elem       Current element
 * @param field_pt   Field evaluation point
 * @param mu_r       Relative permeability
 * @return           Vector potential A [Wb/m]
 */
VectorPotential  vector_potential_element(const CurrentElement *elem,
                                           Vec3 field_pt,
                                           double mu_r);

/**
 * @brief Compute total magnetic field intensity H from B.
 *
 *        H = B / (μ₀·μ_r)   [A/m]
 *
 * @param B     Magnetic flux density
 * @param mu_r  Relative permeability
 * @return      Magnetic field intensity H [A/m]
 */
MagneticFieldIntensity  H_from_B(const MagneticFluxDensity *B, double mu_r);

/* ─── L4: Ampère's Circuital Law ──────────────────────────────────────────── */

/**
 * @brief Compute the total current enclosed by a circular Ampèrian loop
 *        using the line integral of H.
 *
 *        Ampère's Law (integral form):
 *        ∮_C H·dℓ = I_enclosed
 *
 *        Checks: for an infinite straight wire, ∮ H·dℓ = I.
 *
 * @param wire_current    Current in the wire [A]
 * @param loop_radius     Radius of Ampèrian circle [m]
 * @param mu_r            Relative permeability
 * @param num_samples     Discretization of the circle
 * @return                Absolute difference |∮H·dℓ - I_enclosed|
 */
double  ampere_law_check_wire(double wire_current, double loop_radius,
                               double mu_r, size_t num_samples);

/**
 * @brief Compute H-field magnitude at distance ρ from an infinite straight wire.
 *
 *        Ampère's law for infinite wire:
 *        H(ρ) = I / (2πρ)   →   B(ρ) = μ₀·μ_r·I / (2πρ)
 *
 *        Direction: azimuthal φ̂ via right-hand rule.
 *
 * @param current     Wire current I [A]
 * @param rho         Perpendicular distance from wire [m]
 * @param mu_r        Relative permeability
 * @return            Magnetic field intensity H [A/m]
 */
MagneticFieldIntensity  H_infinite_wire(double current, double rho,
                                         double mu_r);

/**
 * @brief Compute B-field of an ideal infinite solenoid (inside).
 *
 *        For an ideal solenoid with n = N/L turns per unit length:
 *        B = μ₀·μ_r·n·I  (inside, uniform)
 *        B ≈ 0            (outside, for L ≫ radius)
 *
 *        Direction: along solenoid axis, right-hand rule.
 *
 * @param turns_per_meter  n = N/L [turns/m]
 * @param current          I [A]
 * @param mu_r             Relative permeability of core
 * @return                 Magnetic flux density B inside [T]
 */
MagneticFluxDensity  B_solenoid_ideal(double turns_per_meter, double current,
                                       double mu_r);

/**
 * @brief Compute B-field inside a toroidal coil.
 *
 *        For a toroid with N turns, carrying current I, at radius ρ
 *        from the center (a < ρ < b, where a = inner radius, b = outer):
 *        B(ρ) = μ₀·μ_r·N·I / (2πρ)
 *
 * @param turns          Number of turns N
 * @param current         Current I [A]
 * @param rho             Radial position ρ [m]
 * @param mu_r            Relative permeability of core
 * @return                Magnetic flux density B [T]
 */
MagneticFluxDensity  B_toroid(double turns, double current, double rho,
                               double mu_r);

/* ─── L6: Inductance ──────────────────────────────────────────────────────── */

/**
 * @brief Compute self-inductance of a long solenoid.
 *
 *        L = μ₀·μ_r·N²·A / l  [H]
 *
 *        where N = turns, A = cross-sectional area, l = length.
 *
 * @param turns          Number of turns N
 * @param cross_area     Cross-sectional area A [m²]
 * @param length         Solenoid length l [m]
 * @param mu_r           Relative permeability of core
 * @return               Inductance L [H]
 */
double  inductance_solenoid(double turns, double cross_area,
                             double length, double mu_r);

/**
 * @brief Compute self-inductance of a toroidal coil.
 *
 *        L = μ₀·μ_r·N²·h·ln(b/a) / (2π)  [H]
 *
 *        where h = height (cross-section), a = inner radius, b = outer radius.
 *
 * @param turns          Number of turns N
 * @param height          Toroid height h [m]
 * @param inner_radius    Inner radius a [m]
 * @param outer_radius    Outer radius b [m]
 * @param mu_r           Relative permeability
 * @return               Inductance L [H]
 */
double  inductance_toroid(double turns, double height,
                           double inner_radius, double outer_radius,
                           double mu_r);

/**
 * @brief Compute per-unit-length inductance of a coaxial cable.
 *
 *        L' = (μ₀·μ_r / 2π) · ln(b/a)  [H/m]
 *
 *        where a = inner conductor radius, b = outer conductor inner radius.
 *
 * @param inner_radius   Inner conductor radius a [m]
 * @param outer_radius   Outer conductor radius b [m]
 * @param mu_r           Relative permeability of dielectric
 * @return               Per-unit-length inductance L' [H/m]
 */
double  inductance_coaxial_per_meter(double inner_radius,
                                      double outer_radius,
                                      double mu_r);

/**
 * @brief Compute mutual inductance between two coaxial circular loops.
 *
 *        Using elliptic integral formula for two coaxial loops of radii
 *        a and b separated by distance d:
 *
 *        M = μ₀·μ_r·√(a·b) · [(2/k - k)·K(k) - (2/k)·E(k)]
 *
 *        where k² = 4ab/((a+b)² + d²), and K, E are complete elliptic integrals.
 *
 * @param radius1       Radius of first loop a [m]
 * @param radius2       Radius of second loop b [m]
 * @param separation    Axial separation d [m]
 * @param mu_r          Relative permeability
 * @return              Mutual inductance M [H]
 */
double  mutual_inductance_coaxial_loops(double radius1, double radius2,
                                         double separation, double mu_r);

/* ─── L3: Magnetic Flux ───────────────────────────────────────────────────── */

/**
 * @brief Compute magnetic flux Φ through a surface.
 *
 *        Φ = ∫_S B·dS  [Wb]  (Weber)
 *
 *        For a uniform B through a planar area A with normal n̂:
 *        Φ = B·(A·n̂) = B·A·cos(θ)
 *
 * @param B            Magnetic flux density (uniform over area)
 * @param area         Scalar area [m²]
 * @param normal       Unit normal to the surface
 * @return             Magnetic flux Φ [Wb]
 */
double  magnetic_flux_uniform(const MagneticFluxDensity *B,
                               double area, Vec3 normal);

/**
 * @brief Compute flux linkage Λ = N·Φ for a coil.
 *
 *        Λ = N·Φ = L·I  [Wb·turns]
 *
 * @param turns     Number of turns N
 * @param flux      Magnetic flux per turn Φ [Wb]
 * @return          Flux linkage Λ [Wb·turns]
 */
double  flux_linkage(double turns, double flux);

/* ─── L3: Magnetic Energy ─────────────────────────────────────────────────── */

/**
 * @brief Compute magnetostatic energy stored in an inductor.
 *
 *        W_m = ½·L·I²  [Joules]
 *
 * @param inductance  L [H]
 * @param current     I [A]
 * @return            Stored energy W_m [J]
 */
double  magnetic_energy_inductor(double inductance, double current);

/**
 * @brief Compute magnetic energy density at a point.
 *
 *        w_m = ½·B·H = ½·μ₀·μ_r·|H|² = |B|²/(2·μ₀·μ_r)  [J/m³]
 *
 * @param B     Magnetic flux density
 * @param mu_r  Relative permeability
 * @return      Energy density w_m [J/m³]
 */
double  magnetic_energy_density(const MagneticFluxDensity *B, double mu_r);

/* ─── L2: Magnetic Dipole ─────────────────────────────────────────────────── */

/**
 * @brief Compute magnetic dipole moment of a circular current loop.
 *
 *        m = I·A·n̂  [A·m²]
 *
 *        where A = π·a² is the loop area and n̂ is the normal (right-hand rule).
 *
 * @param loop  Circular current loop
 * @return      Magnetic dipole moment vector m [A·m²]
 */
Vec3  magnetic_dipole_moment(const CircularLoop *loop);

/**
 * @brief Compute B-field of a magnetic dipole (far-field approximation).
 *
 *        B(r) = (μ₀·μ_r / 4π) · [3(m·r̂)r̂ - m] / r³
 *
 *        This has the same form as the electric dipole field.
 *
 * @param moment     Magnetic dipole moment m [A·m²]
 * @param position   Position of the dipole [m]
 * @param field_pt   Field evaluation point
 * @param mu_r       Relative permeability
 * @return           Magnetic flux density B [T]
 */
MagneticFluxDensity  magnetic_dipole_field(Vec3 moment, Vec3 position,
                                            Vec3 field_pt, double mu_r);

/**
 * @brief Compute torque on a magnetic dipole in an external B-field.
 *
 *        τ = m × B
 *
 * @param moment  Magnetic dipole moment [A·m²]
 * @param B_ext   External magnetic flux density [T]
 * @return        Torque vector [N·m]
 */
Vec3  magnetic_dipole_torque(Vec3 moment, const MagneticFluxDensity *B_ext);

/**
 * @brief Compute potential energy of a magnetic dipole in an external B-field.
 *
 *        U = -m·B
 *
 * @param moment  Magnetic dipole moment [A·m²]
 * @param B_ext   External magnetic flux density
 * @return        Potential energy [J]
 */
double  magnetic_dipole_energy(Vec3 moment, const MagneticFluxDensity *B_ext);

/* ─── L5: Magnetic Multipole Expansion ────────────────────────────────────── */

/**
 * @brief Compute magnetic multipole moments from a current distribution.
 *
 *        The magnetic dipole moment:
 *        m = ½ ∫ r × J(r) d³r
 *
 * @param dist   Current distribution J(r)
 * @param result Output multipole moments
 */
void  magnetic_multipole_compute(const CurrentDistribution *dist,
                                  MagneticMultipole *result);

/* ─── L2: Lorentz Force (Static Part) ─────────────────────────────────────── */

/**
 * @brief Compute Lorentz force on a moving point charge in static E and B fields.
 *
 *        F = q·(E + v × B)
 *
 *        For purely static analysis, v = 0 gives F_e = q·E.
 *
 * @param charge   Point charge q [C]
 * @param velocity Velocity v [m/s] (set to {0,0,0} for static E only)
 * @param E        Electric field [V/m]
 * @param B        Magnetic flux density [T]
 * @return         Lorentz force vector [N]
 */
Vec3  lorentz_force(double charge, Vec3 velocity,
                     const ElectricField *E,
                     const MagneticFluxDensity *B);

/**
 * @brief Compute force on a current-carrying wire segment in a B-field.
 *
 *        F = I·L × B  (for straight wire of length L)
 *
 * @param current     Current I [A]
 * @param length_vec  Vector length element L (direction of current) [m]
 * @param B           External magnetic flux density [T]
 * @return            Force vector [N]
 */
Vec3  force_on_current_wire(double current, Vec3 length_vec,
                              const MagneticFluxDensity *B);

#endif /* MAGNETOSTATICS_H */
