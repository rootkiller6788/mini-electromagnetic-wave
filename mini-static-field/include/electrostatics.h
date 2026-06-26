/**
 * @file    electrostatics.h
 * @brief   Electrostatics — Coulomb's Law, Gauss's Law, Potential, Capacitance
 *
 * @details Core electrostatic field computations covering L1-L6 knowledge:
 *          - Coulomb's law for point charges and continuous distributions
 *          - Gauss's law in integral and differential forms
 *          - Electric potential from charge distributions
 *          - Method of images for planar and spherical conductors
 *          - Capacitance calculation for canonical geometries
 *          - Electrostatic energy and force
 *          - Boundary value problems (Poisson/Laplace)
 *
 * Knowledge Mapping:
 *   L1: Coulomb's law, E-field, V-potential, ε, capacitance, charge density
 *   L2: Superposition principle, method of images, boundary conditions
 *   L3: Poisson's equation, Laplace's equation, Green's function
 *   L4: Coulomb's law, Gauss's law (electric), uniqueness theorem
 *   L5: Finite difference relaxation, method of images algorithm
 *   L6: Point charge above ground plane, spherical capacitor, dipole fields
 *
 * Reference: Ulaby & Ravaioli (2015), Ch.3-4
 *            Jackson, "Classical Electrodynamics" (1999), Ch.1-2
 *            Griffiths, "Introduction to Electrodynamics" (2017), Ch.2-3
 */

#ifndef ELECTROSTATICS_H
#define ELECTROSTATICS_H

#include "field_types.h"

/* ─── L4: Coulomb's Law ───────────────────────────────────────────────────── */

/**
 * @brief Compute electric field E at a field point due to a point charge.
 *
 *        Coulomb's Law:
 *        E(r) = (q / 4πε₀·ε_r) · (r - r') / |r - r'|³
 *
 *        where r is the field point, r' is the source point.
 *        In vacuum, ε_r = 1.
 *
 * @param charge   Source point charge (position + value)
 * @param field_pt Field evaluation point r
 * @param epsilon_r Relative permittivity of medium
 * @return         Electric field vector E at field_pt [V/m]
 *
 * Complexity: O(1)
 */
ElectricField  coulomb_field_point(const PointCharge *charge,
                                    Vec3 field_pt,
                                    double epsilon_r);

/**
 * @brief Compute electric potential V at a field point due to a point charge.
 *
 *        V(r) = q / (4πε₀·ε_r · |r - r'|)
 *
 *        Reference potential V=0 at infinity.
 *
 * @param charge   Source point charge
 * @param field_pt Field evaluation point
 * @param epsilon_r Relative permittivity
 * @return         Electric potential V [V]
 */
double  coulomb_potential_point(const PointCharge *charge,
                                 Vec3 field_pt,
                                 double epsilon_r);

/**
 * @brief Compute electric field E at a field point due to N point charges
 *        using the superposition principle.
 *
 *        E(r) = Σ_{i=1}^N (q_i / 4πε₀·ε_r) · (r - r_i') / |r - r_i'|³
 *
 * @param charges   Array of N point charges
 * @param N         Number of charges
 * @param field_pt  Field evaluation point
 * @param epsilon_r Relative permittivity
 * @return          Total electric field [V/m]
 *
 * Complexity: O(N)
 */
ElectricField  coulomb_field_multi(const PointCharge *charges,
                                    size_t N,
                                    Vec3 field_pt,
                                    double epsilon_r);

/**
 * @brief Compute electric potential V due to N point charges.
 *
 *        V(r) = Σ_{i=1}^N q_i / (4πε₀·ε_r · |r - r_i'|)
 *
 * Complexity: O(N)
 */
double  coulomb_potential_multi(const PointCharge *charges,
                                 size_t N,
                                 Vec3 field_pt,
                                 double epsilon_r);

/**
 * @brief Compute electric field due to a continuous volume charge
 *        distribution ρ(r') via numerical integration.
 *
 *        E(r) = (1/4πε₀·ε_r) ∫ ρ(r')·(r - r')/|r - r'|³ d³r'
 *
 *        Uses midpoint quadrature over the 3D grid.
 *
 * @param dist     Volume charge distribution
 * @param field_pt Field evaluation point
 * @param epsilon_r Relative permittivity
 * @return         Electric field [V/m]
 *
 * Complexity: O(N_grid) where N_grid = nx·ny·nz
 */
ElectricField  coulomb_field_volume(const ChargeDistribution *dist,
                                     Vec3 field_pt,
                                     double epsilon_r);

/**
 * @brief Compute electric potential from a volume charge distribution.
 *
 *        V(r) = (1/4πε₀·ε_r) ∫ ρ(r')/|r - r'| d³r'
 *
 * Complexity: O(N_grid)
 */
double  coulomb_potential_volume(const ChargeDistribution *dist,
                                  Vec3 field_pt,
                                  double epsilon_r);

/* ─── L2: Electric Field of a Dipole ──────────────────────────────────────── */

/**
 * @brief Compute electric field of an ideal dipole (far-field approximation).
 *
 *        For a dipole p at the origin, the far-field is:
 *        E(r) = (1/4πε₀·ε_r) · [3(p·r̂)r̂ - p] / r³
 *
 *        This is the exact field of a point dipole. For a physical
 *        dipole (two charges ±q separated by d), use when r ≫ d.
 *
 * @param dipole   Dipole moment and position
 * @param field_pt Field evaluation point
 * @param epsilon_r Relative permittivity
 * @return         Electric field [V/m]
 */
ElectricField  dipole_field(const ElectricDipole *dipole,
                             Vec3 field_pt,
                             double epsilon_r);

/**
 * @brief Compute electric potential of an ideal dipole.
 *
 *        V(r) = (1/4πε₀·ε_r) · (p·r̂) / r²
 *
 * Complexity: O(1)
 */
double  dipole_potential(const ElectricDipole *dipole,
                          Vec3 field_pt,
                          double epsilon_r);

/**
 * @brief Compute torque on an electric dipole in an external E-field.
 *
 *        τ = p × E
 *
 * @param dipole  Dipole moment
 * @param E_ext   External electric field
 * @return        Torque vector [N·m/C] scaled
 */
Vec3  dipole_torque(const ElectricDipole *dipole, const ElectricField *E_ext);

/**
 * @brief Compute potential energy of a dipole in an external E-field.
 *
 *        U = -p·E
 *
 * Complexity: O(1)
 */
double  dipole_energy(const ElectricDipole *dipole, const ElectricField *E_ext);

/* ─── L4: Gauss's Law (Integral Form) ─────────────────────────────────────── */

/**
 * @brief Verify Gauss's law by computing total flux through a closed surface.
 *
 *        ∮_S D·dS = Q_enclosed
 *
 *        Checks: total outward flux of D through a spherical surface
 *        centered on a point charge should equal the enclosed charge.
 *
 * @param charge        Point charge at center
 * @param radius        Radius of Gaussian sphere [m]
 * @param epsilon_r     Relative permittivity
 * @param num_samples   Number of surface sample points
 * @return              Absolute difference |∮D·dS - Q_enclosed|
 *
 * Complexity: O(num_samples)
 */
double  gauss_law_check_sphere(const PointCharge *charge,
                                double radius,
                                double epsilon_r,
                                size_t num_samples);

/**
 * @brief Compute total enclosed charge from a charge distribution.
 *
 *        Q = ∫_V ρ(r') d³r'
 *
 *        Uses midpoint quadrature.
 *
 * @param dist  Volume charge distribution
 * @return      Total charge Q [C]
 */
double  total_charge_volume(const ChargeDistribution *dist);

/* ─── L6: Method of Images ────────────────────────────────────────────────── */

/**
 * @brief Solve the problem of a point charge above an infinite grounded
 *        conducting plane using the method of images.
 *
 *        Configuration: charge q at position (0, 0, h) above ground plane z=0.
 *        Image charge: -q at position (0, 0, -h).
 *
 *        For z ≥ 0, the field is the superposition of the real charge
 *        at (0, 0, h) and the image charge at (0, 0, -h).
 *
 *        This gives the exact field in the region z ≥ 0. Inside the
 *        conductor (z < 0), the field is zero.
 *
 * @param charge       Real point charge above plane
 * @param plane        Ground plane boundary
 * @param field_pt     Field evaluation point (must satisfy boundary conditions)
 * @param epsilon_r    Relative permittivity of the half-space
 * @return             Electric field at field_pt [V/m]
 */
ElectricField  method_of_images_plane(const PointCharge *charge,
                                       const BoundaryPlane *plane,
                                       Vec3 field_pt,
                                       double epsilon_r);

/**
 * @brief Solve the problem of a point charge outside a grounded conducting
 *        sphere using the method of images.
 *
 *        For a sphere of radius a centered at origin, with charge q
 *        at distance d > a from center on the +z axis:
 *
 *        Image charge: q' = -q·a/d, located at distance a²/d from center
 *        on the same axis.
 *
 * @param charge       Real point charge (outside sphere, |r| > radius)
 * @param sphere       Grounded conducting sphere
 * @param field_pt     Field evaluation point (outside sphere)
 * @param epsilon_r    Relative permittivity
 * @return             Electric field [V/m]
 */
ElectricField  method_of_images_sphere(const PointCharge *charge,
                                        const BoundarySphere *sphere,
                                        Vec3 field_pt,
                                        double epsilon_r);

/**
 * @brief Compute the induced surface charge density σ on the ground plane
 *        for the point charge + plane configuration.
 *
 *        σ(ρ) = -q·h / [2π·(ρ² + h²)^(3/2)]
 *
 *        where ρ is the radial distance from the point directly below the charge.
 *
 * @param charge    Real point charge above plane
 * @param plane     Ground plane
 * @param rho       Radial distance from the foot of perpendicular [m]
 * @param epsilon_r Relative permittivity
 * @return          Surface charge density σ [C/m²]
 */
double  induced_surface_charge_plane(const PointCharge *charge,
                                      const BoundaryPlane *plane,
                                      double rho,
                                      double epsilon_r);

/* ─── L6: Canonical Capacitor Problems ────────────────────────────────────── */

/**
 * @brief Compute capacitance of a parallel-plate capacitor.
 *
 *        C = ε₀·ε_r·A/d
 *
 *        Where A is plate area and d is separation distance.
 *        Assumes d ≪ √A (fringing fields neglected).
 *
 * @param area          Plate area A [m²]
 * @param separation    Plate separation d [m]
 * @param epsilon_r     Relative permittivity of dielectric
 * @return              Capacitance C [F]
 */
double  capacitance_parallel_plate(double area, double separation,
                                    double epsilon_r);

/**
 * @brief Compute capacitance of a coaxial cable (cylindrical capacitor).
 *
 *        C = 2π·ε₀·ε_r·L / ln(b/a)
 *
 *        Where a = inner radius, b = outer radius, L = length.
 *        For per-unit-length: C' = 2π·ε₀·ε_r / ln(b/a)  [F/m]
 *
 * @param inner_radius  Inner conductor radius a [m]
 * @param outer_radius  Outer conductor radius b [m] (b > a)
 * @param length        Cable length L [m]
 * @param epsilon_r     Relative permittivity of dielectric
 * @return              Capacitance C [F]
 */
double  capacitance_coaxial(double inner_radius, double outer_radius,
                             double length, double epsilon_r);

/**
 * @brief Compute capacitance of two concentric spheres (spherical capacitor).
 *
 *        C = 4π·ε₀·ε_r·a·b / (b - a)
 *
 *        Where a = inner radius, b = outer radius (b > a).
 *
 * @param inner_radius  Inner sphere radius a [m]
 * @param outer_radius  Outer sphere radius b [m]
 * @param epsilon_r     Relative permittivity
 * @return              Capacitance C [F]
 */
double  capacitance_spherical(double inner_radius, double outer_radius,
                               double epsilon_r);

/**
 * @brief Compute capacitance of an isolated conducting sphere.
 *
 *        C = 4π·ε₀·ε_r·a
 *
 *        Where a is the sphere radius. The "other plate" is at infinity.
 *
 * @param radius        Sphere radius a [m]
 * @param epsilon_r     Relative permittivity of surrounding medium
 * @return              Capacitance C [F]
 */
double  capacitance_isolated_sphere(double radius, double epsilon_r);

/**
 * @brief Estimate the fringing field correction for parallel-plate capacitor.
 *
 *        Using Palmer's approximation for square plates:
 *        C_eff/C_ideal ≈ 1 + (2d/πW)·[1 + ln(2πW/d)]
 *
 *        where W = √A is the plate width.
 *
 * @param area          Plate area [m²]
 * @param separation    Plate separation d [m]
 * @param epsilon_r     Relative permittivity
 * @return              Corrected capacitance C [F]
 */
double  capacitance_parallel_plate_fringing(double area, double separation,
                                             double epsilon_r);

/* ─── L3: Electrostatic Energy ────────────────────────────────────────────── */

/**
 * @brief Compute electrostatic energy stored in a capacitor.
 *
 *        W_e = ½·C·V² = ½·Q·V = ½·Q²/C  [Joules]
 *
 * @param capacitance  Capacitance C [F]
 * @param voltage      Voltage across plates V [V]
 * @return             Stored energy W_e [J]
 */
double  electrostatic_energy_capacitor(double capacitance, double voltage);

/**
 * @brief Compute electrostatic energy density at a point.
 *
 *        w_e = ½·ε₀·ε_r·|E|²  [J/m³]
 *
 * @param E         Electric field
 * @param epsilon_r Relative permittivity
 * @return          Energy density w_e [J/m³]
 */
double  electrostatic_energy_density(const ElectricField *E, double epsilon_r);

/**
 * @brief Compute total electrostatic energy of a system of point charges.
 *
 *        W_e = ½ Σ_{i≠j} q_i·q_j / (4πε₀·ε_r·|r_i - r_j|)
 *
 * @param charges    Array of point charges
 * @param N          Number of charges
 * @param epsilon_r  Relative permittivity
 * @return           Total electrostatic energy [J]
 *
 * Complexity: O(N²)
 */
double  electrostatic_energy_charges(const PointCharge *charges,
                                      size_t N, double epsilon_r);

/* ─── L5: Boundary Value Problems — Finite Difference ─────────────────────── */

/**
 * @brief Initialize a scalar field for a Laplace/Poisson boundary value problem.
 *
 *        Sets Dirichlet boundary conditions on all four edges.
 *
 * @param field    Field to initialize (pre-allocated)
 * @param left_v   Potential on x=0 boundary
 * @param right_v  Potential on x=x_max boundary
 * @param bottom_v Potential on y=0 boundary
 * @param top_v    Potential on y=y_max boundary
 */
void  bvp_set_dirichlet_boundary(ScalarField2D *field,
                                  double left_v, double right_v,
                                  double bottom_v, double top_v);

/**
 * @brief Set a source term (charge density) for Poisson's equation.
 *
 *        Poisson's equation: ∇²V = -ρ/ε₀
 *
 * @param field       Potential field
 * @param rho         Charge density field (same grid)
 * @param epsilon_r   Relative permittivity
 */
void  bvp_set_source_term(ScalarField2D *field,
                           const ScalarField2D *rho,
                           double epsilon_r);

/**
 * @brief Perform one Jacobi iteration step for Laplace's equation.
 *
 *        V_new[i][j] = (V[i+1][j] + V[i-1][j] + V[i][j+1] + V[i][j-1]) / 4
 *
 * @param current   Current potential field
 * @param next      Output field (next iteration)
 * @return          Maximum absolute change |V_new - V_old|
 */
double  bvp_jacobi_step(const ScalarField2D *current, ScalarField2D *next);

/**
 * @brief Perform one Gauss-Seidel (in-place) iteration step for Laplace's equation.
 *
 *        Uses the most recently updated neighbors (converges ~2× faster than Jacobi).
 *
 * @param field  Potential field (updated in-place)
 * @return       Maximum absolute change
 */
double  bvp_gauss_seidel_step(ScalarField2D *field);

/**
 * @brief Solve Laplace's equation ∇²V = 0 using successive over-relaxation (SOR).
 *
 *        V_new = (1 - ω)·V_old + (ω/4)·(V_N + V_S + V_E + V_W)
 *
 *        Optimal ω for Laplace on square grid: ω_opt ≈ 2/(1 + sin(π/N))
 *
 * @param field        Potential field with boundary conditions set
 * @param omega        Relaxation parameter (1 = Gauss-Seidel, 1<ω<2 = SOR)
 * @param max_iters    Maximum iterations
 * @param tolerance    Convergence tolerance (stop when max change < tolerance)
 * @return             Number of iterations performed
 */
size_t  bvp_solve_sor(ScalarField2D *field, double omega,
                       size_t max_iters, double tolerance);

/**
 * @brief Solve Poisson's equation ∇²V = -ρ/ε on a 2D grid using SOR.
 *
 *        V_new = (1-ω)·V_old + (ω/4)·(V_N + V_S + V_E + V_W + h²·ρ/ε)
 *
 * @param field        Potential field
 * @param rho          Source charge density
 * @param epsilon_r    Relative permittivity
 * @param omega        Relaxation parameter
 * @param max_iters    Maximum iterations
 * @param tolerance    Convergence tolerance
 * @return             Number of iterations performed
 */
size_t  bvp_solve_poisson_sor(ScalarField2D *field,
                               const ScalarField2D *rho,
                               double epsilon_r,
                               double omega,
                               size_t max_iters,
                               double tolerance);

/**
 * @brief Compute the electric field from a solved potential field.
 *
 *        E = -∇V  →  E_x = -∂V/∂x, E_y = -∂V/∂y
 *
 *        Uses central differences for interior points.
 *
 * @param potential  Solved potential field
 * @param E_field    Output electric field (pre-allocated)
 */
void  bvp_compute_electric_field(const ScalarField2D *potential,
                                  VectorField2D *E_field);

/* ─── L4: Uniqueness Theorem Verification ─────────────────────────────────── */

/**
 * @brief Verify that two solutions of Laplace's equation with the same
 *        Dirichlet boundary conditions are identical (within tolerance).
 *
 *        The uniqueness theorem states that the solution to Laplace's
 *        equation with Dirichlet boundary conditions is unique.
 *
 * @param sol1   First solution
 * @param sol2   Second solution
 * @return       Maximum absolute difference between solutions
 */
double  uniqueness_verify(const ScalarField2D *sol1, const ScalarField2D *sol2);

/* ─── Electrostatic Force ─────────────────────────────────────────────────── */

/**
 * @brief Compute the force on a point charge due to another point charge.
 *
 *        F_{12} = (q₁·q₂ / 4πε₀·ε_r) · (r₁₂) / |r₁₂|³
 *
 *        where r₁₂ = r₁ - r₂ is the vector from charge 2 to charge 1.
 *
 * @param q1         First charge
 * @param q2         Second charge
 * @param epsilon_r  Relative permittivity
 * @return           Force vector on q1 due to q2 [N]
 */
Vec3  coulomb_force(const PointCharge *q1, const PointCharge *q2,
                     double epsilon_r);

/**
 * @brief Compute the total force on a test charge due to N source charges.
 *
 *        F = q_test · Σ E_i
 *
 * @param test_charge  Test charge
 * @param sources      Array of source charges
 * @param N            Number of source charges
 * @param epsilon_r    Relative permittivity
 * @return             Total force vector [N]
 */
Vec3  coulomb_force_multi(const PointCharge *test_charge,
                           const PointCharge *sources,
                           size_t N, double epsilon_r);

#endif /* ELECTROSTATICS_H */
