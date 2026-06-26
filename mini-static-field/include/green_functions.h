/**
 * @file    green_functions.h
 * @brief   Green's Functions for Static Field Problems
 *
 * @details Green's functions provide the fundamental solution to Poisson's
 *          equation with a point source. They are the kernel of the integral
 *          solution to boundary value problems and form the theoretical
 *          foundation for method of moments and boundary element methods.
 *
 *          Poisson's equation: ∇²G(r, r') = -δ(r - r') / ε₀
 *          The solution for potential is: V(r) = ∫ G(r, r')·ρ(r') d³r'
 *
 *          In free space (3D): G(r, r') = 1 / (4πε₀·|r - r'|)
 *          In free space (2D): G(r, r') = -ln(|r - r'|) / (2πε₀)
 *
 * Knowledge Mapping:
 *   L3: Green's function definition, Dirac delta, convolution integral
 *   L4: Superposition integral, reciprocity theorem
 *   L5: Green's function for canonical geometries
 *   L6: Dirichlet and Neumann Green's functions for sphere, cylinder
 *
 * Reference: Jackson (1999), Ch.1-3
 *            Duffy, "Green's Functions with Applications" (2015)
 */

#ifndef GREEN_FUNCTIONS_H
#define GREEN_FUNCTIONS_H

#include "field_types.h"

/* ─── L3: Free-Space Green's Functions ────────────────────────────────────── */

/**
 * @brief Compute the 3D free-space Green's function for Poisson's equation.
 *
 *        G(r, r') = 1 / (4π·ε₀·|r - r'|)
 *
 *        This satisfies: -ε₀·∇²G(r, r') = δ³(r - r')
 *
 *        The potential due to a charge distribution is:
 *        V(r) = ∫ G(r, r')·ρ(r') d³r'
 *
 * @param r         Field point
 * @param r_prime   Source point
 * @return          G(r, r') [V/C·m]
 *
 * Complexity: O(1)
 */
double  green_function_3d_free(Vec3 r, Vec3 r_prime);

/**
 * @brief Compute the 2D free-space Green's function for Poisson's equation.
 *
 *        G(ρ, ρ') = -ln(|ρ - ρ'|/L₀) / (2π·ε₀)
 *
 *        where L₀ is an arbitrary reference length (the potential in 2D
 *        is defined up to an additive constant).
 *
 *        This satisfies: -ε₀·∇²G(ρ, ρ') = δ²(ρ - ρ')
 *
 * @param rho       Field point (x,y only; z ignored)
 * @param rho_prime Source point
 * @param L0        Reference length scale [m]
 * @return          G(ρ, ρ') [V/C]
 */
double  green_function_2d_free(Vec3 rho, Vec3 rho_prime, double L0);

/**
 * @brief Compute the gradient of the 3D free-space Green's function.
 *
 *        ∇G(r, r') = -(r - r') / (4π·ε₀·|r - r'|³)
 *
 *        This is used to compute the electric field:
 *        E(r) = -∇V(r) = -∫ ∇G(r, r')·ρ(r') d³r'
 *
 * @param r         Field point
 * @param r_prime   Source point
 * @return          ∇G as a Vec3 [V/C·m²]
 */
Vec3  green_function_3d_gradient(Vec3 r, Vec3 r_prime);

/* ─── L6: Dirichlet Green's Function for a Grounded Conducting Sphere ─────── */

/**
 * @brief Compute the Dirichlet Green's function for the exterior of a
 *        grounded conducting sphere of radius a.
 *
 *        G_D(r, r') = (1/4πε₀) · [1/|r - r'| - (a/r') / |r - a²·r'/r'²|]
 *
 *        This satisfies:
 *        - ∇²G_D = δ(r - r')/ε₀  for r, r' > a
 *        - G_D = 0 when r is on the sphere surface
 *
 *        The potential with this Green's function is:
 *        V(r) = ∫_{r'>a} G_D(r, r')·ρ(r') d³r' - ∮ V_s·(∂G_D/∂n') dS'
 *
 * @param r         Field point (outside sphere, |r| > a)
 * @param r_prime   Source point (outside sphere)
 * @param sphere_radius  Radius of conducting sphere a [m]
 * @return          G_D(r, r') [V/C·m]
 */
double  green_function_dirichlet_sphere(Vec3 r, Vec3 r_prime,
                                         double sphere_radius);

/**
 * @brief Compute the normal derivative of the Dirichlet Green's function
 *        on the sphere surface (needed for boundary integral equation).
 *
 *        ∂G_D/∂n' evaluated at r' on the sphere surface (|r'| = a).
 *
 * @param r             Field point (outside sphere)
 * @param r_prime       Point on sphere surface (|r'| = a)
 * @param sphere_radius a [m]
 * @return              ∂G_D/∂n'
 */
double  green_function_dirichlet_sphere_normal(Vec3 r, Vec3 r_prime,
                                                double sphere_radius);

/* ─── L6: Dirichlet Green's Function for an Infinite Grounded Plane ───────── */

/**
 * @brief Compute the Dirichlet Green's function for the half-space z > 0
 *        above an infinite grounded conducting plane at z = 0.
 *
 *        G_D(r, r') = (1/4πε₀) · [1/|r - r'| - 1/|r - r''|]
 *
 *        where r'' = (x', y', -z') is the image point.
 *
 * @param r         Field point (z > 0)
 * @param r_prime   Source point (z > 0)
 * @return          G_D(r, r') [V/C·m]
 */
double  green_function_dirichlet_plane(Vec3 r, Vec3 r_prime);

/* ─── L6: Neumann Green's Function ────────────────────────────────────────── */

/**
 * @brief Compute the Neumann Green's function for the half-space with
 *        zero normal derivative boundary condition.
 *
 *        ∂G_N/∂n = 0 on the boundary plane.
 *
 *        G_N(r, r') = (1/4πε₀) · [1/|r - r'| + 1/|r - r''|]
 *
 *        where r'' is the image point (same charge sign for Neumann).
 *
 * @param r         Field point
 * @param r_prime   Source point
 * @return          G_N(r, r') [V/C·m]
 */
double  green_function_neumann_plane(Vec3 r, Vec3 r_prime);

/* ─── L4: Reciprocity Theorem ─────────────────────────────────────────────── */

/**
 * @brief Verify the Green's reciprocity theorem for electrostatics.
 *
 *        For two charge distributions ρ₁ and ρ₂ producing potentials
 *        V₁ and V₂ respectively:
 *
 *        ∫ ρ₁·V₂ d³r = ∫ ρ₂·V₁ d³r
 *
 *        This function computes the absolute difference between the
 *        two sides for verification.
 *
 * @param charges1   First set of charges
 * @param N1         Number of charges in set 1
 * @param charges2   Second set of charges
 * @param N2         Number of charges in set 2
 * @param epsilon_r  Relative permittivity
 * @return           |∫ρ₁V₂ - ∫ρ₂V₁|
 */
double  reciprocity_theorem_check(const PointCharge *charges1, size_t N1,
                                   const PointCharge *charges2, size_t N2,
                                   double epsilon_r);

/* ─── L3: Green's Function Convolution ────────────────────────────────────── */

/**
 * @brief Compute the potential on a 3D grid by convolving the charge
 *        distribution with the free-space Green's function.
 *
 *        V(r_i) = Σ_j G(r_i, r_j)·ρ(r_j)·ΔV_j
 *
 *        This is the discrete analog of V = G ∗ ρ.
 *
 * @param dist      Charge distribution on grid
 * @param epsilon_r Relative permittivity
 * @param V         Output potential on same grid (pre-allocated)
 */
void  green_convolution_3d(const ChargeDistribution *dist,
                            double epsilon_r,
                            double *V);

/**
 * @brief Compute the field at arbitrary points by convolving with the
 *        gradient of the Green's function.
 *
 *        E(r) = -Σ_j ∇G(r, r_j)·ρ(r_j)·ΔV_j
 *
 * @param dist      Charge distribution on grid
 * @param field_pts Field evaluation points
 * @param M         Number of field points
 * @param epsilon_r Relative permittivity
 * @param E_out     Output electric fields (length M)
 */
void  green_field_evaluation(const ChargeDistribution *dist,
                              const Vec3 *field_pts, size_t M,
                              double epsilon_r,
                              ElectricField *E_out);

#endif /* GREEN_FUNCTIONS_H */
