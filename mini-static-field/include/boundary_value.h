/**
 * @file    boundary_value.h
 * @brief   Boundary Value Problems — Laplace, Poisson, Separation of Variables
 *
 * @details Analytical and semi-analytical solutions to boundary value problems
 *          in electrostatics and magnetostatics. Covers separation of variables
 *          in Cartesian, cylindrical, and spherical coordinates, Green's function
 *          methods, and the uniqueness theorem.
 *
 * Knowledge Mapping:
 *   L2: Dirichlet and Neumann boundary conditions
 *   L3: Separation of variables, Fourier series solution, Green's functions
 *   L4: Uniqueness theorem, mean value theorem
 *   L5: Modal expansion, eigenfunction expansion
 *   L6: Rectangular box potential, cylindrical capacitor, sphere in uniform field
 *
 * Reference: Jackson (1999), Ch.2-3
 *            Strauss, "Partial Differential Equations" (2008), Ch.6
 */

#ifndef BOUNDARY_VALUE_H
#define BOUNDARY_VALUE_H

#include "field_types.h"

/* ─── L3: Separation of Variables in Cartesian Coordinates ───────────────── */

/**
 * @brief Solve Laplace's equation ∇²V = 0 in a 2D rectangular region
 *        [0, Lx] × [0, Ly] with prescribed Dirichlet boundary conditions
 *        using separation of variables.
 *
 *        General solution:
 *        V(x,y) = Σ_{n=1}^∞ [A_n·sinh(nπy/Lx) + B_n·sinh(nπ(Ly-y)/Lx)]
 *                          · sin(nπx/Lx) / sinh(nπLy/Lx)
 *
 *        The coefficients A_n, B_n are determined by the boundary values
 *        at y = Ly (top) and y = 0 (bottom) through Fourier sine series.
 *
 * @param field      Output potential field (pre-allocated grid)
 * @param bottom     Potential on bottom edge y=0 (array of length nx)
 * @param top        Potential on top edge y=Ly
 * @param left       Potential on left edge x=0
 * @param right      Potential on right edge x=Lx
 * @param n_terms    Number of Fourier terms to retain
 * @return           0 on success, -1 on error
 */
int  bvp_laplace_rectangular_2d(ScalarField2D *field,
                                 const double *bottom,
                                 const double *top,
                                 const double *left,
                                 const double *right,
                                 size_t n_terms);

/**
 * @brief Compute Fourier sine series coefficients from boundary data.
 *
 *        For boundary function f(x) on [0, L]:
 *        f(x) = Σ_{n=1}^∞ b_n · sin(nπx/L)
 *
 *        b_n = (2/L) ∫_0^L f(x)·sin(nπx/L) dx
 *
 * @param f        Boundary function values (length N samples)
 * @param N        Number of samples
 * @param L        Domain length [m]
 * @param n_terms  Number of Fourier coefficients to compute
 * @param b_n      Output coefficients (length n_terms)
 */
void  fourier_sine_coefficients(const double *f, size_t N, double L,
                                 size_t n_terms, double *b_n);

/* ─── L3: Separation of Variables in Cylindrical Coordinates ──────────────── */

/**
 * @brief Solve Laplace's equation in cylindrical coordinates with
 *        azimuthal symmetry (no φ-dependence).
 *
 *        ∇²V(ρ, z) = (1/ρ)·∂/∂ρ(ρ·∂V/∂ρ) + ∂²V/∂z² = 0
 *
 *        General solution:
 *        V(ρ, z) = ∫_0^∞ [A(k)·J₀(kρ) + B(k)·Y₀(kρ)]·[C(k)·e^{kz} + D(k)·e^{-kz}] dk
 *
 *        For a specific cylindrical boundary value problem (e.g., two
 *        coaxial disks at different potentials), this function computes
 *        the solution using numerical Bessel function integration.
 *
 * @param field_2d   Output potential on (ρ, z) grid
 * @param n_terms    Number of integration terms
 * @return           0 on success
 */
int  bvp_laplace_cylindrical_symmetric(ScalarField2D *field_2d,
                                        size_t n_terms);

/**
 * @brief Evaluate Bessel function of the first kind J₀(x).
 *
 *        Series expansion:
 *        J₀(x) = Σ_{k=0}^∞ (-1)^k·(x/2)^{2k} / (k!)²
 *
 * @param x  Argument
 * @return   J₀(x)
 */
double  bessel_J0(double x);

/**
 * @brief Evaluate Bessel function of the first kind J₁(x).
 */
double  bessel_J1(double x);

/**
 * @brief Evaluate Bessel function of the second kind Y₀(x).
 *        Uses asymptotic forms and polynomial approximations.
 */
double  bessel_Y0(double x);

/* ─── L3: Separation of Variables in Spherical Coordinates ───────────────── */

/**
 * @brief Solve Laplace's equation in spherical coordinates with
 *        azimuthal symmetry (no φ-dependence).
 *
 *        ∇²V(r, θ) = (1/r²)·∂/∂r(r²·∂V/∂r) + (1/r²·sin θ)·∂/∂θ(sin θ·∂V/∂θ) = 0
 *
 *        General solution:
 *        V(r, θ) = Σ_{ℓ=0}^∞ [A_ℓ·r^ℓ + B_ℓ·r^{-(ℓ+1)}] · P_ℓ(cos θ)
 *
 *        where P_ℓ is the Legendre polynomial of degree ℓ.
 *
 * @param r_values   Radial coordinates (length Nr)
 * @param theta_values Polar angles (length Nt)
 * @param Nr         Number of radial points
 * @param Nt         Number of angular points
 * @param A_coeffs   Coefficients for r^ℓ terms (length n_terms)
 * @param B_coeffs   Coefficients for r^{-(ℓ+1)} terms (length n_terms)
 * @param n_terms    Number of terms in expansion
 * @param V          Output potential field (Nr × Nt, row-major)
 */
void  bvp_laplace_spherical_symmetric(const double *r_values,
                                       const double *theta_values,
                                       size_t Nr, size_t Nt,
                                       const double *A_coeffs,
                                       const double *B_coeffs,
                                       size_t n_terms,
                                       double *V);

/* ─── L6: Canonical Boundary Value Problems ────────────────────────────────── */

/**
 * @brief Solve: conducting sphere of radius a in a uniform external
 *        electric field E₀ = E₀·ẑ.
 *
 *        The sphere is grounded (V=0) or uncharged floating.
 *
 *        Solution for grounded sphere (r ≥ a):
 *        V(r, θ) = -E₀·r·cos θ + E₀·a³·cos θ / r²
 *
 *        Induced surface charge:
 *        σ(θ) = 3·ε₀·ε_r·E₀·cos θ
 *
 * @param radius     Sphere radius a [m]
 * @param E0         External field magnitude [V/m]
 * @param epsilon_r  Relative permittivity of surrounding medium
 * @param r          Radial coordinate [m] (≥ a)
 * @param theta      Polar angle [rad]
 * @return           Potential V(r, θ) [V]
 */
double  sphere_in_uniform_field_potential(double radius, double E0,
                                           double epsilon_r,
                                           double r, double theta);

/**
 * @brief Compute the electric field for a conducting sphere in a
 *        uniform external field.
 *
 *        E_r(r, θ) = E₀·cos θ · (1 + 2a³/r³)
 *        E_θ(r, θ) = -E₀·sin θ · (1 - a³/r³)
 *
 * @param radius     Sphere radius a [m]
 * @param E0         External field magnitude [V/m]
 * @param r          Radial coordinate [m] (≥ a)
 * @param theta      Polar angle [rad]
 * @return           Electric field vector (in Cartesian) [V/m]
 */
ElectricField  sphere_in_uniform_field_E(double radius, double E0,
                                          double r, double theta);

/**
 * @brief Solve: dielectric sphere of permittivity ε_in in a uniform
 *        external field E₀ in a medium of permittivity ε_out.
 *
 *        Internal field (r < a):
 *        E_in = 3·ε_out/(ε_in + 2·ε_out) · E₀  (uniform!)
 *
 *        External field (r > a):
 *        E_out = E₀ + dipole field with p = 4πε₀·ε_out·a³·(ε_in - ε_out)/(ε_in + 2ε_out)·E₀
 *
 * @param radius       Sphere radius a [m]
 * @param epsilon_in   Relative permittivity inside sphere
 * @param epsilon_out  Relative permittivity outside
 * @param E0           External field magnitude [V/m]
 * @param inside       Nonzero if evaluating internal field
 * @return             Internal field enhancement factor E_in/E₀
 */
double  dielectric_sphere_field_factor(double radius,
                                        double epsilon_in,
                                        double epsilon_out,
                                        double E0,
                                        int inside);

/* ─── L2: Mean Value Theorem ──────────────────────────────────────────────── */

/**
 * @brief Verify the mean value theorem for harmonic functions.
 *
 *        For any harmonic function V (satisfying ∇²V = 0), the value
 *        at the center of a sphere equals the average over its surface:
 *
 *        V(center) = (1/4π) ∮ V(r, θ, φ) dΩ
 *
 * @param field_3d   3D scalar field (must satisfy Laplace's equation)
 * @param center     Grid indices of the center point
 * @param radius     Radius in grid cells
 * @return           Absolute difference |V(center) - average|
 */
double  mean_value_theorem_check(const ScalarField3D *field_3d,
                                  Vec3 center, int radius);

/* ─── L3: Eigenfunction Expansion ─────────────────────────────────────────── */

/**
 * @brief Compute the eigenvalues and eigenfunctions of the 2D Laplacian
 *        on a rectangular domain with Dirichlet boundary conditions.
 *
 *        -∇²φ_{mn} = λ_{mn}·φ_{mn}  on [0, Lx] × [0, Ly]
 *        φ_{mn}(x,y) = sin(mπx/Lx)·sin(nπy/Ly)
 *        λ_{mn} = (mπ/Lx)² + (nπ/Ly)²
 *
 * @param Lx     Domain width [m]
 * @param Ly     Domain height [m]
 * @param m_max  Maximum x mode number
 * @param n_max  Maximum y mode number
 * @return       Array of eigenvalues λ_{mn} (length m_max·n_max, row-major)
 */
double*  laplacian_eigenvalues_2d(double Lx, double Ly,
                                   size_t m_max, size_t n_max);

/**
 * @brief Evaluate the (m,n) eigenfunction at point (x,y).
 *
 *        φ_{mn}(x,y) = sin(mπx/Lx)·sin(nπy/Ly)
 */
double  laplacian_eigenfunction_2d(size_t m, size_t n,
                                    double x, double y,
                                    double Lx, double Ly);

#endif /* BOUNDARY_VALUE_H */
