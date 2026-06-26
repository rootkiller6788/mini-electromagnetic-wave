/**
 * fem_boundary.h - Boundary Conditions for EM FEM
 *
 * Implementation of absorbing boundary conditions, perfectly matched
 * layers, and waveguide port boundary conditions for electromagnetic
 * finite element simulations.
 *
 * Level: L2 (Core Concepts) + L5 (Algorithms/Methods)
 *   - Dirichlet/PEC for perfect conductors
 *   - Radiation BC (Bayliss-Turkel ABC)
 *   - PML absorbing layer
 *   - Waveguide port excitation
 *
 * Reference: Jin, "FEM in EM", Ch.9 "Absorbing Boundary Conditions"
 *            Berenger, "A perfectly matched layer for the absorption of EM waves",
 *              J. Comput. Phys. 1994
 *            Bayliss & Turkel, "Radiation boundary conditions for wave-like eqns",
 *              Comm. Pure Appl. Math. 1980
 *
 * Course alignment:
 *   - MIT 6.630: ABCs and PML for open-region problems
 *   - UMich EECS 411: radiation conditions
 *   - TUM High-Frequency Engineering: absorbing boundaries
 */

#ifndef FEM_BOUNDARY_H
#define FEM_BOUNDARY_H

#include "fem_mesh.h"
#include "fem_assembly.h"

/**
 * Apply the first-order Bayliss-Turkel radiation boundary condition
 * on a circular/cylindrical outer boundary.
 *
 * For 2D scalar Helmholtz (TM_z), the 1st-order ABC on boundary Gamma is:
 *   ∂E_z/∂n + (j*k0 + 1/(2*ρ)) * E_z = 0
 * where ρ is the radius of the boundary.
 *
 * This adds a boundary integral contribution to the system matrix:
 *   B_ij = ∫_Γ (j*k0 + 1/(2*ρ)) * N_i * N_j dΓ
 *
 * @param ctx      assembly context
 * @param mesh     FEM mesh
 * @param bc_faces array of boundary face indices
 * @param n_faces  number of boundary faces
 * @param k0       free-space wavenumber
 * @param radius   mean radius of the boundary
 *
 * Reference: Bayliss & Turkel (1980), Eq. 2.6
 */
void fem_bc_radiation_1st_2d(FemAssembly *ctx, const FemMesh *mesh,
                              const int *bc_faces, int n_faces,
                              double k0, double radius);

/**
 * Apply the second-order Bayliss-Turkel radiation boundary condition.
 *
 * For 2D TM_z on a circular boundary of radius ρ:
 *   ∂E_z/∂n + α*E_z + β*∂²E_z/∂s² = 0
 * where:
 *   α = j*k0 + 1/(2*ρ) - 1/(8*ρ²*(j*k0 + 1/ρ))
 *   β = 1/(2*(j*k0 + 1/ρ))
 *
 * @param ctx      assembly context
 * @param mesh     FEM mesh
 * @param bc_faces boundary face indices
 * @param n_faces  number of boundary faces
 * @param k0       free-space wavenumber
 * @param radius   boundary radius
 *
 * Reference: Bayliss & Turkel (1980), Eq. 2.8
 */
void fem_bc_radiation_2nd_2d(FemAssembly *ctx, const FemMesh *mesh,
                              const int *bc_faces, int n_faces,
                              double k0, double radius);

/**
 * Subdivide an impedance boundary condition matrix contribution.
 * For a boundary with surface impedance Z_s:
 *   ∂E_z/∂n + j*k0*η0/(2*Z_s) * E_z = 0    (TM_z case)
 * where η0 = 120π ≈ 377 Ω is the free-space impedance.
 *
 * This adds to the system matrix:
 *   B_ij = j*k0*η0/(2*Z_s) * ∫_Γ N_i * N_j dΓ
 *
 * @param ctx      assembly context
 * @param mesh     FEM mesh
 * @param bc_faces boundary face indices
 * @param n_faces  number of boundary faces
 * @param k0       free-space wavenumber
 * @param Zs       surface impedance [Ω]
 */
void fem_bc_impedance_2d(FemAssembly *ctx, const FemMesh *mesh,
                          const int *bc_faces, int n_faces,
                          double k0, double Zs);

/**
 * Compute the PML stretching parameters for a coordinate-stretched PML.
 *
 * In the PML region, coordinates are stretched:
 *   x̃ = x - j*σ_x(x)/ω
 * yielding complex permittivity and permeability:
 *   ε̃ = ε * s_y * s_z / s_x
 *   μ̃ = μ * s_y * s_z / s_x
 * where s_α = 1 - j*σ_α/ω for α = x, y, z.
 *
 * This function computes s_x, s_y given the PML conductivity profile.
 * For polynomial grading of order m:
 *   σ(ρ) = σ_max * (ρ/d)^m
 * where ρ is depth into PML, d is PML thickness.
 *
 * @param depth     depth into PML region [0, thickness]
 * @param thickness total PML thickness
 * @param sigma_max maximum conductivity (typically opt for R ≅ e^{-16})
 * @param omega     angular frequency
 * @param m         polynomial order (typically 3 or 4)
 * @param s         output: complex stretching factor s = 1 - j*σ/ω
 *
 * Reference: Berenger (1994); Gedney, "An anisotropic PML", IEEE TAP 1996
 */
void fem_pml_stretch_factor(double depth, double thickness,
                             double sigma_max, double omega, int m,
                             double s[2]);

/**
 * Compute the optimal PML conductivity for a given reflection target.
 *
 * For a PML of thickness d, the optimal σ_max for polynomial order m:
 *   σ_max = -(m+1)*ln(R) / (2*η0*d)
 * where R is the target reflection coefficient.
 *
 * @param thickness  PML thickness [m]
 * @param R_target   target reflection coefficient (e.g., 1e-16)
 * @param m          polynomial order
 * @return optimal sigma_max
 */
double fem_pml_sigma_opt(double thickness, double R_target, int m);

#endif /* FEM_BOUNDARY_H */