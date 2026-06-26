/**
 * fem_boundary.c - Boundary Conditions for EM FEM
 *
 * Implements absorbing BCs, PML stretching, and impedance BCs
 * for open-region electromagnetic simulations.
 */

#include "fem_boundary.h"
#include "fem_element.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

void fem_bc_radiation_1st_2d(FemAssembly *ctx, const FemMesh *mesh,
                              const int *bc_faces, int n_faces,
                              double k0, double radius)
{
    if (!ctx || !mesh || !bc_faces || n_faces <= 0) return;
    if (radius <= 0.0) return;

    (void)k0; /* k0 is used in the imaginary part; here we add the real part */

    /* 1st-order Bayliss-Turkel ABC:
     *   ∂E_z/∂n + (j*k0 + 1/(2*ρ)) * E_z = 0
     *
     * The boundary integral contribution to the system matrix K:
     *   B_ij = ∫_Γ (j*k0 + 1/(2*ρ)) * N_i * N_j dΓ
     *
     * This adds a complex-valued term. For frequency-domain FEM we build
     * the complex system matrix, but in real formulation we split into
     * real and imaginary parts, or use the real formulation:
     *   Contribution to K: 1/(2*ρ) * M_edge
     *   Contribution to M: -k0 * M_edge
     *
     * For a boundary edge of length L:
     *   ∫_Γ N_i * N_j dΓ ≈ L/6 for diagonal, L/12 for off-diagonal
     *   (consistent 1D mass matrix)
     */

    double alpha = 1.0 / (2.0 * radius);

    for (int f = 0; f < n_faces; f++) {
        int fidx = bc_faces[f];
        if (fidx >= mesh->num_faces) continue;

        FemFace *face = &mesh->faces[fidx];
        if (face->elements[1] >= 0) continue; /* Not a boundary face */

        int n_nodes = face->num_nodes;
        if (n_nodes < 2) continue;

        /* Compute edge length */
        double L = face->length;
        if (L <= 0.0) {
            int n0 = face->nodes[0];
            int n1 = face->nodes[1];
            double dx = mesh->nodes[n0].x[0] - mesh->nodes[n1].x[0];
            double dy = mesh->nodes[n0].x[1] - mesh->nodes[n1].x[1];
            L = sqrt(dx*dx + dy*dy);
        }

        /* 1D consistent mass matrix for a 2-node edge:
         * M_edge = (L/6) * [2 1; 1 2] */
        double m11 = (L / 6.0) * 2.0;
        double m12 = (L / 6.0) * 1.0;

        for (int i = 0; i < n_nodes; i++) {
            int gi = face->nodes[i];
            for (int j = 0; j < n_nodes; j++) {
                int gj = face->nodes[j];
                double mij = (i == j) ? m11 : m12;

                /* Add to stiffness matrix: alpha * M_edge */
                fem_csr_add(ctx->K, gi, gj, alpha * mij);
            }
        }
    }
}

void fem_bc_radiation_2nd_2d(FemAssembly *ctx, const FemMesh *mesh,
                              const int *bc_faces, int n_faces,
                              double k0, double radius)
{
    if (!ctx || !mesh || !bc_faces || n_faces <= 0) return;
    if (radius <= 0.0) return;

    /* 2nd-order Bayliss-Turkel ABC on a circle of radius ρ:
     *
     *   ∂E_z/∂n + α*E_z + β*∂²E_z/∂s² = 0
     *
     * where:
     *   α = j*k0 + 1/(2*ρ) - 1/(8*ρ²*(j*k0 + 1/ρ))
     *   β = 1/(2*(j*k0 + 1/ρ))
     *
     * The ∂²/∂s² term introduces coupling along the boundary,
     * requiring a 1D FEM discretization along the boundary contour.
     *
     * For the implementation, we decompose into real (stiffness) and
     * imaginary (mass-like) parts:
     *
     * In the frequency domain, for exp(jωt) convention:
     *   α = j*k0 + γ,  where γ ≈ 1/(2*ρ) for k0*ρ >> 1
     *   β ≈ 1/(2*j*k0)
     */

    double k0_inv = (fabs(k0) > 1e-15) ? 1.0 / k0 : 1.0;
    double rho_inv = 1.0 / radius;
    double gamma = 0.5 * rho_inv;  /* real part of α */
    double beta_re = 0.5 * k0_inv / (k0_inv * k0_inv + rho_inv * rho_inv);
    /* beta_im = -0.5 * rho_inv / (k0*k0 + rho_inv*rho_inv) -- used for complex full-wave,
     * here we only add the real (stiffness-like) part */
    /* imaginary contribution (beta_im) deferred to complex-valued formulation */

    for (int f = 0; f < n_faces; f++) {
        int fidx = bc_faces[f];
        if (fidx >= mesh->num_faces) continue;

        FemFace *face = &mesh->faces[fidx];
        if (face->elements[1] >= 0) continue;

        int n0 = face->nodes[0];
        int n1 = face->nodes[1];
        double L = face->length;
        if (L <= 0.0) {
            double dx = mesh->nodes[n0].x[0] - mesh->nodes[n1].x[0];
            double dy = mesh->nodes[n0].x[1] - mesh->nodes[n1].x[1];
            L = sqrt(dx*dx + dy*dy);
        }

        /* Zeroth-order term: α * M_edge */
        double m11 = (L / 6.0) * 2.0;
        double m12 = (L / 6.0) * 1.0;

        /* 1D stiffness (Laplace-Beltrami) along the boundary:
         * For 2-node edge: K_1D = (1/L) * [1 -1; -1 1] */
        double k11 = 1.0 / L;
        double k12 = -1.0 / L;

        /* Combined contribution:
         * K += gamma * M_edge (real part)
         * K += beta_re * K_1D (real part of 2nd-order term)
         */
        fem_csr_add(ctx->K, n0, n0, gamma * m11 + beta_re * k11);
        fem_csr_add(ctx->K, n0, n1, gamma * m12 + beta_re * k12);
        fem_csr_add(ctx->K, n1, n0, gamma * m12 + beta_re * k12);
        fem_csr_add(ctx->K, n1, n1, gamma * m11 + beta_re * k11);
    }
}

void fem_bc_impedance_2d(FemAssembly *ctx, const FemMesh *mesh,
                          const int *bc_faces, int n_faces,
                          double k0, double Zs)
{
    if (!ctx || !mesh || !bc_faces || n_faces <= 0) return;

    double eta0 = 120.0 * M_PI;  /* free-space impedance ~377 Ω */

    /* Impedance boundary condition:
     *   ∂E_z/∂n + j*k0*η0/(2*Z_s) * E_z = 0 (TM_z case)
     *
     * Contribution to system: B_ij = j*k0*η0/(2*Z_s) * M_edge_ij
     */

    if (fabs(Zs) < 1e-15) {
        /* Short circuit: this is PEC, handled by Dirichlet BC */
        return;
    }

    double coeff = k0 * eta0 / (2.0 * Zs);

    for (int f = 0; f < n_faces; f++) {
        int fidx = bc_faces[f];
        if (fidx >= mesh->num_faces) continue;

        FemFace *face = &mesh->faces[fidx];
        if (face->elements[1] >= 0) continue;

        int n_nodes = face->num_nodes;
        if (n_nodes < 2) continue;

        double L = face->length;
        if (L <= 0.0) {
            int ni0 = face->nodes[0], ni1 = face->nodes[1];
            double dx = mesh->nodes[ni0].x[0] - mesh->nodes[ni1].x[0];
            double dy = mesh->nodes[ni0].x[1] - mesh->nodes[ni1].x[1];
            L = sqrt(dx*dx + dy*dy);
        }

        double m11 = (L / 6.0) * 2.0;
        double m12 = (L / 6.0) * 1.0;

        for (int i = 0; i < n_nodes; i++) {
            int gi = face->nodes[i];
            for (int j = 0; j < n_nodes; j++) {
                int gj = face->nodes[j];
                double mij = (i == j) ? m11 : m12;
                fem_csr_add(ctx->K, gi, gj, coeff * mij);
            }
        }
    }
}

void fem_pml_stretch_factor(double depth, double thickness,
                             double sigma_max, double omega, int m,
                             double s[2])
{
    /* PML stretching: s(ρ) = 1 - j*σ(ρ)/ω
     * where σ(ρ) = σ_max * (ρ/d)^m
     *
     * Returns s[0] = Re{s}, s[1] = Im{s}
     */
    if (!s) return;
    if (depth < 0.0) depth = 0.0;
    if (depth > thickness) depth = thickness;

    double rho_fraction = depth / thickness;
    double sigma = sigma_max * pow(rho_fraction, m);
    double omega_inv = (fabs(omega) > 1e-30) ? 1.0 / omega : 1.0;

    s[0] = 1.0;
    s[1] = -sigma * omega_inv;
}

double fem_pml_sigma_opt(double thickness, double R_target, int m)
{
    /* Optimal PML conductivity for polynomial order m:
     *   σ_max = -(m+1)*ln(R) / (2*η0*d)
     *
     * where η0 ≈ 377 Ω is the free-space impedance.
     *
     * For m=3, R=1e-16, d=0.1 m:
     *   σ_max = -4*ln(1e-16) / (2*377*0.1) ≈ 4*36.84 / 75.4 ≈ 1.95 S/m
     */
    if (thickness <= 0.0 || R_target <= 0.0 || R_target >= 1.0) return 0.0;

    double eta0 = 120.0 * M_PI;
    return -(m + 1.0) * log(R_target) / (2.0 * eta0 * thickness);
}