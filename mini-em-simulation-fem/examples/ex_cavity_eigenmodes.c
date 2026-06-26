/*
 * ex_cavity_eigenmodes.c -- Example: Find resonant modes of a 2D cavity
 *
 * Problem: Find eigenvalues lambda = k0^2 of:
 *   -nabla^2 u = lambda * u in Omega = [0,a]x[0,b]
 *   u = 0 on boundary (PEC walls)
 *
 * Analytical solution (rectangular cavity):
 *   k0_{mn} = pi * sqrt((m/a)^2 + (n/b)^2)
 *   u_{mn}(x,y) = sin(m*pi*x/a) * sin(n*pi*y/b)
 *
 * Level: L6 (Canonical Problems) -- cavity eigenmode analysis
 * Reference: Jackson, "Classical Electrodynamics", 3e, Sec 8.4
 *            Jin, "FEM in EM", Ch.3
 */

#include "fem_mesh.h"
#include "fem_element.h"
#include "fem_assembly.h"
#include "fem_solver.h"
#include "fem_postprocess.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void)
{
    printf("============================================================\n");
    printf(" 2D Cavity Resonator -- Eigenmode Analysis with FEM\n");
    printf("============================================================\n\n");

    double a = 1.0, b = 0.5; /* cavity dimensions [m] */
    int nx = 12, ny = 6;

    /* Analytical eigenvalues for the first 4 modes:
     * TE_{mn} in 2D TM_z formulation:
     * k0 = pi*sqrt((m/a)^2 + (n/b)^2),  m,n = 1,2,3,...
     */
    double analytical[4];
    analytical[0] = M_PI * sqrt(1.0/(a*a) + 1.0/(b*b));  /* TE11 */
    analytical[1] = M_PI * sqrt(4.0/(a*a) + 1.0/(b*b));  /* TE21 */
    analytical[2] = M_PI * sqrt(1.0/(a*a) + 4.0/(b*b));  /* TE12 */
    analytical[3] = M_PI * sqrt(4.0/(a*a) + 4.0/(b*b));  /* TE22 */

    printf("Cavity dimensions: a=%.2f m, b=%.2f m\n", a, b);
    printf("Mesh: %d x %d elements\n", nx, ny);
    printf("Analytical eigenvalues (k0):\n");
    for (int i = 0; i < 4; i++)
        printf("  Mode %d: k0 = %.6f rad/m  (f = %.3f GHz)\n",
               i+1, analytical[i], analytical[i] * 299792458.0 / (2.0 * M_PI * 1e9));
    printf("\n");

    /* Create mesh */
    int n_nodes_est = (nx + 1) * (ny + 1);
    FemMesh *mesh = fem_mesh_create(2, n_nodes_est, nx * ny * 2);
    fem_mesh_generate_rect2d(mesh, 0.0, a, 0.0, b, nx, ny, 1);
    fem_mesh_compute_quality(mesh);

    printf("Mesh stats: %d nodes, %d elements\n",
           mesh->num_nodes, mesh->num_elements);
    printf("Element quality: min=%.3f, max=%.3f, avg=%.3f\n",
           mesh->elements[0].quality_metric,
           mesh->elements[0].quality_metric,
           mesh->elements[0].quality_metric);
    printf("\n");

    /* Assembly */
    FemAssembly *ctx = fem_assembly_create(mesh, 1);
    fem_assemble_helmholtz_2d(ctx, mesh, 0.0); /* k0=0 -> pure stiffness matrix */

    /* Apply Dirichlet BC on all boundaries */
    double *bc_mask = (double*)calloc(ctx->n_dof, sizeof(double));
    double *bc_vals = (double*)calloc(ctx->n_dof, sizeof(double));

    for (int i = 0; i < mesh->num_nodes; i++) {
        double x = mesh->nodes[i].x[0];
        double y = mesh->nodes[i].x[1];
        if (fabs(x) < 1e-10 || fabs(x - a) < 1e-10 ||
            fabs(y) < 1e-10 || fabs(y - b) < 1e-10) {
            bc_mask[i] = 1.0;
            bc_vals[i] = 0.0;
        }
    }

    fem_apply_dirichlet_bc(ctx, bc_mask, bc_vals);

    printf("Finding dominant eigenvalue using power iteration...\n");

    /* Initial guess: sin(pi*x/a)*sin(pi*y/b) approximation */
    double *eigenvector = (double*)calloc(ctx->n_dof, sizeof(double));
    for (int i = 0; i < mesh->num_nodes; i++) {
        double x = mesh->nodes[i].x[0];
        double y = mesh->nodes[i].x[1];
        if (bc_mask[i] == 0.0) {
            eigenvector[i] = sin(M_PI * x / a) * sin(M_PI * y / b);
        }
    }

    double lambda = 0.0;
    int iter = fem_power_iteration(ctx->K, ctx->M, eigenvector, &lambda,
                                    1e-6, 200, ctx->n_dof);
    double k0_fem = sqrt(lambda);

    printf("Power iteration converged in %d iterations\n", iter);
    printf("\nResults:\n");
    printf("  Computed eigenvalue (largest):   lambda = %.6f\n", lambda);
    printf("  Computed wavenumber:             k0     = %.6f rad/m\n", k0_fem);
    printf("  Analytical TE11 mode:            k0     = %.6f rad/m\n", analytical[0]);
    if (fabs(k0_fem) > 1e-10) {
        printf("  Relative error:                         %.4f%%\n",
               100.0 * fabs(k0_fem - analytical[0]) / analytical[0]);
    }

    /* Compute energy of the eigenmode */
    double We = fem_compute_electric_energy(mesh, eigenvector, 0.0);
    printf("  Electric energy (unnormalized):   %.6e\n", We);

    printf("\nNote: Power iteration finds the dominant (largest) eigenvalue.\n");
    printf("For interior eigenvalues (resonant frequencies), use shift-invert.\n");
    printf("============================================================\n");

    free(bc_mask);
    free(bc_vals);
    free(eigenvector);
    fem_assembly_destroy(ctx);
    fem_mesh_destroy(mesh);

    return 0;
}