/*
 * ex_helmholtz_2d.c -- Example: Solve 2D Helmholtz equation with FEM
 *
 * Problem: -nabla^2 u - k0^2*u = 0 in Omega = [0,1]x[0,1]
 *          u = 0 on x = 0, x = 1 (PEC walls)
 *          u = sin(pi*x) on y = 0 (excitation)
 *          u = 0 on y = 1
 *
 * This models a 2D waveguide/resonator cross-section.
 * The exact solution for k0 != m*pi is known analytically.
 *
 * Level: L6 (Canonical Problems) -- Helmholtz eigenproblem
 * Reference: Jin, "FEM in EM", Ch.2 example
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
    printf(" 2D Helmholtz Equation Solver using FEM\n");
    printf(" -nabla^2 u - k0^2*u = 0, with Dirichlet BCs\n");
    printf("============================================================\n\n");

    /* Mesh: nx=8 x ny=8 quad grid */
    int nx = 8, ny = 8;
    int n_nodes_est = (nx + 1) * (ny + 1);
    FemMesh *mesh = fem_mesh_create(2, n_nodes_est, nx * ny * 2);
    fem_mesh_generate_rect2d(mesh, 0.0, 1.0, 0.0, 1.0, nx, ny, 1);
    fem_mesh_print_stats(mesh);
    printf("\n");

    /* Assembly */
    FemAssembly *ctx = fem_assembly_create(mesh, 1);
    double k0 = 2.0; /* wavenumber below cutoff */
    fem_assemble_helmholtz_2d(ctx, mesh, k0);

    printf("Assembled system: %d x %d, K nnz=%d, M nnz=%d\n",
           ctx->n_dof, ctx->n_dof, ctx->K->nnz, ctx->M->nnz);

    /* Set boundary conditions:
     *   y=0: u(x,0) = sin(pi*x)
     *   y=1: u = 0
     *   x=0: u = 0
     *   x=1: u = 0
     */
    double *bc_mask = (double*)calloc(ctx->n_dof, sizeof(double));
    double *bc_vals = (double*)calloc(ctx->n_dof, sizeof(double));

    for (int i = 0; i < mesh->num_nodes; i++) {
        double x = mesh->nodes[i].x[0];
        double y = mesh->nodes[i].x[1];

        if (fabs(x) < 1e-10 || fabs(x - 1.0) < 1e-10 || fabs(y - 1.0) < 1e-10) {
            bc_mask[i] = 1.0;
            bc_vals[i] = 0.0;
        }
        if (fabs(y) < 1e-10) {
            bc_mask[i] = 1.0;
            bc_vals[i] = sin(M_PI * x);
        }
    }

    fem_apply_dirichlet_bc(ctx, bc_mask, bc_vals);

    /* Solve with CG */
    FemSolverParams params;
    fem_solver_params_init(&params);
    params.tol = 1e-10;
    params.max_iter = 5000;

    int iter = fem_solve_csr(ctx->K, ctx->b, ctx->u, &params, ctx->n_dof);
    printf("CG solver converged in %d iterations\n", iter);

    /* Compute residual */
    double residual = fem_residual_norm(ctx->K, ctx->b, ctx->u, ctx->n_dof);
    printf("Final residual ||b - K*u|| = %.6e\n\n", residual);

    /* Print field values along centerline */
    printf("Field E_z along centerline (x=0.5):\n");
    printf("  y          E_z\n");
    printf("  ---------  ----------\n");
    for (int j = 0; j <= 10; j++) {
        double y = j / 10.0;
        double val;
        int ret = fem_evaluate_field(mesh, ctx->u, 0.5, y, &val);
        if (ret == 0)
            printf("  %.4f    % .6e\n", y, val);
    }

    printf("\n");

    /* Compute stored electric energy */
    double We = fem_compute_electric_energy(mesh, ctx->u, 0.0);
    printf("Total electric energy: %.10e J/m\n", We);

    printf("\n============================================================\n");
    printf("Example completed successfully.\n");
    printf("============================================================\n");

    free(bc_mask);
    free(bc_vals);
    fem_assembly_destroy(ctx);
    fem_mesh_destroy(mesh);

    return 0;
}