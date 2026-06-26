/*
 * demo_wave_visual.c -- Visualization demo for FEM field solution
 *
 * Outputs the FEM field solution on a regular grid for plotting
 * with external tools (gnuplot, MATLAB, Python matplotlib).
 *
 * Usage: ./demo_wave_visual | gnuplot -p -e "splot '-' with pm3d"
 */

#include "fem_mesh.h"
#include "fem_element.h"
#include "fem_assembly.h"
#include "fem_solver.h"
#include "fem_boundary.h"
#include "fem_postprocess.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

int main(void)
{
    /* Solve a simple 2D Helmholtz problem and output field grid */
    int nx = 16, ny = 16;
    int n_nodes_est = (nx + 1) * (ny + 1);
    FemMesh *mesh = fem_mesh_create(2, n_nodes_est, nx * ny * 2);
    fem_mesh_generate_rect2d(mesh, -1.0, 1.0, -1.0, 1.0, nx, ny, 1);

    FemAssembly *ctx = fem_assembly_create(mesh, 1);
    double k0 = 3.0;
    fem_assemble_helmholtz_2d(ctx, mesh, k0);

    /* Dirichlet BC: u = sin(pi*x)*cos(pi*y/2) on boundary */
    double *bc_mask = (double*)calloc(ctx->n_dof, sizeof(double));
    double *bc_vals = (double*)calloc(ctx->n_dof, sizeof(double));

    for (int i = 0; i < mesh->num_nodes; i++) {
        double x = mesh->nodes[i].x[0];
        double y = mesh->nodes[i].x[1];
        if (fabs(x + 1.0) < 1e-10 || fabs(x - 1.0) < 1e-10 ||
            fabs(y + 1.0) < 1e-10 || fabs(y - 1.0) < 1e-10) {
            bc_mask[i] = 1.0;
            bc_vals[i] = sin(M_PI * (x + 1.0) / 2.0) * cos(M_PI * y / 4.0);
        }
    }

    fem_apply_dirichlet_bc(ctx, bc_mask, bc_vals);

    FemSolverParams params;
    fem_solver_params_init(&params);
    fem_solve_csr(ctx->K, ctx->b, ctx->u, &params, ctx->n_dof);

    /* Output grid for visualization */
    int grid_nx = 50, grid_ny = 50;
    printf("# FEM Field Solution Grid\n");
    printf("# x y Ez\n");

    for (int j = 0; j <= grid_ny; j++) {
        for (int i = 0; i <= grid_nx; i++) {
            double x = -1.0 + 2.0 * i / grid_nx;
            double y = -1.0 + 2.0 * j / grid_ny;
            double val;
            if (fem_evaluate_field(mesh, ctx->u, x, y, &val) == 0) {
                printf("%.6f %.6f %.6e\n", x, y, val);
            }
        }
        printf("\n"); /* gnuplot blank line for pm3d */
    }

    free(bc_mask);
    free(bc_vals);
    fem_assembly_destroy(ctx);
    fem_mesh_destroy(mesh);
    return 0;
}
