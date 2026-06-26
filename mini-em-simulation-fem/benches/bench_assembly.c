/*
 * bench_assembly.c -- Performance benchmark for FEM assembly
 *
 * Measures assembly time and memory for various mesh sizes.
 */

#include "fem_mesh.h"
#include "fem_assembly.h"
#include "fem_solver.h"
#include <stdio.h>
#include <stdlib.h>
#include <time.h>

int main(void)
{
    printf("FEM Assembly Benchmark\n");
    printf("======================\n\n");
    printf("%8s %8s %10s %10s %10s\n",
           "Grid", "n_dof", "nnz(K)", "Assembly(s)", "CG_iter");

    int grid_sizes[] = {4, 8, 16, 32};
    for (int g = 0; g < 4; g++) {
        int n = grid_sizes[g];
        int n_nodes = (n + 1) * (n + 1);
        FemMesh *mesh = fem_mesh_create(2, n_nodes, n * n * 2);
        fem_mesh_generate_rect2d(mesh, 0.0, 1.0, 0.0, 1.0, n, n, 1);

        FemAssembly *ctx = fem_assembly_create(mesh, 1);

        clock_t start = clock();
        fem_assemble_helmholtz_2d(ctx, mesh, 0.0);
        clock_t end = clock();
        double asm_time = (double)(end - start) / CLOCKS_PER_SEC;

        /* Quick solve test */
        FemSolverParams params;
        fem_solver_params_init(&params);
        params.tol = 1e-6;
        params.max_iter = 1000;
        int iter = fem_solve_csr(ctx->K, ctx->b, ctx->u, &params, ctx->n_dof);

        printf("%8d %8d %10d %10.6f %10d\n",
               n, ctx->n_dof, ctx->K->nnz, asm_time, iter);

        fem_assembly_destroy(ctx);
        fem_mesh_destroy(mesh);
    }

    printf("\nBenchmark complete.\n");
    return 0;
}
