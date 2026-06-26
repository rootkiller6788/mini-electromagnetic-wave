/**
 * @file bench_maxwell.c
 * @brief Performance benchmarks for EM computations (L5)
 *
 * Benchmarks key computational kernels:
 * - Vector arithmetic throughput
 * - FDTD update loop performance
 * - Plane wave field evaluation
 */

#include "maxwell_defs.h"
#include "maxwell_field.h"
#include "maxwell_wave.h"
#include "maxwell_solver.h"
#include <stdio.h>
#include <time.h>

int main(void)
{
    printf("=== mini-maxwell-equation Benchmarks ===\n\n");

    /* Vector ops bench */
    clock_t start = clock();
    maxwell_vec3_t a = maxwell_vec3_make(1,2,3), b = maxwell_vec3_make(4,5,6);
    double sum = 0;
    int n_ops = 10000000;
    for (int i = 0; i < n_ops; i++) {
        maxwell_vec3_t c = maxwell_vec3_cross(a, b);
        sum += c.x + c.y + c.z;
    }
    clock_t end = clock();
    double t_vec = (double)(end-start)/CLOCKS_PER_SEC;
    printf("Vector cross product: %.1f Mops/s (%.2f s for %d ops)\n",
           n_ops/1e6/t_vec, t_vec, n_ops);

    /* FDTD bench */
    maxwell_fdtd_grid_t grid;
    maxwell_fdtd_init(20, 20, 20, 0.01, 0.01, 0.01, &grid);
    start = clock();
    int n_steps = 100;
    for (int i = 0; i < n_steps; i++)
        maxwell_fdtd_step(&grid);
    end = clock();
    double t_fdtd = (double)(end-start)/CLOCKS_PER_SEC;
    printf("FDTD (20x20x20, %d steps): %.3f s (%.1f Mcell-updates/s)\n",
           n_steps, t_fdtd, n_steps*8000.0/1e6/t_fdtd);

    maxwell_fdtd_free(&grid);
    printf("\nSum check: %.0f (ignore)\n", sum);
    return 0;
}
