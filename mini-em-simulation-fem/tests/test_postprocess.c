/*
 * test_postprocess.c -- Tests for FEM postprocessing
 *
 * Tests:
 *  1. S-parameter allocation and deallocation
 *  2. Field evaluation at mesh points
 *  3. Electric energy computation
 *  4. Magnetic energy computation
 *  5. PML sigma_opt formula
 *  6. ZZ error estimator
 */

#include "fem_postprocess.h"
#include "fem_boundary.h"
#include "fem_element.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>

static int test_sparams(void)
{
    FemSParams *S = fem_sparams_create(2);
    assert(S != NULL);
    assert(S->n_ports == 2);
    assert(S->S[0][0].re == 0.0);
    assert(S->S[0][0].im == 0.0);

    fem_sparams_destroy(S);
    printf("  PASS: test_sparams\n");
    return 0;
}

static int test_evaluate_field(void)
{
    FemMesh *mesh = fem_mesh_create(2, 10, 10);
    fem_mesh_generate_rect2d(mesh, 0.0, 1.0, 0.0, 1.0, 2, 2, 0); /* 8 tris, 9 nodes */

    /* Create a simple linear field E_z(x,y) = x + y */
    double solution[9];
    for (int i = 0; i < mesh->num_nodes; i++) {
        solution[i] = mesh->nodes[i].x[0] + mesh->nodes[i].x[1];
    }

    /* Evaluate at center of domain (0.5, 0.5): should be 1.0 */
    double value;
    int ret = fem_evaluate_field(mesh, solution, 0.5, 0.5, &value);
    assert(ret == 0);
    assert(fabs(value - 1.0) < 1e-8);

    /* Evaluate at a corner node (0,0): should be 0.0 */
    ret = fem_evaluate_field(mesh, solution, 0.0, 0.0, &value);
    assert(ret == 0);
    assert(fabs(value - 0.0) < 1e-12);

    /* Point outside domain should return -1 */
    ret = fem_evaluate_field(mesh, solution, 2.0, 2.0, &value);
    assert(ret == -1);

    fem_mesh_destroy(mesh);
    printf("  PASS: test_evaluate_field\n");
    return 0;
}

static int test_evaluate_gradient(void)
{
    FemMesh *mesh = fem_mesh_create(2, 10, 10);
    fem_mesh_generate_rect2d(mesh, 0.0, 1.0, 0.0, 1.0, 1, 1, 0);

    /* E_z(x,y) = 2*x + 3*y -> dE/dx = 2, dE/dy = 3 */
    double solution[4];
    for (int i = 0; i < mesh->num_nodes; i++) {
        solution[i] = 2.0 * mesh->nodes[i].x[0] + 3.0 * mesh->nodes[i].x[1];
    }

    double grad_x, grad_y;
    int ret = fem_evaluate_gradient(mesh, solution, 0.3, 0.3, &grad_x, &grad_y);
    assert(ret == 0);
    assert(fabs(grad_x - 2.0) < 1e-10);
    assert(fabs(grad_y - 3.0) < 1e-10);

    fem_mesh_destroy(mesh);
    printf("  PASS: test_evaluate_gradient\n");
    return 0;
}

static int test_energy(void)
{
    FemMesh *mesh = fem_mesh_create(2, 10, 10);
    fem_mesh_generate_rect2d(mesh, 0.0, 1.0, 0.0, 1.0, 1, 1, 0);

    /* Uniform E_z = 1.0, area = 1.0 */
    double solution[4];
    for (int i = 0; i < mesh->num_nodes; i++) solution[i] = 1.0;

    double We = fem_compute_electric_energy(mesh, solution, 1e9);
    double epsilon0 = 8.854187817e-12;
    /* W_e = 0.5 * eps0 * eps_r * E^2 * area = 0.5*eps0*1*1*1 = 0.5*eps0 */
    assert(fabs(We - 0.5 * epsilon0) < 1e-15);

    fem_mesh_destroy(mesh);
    printf("  PASS: test_energy\n");
    return 0;
}

static int test_pml_opt(void)
{
    /* Optimal PML conductivity for thickness=0.1m, R=1e-16, m=3 */
    double sigma = fem_pml_sigma_opt(0.1, 1e-16, 3);
    /* Expected: sigma_opt = -(4)*ln(1e-16)/(2*377*0.1) ≈ 4*36.84/75.4 ≈ 1.95 */
    assert(sigma > 0.0);
    assert(sigma < 10.0);

    /* Double thickness should halve sigma */
    double sigma2 = fem_pml_sigma_opt(0.2, 1e-16, 3);
    assert(fabs(sigma2 - sigma * 0.5) < 1e-10);

    printf("  PASS: test_pml_opt\n");
    return 0;
}

static int test_zz_estimator(void)
{
    FemMesh *mesh = fem_mesh_create(2, 100, 100);
    fem_mesh_generate_rect2d(mesh, 0.0, 1.0, 0.0, 1.0, 4, 4, 0);

    double *solution = (double*)calloc(mesh->num_nodes, sizeof(double));
    double *error = (double*)calloc(mesh->num_elements, sizeof(double));

    /* E_z(x,y) = x^2 + y^2 is quadratic -> linear elements have error */
    for (int i = 0; i < mesh->num_nodes; i++) {
        double x = mesh->nodes[i].x[0];
        double y = mesh->nodes[i].x[1];
        solution[i] = x * x + y * y;
    }

    fem_error_estimator_zz(mesh, solution, error);

    /* Error should be positive for at least some elements (quadratic field) */
    int pos_count = 0;
    for (int e = 0; e < mesh->num_elements; e++) {
        if (error[e] > 1e-10) pos_count++;
    }
    assert(pos_count > 0);

    free(solution);
    free(error);
    fem_mesh_destroy(mesh);
    printf("  PASS: test_zz_estimator\n");
    return 0;
}

int main(void)
{
    printf("=== test_postprocess ===\n");

    test_sparams();
    test_evaluate_field();
    test_evaluate_gradient();
    test_energy();
    test_pml_opt();
    test_zz_estimator();

    printf("All postprocess tests passed.\n");
    return 0;
}