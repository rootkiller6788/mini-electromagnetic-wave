/*
 * test_solver.c -- Tests for FEM linear system solvers
 *
 * Tests:
 *  1. Vector utility functions
 *  2. Conjugate Gradient on 1D Poisson
 *  3. PCG with Jacobi preconditioner
 *  4. GMRES on non-symmetric matrix
 *  5. Power iteration for eigenvalue
 *  6. Residual norm computation
 */

#include "fem_solver.h"
#include "fem_assembly.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>

static int test_vec_utils(void)
{
    double a[4] = {1.0, 2.0, 3.0, 4.0};
    double b[4] = {0.0, 0.0, 0.0, 0.0};
    double c[4] = {0.0, 0.0, 0.0, 0.0};

    double n2 = fem_vec_norm2(a, 4);
    assert(fabs(n2 - sqrt(30.0)) < 1e-12);

    double dot = fem_vec_dot(a, a, 4);
    assert(fabs(dot - 30.0) < 1e-12);

    fem_vec_copy(a, b, 4);
    assert(fabs(b[0] - 1.0) < 1e-12);

    fem_vec_ax(2.0, a, c, 4);
    assert(fabs(c[0] - 2.0) < 1e-12);

    fem_vec_axpy(1.0, a, c, 4);
    assert(fabs(c[0] - 3.0) < 1e-12);

    printf("  PASS: test_vec_utils\n");
    return 0;
}

static int test_cg_poisson(void)
{
    /* 1D Poisson: -u'' = 1, u(0)=0, u(1)=0
     * Discretized with 3 interior points:
     * A = [2 -1 0; -1 2 -1; 0 -1 2], b = h^2 * [1;1;1], h=0.25 */
    int n = 3;
    FemSparseCSR *A = fem_csr_create(n, 10);
    fem_csr_add(A, 0, 0, 2.0);
    fem_csr_add(A, 0, 1, -1.0);
    fem_csr_add(A, 1, 0, -1.0);
    fem_csr_add(A, 1, 1, 2.0);
    fem_csr_add(A, 1, 2, -1.0);
    fem_csr_add(A, 2, 1, -1.0);
    fem_csr_add(A, 2, 2, 2.0);
    fem_csr_finalize(A);

    double h = 0.25;
    double b[3] = {h*h, h*h, h*h};
    double x[3] = {0.0, 0.0, 0.0};

    int iter = fem_cg_solve(A, b, x, 1e-10, 100, n);
    assert(iter > 0);
    assert(iter <= n); /* CG converges in at most n steps */

    /* Exact solution: u(x) = x*(1-x)/2, so u(h)=0.09375, u(2h)=0.125, u(3h)=0.09375 */
    assert(fabs(x[0] - 0.09375) < 1e-6);
    assert(fabs(x[1] - 0.125)   < 1e-6);
    assert(fabs(x[2] - 0.09375) < 1e-6);

    double res = fem_residual_norm(A, b, x, n);
    assert(res < 1e-8);

    fem_csr_destroy(A);
    printf("  PASS: test_cg_poisson\n");
    return 0;
}

static int test_pcg_jacobi(void)
{
    int n = 3;
    FemSparseCSR *A = fem_csr_create(n, 10);
    fem_csr_add(A, 0, 0, 4.0);
    fem_csr_add(A, 0, 1, 1.0);
    fem_csr_add(A, 1, 0, 1.0);
    fem_csr_add(A, 1, 1, 4.0);
    fem_csr_add(A, 1, 2, 1.0);
    fem_csr_add(A, 2, 1, 1.0);
    fem_csr_add(A, 2, 2, 4.0);
    fem_csr_finalize(A);

    double b[3] = {1.0, 1.0, 1.0};
    double x[3] = {0.0, 0.0, 0.0};

    int iter = fem_pcg_jacobi_solve(A, b, x, 1e-10, 100, n);
    assert(iter > 0);

    /* Check residual */
    double res = fem_residual_norm(A, b, x, n);
    assert(res < 1e-8);

    fem_csr_destroy(A);
    printf("  PASS: test_pcg_jacobi\n");
    return 0;
}

static int test_gmres(void)
{
    /* Non-symmetric matrix: A = [3 1; 0 3] */
    int n = 2;
    FemSparseCSR *A = fem_csr_create(n, 4);
    fem_csr_add(A, 0, 0, 3.0);
    fem_csr_add(A, 0, 1, 1.0);
    fem_csr_add(A, 1, 0, 0.0);
    fem_csr_add(A, 1, 1, 3.0);
    fem_csr_finalize(A);

    /* Exact solution: x = [1; 1], b = A*x = [4; 3] */
    double b[2] = {4.0, 3.0};
    double x[2] = {0.0, 0.0};

    int iter = fem_gmres_solve(A, b, x, 1e-10, 5, 50, n);
    assert(iter > 0);

    assert(fabs(x[0] - 1.0) < 1e-8);
    assert(fabs(x[1] - 1.0) < 1e-8);

    double res = fem_residual_norm(A, b, x, n);
    assert(res < 1e-8);

    fem_csr_destroy(A);
    printf("  PASS: test_gmres\n");
    return 0;
}

static int test_power_iteration(void)
{
    /* Test eigenvalue: A = [2 -1; -1 2], B = I
     * Dominant eigenvalue: lambda_max = 3, eigenvector = [1; -1] */
    int n = 2;
    FemSparseCSR *A = fem_csr_create(n, 4);
    FemSparseCSR *B = fem_csr_create(n, 4);

    fem_csr_add(A, 0, 0, 2.0);
    fem_csr_add(A, 0, 1, -1.0);
    fem_csr_add(A, 1, 0, -1.0);
    fem_csr_add(A, 1, 1, 2.0);
    fem_csr_finalize(A);

    fem_csr_add(B, 0, 0, 1.0);
    fem_csr_add(B, 1, 1, 1.0);
    fem_csr_finalize(B);

    double x[2] = {1.0, 0.0}; /* initial guess */
    double lambda = 0.0;

    int iter = fem_power_iteration(A, B, x, &lambda, 1e-8, 100, n);
    assert(iter > 0);

    /* lambda should be close to 3.0 */
    assert(fabs(lambda - 3.0) < 1e-6);

    /* Eigenvector: normalized [1; -1] */
    assert(fabs(fabs(x[0]) - 0.70710678) < 1e-4);

    fem_csr_destroy(A);
    fem_csr_destroy(B);
    printf("  PASS: test_power_iteration\n");
    return 0;
}

int main(void)
{
    printf("=== test_solver ===\n");

    test_vec_utils();
    test_cg_poisson();
    test_pcg_jacobi();
    test_gmres();
    test_power_iteration();

    printf("All solver tests passed.\n");
    return 0;
}