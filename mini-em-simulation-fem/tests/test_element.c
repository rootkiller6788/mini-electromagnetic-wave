/*
 * test_element.c -- Unit tests for finite element basis functions
 *
 * Tests:
 *  1. Gauss-Legendre quadrature correctness
 *  2. TRI3 shape functions and partition of unity
 *  3. TRI6 quadratic shape functions
 *  4. QUAD4 shape functions
 *  5. Whitney edge element basis properties
 *  6. Jacobian mapping for TRI3
 *  7. Element stiffness matrix for Helmholtz
 *  8. Element mass matrix
 */

#include "fem_element.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>

static int test_quadrature(void)
{
    double xi[8], w[8];

    /* Test n=1: midpoint rule */
    fem_quadrature_gauss_legendre_1d(1, xi, w);
    assert(fabs(xi[0] - 0.0) < 1e-12);
    assert(fabs(w[0] - 2.0) < 1e-12);

    /* Test n=2: integrates f(x)=1, x, x^2, x^3 exactly */
    fem_quadrature_gauss_legendre_1d(2, xi, w);
    double sum1 = 0.0, sum_x = 0.0, sum_x2 = 0.0, sum_x3 = 0.0;
    for (int i = 0; i < 2; i++) {
        sum1  += w[i];
        sum_x  += w[i] * xi[i];
        sum_x2 += w[i] * xi[i] * xi[i];
        sum_x3 += w[i] * xi[i] * xi[i] * xi[i];
    }
    assert(fabs(sum1 - 2.0) < 1e-12);
    assert(fabs(sum_x - 0.0) < 1e-12);
    assert(fabs(sum_x2 - 2.0/3.0) < 1e-12);
    assert(fabs(sum_x3 - 0.0) < 1e-12);

    /* Test n=3: integrates up to degree 5 */
    fem_quadrature_gauss_legendre_1d(3, xi, w);
    sum1 = 0.0;
    double sum_x4 = 0.0, sum_x5 = 0.0;
    for (int i = 0; i < 3; i++) {
        sum1  += w[i];
        sum_x4 += w[i] * xi[i] * xi[i] * xi[i] * xi[i];
        sum_x5 += w[i] * xi[i] * xi[i] * xi[i] * xi[i] * xi[i];
    }
    assert(fabs(sum1 - 2.0) < 1e-12);
    assert(fabs(sum_x4 - 2.0/5.0) < 1e-12);
    assert(fabs(sum_x5 - 0.0) < 1e-12);

    printf("  PASS: test_quadrature\n");
    return 0;
}

static int test_tri3_partition_of_unity(void)
{
    /* Partition of unity: sum N_i = 1 at any point */
    double test_points[4][2] = {
        {0.0, 0.0}, {1.0, 0.0}, {0.0, 1.0}, {1.0/3.0, 1.0/3.0}
    };

    for (int tp = 0; tp < 4; tp++) {
        double L[3];
        fem_shape_tri3_barycentric(test_points[tp][0], test_points[tp][1], L);
        double N[3];
        fem_shape_tri3_eval(L, N);
        double sum = N[0] + N[1] + N[2];
        assert(fabs(sum - 1.0) < 1e-12);
    }

    printf("  PASS: test_tri3_partition_of_unity\n");
    return 0;
}

static int test_tri3_kronecker_delta(void)
{
    double L[3], N[3];

    fem_shape_tri3_barycentric(0.0, 0.0, L);
    fem_shape_tri3_eval(L, N);
    assert(fabs(N[0] - 1.0) < 1e-12);
    assert(fabs(N[1] - 0.0) < 1e-12);
    assert(fabs(N[2] - 0.0) < 1e-12);

    fem_shape_tri3_barycentric(1.0, 0.0, L);
    fem_shape_tri3_eval(L, N);
    assert(fabs(N[0] - 0.0) < 1e-12);
    assert(fabs(N[1] - 1.0) < 1e-12);
    assert(fabs(N[2] - 0.0) < 1e-12);

    fem_shape_tri3_barycentric(0.0, 1.0, L);
    fem_shape_tri3_eval(L, N);
    assert(fabs(N[0] - 0.0) < 1e-12);
    assert(fabs(N[1] - 0.0) < 1e-12);
    assert(fabs(N[2] - 1.0) < 1e-12);

    printf("  PASS: test_tri3_kronecker_delta\n");
    return 0;
}

static int test_tri6_basis(void)
{
    double L[3];
    fem_shape_tri3_barycentric(1.0/3.0, 1.0/3.0, L);
    double N[6];
    fem_shape_tri6_eval(L, N);

    double sum = 0.0;
    for (int i = 0; i < 6; i++) sum += N[i];
    assert(fabs(sum - 1.0) < 1e-10);

    /* Vertex nodes should be negative at centroid for quadratic serendipity */
    assert(N[0] < 0.0);
    assert(N[1] < 0.0);
    assert(N[2] < 0.0);
    /* Mid-edge nodes should be positive */
    assert(N[3] > 0.0);
    assert(N[4] > 0.0);
    assert(N[5] > 0.0);

    printf("  PASS: test_tri6_basis\n");
    return 0;
}

static int test_quad4_basis(void)
{
    double N[4];
    fem_shape_quad4_eval(0.0, 0.0, N);

    double sum = 0.0;
    for (int i = 0; i < 4; i++) {
        sum += N[i];
        assert(fabs(N[i] - 0.25) < 1e-12);
    }
    assert(fabs(sum - 1.0) < 1e-12);

    fem_shape_quad4_eval(-1.0, -1.0, N);
    assert(fabs(N[0] - 1.0) < 1e-12);
    assert(fabs(N[1] - 0.0) < 1e-12);

    printf("  PASS: test_quad4_basis\n");
    return 0;
}

static int test_whitney_2d(void)
{
    double L[3];
    fem_shape_tri3_barycentric(1.0/3.0, 1.0/3.0, L);
    double Wx[3], Wy[3];
    fem_shape_whitney_2d(L, Wx, Wy);

    double norm_sq = Wx[0]*Wx[0] + Wy[0]*Wy[0]
                   + Wx[1]*Wx[1] + Wy[1]*Wy[1]
                   + Wx[2]*Wx[2] + Wy[2]*Wy[2];
    assert(norm_sq > 1e-10);

    double curl_z[3];
    fem_shape_whitney_curl_2d(0.5, curl_z);
    assert(fabs(curl_z[0] - 4.0) < 1e-12);
    assert(fabs(curl_z[1] - 4.0) < 1e-12);
    assert(fabs(curl_z[2] - 4.0) < 1e-12);

    printf("  PASS: test_whitney_2d\n");
    return 0;
}

static int test_jacobian_tri3(void)
{
    double nx[3] = {0.0, 2.0, 0.0};
    double ny[3] = {0.0, 0.0, 3.0};
    double J[4], detJ;
    fem_jacobian_tri3(nx, ny, J, &detJ);

    assert(fabs(J[0] - 2.0) < 1e-12);
    assert(fabs(J[1] - 0.0) < 1e-12);
    assert(fabs(J[2] - 0.0) < 1e-12);
    assert(fabs(J[3] - 3.0) < 1e-12);
    assert(fabs(detJ - 6.0) < 1e-12);

    printf("  PASS: test_jacobian_tri3\n");
    return 0;
}

static int test_elem_stiffness_helmholtz(void)
{
    double nx[3] = {0.0, 1.0, 0.0};
    double ny[3] = {0.0, 0.0, 1.0};
    double Ke[9];
    fem_elem_stiffness_helmholtz_2d(nx, ny, 0.0, 1.0, FEM_ELEM_TRI3, Ke, 3);

    assert(fabs(Ke[0*3+1] - Ke[1*3+0]) < 1e-12);
    assert(fabs(Ke[0*3+2] - Ke[2*3+0]) < 1e-12);
    assert(fabs(Ke[1*3+2] - Ke[2*3+1]) < 1e-12);

    assert(Ke[0*3+0] > 0.0);
    assert(Ke[1*3+1] > 0.0);
    assert(Ke[2*3+2] > 0.0);

    for (int i = 0; i < 3; i++) {
        double row_sum = Ke[i*3+0] + Ke[i*3+1] + Ke[i*3+2];
        assert(fabs(row_sum) < 1e-12);
    }

    printf("  PASS: test_elem_stiffness_helmholtz\n");
    return 0;
}

static int test_elem_mass_matrix(void)
{
    double nx[3] = {0.0, 1.0, 0.0};
    double ny[3] = {0.0, 0.0, 1.0};
    double Me[9];
    fem_elem_mass_matrix_2d(nx, ny, FEM_ELEM_TRI3, Me, 3);

    double area = 0.5;
    double expected_diag = 2.0 * area / 12.0;
    double expected_off  = area / 12.0;

    assert(fabs(Me[0*3+0] - expected_diag) < 1e-12);
    assert(fabs(Me[0*3+1] - expected_off) < 1e-12);
    assert(fabs(Me[1*3+1] - expected_diag) < 1e-12);

    assert(fabs(Me[0*3+1] - Me[1*3+0]) < 1e-12);

    for (int i = 0; i < 3; i++)
        for (int j = 0; j < 3; j++)
            assert(Me[i*3+j] > 0.0);

    printf("  PASS: test_elem_mass_matrix\n");
    return 0;
}

int main(void)
{
    printf("=== test_element ===\n");

    test_quadrature();
    test_tri3_partition_of_unity();
    test_tri3_kronecker_delta();
    test_tri6_basis();
    test_quad4_basis();
    test_whitney_2d();
    test_jacobian_tri3();
    test_elem_stiffness_helmholtz();
    test_elem_mass_matrix();

    printf("All element tests passed.\n");
    return 0;
}