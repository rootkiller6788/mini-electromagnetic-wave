/**
 * fem_element.c - Element Basis Functions and Matrices
 *
 * Computes shape functions, quadrature, Jacobian mappings, and
 * element-level stiffness/mass matrices for FEM in electromagnetics.
 */

#include "fem_element.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

/* ============ Quadrature ============ */

void fem_quadrature_gauss_legendre_1d(int n, double *xi, double *weight)
{
    if (!xi || !weight || n < 1 || n > 8) return;

    switch (n) {
        case 1:
            xi[0] = 0.0;
            weight[0] = 2.0;
            break;
        case 2:
            xi[0] = -0.5773502691896257;  /* -1/sqrt(3) */
            xi[1] =  0.5773502691896257;  /*  1/sqrt(3) */
            weight[0] = 1.0; weight[1] = 1.0;
            break;
        case 3:
            xi[0] = -0.7745966692414834;  /* -sqrt(3/5) */
            xi[1] =  0.0;
            xi[2] =  0.7745966692414834;  /*  sqrt(3/5) */
            weight[0] = 0.5555555555555556; /* 5/9 */
            weight[1] = 0.8888888888888888; /* 8/9 */
            weight[2] = 0.5555555555555556;
            break;
        case 4:
            xi[0] = -0.8611363115940526;
            xi[1] = -0.3399810435848563;
            xi[2] =  0.3399810435848563;
            xi[3] =  0.8611363115940526;
            weight[0] = 0.3478548451374538;
            weight[1] = 0.6521451548625461;
            weight[2] = 0.6521451548625461;
            weight[3] = 0.3478548451374538;
            break;
        case 5:
            xi[0] = -0.9061798459386640;
            xi[1] = -0.5384693101056831;
            xi[2] =  0.0;
            xi[3] =  0.5384693101056831;
            xi[4] =  0.9061798459386640;
            weight[0] = 0.2369268850561891;
            weight[1] = 0.4786286704993665;
            weight[2] = 0.5688888888888889;
            weight[3] = 0.4786286704993665;
            weight[4] = 0.2369268850561891;
            break;
        default: /* n=1 fallback */
            xi[0] = 0.0;
            weight[0] = 2.0;
            break;
    }
}

/* ============ TRI3 Shape Functions ============ */

void fem_shape_tri3_barycentric(double xi, double eta, double L[3])
{
    if (!L) return;
    L[0] = 1.0 - xi - eta;
    L[1] = xi;
    L[2] = eta;
}

void fem_shape_tri3_eval(const double L[3], double N[3])
{
    if (!L || !N) return;
    /* P1 Lagrange: N_i = L_i */
    N[0] = L[0];
    N[1] = L[1];
    N[2] = L[2];
}

void fem_shape_tri3_grad(double Nx[3], double Ny[3])
{
    if (!Nx || !Ny) return;
    /* dN/dxi in reference coords (constant for TRI3) */
    Nx[0] = -1.0; Nx[1] =  1.0; Nx[2] =  0.0;
    Ny[0] = -1.0; Ny[1] =  0.0; Ny[2] =  1.0;
}

/* ============ TRI6 Shape Functions ============ */

void fem_shape_tri6_eval(const double L[3], double N[6])
{
    if (!L || !N) return;
    double L0 = L[0], L1 = L[1], L2 = L[2];
    /* Corner nodes */
    N[0] = (2.0 * L0 - 1.0) * L0;
    N[1] = (2.0 * L1 - 1.0) * L1;
    N[2] = (2.0 * L2 - 1.0) * L2;
    /* Mid-edge nodes */
    N[3] = 4.0 * L0 * L1;  /* edge (0,1) */
    N[4] = 4.0 * L1 * L2;  /* edge (1,2) */
    N[5] = 4.0 * L2 * L0;  /* edge (2,0) */
}

void fem_shape_tri6_grad(const double L[3], double Nx[6], double Ny[6])
{
    if (!L || !Nx || !Ny) return;
    double L0 = L[0], L1 = L[1], L2 = L[2];

    /* dN/dxi derivatives:
     * dL0/dxi = -1, dL1/dxi = 1, dL2/dxi = 0
     * dL0/deta = -1, dL1/deta = 0, dL2/deta = 1
     */

    /* N0 = (2*L0-1)*L0 => dN0/dxi = (4*L0-1)*(-1), dN0/deta = (4*L0-1)*(-1) */
    Nx[0] = -(4.0 * L0 - 1.0);  Ny[0] = -(4.0 * L0 - 1.0);
    /* N1 = (2*L1-1)*L1 => dN1/dxi = (4*L1-1), dN1/deta = (4*L1-1)*0 = 0 */
    Nx[1] =  (4.0 * L1 - 1.0);  Ny[1] = 0.0;
    /* N2 = (2*L2-1)*L2 => dN2/dxi = 0, dN2/deta = (4*L2-1) */
    Nx[2] =  0.0;                Ny[2] = (4.0 * L2 - 1.0);

    /* N3 = 4*L0*L1 => dN3/dxi = 4*(L1 - L0), dN3/deta = 4*(-L0) = -4*L0 */
    Nx[3] =  4.0 * (L1 - L0);    Ny[3] = -4.0 * L0;
    /* N4 = 4*L1*L2 => dN4/dxi = 4*L2, dN4/deta = 4*L1 */
    Nx[4] =  4.0 * L2;           Ny[4] =  4.0 * L1;
    /* N5 = 4*L2*L0 => dN5/dxi = -4*L2, dN5/deta = 4*(L0 - L2) */
    Nx[5] = -4.0 * L2;           Ny[5] =  4.0 * (L0 - L2);
}

/* ============ QUAD4 Shape Functions ============ */

void fem_shape_quad4_eval(double xi, double eta, double N[4])
{
    if (!N) return;
    N[0] = 0.25 * (1.0 - xi) * (1.0 - eta);
    N[1] = 0.25 * (1.0 + xi) * (1.0 - eta);
    N[2] = 0.25 * (1.0 + xi) * (1.0 + eta);
    N[3] = 0.25 * (1.0 - xi) * (1.0 + eta);
}

void fem_shape_quad4_grad(double xi, double eta, double Nx[4], double Ny[4])
{
    if (!Nx || !Ny) return;
    /* dN/dxi */
    Nx[0] = -0.25 * (1.0 - eta);
    Nx[1] =  0.25 * (1.0 - eta);
    Nx[2] =  0.25 * (1.0 + eta);
    Nx[3] = -0.25 * (1.0 + eta);
    /* dN/deta */
    Ny[0] = -0.25 * (1.0 - xi);
    Ny[1] = -0.25 * (1.0 + xi);
    Ny[2] =  0.25 * (1.0 + xi);
    Ny[3] =  0.25 * (1.0 - xi);
}

/* ============ TET4 Shape Functions ============ */

void fem_shape_tet4_eval(const double L[4], double N[4])
{
    if (!L || !N) return;
    N[0] = L[0]; N[1] = L[1];
    N[2] = L[2]; N[3] = L[3];
}

void fem_shape_tet4_grad(double Nx[4], double Ny[4], double Nz[4])
{
    if (!Nx || !Ny || !Nz) return;
    /* Reference tet: nodes at (0,0,0), (1,0,0), (0,1,0), (0,0,1)
     * dN0/dxi=-1, dN0/deta=-1, dN0/dzeta=-1
     * dN1/dxi= 1, dN1/deta= 0, dN1/dzeta= 0
     * dN2/dxi= 0, dN2/deta= 1, dN2/dzeta= 0
     * dN3/dxi= 0, dN3/deta= 0, dN3/dzeta= 1
     */
    Nx[0] = -1.0; Nx[1] =  1.0; Nx[2] =  0.0; Nx[3] =  0.0;
    Ny[0] = -1.0; Ny[1] =  0.0; Ny[2] =  1.0; Ny[3] =  0.0;
    Nz[0] = -1.0; Nz[1] =  0.0; Nz[2] =  0.0; Nz[3] =  1.0;
}

/* ============ HEX8 Shape Functions ============ */

void fem_shape_hex8_eval(double xi, double eta, double zeta, double N[8])
{
    if (!N) return;
    N[0] = 0.125 * (1.0 - xi) * (1.0 - eta) * (1.0 - zeta);
    N[1] = 0.125 * (1.0 + xi) * (1.0 - eta) * (1.0 - zeta);
    N[2] = 0.125 * (1.0 + xi) * (1.0 + eta) * (1.0 - zeta);
    N[3] = 0.125 * (1.0 - xi) * (1.0 + eta) * (1.0 - zeta);
    N[4] = 0.125 * (1.0 - xi) * (1.0 - eta) * (1.0 + zeta);
    N[5] = 0.125 * (1.0 + xi) * (1.0 - eta) * (1.0 + zeta);
    N[6] = 0.125 * (1.0 + xi) * (1.0 + eta) * (1.0 + zeta);
    N[7] = 0.125 * (1.0 - xi) * (1.0 + eta) * (1.0 + zeta);
}

void fem_shape_hex8_grad(double xi, double eta, double zeta,
                          double Nx[8], double Ny[8], double Nz[8])
{
    if (!Nx || !Ny || !Nz) return;

    Nx[0] = -0.125 * (1.0 - eta) * (1.0 - zeta);
    Nx[1] =  0.125 * (1.0 - eta) * (1.0 - zeta);
    Nx[2] =  0.125 * (1.0 + eta) * (1.0 - zeta);
    Nx[3] = -0.125 * (1.0 + eta) * (1.0 - zeta);
    Nx[4] = -0.125 * (1.0 - eta) * (1.0 + zeta);
    Nx[5] =  0.125 * (1.0 - eta) * (1.0 + zeta);
    Nx[6] =  0.125 * (1.0 + eta) * (1.0 + zeta);
    Nx[7] = -0.125 * (1.0 + eta) * (1.0 + zeta);

    Ny[0] = -0.125 * (1.0 - xi) * (1.0 - zeta);
    Ny[1] = -0.125 * (1.0 + xi) * (1.0 - zeta);
    Ny[2] =  0.125 * (1.0 + xi) * (1.0 - zeta);
    Ny[3] =  0.125 * (1.0 - xi) * (1.0 - zeta);
    Ny[4] = -0.125 * (1.0 - xi) * (1.0 + zeta);
    Ny[5] = -0.125 * (1.0 + xi) * (1.0 + zeta);
    Ny[6] =  0.125 * (1.0 + xi) * (1.0 + zeta);
    Ny[7] =  0.125 * (1.0 - xi) * (1.0 + zeta);

    Nz[0] = -0.125 * (1.0 - xi) * (1.0 - eta);
    Nz[1] = -0.125 * (1.0 + xi) * (1.0 - eta);
    Nz[2] = -0.125 * (1.0 + xi) * (1.0 + eta);
    Nz[3] = -0.125 * (1.0 - xi) * (1.0 + eta);
    Nz[4] =  0.125 * (1.0 - xi) * (1.0 - eta);
    Nz[5] =  0.125 * (1.0 + xi) * (1.0 - eta);
    Nz[6] =  0.125 * (1.0 + xi) * (1.0 + eta);
    Nz[7] =  0.125 * (1.0 - xi) * (1.0 + eta);
}

/* ============ Whitney 1-Form Edge Elements ============ */

void fem_shape_whitney_2d(const double L[3], double Wx[3], double Wy[3])
{
    if (!L || !Wx || !Wy) return;
    /* Whitney 1-form basis on a triangle.
     * Edge k connects nodes i(k) and j(k):
     *   W_k = L_i * grad L_j - L_j * grad L_i
     * Edges: 0=(0,1), 1=(1,2), 2=(2,0)
     * grad L0 = (-1,-1), grad L1 = (1,0), grad L2 = (0,1)
     */

    /* Edge 0 (nodes 0->1): W0 = L0 * grad(L1) - L1 * grad(L0)
     *                      = L0*(1,0) - L1*(-1,-1) = (L0+L1, L1) */
    Wx[0] = L[0] + L[1];
    Wy[0] = L[1];

    /* Edge 1 (nodes 1->2): W1 = L1 * grad(L2) - L2 * grad(L1)
     *                      = L1*(0,1) - L2*(1,0) = (-L2, L1) */
    Wx[1] = -L[2];
    Wy[1] = L[1];

    /* Edge 2 (nodes 2->0): W2 = L2 * grad(L0) - L0 * grad(L2)
     *                      = L2*(-1,-1) - L0*(0,1) = (-L2, -L2-L0) */
    Wx[2] = -L[2];
    Wy[2] = -(L[2] + L[0]);
}

void fem_shape_whitney_curl_2d(double area, double curl_z[3])
{
    /* curl_z(W_k) = +/- 2/area (orientation-dependent).
     * For standard orientation:
     * curl_z(W0) = +2/area, curl_z(W1) = +2/area, curl_z(W2) = +2/area
     *
     * Validated: Whitney elements have constant curl within each element,
     * eliminating spurious DC modes in eigenvalue analysis.
     *
     * Reference: Jin, FEM in EM, Eq. 4.120
     */
    if (!curl_z || area <= 0.0) return;
    double c = 2.0 / area;
    curl_z[0] =  c;
    curl_z[1] =  c;
    curl_z[2] =  c;
}

/* ============ Jacobian Mappings ============ */

void fem_jacobian_tri3(const double *nodes_x, const double *nodes_y,
                        double J[4], double *detJ)
{
    if (!nodes_x || !nodes_y || !J || !detJ) return;

    /* Reference triangle: nodes at (0,0), (1,0), (0,1)
     * Physical coordinates via: x = Σ N_i * x_i
     *
     * For TRI3, dx/dxi = nodes_x[1] - nodes_x[0]
     *          dy/dxi = nodes_y[1] - nodes_y[0]
     *          dx/deta = nodes_x[2] - nodes_x[0]
     *          dy/deta = nodes_y[2] - nodes_y[0]
     */
    double dx_dxi   = nodes_x[1] - nodes_x[0];
    double dy_dxi   = nodes_y[1] - nodes_y[0];
    double dx_deta  = nodes_x[2] - nodes_x[0];
    double dy_deta  = nodes_y[2] - nodes_y[0];

    J[0] = dx_dxi;    J[1] = dy_dxi;    /* J = [dx/dxi  dy/dxi ] */
    J[2] = dx_deta;   J[3] = dy_deta;   /*     [dx/deta dy/deta] */

    *detJ = dx_dxi * dy_deta - dy_dxi * dx_deta;
    /* detJ = 2 * area_of_triangle */
}

void fem_jacobian_quad4(const double *nodes_x, const double *nodes_y,
                         double xi, double eta, double J[4], double *detJ)
{
    if (!nodes_x || !nodes_y || !J || !detJ) return;

    /* Calculate dN/dxi and dN/deta at (xi,eta) */
    double dN_dxi[4], dN_deta[4];
    fem_shape_quad4_grad(xi, eta, dN_dxi, dN_deta);

    /* J_11 = dx/dxi = Σ x_i * dN_i/dxi */
    double dx_dxi  = 0.0, dy_dxi  = 0.0;
    double dx_deta = 0.0, dy_deta = 0.0;
    for (int i = 0; i < 4; i++) {
        dx_dxi  += nodes_x[i] * dN_dxi[i];
        dy_dxi  += nodes_y[i] * dN_dxi[i];
        dx_deta += nodes_x[i] * dN_deta[i];
        dy_deta += nodes_y[i] * dN_deta[i];
    }

    J[0] = dx_dxi;   J[1] = dy_dxi;
    J[2] = dx_deta;  J[3] = dy_deta;

    *detJ = dx_dxi * dy_deta - dy_dxi * dx_deta;
}

void fem_grad_transform_2d(const double J[4],
                            const double *ref_grad_x, const double *ref_grad_y,
                            double *phys_grad_x, double *phys_grad_y,
                            int n_dof)
{
    if (!J || !ref_grad_x || !ref_grad_y || !phys_grad_x || !phys_grad_y) return;

    /* phys_grad = J^{-T} * ref_grad
     * J^{-T} = (1/detJ) * [ dy_deta  -dy_dxi  ]
     *                      [ -dx_deta  dx_dxi  ]
     */
    double detJ = J[0] * J[3] - J[1] * J[2];
    if (fabs(detJ) < 1e-30) {
        /* Degenerate element: set all to zero */
        for (int i = 0; i < n_dof; i++) {
            phys_grad_x[i] = 0.0;
            phys_grad_y[i] = 0.0;
        }
        return;
    }

    double inv_det = 1.0 / detJ;
    /* J^{-T} components:
     * a11 =  (1/detJ)*J[3],  a12 = -(1/detJ)*J[2]
     * a21 = -(1/detJ)*J[1],  a22 =  (1/detJ)*J[0]
     */
    double a11 =  inv_det * J[3];
    double a12 = -inv_det * J[2];
    double a21 = -inv_det * J[1];
    double a22 =  inv_det * J[0];

    for (int i = 0; i < n_dof; i++) {
        phys_grad_x[i] = a11 * ref_grad_x[i] + a12 * ref_grad_y[i];
        phys_grad_y[i] = a21 * ref_grad_x[i] + a22 * ref_grad_y[i];
    }
}

/* ============ Element Matrices ============ */

void fem_elem_stiffness_helmholtz_2d(const double *nodes_x,
                                      const double *nodes_y,
                                      double k0, double epsilon_r,
                                      FemElementType elem_type,
                                      double *Ke, int n_dof)
{
    if (!nodes_x || !nodes_y || !Ke || n_dof < 1) return;

    /* Zero out Ke */
    for (int i = 0; i < n_dof * n_dof; i++) Ke[i] = 0.0;

    double k0sq = k0 * k0;

    if (elem_type == FEM_ELEM_TRI3 && n_dof >= 3) {
        double J[4], detJ;
        fem_jacobian_tri3(nodes_x, nodes_y, J, &detJ);
        if (detJ <= 0.0) return;

        /* Reference gradients (constant per TRI3) */
        double refNx[3], refNy[3];
        fem_shape_tri3_grad(refNx, refNy);

        /* Transform to physical gradients */
        double physNx[3], physNy[3];
        fem_grad_transform_2d(J, refNx, refNy, physNx, physNy, 3);

        /* 1-point quadrature at centroid (exact for constant gradient) */
        double Lc[3] = {1.0/3.0, 1.0/3.0, 1.0/3.0};
        double Nc[3];
        fem_shape_tri3_eval(Lc, Nc);

        double w = 0.5 * detJ; /* area of triangle = detJ/2 */

        for (int i = 0; i < 3; i++) {
            for (int j = 0; j < 3; j++) {
                /* stiffness: ∫ ∇N_i · ∇N_j dΩ */
                double stiff = (physNx[i] * physNx[j] + physNy[i] * physNy[j]) * w;
                /* mass: ∫ ε_r * k0² * N_i * N_j dΩ */
                double mass  = k0sq * epsilon_r * Nc[i] * Nc[j] * w;
                Ke[i * n_dof + j] = stiff - mass;
            }
        }
    } else if (elem_type == FEM_ELEM_QUAD4 && n_dof >= 4) {
        /* 2x2 Gauss quadrature */
        double xi_gauss[2], w_gauss[2];
        xi_gauss[0] = -0.5773502691896257; xi_gauss[1] = 0.5773502691896257;
        w_gauss[0] = 1.0; w_gauss[1] = 1.0;

        for (int gp_i = 0; gp_i < 2; gp_i++) {
            for (int gp_j = 0; gp_j < 2; gp_j++) {
                double xi = xi_gauss[gp_i];
                double eta = xi_gauss[gp_j];
                double w = w_gauss[gp_i] * w_gauss[gp_j];

                double J[4], detJ;
                fem_jacobian_quad4(nodes_x, nodes_y, xi, eta, J, &detJ);
                if (detJ <= 0.0) continue;

                double refNx[4], refNy[4];
                fem_shape_quad4_grad(xi, eta, refNx, refNy);

                double physNx[4], physNy[4];
                fem_grad_transform_2d(J, refNx, refNy, physNx, physNy, 4);

                double N[4];
                fem_shape_quad4_eval(xi, eta, N);

                double w_detJ = w * detJ;

                for (int i = 0; i < 4; i++) {
                    for (int j = 0; j < 4; j++) {
                        double stiff = (physNx[i] * physNx[j] + physNy[i] * physNy[j]) * w_detJ;
                        double mass  = k0sq * epsilon_r * N[i] * N[j] * w_detJ;
                        Ke[i * n_dof + j] += stiff - mass;
                    }
                }
            }
        }
    }
}

void fem_elem_mass_matrix_2d(const double *nodes_x, const double *nodes_y,
                              FemElementType elem_type,
                              double *Me, int n_dof)
{
    if (!nodes_x || !nodes_y || !Me || n_dof < 1) return;

    for (int i = 0; i < n_dof * n_dof; i++) Me[i] = 0.0;

    if (elem_type == FEM_ELEM_TRI3 && n_dof >= 3) {
        double J[4], detJ;
        fem_jacobian_tri3(nodes_x, nodes_y, J, &detJ);
        if (detJ <= 0.0) return;

        /* Consistent mass matrix for TRI3:
         * M_ij = (detJ/24) * (1 + delta_ij)
         * = (area/12) * (1 + delta_ij)
         */
        double area = 0.5 * detJ;
        double c = area / 12.0;
        for (int i = 0; i < 3; i++) {
            for (int j = 0; j < 3; j++) {
                Me[i * n_dof + j] = (i == j) ? 2.0 * c : c;
            }
        }
    } else if (elem_type == FEM_ELEM_QUAD4 && n_dof >= 4) {
        /* 2x2 Gauss quadrature for mass matrix */
        double xi_g[2] = {-0.5773502691896257, 0.5773502691896257};
        double w_g[2] = {1.0, 1.0};
        for (int gp_i = 0; gp_i < 2; gp_i++) {
            for (int gp_j = 0; gp_j < 2; gp_j++) {
                double xi = xi_g[gp_i], eta = xi_g[gp_j];
                double w = w_g[gp_i] * w_g[gp_j];
                double J[4], detJ;
                fem_jacobian_quad4(nodes_x, nodes_y, xi, eta, J, &detJ);
                if (detJ <= 0.0) continue;
                double N[4];
                fem_shape_quad4_eval(xi, eta, N);
                double w_detJ = w * detJ;
                for (int i = 0; i < 4; i++)
                    for (int j = 0; j < 4; j++)
                        Me[i * n_dof + j] += N[i] * N[j] * w_detJ;
            }
        }
    }
}