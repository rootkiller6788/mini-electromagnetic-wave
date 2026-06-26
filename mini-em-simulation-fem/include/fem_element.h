/**
 * fem_element.h - Finite Element Basis Functions and Integration
 *
 * Implements shape functions, quadrature rules, and element-level
 * matrix computations for scalar and vector finite elements.
 *
 * Level: L2 (Core Concepts) + L3 (Mathematical Structures)
 *   - Shape function evaluation (Lagrange P1/P2)
 *   - Whitney/Nedelec edge elements for H(curl)
 *   - Gauss-Legendre quadrature
 *   - Mapping from reference to physical coordinates
 *
 * Reference: Jin, "FEM in EM", Ch.4 "Shape Functions"
 *            Silvester & Ferrari, "Finite Elements for Electrical Engineers", Ch.3
 *            Nedelec, "Mixed finite elements in R^3", Numer. Math. 1980
 *
 * Course alignment:
 *   - MIT 6.630: basis functions and element matrices
 *   - Stanford EE256: numerical methods for EM (curved elements)
 *   - ETH 227-0455: h/p-FEM for Maxwell equations
 */

#ifndef FEM_ELEMENT_H
#define FEM_ELEMENT_H

#include "fem_mesh.h"

/* ---------- Quadrature Constants ---------- */
#define FEM_MAX_QUAD_POINTS 64    /**< max quadrature points per element */
#define FEM_MAX_SHAPE_POINTS 27   /**< max shape function evaluation points */

/* ---------- Shape Function Tables ---------- */

/** 1D Gauss-Legendre quadrature points and weights on [-1,1].
 *  Order N: 2N-1 polynomial exactness.
 *  @param n      number of quadrature points (1 <= n <= 8)
 *  @param xi     output array of abscissae (length n)
 *  @param weight output array of weights (length n)
 *
 *  Reference: Abramowitz & Stegun, Handbook of Math Functions, Sec 25.4
 */
void fem_quadrature_gauss_legendre_1d(int n, double *xi, double *weight);

/** Compute barycentric coordinates for a triangle given point (xi, eta).
 *  @param xi,eta   reference triangle coordinates (xi>=0, eta>=0, xi+eta<=1)
 *  @param L        output barycentric coordinates L[0..2]
 *
 *  Mapping: L0 = 1 - xi - eta, L1 = xi, L2 = eta
 */
void fem_shape_tri3_barycentric(double xi, double eta, double L[3]);

/** Evaluate 3-node linear triangle shape functions at (L0, L1, L2).
 *  @param L  barycentric coordinates (L[0..2])
 *  @param N  output shape function values N[0..2]
 *
 *  N_i = L_i for P1 Lagrange triangle.
 *  Reference: Zienkiewicz, FEM, 7e, Table 4.3
 */
void fem_shape_tri3_eval(const double L[3], double N[3]);

/** Evaluate gradients of TRI3 shape functions in reference coordinates.
 *  @param Nx[3]  output dN/dxi
 *  @param Ny[3]  output dN/deta
 *
 *  dN0/dxi = -1, dN0/deta = -1
 *  dN1/dxi =  1, dN1/deta =  0
 *  dN2/dxi =  0, dN2/deta =  1
 */
void fem_shape_tri3_grad(double Nx[3], double Ny[3]);

/** Evaluate 6-node quadratic triangle (TRI6) shape functions.
 *  Nodes: 3 vertices + 3 mid-edge nodes.
 *  @param L   barycentric coordinates
 *  @param N   output N[0..5]
 *
 *  N0 = (2*L0-1)*L0,  N1 = (2*L1-1)*L1,  N2 = (2*L2-1)*L2
 *  N3 = 4*L0*L1,      N4 = 4*L1*L2,      N5 = 4*L2*L0
 */
void fem_shape_tri6_eval(const double L[3], double N[6]);

/** Evaluate gradients of TRI6 shape functions in reference coords.
 *  @param L    barycentric coordinates
 *  @param Nx   output dN/dxi[0..5]
 *  @param Ny   output dN/deta[0..5]
 */
void fem_shape_tri6_grad(const double L[3], double Nx[6], double Ny[6]);

/** Evaluate 4-node bilinear quadrilateral (QUAD4) shape functions.
 *  @param xi,eta  reference coordinates in [-1,1]^2
 *  @param N       output N[0..3]
 *
 *  N_i = 0.25 * (1 +/- xi)(1 +/- eta)
 */
void fem_shape_quad4_eval(double xi, double eta, double N[4]);

/** Evaluate QUAD4 shape function gradients.
 *  dN_i/dxi, dN_i/deta
 *  @param xi,eta  reference coordinates
 *  @param Nx,Ny   output gradients
 */
void fem_shape_quad4_grad(double xi, double eta, double Nx[4], double Ny[4]);

/** Evaluate 4-node linear tetrahedron (TET4) shape functions using volume coordinates.
 *  @param L    volume coords L0..L3 (L0+L1+L2+L3=1)
 *  @param N    output N[0..3]
 */
void fem_shape_tet4_eval(const double L[4], double N[4]);

/** Evaluate TET4 shape function gradients.
 *  @param Nx,Ny,Nz  output gradients in reference coordinates
 */
void fem_shape_tet4_grad(double Nx[4], double Ny[4], double Nz[4]);

/** Evaluate 8-node trilinear hexahedron (HEX8) shape functions.
 *  @param xi,eta,zeta  reference coordinates in [-1,1]^3
 *  @param N            output N[0..7]
 */
void fem_shape_hex8_eval(double xi, double eta, double zeta, double N[8]);

/** Evaluate HEX8 shape function gradients.
 *  @param xi,eta,zeta  reference coordinates
 *  @param Nx,Ny,Nz     output gradients
 */
void fem_shape_hex8_grad(double xi, double eta, double zeta,
                          double Nx[8], double Ny[8], double Nz[8]);

/** Evaluate Whitney 1-form edge element basis on a segment [0,1].
 *  For a reference segment, the edge basis functions are:
 *    w_ij = lambda_i * grad(lambda_j) - lambda_j * grad(lambda_i)
 *
 *  In 2D on a triangle with barycentric L[0..2], the 3 edge basis vectors are:
 *    W_k = L_{i(k)} * grad(L_{j(k)}) - L_{j(k)} * grad(L_{i(k)})
 *  where edge k connects nodes i(k) and j(k).
 *
 *  @param L    barycentric coordinates
 *  @param Wx   output x-component of each edge basis[3]
 *  @param Wy   output y-component of each edge basis[3]
 *
 *  Reference: Jin, FEM in EM, Sec 4.4 "Whitney Elements"
 *             Webb, "Edge elements and what they can do for you", IEEE Trans. Mag. 1993
 */
void fem_shape_whitney_2d(const double L[3], double Wx[3], double Wy[3]);

/** Compute curl of Whitney edge basis functions in 2D.
 *  For 2D TM case, curl_z W_k = constant per element.
 *  @param area    triangle area ( > 0 )
 *  @param curl_z  output curl_z[3]
 *
 *  curl_z(W_k) = +/- 2 / area for edge k.
 *  Reference: Jin, FEM in EM, Eq. 4.120
 */
void fem_shape_whitney_curl_2d(double area, double curl_z[3]);

/** Compute the Jacobian matrix for a 2D triangular element:
 *   J = [dx/dxi  dy/dxi; dx/deta  dy/deta]
 *  where (x,y) are physical node coordinates and (xi,eta) are reference.
 *
 *  For TRI3: nodes in reference order: (0,0), (1,0), (0,1).
 *
 *  @param nodes_x   physical x-coordinates[3]
 *  @param nodes_y   physical y-coordinates[3]
 *  @param J         2x2 Jacobian matrix (row-major: J[0]=Jxx, J[1]=Jxy, ...)
 *  @param detJ      pointer to determinant |J|
 *
 *  detJ = 2 * area — used for dx dy = |J| dxi deta.
 */
void fem_jacobian_tri3(const double *nodes_x, const double *nodes_y,
                        double J[4], double *detJ);

/** Compute the Jacobian for a 4-node quadrilateral element.
 *  @param nodes_x,nodes_y  physical coordinates[4]
 *  @param xi,eta           evaluation point in reference [-1,1]^2
 *  @param J                2x2 Jacobian matrix
 *  @param detJ             determinant
 */
void fem_jacobian_quad4(const double *nodes_x, const double *nodes_y,
                         double xi, double eta, double J[4], double *detJ);

/** Transform reference gradients to physical gradients.
 *  physical_grad = J^{-T} * reference_grad.
 *
 *  @param J      2x2 Jacobian matrix
 *  @param ref_grad_x,ref_grad_y  reference gradients (arrays of length n_dof)
 *  @param phys_grad_x,phys_grad_y output physical gradients
 *  @param n_dof  number of degrees of freedom
 */
void fem_grad_transform_2d(const double J[4],
                            const double *ref_grad_x, const double *ref_grad_y,
                            double *phys_grad_x, double *phys_grad_y,
                            int n_dof);

/** Assemble the element stiffness matrix for the 2D scalar Helmholtz equation:
 *   K_ij = ∫_Ω (∇N_i · ∇N_j - k_0^2 * ε_r * N_i * N_j) dΩ
 *
 *  @param nodes_x,nodes_y  physical node coordinates
 *  @param k0        free-space wavenumber (ω/c)
 *  @param epsilon_r relative permittivity
 *  @param elem_type element type (TRI3 or QUAD4)
 *  @param Ke         output stiffness matrix (row-major, size n_dof * n_dof)
 *  @param n_dof      number of DOFs
 *
 *  Quadrature: 3-point for TRI3, 2x2 Gauss for QUAD4
 *  Reference: Jin, FEM in EM, Eq. 2.78
 */
void fem_elem_stiffness_helmholtz_2d(const double *nodes_x,
                                      const double *nodes_y,
                                      double k0, double epsilon_r,
                                      FemElementType elem_type,
                                      double *Ke, int n_dof);

/** Assemble the element mass matrix:
 *   M_ij = ∫_Ω N_i * N_j dΩ
 *
 *  @param nodes_x,nodes_y  physical node coordinates
 *  @param elem_type        element type
 *  @param Me               output mass matrix (row-major, size n_dof * n_dof)
 *  @param n_dof            number of DOFs
 */
void fem_elem_mass_matrix_2d(const double *nodes_x, const double *nodes_y,
                              FemElementType elem_type,
                              double *Me, int n_dof);

#endif /* FEM_ELEMENT_H */