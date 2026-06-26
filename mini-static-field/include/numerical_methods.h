/**
 * @file    numerical_methods.h
 * @brief   Numerical Methods for Static Field Computation
 *
 * @details Implements numerical techniques for solving electrostatic and
 *          magnetostatic boundary value problems beyond basic finite difference.
 *          Includes finite element method (FEM) basics, method of moments (MoM),
 *          Monte Carlo integration for field quantities, and adaptive mesh
 *          refinement.
 *
 * Knowledge Mapping:
 *   L5: Finite difference (FDM), finite element (FEM), method of moments (MoM)
 *   L7: Capacitance extraction, transmission line parameter computation
 *   L8: Monte Carlo field computation, stochastic field analysis
 *   L8: Adaptive mesh refinement, error estimation
 *
 * Reference: Sadiku, "Numerical Techniques in Electromagnetics" (2009)
 *            Jin, "The Finite Element Method in Electromagnetics" (2014)
 *            Harrington, "Field Computation by Moment Methods" (1968)
 */

#ifndef NUMERICAL_METHODS_H
#define NUMERICAL_METHODS_H

#include "field_types.h"

/* ─── L5: 2D Finite Element Method (FEM) for Laplace/Poisson ──────────────── */

/**
 * @brief FEM mesh node for 2D triangular elements.
 */
typedef struct {
    double x, y;            /**< Node coordinates [m] */
    double potential;       /**< Solved potential at this node [V] */
    int is_boundary;        /**< 1 if node is on Dirichlet boundary */
    int is_free;            /**< 1 if node potential is unknown */
} FEMNode;

/**
 * @brief FEM triangular element in 2D.
 */
typedef struct {
    size_t n1, n2, n3;      /**< Node indices (counter-clockwise) */
    double epsilon_r;       /**< Material permittivity in element */
    double area;            /**< Element area [m²] */
} FEMElement;

/**
 * @brief FEM mesh for 2D electrostatic problems.
 */
typedef struct {
    size_t num_nodes;       /**< Total number of nodes */
    size_t num_elements;    /**< Total number of triangular elements */
    FEMNode *nodes;         /**< Array of nodes, length num_nodes */
    FEMElement *elements;   /**< Array of elements, length num_elements */
} FEMMesh2D;

/**
 * @brief Compute the local stiffness matrix for a triangular element.
 *
 *        The element stiffness matrix K^e_{ij} relates node potentials
 *        to the energy functional:
 *
 *        K^e_{ij} = ε ∫_{Ω_e} ∇N_i·∇N_j dΩ
 *
 *        For linear triangular elements with area Δ:
 *        K^e = (ε / 4Δ) · [b_i·b_j + c_i·c_j]
 *
 *        where b_i = y_j - y_k, c_i = x_k - x_j (cyclic).
 *
 * @param elem      Triangular element
 * @param nodes     Array of all nodes
 * @param Ke        3×3 local stiffness matrix (output, row-major)
 */
void  fem_element_stiffness(const FEMElement *elem,
                             const FEMNode *nodes,
                             double Ke[9]);

/**
 * @brief Assemble the global stiffness matrix from element contributions.
 *
 *        K_global is a sparse matrix. This function assembles it in
 *        compressed sparse row (CSR) format.
 *
 * @param mesh          FEM mesh
 * @param row_ptr       CSR row pointers (output, length num_nodes+1)
 * @param col_ind       CSR column indices (output)
 * @param values        CSR values (output)
 * @param max_nonzeros  Maximum number of nonzeros (buffer size)
 * @return              Actual number of nonzeros
 */
size_t  fem_assemble_stiffness_csr(const FEMMesh2D *mesh,
                                    size_t *row_ptr,
                                    size_t *col_ind,
                                    double *values,
                                    size_t max_nonzeros);

/**
 * @brief Apply Dirichlet boundary conditions to the linear system.
 *
 *        Modifies the matrix and RHS to enforce V = V_bc on boundary nodes.
 *
 * @param n           System size
 * @param A           Stiffness matrix (CSR, modified in-place)
 * @param b           RHS vector (modified in-place)
 * @param bc_nodes    Array of boundary condition values (0 for free nodes)
 */
void  fem_apply_dirichlet_bc(size_t n, double *A_dense, double *b,
                              const double *bc_nodes);

/**
 * @brief Solve the linear system using conjugate gradient (CG) method.
 *
 *        Suitable for symmetric positive-definite matrices (FEM stiffness matrix).
 *
 * @param A         Dense matrix (n×n, row-major)
 * @param b         RHS vector
 * @param x         Solution vector (output, initial guess on input)
 * @param n         System size
 * @param max_iters Maximum iterations
 * @param tol       Convergence tolerance
 * @return          Number of iterations performed
 */
size_t  conjugate_gradient_solve(const double *A, const double *b,
                                  double *x, size_t n,
                                  size_t max_iters, double tol);

/* ─── L5-L7: Method of Moments (MoM) for Capacitance Extraction ───────────── */

/**
 * @brief Solve for the charge distribution on a conductor surface using
 *        the method of moments with pulse basis functions and point matching.
 *
 *        Integral equation: V(r) = (1/4πε₀) ∫_S σ(r')/|r - r'| dS'
 *
 *        Discretized: V_i = Σ_j Z_{ij}·σ_j
 *        where Z_{ij} = (1/4πε₀) ∫_{patch j} 1/|r_i - r'| dS'
 *
 *        For self-term (i=j): Z_{ii} ≈ (1/4πε₀) · (ΔS/π)^{1/2} · 2√π
 *
 * @param surface_points  Surface discretization points (length N)
 * @param patch_areas     Area of each surface patch (length N)
 * @param patch_normals   Normal of each patch
 * @param potentials      Known potential at each point
 * @param N               Number of patches
 * @param epsilon_r       Relative permittivity
 * @param sigma           Output surface charge density [C/m²] (length N)
 * @return                0 on success
 */
int  mom_capacitance_solve(const Vec3 *surface_points,
                            const double *patch_areas,
                            const Vec3 *patch_normals,
                            const double *potentials,
                            size_t N,
                            double epsilon_r,
                            double *sigma);

/**
 * @brief Compute the MoM impedance matrix element Z_{ij}.
 *
 *        Z_{ij} = (1/4πε₀) · (1/|r_i - r_j|) · ΔS_j  (point matching)
 *
 * @param ri          Observation point i
 * @param rj          Source patch center j
 * @param area_j      Area of patch j [m²]
 * @param epsilon_r   Relative permittivity
 * @return            Z_{ij} [V·m²/C]
 */
double  mom_impedance_element(Vec3 ri, Vec3 rj, double area_j,
                               double epsilon_r);

/**
 * @brief Extract total capacitance from MoM solution.
 *
 *        C = Q/V = (Σ σ_j·ΔS_j) / V  where V is the conductor potential.
 *
 * @param sigma       Surface charge density [C/m²]
 * @param areas       Patch areas [m²]
 * @param N           Number of patches
 * @param voltage     Conductor potential [V]
 * @return            Capacitance C [F]
 */
double  mom_extract_capacitance(const double *sigma, const double *areas,
                                 size_t N, double voltage);

/* ─── L5: Iterative Solvers for Large Linear Systems ──────────────────────── */

/**
 * @brief Solve linear system Ax = b using Gauss-Seidel iteration.
 *
 *        x_i^{(k+1)} = (b_i - Σ_{j<i} A_{ij}·x_j^{(k+1)} - Σ_{j>i} A_{ij}·x_j^{(k)}) / A_{ii}
 *
 * @param A         Dense matrix (n×n, row-major)
 * @param b         RHS vector
 * @param x         Solution vector (output, updated in-place)
 * @param n         System size
 * @param max_iters Maximum iterations
 * @param tol       Convergence tolerance
 * @return          Number of iterations performed
 */
size_t  gauss_seidel_solve(const double *A, const double *b,
                            double *x, size_t n,
                            size_t max_iters, double tol);

/* ─── L8: Monte Carlo Field Computation ───────────────────────────────────── */

/**
 * @brief Estimate capacitance using Monte Carlo random walk method.
 *
 *        The floating random walk algorithm (FRW) estimates capacitance
 *        by launching random walks from the conductor surface.
 *
 *        Each walk terminates on another conductor; the statistical
 *        average gives the capacitance.
 *
 * @param conductor_points  Points on the conductor surface
 * @param N                 Number of surface points
 * @param epsilon_r         Relative permittivity
 * @param num_walks         Number of Monte Carlo walks
 * @param voltage           Applied voltage [V]
 * @return                  Estimated capacitance C [F]
 */
double  monte_carlo_capacitance(const Vec3 *conductor_points,
                                 size_t N,
                                 double epsilon_r,
                                 size_t num_walks,
                                 double voltage);

/**
 * @brief Perform a single floating random walk from a starting point
 *        on a conductor to estimate the hitting probability.
 *
 *        The walker takes maximal steps bounded by the nearest boundary,
 *        terminating when within ε of another conductor.
 *
 * @param start_pos    Start position
 * @param epsilon_r    Relative permittivity
 * @param max_steps    Maximum steps per walk
 * @return             Charge contribution of this walk
 */
double  random_walk_single_step(Vec3 start_pos, double epsilon_r,
                                 size_t max_steps);

/* ─── L7: Adaptive Mesh Refinement ────────────────────────────────────────── */

/**
 * @brief Estimate the local error on a 2D grid using Richardson extrapolation.
 *
 *        Compares solution on current grid with solution on coarser grid
 *        to estimate the local discretization error.
 *
 * @param field       Solution on current (fine) grid
 * @param error_map   Output: estimated local error at each grid point
 */
void  error_estimate_richardson(const ScalarField2D *field,
                                 ScalarField2D *error_map);

/**
 * @brief Refine grid in regions of high error.
 *
 *        Doubles resolution in cells where error exceeds threshold.
 *
 * @param field        Current solution field
 * @param error_map    Error estimates
 * @param threshold    Refinement threshold
 * @param refined      Output refined field (caller allocates)
 * @return             Number of cells refined
 */
size_t  adaptive_refine_2d(const ScalarField2D *field,
                            const ScalarField2D *error_map,
                            double threshold,
                            ScalarField2D *refined);

/* ─── L5: Fast Summation for N-body Field Problems ────────────────────────── */

/**
 * @brief Compute electric field at M field points due to N source charges
 *        using direct O(M·N) summation.
 *
 *        E_j = Σ_{i=1}^N (q_i / 4πε₀·ε_r) · (r_j - r_i') / |r_j - r_i'|³
 *
 * @param sources     Source charges (length N)
 * @param N           Number of sources
 * @param field_pts   Field evaluation points (length M)
 * @param M           Number of field points
 * @param epsilon_r   Relative permittivity
 * @param E_out       Output electric fields (length M)
 */
void  direct_nbody_field(const PointCharge *sources, size_t N,
                          const Vec3 *field_pts, size_t M,
                          double epsilon_r,
                          ElectricField *E_out);

/**
 * @brief Compute electric potential at M field points due to N source
 *        charges using direct summation.
 */
void  direct_nbody_potential(const PointCharge *sources, size_t N,
                              const Vec3 *field_pts, size_t M,
                              double epsilon_r,
                              double *V_out);

#endif /* NUMERICAL_METHODS_H */
