/**
 * fem_solver.h - Sparse Linear System Solvers for FEM
 *
 * Implements direct and iterative solvers for the linear systems
 * arising from FEM discretization of Maxwell's equations.
 *
 * Level: L5 (Algorithms/Methods) - sparse solvers
 * Reference: Saad, "Iterative Methods for Sparse Linear Systems", 2e
 *            Golub & Van Loan, "Matrix Computations", 4e
 *            Jin, "FEM in EM", Ch.5 "Solution of FEM Equations"
 *
 * Course alignment:
 *   - Stanford CME342/EE364b: iterative methods for large systems
 *   - ETH 227-0455: sparse direct and iterative solvers
 *   - Berkeley EE219: numerical linear algebra for engineers
 */

#ifndef FEM_SOLVER_H
#define FEM_SOLVER_H

#include "fem_mesh.h"
#include "fem_assembly.h"

/* ---------- Solver Types ---------- */
typedef enum {
    FEM_SOLVER_CG          = 0,  /**< Conjugate Gradient (SPD systems) */
    FEM_SOLVER_GMRES       = 1,  /**< Generalized Minimal RESidual */
    FEM_SOLVER_DIRECT_LU   = 2,  /**< Sparse direct LU factorization */
    FEM_SOLVER_JACOBI      = 3,  /**< Jacobi iteration (academic) */
    FEM_SOLVER_GAUSS_SEIDEL= 4,  /**< Gauss-Seidel iteration */
} FemSolverType;

/* ---------- Preconditioner Types ---------- */
typedef enum {
    FEM_PREC_NONE    = 0,  /**< No preconditioner */
    FEM_PREC_JACOBI  = 1,  /**< Jacobi (diagonal) preconditioner */
    FEM_PREC_SSOR    = 2,  /**< Symmetric Successive Over-Relaxation */
    FEM_PREC_ILU0    = 3,  /**< Incomplete LU with zero fill-in */
} FemPrecondType;

/* ---------- Solver Parameters ---------- */
typedef struct {
    FemSolverType   type;
    FemPrecondType  precond;
    int    max_iter;        /**< maximum iterations */
    double tol;             /**< relative residual tolerance ||r_k||/||r_0|| */
    double omega;           /**< relaxation parameter for SSOR (0 < omega < 2) */
    int    restart;         /**< GMRES restart parameter */
    int    verbose;         /**< print convergence info */
} FemSolverParams;

/** Initialize solver parameters with sensible defaults for EM problems.
 *  @param params  parameter struct to initialize
 *
 *  Defaults: CG + Jacobi prec, max_iter=5000, tol=1e-8
 */
void fem_solver_params_init(FemSolverParams *params);

/**
 * Solve the linear system:
 *   A * x = b
 * where A is stored in CSR format and is assumed to be symmetric positive
 * definite (for CG and direct LU) or general (for GMRES).
 *
 * @param A       CSR matrix
 * @param b       RHS vector (length n)
 * @param x       solution vector (length n) — initial guess on input
 * @param params  solver settings
 * @param n       system size
 * @return number of iterations on success, -1 on failure
 */
int fem_solve_csr(const FemSparseCSR *A, const double *b, double *x,
                   const FemSolverParams *params, int n);

/**
 * Conjugate Gradient method for solving A*x = b where A is SPD.
 *
 * Algorithm (Hestenes & Stiefel, 1952):
 *   r0 = b - A*x0; p0 = r0
 *   for k = 0, 1, 2, ...:
 *     alpha = (r_k, r_k) / (p_k, A*p_k)
 *     x_{k+1} = x_k + alpha * p_k
 *     r_{k+1} = r_k - alpha * A*p_k
 *     if ||r_{k+1}|| < tol: break
 *     beta = (r_{k+1}, r_{k+1}) / (r_k, r_k)
 *     p_{k+1} = r_{k+1} + beta * p_k
 *
 * Convergence: in exact arithmetic, CG converges in at most n steps.
 * In practice, for elliptic PDEs, O(sqrt(kappa)) where kappa = cond(A).
 *
 * @param A      SPD matrix in CSR format
 * @param b      RHS vector
 * @param x      solution (initial guess on input)
 * @param tol    relative residual tolerance
 * @param max_iter max iterations
 * @param n      system size
 * @return number of iterations, or -1 on divergence
 *
 * Reference: Saad, Algorithm 6.17; Shewchuk, "An Introduction to CG", 1994
 */
int fem_cg_solve(const FemSparseCSR *A, const double *b, double *x,
                  double tol, int max_iter, int n);

/**
 * Preconditioned Conjugate Gradient with Jacobi (diagonal) preconditioner.
 * M = diag(A), solve M*z = r.
 *
 * @param A      SPD matrix
 * @param b      RHS vector
 * @param x      solution
 * @param tol    tolerance
 * @param max_iter max iterations
 * @param n      system size
 * @return number of iterations
 */
int fem_pcg_jacobi_solve(const FemSparseCSR *A, const double *b, double *x,
                          double tol, int max_iter, int n);

/**
 * GMRES(m) for general (non-symmetric) systems.
 * Uses Arnoldi process with modified Gram-Schmidt orthogonalization
 * and Givens rotation for the least-squares problem.
 *
 * Reference: Saad & Schultz, "GMRES", SIAM J. Sci. Comput. 1986
 *
 * @param A       CSR matrix
 * @param b       RHS vector
 * @param x       solution
 * @param tol     tolerance
 * @param restart restart parameter m
 * @param max_iter max iterations (outer)
 * @param n       system size
 * @return number of iterations
 */
int fem_gmres_solve(const FemSparseCSR *A, const double *b, double *x,
                     double tol, int restart, int max_iter, int n);

/**
 * Solve a generalized eigenvalue problem using the power iteration method:
 *   A * x = lambda * B * x
 *
 * Finds the eigenvalue with largest magnitude and corresponding eigenvector.
 * For EM cavity problems, one typically uses shift-invert to find
 * interior eigenvalues (resonant frequencies).
 *
 * @param A      stiffness-like matrix
 * @param B      mass-like matrix (must be SPD for shift-invert)
 * @param x      eigenvector (initial guess on input, result on output)
 * @param lambda eigenvalue output
 * @param tol    convergence tolerance
 * @param max_iter max iterations
 * @param n      system size
 * @return number of iterations, or -1
 *
 * Reference: Parlett, "The Symmetric Eigenvalue Problem", Ch.4
 */
int fem_power_iteration(const FemSparseCSR *A, const FemSparseCSR *B,
                         double *x, double *lambda,
                         double tol, int max_iter, int n);

/**
 * Compute the residual norm ||b - A*x||_2.
 * @param A  CSR matrix
 * @param b  RHS vector
 * @param x  approximate solution
 * @param n  system size
 * @return ||b - A*x||_2
 */
double fem_residual_norm(const FemSparseCSR *A, const double *b,
                          const double *x, int n);

/**
 * L2 norm of a vector.
 * @param x  vector
 * @param n  length
 * @return sqrt(sum(x_i^2))
 */
double fem_vec_norm2(const double *x, int n);

/**
 * Dot product of two vectors.
 * @param a,b  vectors
 * @param n    length
 * @return sum(a_i * b_i)
 */
double fem_vec_dot(const double *a, const double *b, int n);

/** Copy vector: y = x.
 *  @param x  source
 *  @param y  destination
 *  @param n  length
 */
void fem_vec_copy(const double *x, double *y, int n);

/** Scaled copy: y = alpha * x.
 *  @param alpha  scalar
 *  @param x      source
 *  @param y      destination
 *  @param n      length
 */
void fem_vec_ax(double alpha, const double *x, double *y, int n);

/** Scaled accumulation: y = alpha * x + y.
 *  @param alpha  scalar
 *  @param x      source
 *  @param y      destination (in/out)
 *  @param n      length
 */
void fem_vec_axpy(double alpha, const double *x, double *y, int n);

#endif /* FEM_SOLVER_H */