/**
 * fem_solver.c - Sparse Linear Solvers for FEM
 *
 * Implements CG, PCG, GMRES, and eigenvalue solvers for the sparse
 * systems arising from FEM discretization of Maxwell's equations.
 */

#include "fem_solver.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ============ Vector Utility Functions ============ */

double fem_vec_norm2(const double *x, int n)
{
    if (!x || n <= 0) return 0.0;
    double s = 0.0;
    for (int i = 0; i < n; i++) s += x[i] * x[i];
    return sqrt(s);
}

double fem_vec_dot(const double *a, const double *b, int n)
{
    if (!a || !b || n <= 0) return 0.0;
    double s = 0.0;
    for (int i = 0; i < n; i++) s += a[i] * b[i];
    return s;
}

void fem_vec_copy(const double *x, double *y, int n)
{
    if (!x || !y || n <= 0) return;
    for (int i = 0; i < n; i++) y[i] = x[i];
}

void fem_vec_ax(double alpha, const double *x, double *y, int n)
{
    if (!x || !y || n <= 0) return;
    for (int i = 0; i < n; i++) y[i] = alpha * x[i];
}

void fem_vec_axpy(double alpha, const double *x, double *y, int n)
{
    if (!x || !y || n <= 0) return;
    for (int i = 0; i < n; i++) y[i] += alpha * x[i];
}

/* ============ Solver Parameter Initialization ============ */

void fem_solver_params_init(FemSolverParams *params)
{
    if (!params) return;
    params->type     = FEM_SOLVER_CG;
    params->precond  = FEM_PREC_JACOBI;
    params->max_iter = 5000;
    params->tol      = 1e-8;
    params->omega    = 1.0;
    params->restart  = 30;
    params->verbose  = 0;
}

/* ============ Top-level Solver Dispatch ============ */

int fem_solve_csr(const FemSparseCSR *A, const double *b, double *x,
                   const FemSolverParams *params, int n)
{
    if (!A || !b || !x || !params || n < 1) return -1;

    switch (params->type) {
        case FEM_SOLVER_CG:
            return fem_cg_solve(A, b, x, params->tol, params->max_iter, n);
        case FEM_SOLVER_GMRES:
            return fem_gmres_solve(A, b, x, params->tol, params->restart,
                                    params->max_iter, n);
        case FEM_SOLVER_JACOBI:
        case FEM_SOLVER_GAUSS_SEIDEL:
        default:
            return fem_pcg_jacobi_solve(A, b, x, params->tol,
                                         params->max_iter, n);
    }
}

/* ============ Conjugate Gradient ============ */

int fem_cg_solve(const FemSparseCSR *A, const double *b, double *x,
                  double tol, int max_iter, int n)
{
    if (!A || !b || !x || n < 1) return -1;

    double *r = (double*)calloc(n, sizeof(double));
    double *p = (double*)calloc(n, sizeof(double));
    double *Ap = (double*)calloc(n, sizeof(double));
    if (!r || !p || !Ap) {
        free(r); free(p); free(Ap);
        return -1;
    }

    /* r = b - A*x */
    fem_vec_copy(b, r, n);
    fem_csr_matvec(A, x, r, -1.0, 1.0);

    /* p = r */
    fem_vec_copy(r, p, n);

    double r_norm0 = fem_vec_norm2(r, n);
    if (r_norm0 < 1e-30) {
        free(r); free(p); free(Ap);
        return 0; /* initial guess is already the solution */
    }

    double rho_old = fem_vec_dot(r, r, n);

    for (int k = 0; k < max_iter; k++) {
        /* Ap = A * p */
        fem_csr_matvec(A, p, Ap, 1.0, 0.0);
        for (int i = 0; i < n; i++) Ap[i] = Ap[i]; /* ensure Ap is fresh */

        double pAp = fem_vec_dot(p, Ap, n);
        if (pAp <= 0.0) {
            /* Matrix is not SPD: CG may diverge */
            free(r); free(p); free(Ap);
            return -1;
        }

        double alpha = rho_old / pAp;

        /* x = x + alpha * p */
        fem_vec_axpy(alpha, p, x, n);

        /* r = r - alpha * Ap */
        fem_vec_axpy(-alpha, Ap, r, n);

        double r_norm = fem_vec_norm2(r, n);
        if (r_norm / r_norm0 < tol) {
            free(r); free(p); free(Ap);
            return k + 1;
        }

        double rho_new = fem_vec_dot(r, r, n);
        double beta = rho_new / rho_old;

        /* p = r + beta * p */
        for (int i = 0; i < n; i++) p[i] = r[i] + beta * p[i];

        rho_old = rho_new;
    }

    free(r); free(p); free(Ap);
    return max_iter; /* did not converge within max_iter */
}

/* ============ Preconditioned CG with Jacobi ============ */

int fem_pcg_jacobi_solve(const FemSparseCSR *A, const double *b, double *x,
                          double tol, int max_iter, int n)
{
    if (!A || !b || !x || n < 1) return -1;

    /* Extract diagonal of A for Jacobi preconditioner */
    double *diag = (double*)calloc(n, sizeof(double));
    if (!diag) return -1;

    for (int i = 0; i < n; i++) {
        for (int k = A->row_ptr[i]; k < A->row_ptr[i+1]; k++) {
            if (A->col_idx[k] == i) {
                diag[i] = A->val[k];
                break;
            }
        }
        if (diag[i] == 0.0) diag[i] = 1.0; /* defend against zero diagonal */
    }

    double *r = (double*)calloc(n, sizeof(double));
    double *z = (double*)calloc(n, sizeof(double));
    double *p = (double*)calloc(n, sizeof(double));
    double *Ap = (double*)calloc(n, sizeof(double));

    if (!r || !z || !p || !Ap) {
        free(diag); free(r); free(z); free(p); free(Ap);
        return -1;
    }

    /* r = b - A*x */
    fem_vec_copy(b, r, n);
    fem_csr_matvec(A, x, r, -1.0, 1.0);

    /* z = M^{-1} * r (Jacobi: divide by diagonal) */
    for (int i = 0; i < n; i++) z[i] = r[i] / diag[i];

    /* p = z */
    fem_vec_copy(z, p, n);

    double r_norm0 = fem_vec_norm2(r, n);
    if (r_norm0 < 1e-30) {
        free(diag); free(r); free(z); free(p); free(Ap);
        return 0;
    }

    double rz_old = fem_vec_dot(r, z, n);

    for (int k = 0; k < max_iter; k++) {
        /* Ap = A * p */
        fem_csr_matvec(A, p, Ap, 1.0, 0.0);

        double pAp = fem_vec_dot(p, Ap, n);
        if (pAp <= 0.0) {
            free(diag); free(r); free(z); free(p); free(Ap);
            return -1;
        }

        double alpha = rz_old / pAp;

        fem_vec_axpy(alpha, p, x, n);
        fem_vec_axpy(-alpha, Ap, r, n);

        double r_norm = fem_vec_norm2(r, n);
        if (r_norm / r_norm0 < tol) {
            free(diag); free(r); free(z); free(p); free(Ap);
            return k + 1;
        }

        /* z = M^{-1} * r */
        for (int i = 0; i < n; i++) z[i] = r[i] / diag[i];

        double rz_new = fem_vec_dot(r, z, n);
        double beta = rz_new / rz_old;

        /* p = z + beta * p */
        for (int i = 0; i < n; i++) p[i] = z[i] + beta * p[i];

        rz_old = rz_new;
    }

    free(diag); free(r); free(z); free(p); free(Ap);
    return max_iter;
}

/* ============ GMRES(m) ============ */

int fem_gmres_solve(const FemSparseCSR *A, const double *b, double *x,
                     double tol, int restart, int max_iter, int n)
{
    if (!A || !b || !x || n < 1 || restart < 1 || restart > 100) return -1;

    /* Allocate work arrays */
    double *r = (double*)calloc(n, sizeof(double));
    double *w = (double*)calloc(n, sizeof(double));
    double *V = (double*)calloc(n * (restart + 1), sizeof(double));
    double *H = (double*)calloc((restart + 1) * restart, sizeof(double));
    double *c = (double*)calloc(restart, sizeof(double));
    double *s = (double*)calloc(restart, sizeof(double));
    double *g = (double*)calloc(restart + 1, sizeof(double));

    if (!r || !w || !V || !H || !c || !s || !g) {
        free(r); free(w); free(V); free(H); free(c); free(s); free(g);
        return -1;
    }

    double b_norm = fem_vec_norm2(b, n);
    if (b_norm < 1e-30) b_norm = 1.0;

    int outer_iter = 0;

    while (outer_iter < max_iter) {
        /* r = b - A*x */
        fem_vec_copy(b, r, n);
        fem_csr_matvec(A, x, r, -1.0, 1.0);

        double r_norm = fem_vec_norm2(r, n);
        double beta = r_norm;

        if (beta / b_norm < tol) {
            free(r); free(w); free(V); free(H); free(c); free(s); free(g);
            return outer_iter;
        }

        /* v1 = r / beta */
        for (int i = 0; i < n; i++) V[i] = r[i] / beta;
        g[0] = beta;
        for (int j = 1; j <= restart; j++) g[j] = 0.0;

        int m = 0;
        for (m = 0; m < restart; m++) {
            /* w = A * v_m */
            fem_csr_matvec(A, &V[m * n], w, 1.0, 0.0);

            /* Arnoldi: modified Gram-Schmidt */
            for (int j = 0; j <= m; j++) {
                H[j * restart + m] = fem_vec_dot(w, &V[j * n], n);
                fem_vec_axpy(-H[j * restart + m], &V[j * n], w, n);
            }

            double w_norm = fem_vec_norm2(w, n);
            H[(m + 1) * restart + m] = w_norm;

            if (w_norm > 1e-15) {
                for (int i = 0; i < n; i++) V[(m + 1) * n + i] = w[i] / w_norm;
            }

            /* Apply Givens rotations to Hessenberg column m */
            for (int j = 0; j < m; j++) {
                double h1 = H[j * restart + m];
                double h2 = H[(j + 1) * restart + m];
                H[j * restart + m]           =  c[j] * h1 + s[j] * h2;
                H[(j + 1) * restart + m]     = -s[j] * h1 + c[j] * h2;
            }

            /* Compute new Givens rotation */
            double h_curr = H[m * restart + m];
            double h_next = H[(m + 1) * restart + m];
            double rot_norm = sqrt(h_curr * h_curr + h_next * h_next);
            if (rot_norm < 1e-15) rot_norm = 1e-30;

            c[m] = h_curr / rot_norm;
            s[m] = h_next / rot_norm;

            H[m * restart + m] = rot_norm;
            H[(m + 1) * restart + m] = 0.0;

            /* Apply rotation to g */
            double g_m = g[m];
            g[m]     =  c[m] * g_m + s[m] * g[m + 1];
            g[m + 1] = -s[m] * g_m + c[m] * g[m + 1];

            if (fabs(g[m + 1]) / b_norm < tol) break;
        }

        /* Back substitution to get y */
        double *y = (double*)calloc(m + 2, sizeof(double));
        if (y) {
            for (int i = m; i >= 0; i--) {
                double sum = g[i];
                for (int j = i + 1; j <= m; j++) {
                    sum -= H[i * restart + j] * y[j];
                }
                y[i] = sum / H[i * restart + i];
            }

            /* x = x + V * y */
            for (int i = 0; i < n; i++) {
                double sum = 0.0;
                for (int j = 0; j <= m; j++) {
                    sum += V[j * n + i] * y[j];
                }
                x[i] += sum;
            }
            free(y);
        }

        outer_iter += m + 1;
    }

    free(r); free(w); free(V); free(H); free(c); free(s); free(g);
    return max_iter;
}

/* ============ Power Iteration (Eigenvalue) ============ */

int fem_power_iteration(const FemSparseCSR *A, const FemSparseCSR *B,
                         double *x, double *lambda,
                         double tol, int max_iter, int n)
{
    if (!A || !B || !x || !lambda || n < 1) return -1;

    /* Normalize initial guess */
    double xn = fem_vec_norm2(x, n);
    for (int i = 0; i < n; i++) x[i] /= xn;

    double *y = (double*)calloc(n, sizeof(double));
    double *z = (double*)calloc(n, sizeof(double));
    if (!y || !z) { free(y); free(z); return -1; }

    double lambda_old = 0.0;

    for (int k = 0; k < max_iter; k++) {
        /* y = A * x */
        fem_csr_matvec(A, x, y, 1.0, 0.0);

        /* Rayleigh quotient: lambda = (x, A*x) / (x, B*x) */
        double xAx = fem_vec_dot(x, y, n);

        /* w = B * x */
        fem_csr_matvec(B, x, z, 1.0, 0.0);
        double xBx = fem_vec_dot(x, z, n);

        if (fabs(xBx) < 1e-30) {
            free(y); free(z);
            return -1;
        }

        *lambda = xAx / xBx;

        /* Generalized power iteration: solve B * z_new = A * x for next eigenvector
         * x_{k+1} = B^{-1} * A * x_k, then normalize */
        fem_vec_copy(y, z, n);
        fem_cg_solve(B, y, z, 1e-6, 100, n);

        /* Normalize eigenvector: x = z / ||z|| */
        double zn2 = fem_vec_norm2(z, n);
        if (zn2 > 1e-30) {
            for (int i = 0; i < n; i++) x[i] = z[i] / zn2;
        }

        if (fabs(*lambda - lambda_old) / (fabs(*lambda) + 1e-30) < tol) {
            free(y); free(z);
            return k + 1;
        }

        lambda_old = *lambda;
    }

    free(y); free(z);
    return max_iter;
}

/* ============ Residual Computation ============ */

double fem_residual_norm(const FemSparseCSR *A, const double *b,
                          const double *x, int n)
{
    if (!A || !b || !x || n < 1) return 0.0;
    double *Ax = (double*)calloc(n, sizeof(double));
    if (!Ax) return -1.0;

    fem_csr_matvec(A, x, Ax, 1.0, 0.0);
    double norm = 0.0;
    for (int i = 0; i < n; i++) {
        double d = b[i] - Ax[i];
        norm += d * d;
    }
    free(Ax);
    return sqrt(norm);
}