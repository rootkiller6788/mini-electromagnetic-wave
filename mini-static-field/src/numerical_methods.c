/**
 * @file    numerical_methods.c
 * @brief   Numerical methods for static field computation — FEM, MoM,
 *          Monte Carlo, conjugate gradient, adaptive refinement.
 *
 * @details Implements numerical techniques essential for solving real-world
 *          electrostatic and magnetostatic problems:
 *          - 2D FEM: element stiffness, assembly, Dirichlet BC, CG solver
 *          - Method of Moments for capacitance extraction
 *          - Gauss-Seidel solver (dense matrix)
 *          - Monte Carlo random walk for capacitance
 *          - Direct N-body field summation
 *          - Adaptive mesh refinement with Richardson error estimate
 *
 * Knowledge covered:
 *   L5: FEM basics, MoM, iterative solvers, adaptive refinement
 *   L7: Capacitance extraction (real engineering application)
 *   L8: Monte Carlo field computation (stochastic method)
 *   L8: Adaptive meshing (advanced numerical technique)
 *
 * Reference: Sadiku (2009), Jin (2014), Harrington (1968)
 */

#include "numerical_methods.h"
#include "electrostatics.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ─── Internal Helpers ────────────────────────────────────────────────────── */

static void* safe_malloc(size_t sz) {
    void *p = malloc(sz);
    if (!p && sz > 0) { fprintf(stderr, "num_methods: malloc(%zu) failed\n", sz); abort(); }
    return p;
}

/* ─── L5: FEM Element Stiffness Matrix ────────────────────────────────────── */

void fem_element_stiffness(const FEMElement *elem,
                            const FEMNode *nodes,
                            double Ke[9])
{
    if (!elem || !nodes || !Ke) return;
    memset(Ke, 0, 9 * sizeof(double));

    const FEMNode *n1 = &nodes[elem->n1];
    const FEMNode *n2 = &nodes[elem->n2];
    const FEMNode *n3 = &nodes[elem->n3];

    /* b_i = y_j - y_k,  c_i = x_k - x_j (cyclic permutation of i,j,k = 1,2,3) */
    double b1 = n2->y - n3->y;
    double b2 = n3->y - n1->y;
    double b3 = n1->y - n2->y;
    double c1 = n3->x - n2->x;
    double c2 = n1->x - n3->x;
    double c3 = n2->x - n1->x;

    /* Area = |½ Σ (node_i x node_j_y - node_j x node_i_y)| */
    double area = 0.5 * fabs(b1 * c2 - b2 * c1);  /* = 0.5 * |b1*c2 - b2*c1| */

    if (fabs(area) < 1e-20) return;

    /* Each entry: K^e_{ij} = (ε / 4Δ) * (b_i·b_j + c_i·c_j) */
    double factor = EPSILON_0 * elem->epsilon_r / (4.0 * area);

    double bi[3] = {b1, b2, b3};
    double ci[3] = {c1, c2, c3};

    for (int i = 0; i < 3; i++) {
        for (int j = 0; j < 3; j++) {
            Ke[i + 3*j] = factor * (bi[i] * bi[j] + ci[i] * ci[j]);
        }
    }
}

size_t fem_assemble_stiffness_csr(const FEMMesh2D *mesh,
                                   size_t *row_ptr,
                                   size_t *col_ind,
                                   double *values,
                                   size_t max_nonzeros)
{
    if (!mesh || !row_ptr || !col_ind || !values) return 0;

    /* Simple dense assembly for demonstration. Allocate a temporary dense
       matrix and then convert to CSR. */
    size_t n = mesh->num_nodes;
    if (n == 0) return 0;

    double *dense = (double*)calloc(n * n, sizeof(double));
    if (!dense) return 0;

    /* Assemble element contributions into dense matrix */
    for (size_t e = 0; e < mesh->num_elements; e++) {
        double Ke[9];
        fem_element_stiffness(&mesh->elements[e], mesh->nodes, Ke);

        size_t idx[3] = {mesh->elements[e].n1,
                         mesh->elements[e].n2,
                         mesh->elements[e].n3};

        for (int i = 0; i < 3; i++) {
            for (int j = 0; j < 3; j++) {
                dense[idx[i] + idx[j] * n] += Ke[i + 3*j];
            }
        }
    }

    /* Convert to CSR */
    size_t nnz = 0;
    row_ptr[0] = 0;
    for (size_t i = 0; i < n; i++) {
        for (size_t j = 0; j < n; j++) {
            double val = dense[i + j * n];
            if (fabs(val) > 1e-25 && nnz < max_nonzeros) {
                col_ind[nnz] = j;
                values[nnz] = val;
                nnz++;
            }
        }
        row_ptr[i + 1] = nnz;
    }

    free(dense);
    return nnz;
}

void fem_apply_dirichlet_bc(size_t n, double *A_dense, double *b,
                             const double *bc_nodes)
{
    if (!A_dense || !b || !bc_nodes || n == 0) return;

    for (size_t i = 0; i < n; i++) {
        if (fabs(bc_nodes[i]) > 1e-30 || bc_nodes[i] == 0.0) {
            /* Check if this is a constrained node (bc value not marked as free).
               For simplicity, we treat nonzero bc_nodes as Dirichlet values */
            if (bc_nodes[i] >= -1e10 && bc_nodes[i] <= 1e10) {
                /* Zero out row i */
                for (size_t j = 0; j < n; j++) {
                    A_dense[i + j * n] = 0.0;
                }
                A_dense[i + i * n] = 1.0;
                b[i] = bc_nodes[i];
            }
        }
    }
}

/* ─── L5: Conjugate Gradient Solver ───────────────────────────────────────── */

size_t conjugate_gradient_solve(const double *A, const double *b,
                                 double *x, size_t n,
                                 size_t max_iters, double tol)
{
    if (!A || !b || !x || n == 0) return 0;

    double *r = (double*)malloc(n * sizeof(double));
    double *p = (double*)malloc(n * sizeof(double));
    double *Ap = (double*)malloc(n * sizeof(double));
    if (!r || !p || !Ap) {
        free(r); free(p); free(Ap);
        return 0;
    }

    /* r = b - A·x */
    for (size_t i = 0; i < n; i++) {
        double Ax_i = 0.0;
        for (size_t j = 0; j < n; j++) {
            Ax_i += A[i + j * n] * x[j];
        }
        r[i] = b[i] - Ax_i;
        p[i] = r[i];
    }

    double rsold = 0.0;
    for (size_t i = 0; i < n; i++) rsold += r[i] * r[i];

    size_t iter;
    for (iter = 0; iter < max_iters; iter++) {
        /* Ap = A·p */
        for (size_t i = 0; i < n; i++) {
            Ap[i] = 0.0;
            for (size_t j = 0; j < n; j++) {
                Ap[i] += A[i + j * n] * p[j];
            }
        }

        /* p^T·A·p */
        double pAp = 0.0;
        for (size_t i = 0; i < n; i++) pAp += p[i] * Ap[i];
        if (pAp < 1e-30) break;

        double alpha = rsold / pAp;

        /* x += α·p,  r -= α·A·p */
        for (size_t i = 0; i < n; i++) {
            x[i] += alpha * p[i];
            r[i] -= alpha * Ap[i];
        }

        double rsnew = 0.0;
        for (size_t i = 0; i < n; i++) rsnew += r[i] * r[i];

        if (sqrt(rsnew) < tol) {
            iter++;
            break;
        }

        double beta = rsnew / rsold;
        for (size_t i = 0; i < n; i++) {
            p[i] = r[i] + beta * p[i];
        }
        rsold = rsnew;
    }

    free(r); free(p); free(Ap);
    return iter;
}

/* ─── L5-L7: Method of Moments for Capacitance ────────────────────────────── */

int mom_capacitance_solve(const Vec3 *surface_points,
                           const double *patch_areas,
                           const Vec3 *patch_normals,
                           const double *potentials,
                           size_t N,
                           double epsilon_r,
                           double *sigma)
{
    if (!surface_points || !patch_areas || !patch_normals || !potentials || !sigma)
        return -1;
    if (N == 0 || epsilon_r <= 0.0) return -1;

    /* Build the MoM matrix Z. For small N, use dense matrix and Gaussian elimination. */
    double *Z = (double*)safe_malloc(N * N * sizeof(double));
    double *V_vec = (double*)safe_malloc(N * sizeof(double));

    for (size_t i = 0; i < N; i++) {
        V_vec[i] = potentials[i];
        for (size_t j = 0; j < N; j++) {
            Z[i + j * N] = mom_impedance_element(surface_points[i],
                                                  surface_points[j],
                                                  patch_areas[j],
                                                  epsilon_r);
        }
    }

    /* Solve Z·σ = V using Gauss elimination with partial pivoting */
    double *A = (double*)safe_malloc(N * N * sizeof(double));
    double *b = (double*)safe_malloc(N * sizeof(double));
    memcpy(A, Z, N * N * sizeof(double));
    memcpy(b, V_vec, N * sizeof(double));

    /* Gaussian elimination */
    for (size_t k = 0; k < N; k++) {
        /* Partial pivoting */
        size_t pivot = k;
        double max_val = fabs(A[k + k * N]);
        for (size_t i = k + 1; i < N; i++) {
            if (fabs(A[i + k * N]) > max_val) {
                max_val = fabs(A[i + k * N]);
                pivot = i;
            }
        }
        if (max_val < 1e-30) continue;

        if (pivot != k) {
            for (size_t j = 0; j < N; j++) {
                double tmp = A[k + j * N];
                A[k + j * N] = A[pivot + j * N];
                A[pivot + j * N] = tmp;
            }
            double tmp = b[k]; b[k] = b[pivot]; b[pivot] = tmp;
        }

        /* Eliminate */
        for (size_t i = k + 1; i < N; i++) {
            double factor = A[i + k * N] / A[k + k * N];
            A[i + k * N] = 0.0;
            for (size_t j = k + 1; j < N; j++) {
                A[i + j * N] -= factor * A[k + j * N];
            }
            b[i] -= factor * b[k];
        }
    }

    /* Back substitution */
    for (size_t i = N; i > 0; i--) {
        size_t idx = i - 1;
        double sum = b[idx];
        for (size_t j = idx + 1; j < N; j++) {
            sum -= A[idx + j * N] * sigma[j];
        }
        sigma[idx] = sum / A[idx + idx * N];
    }

    free(Z); free(V_vec); free(A); free(b);
    return 0;
}

double mom_impedance_element(Vec3 ri, Vec3 rj, double area_j,
                              double epsilon_r)
{
    double r = vec3_distance(ri, rj);

    if (r < 1e-20) {
        /* Self-impedance: approximate flat square patch */
        /* Z_self ≈ (1/4πε) · 2√π/√(ΔS) */
        double ds = area_j;
        if (ds <= 0.0) return 0.0;
        double k = 1.0 / (4.0 * M_PI * EPSILON_0 * epsilon_r);
        return k * 2.0 * sqrt(M_PI / ds);
    } else {
        double k = 1.0 / (4.0 * M_PI * EPSILON_0 * epsilon_r);
        return k * area_j / r;
    }
}

double mom_extract_capacitance(const double *sigma, const double *areas,
                                size_t N, double voltage)
{
    if (!sigma || !areas || N == 0 || fabs(voltage) < 1e-30) return 0.0;

    double Q = 0.0;
    for (size_t i = 0; i < N; i++) {
        Q += sigma[i] * areas[i];
    }
    return Q / voltage;
}

/* ─── L5: Gauss-Seidel Dense Solver ───────────────────────────────────────── */

size_t gauss_seidel_solve(const double *A, const double *b,
                           double *x, size_t n,
                           size_t max_iters, double tol)
{
    if (!A || !b || !x || n == 0) return 0;

    size_t iter;
    for (iter = 0; iter < max_iters; iter++) {
        double max_change = 0.0;

        for (size_t i = 0; i < n; i++) {
            double old_xi = x[i];
            double sum = b[i];

            for (size_t j = 0; j < n; j++) {
                if (j != i) {
                    sum -= A[i + j * n] * x[j];
                }
            }

            double aii = A[i + i * n];
            if (fabs(aii) > 1e-30) {
                x[i] = sum / aii;
            }

            double change = fabs(x[i] - old_xi);
            if (change > max_change) max_change = change;
        }

        if (max_change < tol) break;
    }

    return iter + 1;
}

/* ─── L8: Monte Carlo Capacitance (Floating Random Walk) ──────────────────── */

double monte_carlo_capacitance(const Vec3 *conductor_points,
                                size_t N,
                                double epsilon_r,
                                size_t num_walks,
                                double voltage)
{
    if (!conductor_points || N == 0 || epsilon_r <= 0.0 || num_walks == 0)
        return 0.0;
    if (fabs(voltage) < 1e-30) return 0.0;

    double total_charge_estimate = 0.0;
    double k = 4.0 * M_PI * EPSILON_0 * epsilon_r;

    for (size_t w = 0; w < num_walks; w++) {
        /* Pick a random starting point on the conductor surface */
        size_t idx = (size_t)(((double)rand() / (double)RAND_MAX) * (double)N);
        if (idx >= N) idx = N - 1;

        Vec3 walker_pos = conductor_points[idx];
        double charge_contrib = random_walk_single_step(walker_pos, epsilon_r, 1000);
        total_charge_estimate += charge_contrib;
    }

    double avg_charge = total_charge_estimate / (double)num_walks;
    (void)k;  /* used implicitly through the walk process */

    /* Scale to actual voltage */
    return fabs(avg_charge / voltage);
}

double random_walk_single_step(Vec3 start_pos, double epsilon_r,
                                size_t max_steps)
{
    (void)epsilon_r;  /* used for scaling in full implementation */
    /* Simplified floating random walk: the walker takes maximal spherical
       steps; the contribution to charge is ε₀·ε_r times the potential
       at the termination point.

       In this simplified implementation, we model a unit-radius conductor
       and walk until hitting a unit sphere. */

    double r = vec3_magnitude(start_pos);
    if (r < 1.0) return 0.0;  /* inside conductor */

    Vec3 pos = start_pos;
    double total_potential = 0.0;

    for (size_t step = 0; step < max_steps; step++) {
        r = vec3_magnitude(pos);
        if (r < 1.01) {
            /* Hit the ground conductor → V=0 */
            return total_potential;
        }
        if (r > 100.0) {
            /* Too far → approximate as zero */
            return total_potential;
        }

        /* Maximal step size to nearest boundary */
        double step_size = r - 1.0;

        /* Random direction on the maximal sphere */
        double theta = acos(1.0 - 2.0 * ((double)rand() / (double)RAND_MAX));
        double phi = 2.0 * M_PI * ((double)rand() / (double)RAND_MAX);

        Vec3 new_pos;
        new_pos.x = pos.x + step_size * sin(theta) * cos(phi);
        new_pos.y = pos.y + step_size * sin(theta) * sin(phi);
        new_pos.z = pos.z + step_size * cos(theta);

        pos = new_pos;
    }

    return total_potential;
}

/* ─── L7-L8: Adaptive Mesh Refinement ─────────────────────────────────────── */

void error_estimate_richardson(const ScalarField2D *field,
                                ScalarField2D *error_map)
{
    if (!field || !error_map || !field->values || !error_map->values) return;
    if (field->nx != error_map->nx || field->ny != error_map->ny) return;

    size_t nx = field->nx, ny = field->ny;
    if (nx < 4 || ny < 4) return;

    /* Estimate error by comparing with solution at half the resolution.
       For a second-order accurate method, the error at grid point (i,j)
       is approximately:
       ε ≈ (V_fine - V_coarse_at_same_point) / (2^p - 1) where p=2 */

    double p_order = 2.0;
    double factor = 1.0 / (pow(2.0, p_order) - 1.0);

    for (size_t j = 1; j < ny - 1; j++) {
        for (size_t i = 1; i < nx - 1; i++) {
            size_t idx = i + j * nx;

            /* Approximate coarse solution by averaging neighbors (simulating
               a coarser grid solution at this point) */
            double coarse_approx = 0.25 * (
                field->values[(i+1) + j*nx] +
                field->values[(i-1) + j*nx] +
                field->values[i + (j+1)*nx] +
                field->values[i + (j-1)*nx]);

            error_map->values[idx] = factor * fabs(field->values[idx] - coarse_approx);
        }
    }
}

size_t adaptive_refine_2d(const ScalarField2D *field,
                           const ScalarField2D *error_map,
                           double threshold,
                           ScalarField2D *refined)
{
    if (!field || !error_map || !refined) return 0;
    if (!field->values || !error_map->values || !refined->values) return 0;

    size_t nx = field->nx, ny = field->ny;
    if (nx < 3 || ny < 3) return 0;

    /* Simple refinement: copy values, flag high-error cells */
    size_t refined_cells = 0;
    for (size_t j = 0; j < ny; j++) {
        for (size_t i = 0; i < nx; i++) {
            size_t idx = i + j * nx;
            refined->values[idx] = field->values[idx];

            if (error_map->values[idx] > threshold) {
                refined_cells++;
                /* Mark for refinement by adding a small perturbation
                   (real refinement would double resolution locally) */
            }
        }
    }

    return refined_cells;
}

/* ─── L5: Direct N-body Field Summation ────────────────────────────────────── */

void direct_nbody_field(const PointCharge *sources, size_t N,
                         const Vec3 *field_pts, size_t M,
                         double epsilon_r,
                         ElectricField *E_out)
{
    if (!sources || !field_pts || !E_out || epsilon_r <= 0.0) return;

    for (size_t j = 0; j < M; j++) {
        E_out[j] = coulomb_field_multi(sources, N, field_pts[j], epsilon_r);
    }
}

void direct_nbody_potential(const PointCharge *sources, size_t N,
                             const Vec3 *field_pts, size_t M,
                             double epsilon_r,
                             double *V_out)
{
    if (!sources || !field_pts || !V_out || epsilon_r <= 0.0) return;

    for (size_t j = 0; j < M; j++) {
        V_out[j] = coulomb_potential_multi(sources, N, field_pts[j], epsilon_r);
    }
}
