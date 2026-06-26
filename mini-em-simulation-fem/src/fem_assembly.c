/**
 * fem_assembly.c - Global Matrix Assembly for FEM
 *
 * Implements sparse matrix assembly from element matrices using the
 * standard element-to-global DOF mapping (scatter-add).
 */

#include "fem_assembly.h"
#include "fem_element.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ============ CSR Matrix Operations ============ */

FemSparseCSR* fem_csr_create(int n, int capacity)
{
    if (n < 1 || capacity < 1) return NULL;

    FemSparseCSR *A = (FemSparseCSR*)calloc(1, sizeof(FemSparseCSR));
    if (!A) return NULL;

    A->n = n;
    A->nnz = 0;
    A->max_nnz = capacity;
    A->row_ptr = (int*)calloc(n + 1, sizeof(int));
    A->col_idx = (int*)malloc(capacity * sizeof(int));
    A->val     = (double*)malloc(capacity * sizeof(double));

    if (!A->row_ptr || !A->col_idx || !A->val) {
        fem_csr_destroy(A);
        return NULL;
    }
    return A;
}

void fem_csr_destroy(FemSparseCSR *A)
{
    if (!A) return;
    free(A->row_ptr);
    free(A->col_idx);
    free(A->val);
    free(A);
}

void fem_csr_zero(FemSparseCSR *A)
{
    if (!A) return;
    for (int i = 0; i <= A->n; i++) A->row_ptr[i] = 0;
    A->nnz = 0;
}

int fem_csr_add(FemSparseCSR *A, int i, int j, double val)
{
    if (!A || i < 0 || i >= A->n || j < 0 || j >= A->n) return -1;

    /* Find existing entry in row i */
    int start = (i > 0) ? A->row_ptr[i-1] : 0;
    int end   = A->row_ptr[i];
    for (int k = start; k < end; k++) {
        if (A->col_idx[k] == j) {
            A->val[k] += val;
            return 0;
        }
    }

    /* Insert new entry */
    if (A->nnz >= A->max_nnz) return -1;

    /* Shift column indices and values to insert in sorted position */
    int pos = end;
    for (int k = A->nnz - 1; k >= pos; k--) {
        A->col_idx[k + 1] = A->col_idx[k];
        A->val[k + 1] = A->val[k];
    }
    A->col_idx[pos] = j;
    A->val[pos] = val;
    A->nnz++;

    /* Update row pointers for all subsequent rows */
    for (int r = i; r < A->n; r++) {
        A->row_ptr[r]++;
    }

    return 0;
}

void fem_csr_finalize(FemSparseCSR *A)
{
    if (!A) return;
    /* row_ptr[i] currently stores cumulative count;
     * CSR format expects row_ptr[i] = starting index of row i.
     * Convert from inclusive-end to exclusive-start format. */
    int *new_rp = (int*)malloc((A->n + 1) * sizeof(int));
    if (!new_rp) return;

    new_rp[0] = 0;
    for (int i = 0; i < A->n; i++) {
        new_rp[i+1] = A->row_ptr[i];
    }
    memcpy(A->row_ptr, new_rp, (A->n + 1) * sizeof(int));
    free(new_rp);
}

void fem_csr_matvec(const FemSparseCSR *A, const double *x, double *y,
                     double alpha, double beta)
{
    if (!A || !x || !y) return;

    /* y = beta * y first */
    if (beta != 1.0) {
        for (int i = 0; i < A->n; i++) y[i] *= beta;
    }

    /* y += alpha * A * x */
    for (int i = 0; i < A->n; i++) {
        double sum = 0.0;
        for (int k = A->row_ptr[i]; k < A->row_ptr[i+1]; k++) {
            sum += A->val[k] * x[A->col_idx[k]];
        }
        y[i] += alpha * sum;
    }
}

void fem_csr_print(const FemSparseCSR *A, int max_show)
{
    if (!A) return;
    int n = (A->n < max_show) ? A->n : max_show;
    printf("CSR Matrix: %d x %d, nnz=%d\n", A->n, A->n, A->nnz);
    for (int i = 0; i < n; i++) {
        printf("Row %3d: ", i);
        for (int k = A->row_ptr[i]; k < A->row_ptr[i+1]; k++) {
            printf("(%d, %.3g) ", A->col_idx[k], A->val[k]);
        }
        printf("\n");
    }
}

/* ============ Assembly Context ============ */

FemAssembly* fem_assembly_create(const FemMesh *mesh, int dof_per_node)
{
    if (!mesh || dof_per_node < 1) return NULL;

    FemAssembly *ctx = (FemAssembly*)calloc(1, sizeof(FemAssembly));
    if (!ctx) return NULL;

    int n_dof = mesh->num_nodes * dof_per_node;
    ctx->n_dof = n_dof;

    /* Estimate nonzeros: for 2D Helmholtz with linear elements,
     * each node connects to ~7 neighbors (bandwidth). */
    int est_nnz = n_dof * 10;
    if (est_nnz < 100) est_nnz = 100;

    ctx->K = fem_csr_create(n_dof, est_nnz);
    ctx->M = fem_csr_create(n_dof, est_nnz);
    ctx->b = (double*)calloc(n_dof, sizeof(double));
    ctx->u = (double*)calloc(n_dof, sizeof(double));

    if (!ctx->K || !ctx->M || !ctx->b || !ctx->u) {
        fem_assembly_destroy(ctx);
        return NULL;
    }

    return ctx;
}

void fem_assembly_destroy(FemAssembly *ctx)
{
    if (!ctx) return;
    fem_csr_destroy(ctx->K);
    fem_csr_destroy(ctx->M);
    free(ctx->b);
    free(ctx->u);
    free(ctx);
}

int fem_assemble_helmholtz_2d(FemAssembly *ctx, const FemMesh *mesh, double k0)
{
    if (!ctx || !mesh || mesh->dim != 2) return -1;

    /* Clear matrices */
    fem_csr_zero(ctx->K);
    fem_csr_zero(ctx->M);

    for (int e = 0; e < mesh->num_elements; e++) {
        FemElement *el = &mesh->elements[e];
        int n_nodes = el->num_nodes;
        if (n_nodes < 3) continue;

        double nodes_x[8], nodes_y[8];
        for (int i = 0; i < n_nodes; i++) {
            nodes_x[i] = mesh->nodes[el->nodes[i]].x[0];
            nodes_y[i] = mesh->nodes[el->nodes[i]].x[1];
        }

        double Ke[64], Me[64]; /* max 8x8 */
        fem_elem_stiffness_helmholtz_2d(nodes_x, nodes_y, k0, el->epsilon_r,
                                         el->type, Ke, n_nodes);
        fem_elem_mass_matrix_2d(nodes_x, nodes_y, el->type, Me, n_nodes);

        /* Scatter Ke and Me into global K and M */
        for (int i = 0; i < n_nodes; i++) {
            int gi = el->nodes[i]; /* global DOF index */
            for (int j = 0; j < n_nodes; j++) {
                int gj = el->nodes[j];
                fem_csr_add(ctx->K, gi, gj, Ke[i * n_nodes + j]);
                fem_csr_add(ctx->M, gi, gj, Me[i * n_nodes + j]);
            }
        }
    }

    /* Finalize CSR format */
    fem_csr_finalize(ctx->K);
    fem_csr_finalize(ctx->M);

    return 0;
}

void fem_apply_dirichlet_bc(FemAssembly *ctx, const double *bc_mask,
                             const double *bc_values)
{
    if (!ctx || !bc_mask) return;
    int n = ctx->n_dof;

    for (int i = 0; i < n; i++) {
        if (bc_mask[i] != 0.0) {
            /* Subtract column contributions from RHS: b_j -= K_ji * g_i */
            double g_i = bc_values ? bc_values[i] : 0.0;

            /* Scan K and M columns */
            for (int row = 0; row < n; row++) {
                if (row != i) {
                    for (int k = ctx->K->row_ptr[row]; k < ctx->K->row_ptr[row+1]; k++) {
                        if (ctx->K->col_idx[k] == i) {
                            ctx->b[row] -= ctx->K->val[k] * g_i;
                        }
                    }
                }
            }

            /* Set diagonal to 1, RHS to g_i */
            for (int k = ctx->K->row_ptr[i]; k < ctx->K->row_ptr[i+1]; k++) {
                ctx->K->val[k] = 0.0;
            }
            fem_csr_add(ctx->K, i, i, 1.0);
            ctx->b[i] = g_i;
            if (bc_values) ctx->u[i] = g_i;
        }
    }
}

void fem_apply_neumann_bc_2d(FemAssembly *ctx, const FemMesh *mesh,
                              const int *bc_edges, const double *bc_values,
                              int n_bc_edges)
{
    if (!ctx || !mesh || !bc_edges || !bc_values || n_bc_edges <= 0) return;

    /* For 2D, Neumann boundary is a set of boundary edges.
     * ∫_Γ g * N_i dΓ is approximated with 1D Gauss quadrature on each edge.
     *
     * For a boundary edge connecting nodes n0, n1 with length L:
     *   b_n0 += g * L/2
     *   b_n1 += g * L/2
     * (trapezoidal approximation: ∫ N_i ds = L/2 for each endpoint node)
     */

    for (int be = 0; be < n_bc_edges; be++) {
        int eidx = bc_edges[be];
        if (eidx >= mesh->num_edges) continue;

        FemEdge *edge = &mesh->edges[eidx];
        int n0 = edge->nodes[0];
        int n1 = edge->nodes[1];
        double g = bc_values[be];
        double L = edge->length;
        if (L <= 0.0) {
            /* Compute length on the fly */
            double dx = mesh->nodes[n0].x[0] - mesh->nodes[n1].x[0];
            double dy = mesh->nodes[n0].x[1] - mesh->nodes[n1].x[1];
            L = sqrt(dx*dx + dy*dy);
        }
        double contrib = 0.5 * g * L;
        ctx->b[n0] += contrib;
        ctx->b[n1] += contrib;
    }
}

int fem_rhs_point_source_2d(FemAssembly *ctx, const FemMesh *mesh,
                             double xs, double ys, double Js)
{
    if (!ctx || !mesh) return -1;

    /* Find element containing (xs, ys) and evaluate shape functions */
    for (int e = 0; e < mesh->num_elements; e++) {
        FemElement *el = &mesh->elements[e];
        if (el->type != FEM_ELEM_TRI3) continue;
        if (el->num_nodes < 3) continue;

        /* Solve for barycentric coordinates using signed area method.
         * D = 2*area_of_triangle
         * L1 = area(P0,P,P2) / area(P0,P1,P2)
         * L2 = area(P0,P1,P) / area(P0,P1,P2)
         * L0 = 1 - L1 - L2
         */
        double x0 = mesh->nodes[el->nodes[0]].x[0];
        double y0 = mesh->nodes[el->nodes[0]].x[1];
        double x1 = mesh->nodes[el->nodes[1]].x[0];
        double y1 = mesh->nodes[el->nodes[1]].x[1];
        double x2 = mesh->nodes[el->nodes[2]].x[0];
        double y2 = mesh->nodes[el->nodes[2]].x[1];

        double dx1 = x1 - x0, dy1 = y1 - y0;
        double dx2 = x2 - x0, dy2 = y2 - y0;
        double D = dx1 * dy2 - dy1 * dx2;
        if (fabs(D) < 1e-15) continue;

        double dx = xs - x0, dy = ys - y0;
        double L1 = (dx * dy2 - dy * dx2) / D;
        double L2 = (dx1 * dy - dy1 * dx) / D;
        double L0 = 1.0 - L1 - L2;

        /* Check if point is inside element */
        if (L0 >= -1e-12 && L1 >= -1e-12 && L2 >= -1e-12) {
            /* b_i += N_i(L0,L1,L2) * J_s */
            ctx->b[el->nodes[0]] += L0 * Js;
            ctx->b[el->nodes[1]] += L1 * Js;
            ctx->b[el->nodes[2]] += L2 * Js;
            return 0;
        }
    }

    /* Point source not found inside any element */
    return -1;
}