/**
 * fem_assembly.h - Global Finite Element Assembly
 *
 * Implements sparse matrix assembly from element matrices,
 * boundary condition imposition, and right-hand side vector construction.
 *
 * Level: L5 (Algorithms/Methods) - matrix assembly algorithm
 * Reference: Jin, "FEM in EM", Ch.3 "Assembly and Boundary Conditions"
 *            Saad, "Iterative Methods for Sparse Linear Systems", 2e, Ch.3
 *
 * Course alignment:
 *   - MIT 6.630: global matrix assembly and imposition of BCs
 *   - UMich EECS 411: full-wave FEM assembly
 *   - Georgia Tech ECE 6350: sparse FEM for EM
 */

#ifndef FEM_ASSEMBLY_H
#define FEM_ASSEMBLY_H

#include "fem_mesh.h"
#include <stdint.h>

/* ---------- Sparse Matrix: Compressed Sparse Row (CSR) Format ---------- */
/**
 * CSR is the standard sparse storage for FEM.
 *
 * For a matrix A of size n×n with nnz nonzeros:
 *   val[k]      = A(i, j) value for the k-th nonzero
 *   col_idx[k]  = column index j
 *   row_ptr[i]  = start index in val[] for row i
 *   row_ptr[n]  = total number of nonzeros (nnz)
 *
 * Memory: ~ nnz * (sizeof(double) + sizeof(int)) + (n+1)*sizeof(int)
 * Reference: Saad, Sec 3.4 "Compressed Sparse Row"
 */
typedef struct {
    int     n;          /**< matrix dimension */
    int     nnz;        /**< number of nonzeros */
    int     max_nnz;    /**< allocated capacity */
    int    *row_ptr;    /**< size n+1 */
    int    *col_idx;    /**< size max_nnz */
    double *val;        /**< size max_nnz */
} FemSparseCSR;

/** Allocate a CSR matrix.
 *  @param n       matrix dimension
 *  @param capacity estimated nonzero capacity
 *  @return allocated matrix, or NULL
 */
FemSparseCSR* fem_csr_create(int n, int capacity);

/** Deallocate CSR matrix.
 *  @param A  matrix to destroy
 */
void fem_csr_destroy(FemSparseCSR *A);

/** Set all entries of a CSR matrix to zero.
 *  Resets row_ptr and clears stored values.
 *  @param A  the matrix
 */
void fem_csr_zero(FemSparseCSR *A);

/** Add a value to position (i,j) in a CSR matrix.
 *  If the position already exists, adds to it. Otherwise, creates a new entry.
 *  @param A    the matrix
 *  @param i    row index (0 <= i < n)
 *  @param j    column index (0 <= j < n)
 *  @param val  value to add
 *  @return 0 on success, -1 on overflow
 */
int fem_csr_add(FemSparseCSR *A, int i, int j, double val);

/** Finalize CSR matrix after all additions.
 *  Sorts column indices and compacts storage.
 *  @param A  the matrix
 */
void fem_csr_finalize(FemSparseCSR *A);

/** Matrix-vector product: y = alpha * A * x + beta * y.
 *  @param A      CSR matrix
 *  @param x      input vector (length A->n)
 *  @param y      output vector (length A->n)
 *  @param alpha  scalar multiplier for A*x
 *  @param beta   scalar multiplier for y (on input: existing y)
 */
void fem_csr_matvec(const FemSparseCSR *A, const double *x, double *y,
                     double alpha, double beta);

/** Print CSR matrix nonzeros to stdout (for debugging small matrices).
 *  @param A       the matrix
 *  @param max_show max rows to display
 */
void fem_csr_print(const FemSparseCSR *A, int max_show);

/* ---------- Assembly Context ---------- */
/**
 * Assembly context holds the global system matrices and vector.
 * For frequency-domain FEM, the system is:
 *   [K - k0^2 * M] * u = b
 * where K is the stiffness matrix, M is the mass matrix, and b is
 * the excitation/forcing vector.
 */
typedef struct {
    FemSparseCSR *K;    /**< global stiffness matrix  */
    FemSparseCSR *M;    /**< global mass matrix       */
    double       *b;    /**< right-hand side vector    */
    double       *u;    /**< solution vector           */
    int           n_dof; /**< total degrees of freedom  */
} FemAssembly;

/** Allocate assembly context for a mesh.
 *  @param mesh          FEM mesh
 *  @param dof_per_node  DOFs per node (for E-field: dim; for scalar: 1)
 *  @return allocated assembly, or NULL
 */
FemAssembly* fem_assembly_create(const FemMesh *mesh, int dof_per_node);

/** Deallocate assembly context.
 *  @param ctx  assembly to free
 */
void fem_assembly_destroy(FemAssembly *ctx);

/**
 * Assemble the global stiffness and mass matrices for the 2D scalar
 * Helmholtz equation on the given mesh:
 *
 *   K_ij = ∫_Ω ∇N_i · ∇N_j dΩ
 *   M_ij = ∫_Ω ε_r N_i N_j dΩ
 *
 * This is the core FEM assembly loop. For each element e:
 *   1. Compute element matrices Ke, Me via fem_elem_stiffness_helmholtz_2d()
 *   2. Map local DOFs to global DOFs via element node connectivity
 *   3. Add (scatter) into global K and M
 *
 * @param ctx     assembly context
 * @param mesh    FEM mesh
 * @param k0      free-space wavenumber
 *
 * Reference: Jin, FEM in EM, Algorithm 3.1 "Global Assembly"
 */
int fem_assemble_helmholtz_2d(FemAssembly *ctx, const FemMesh *mesh, double k0);

/**
 * Apply Dirichlet (essential) boundary conditions.
 * For node i with prescribed value u_i = g_i:
 *   - Zero row i, set A(i,i) = 1
 *   - Set b(i) = g_i (after subtracting column contributions)
 *
 * @param ctx         assembly context
 * @param mesh        FEM mesh
 * @param bc_mask     array[n_dof], 1 = Dirichlet node, 0 = free node
 * @param bc_values   array[n_dof], prescribed values at Dirichlet nodes
 *
 * Reference: Hughes, "The Finite Element Method", Sec 3.7
 */
void fem_apply_dirichlet_bc(FemAssembly *ctx, const double *bc_mask,
                             const double *bc_values);

/**
 * Apply Neumann/natural boundary conditions to the RHS.
 * For a boundary integral: b_i += ∫_Γ g * N_i dΓ
 *
 * For the 2D Helmholtz equation, Neumann BC on a boundary edge:
 *   b_i += Σ_edges ∫_edge N_i(s) * g(s) ds
 *
 * @param ctx         assembly context
 * @param mesh        FEM mesh
 * @param bc_edges    array of edge indices on the Neumann boundary
 * @param bc_values   prescribed normal derivative values per edge
 * @param n_bc_edges  number of Neumann edges
 */
void fem_apply_neumann_bc_2d(FemAssembly *ctx, const FemMesh *mesh,
                              const int *bc_edges, const double *bc_values,
                              int n_bc_edges);

/**
 * Compute the RHS forcing vector for a point source at (x_s, y_s):
 *   b_i = N_i(x_s, y_s) * J_s
 * where J_s is the source current density (for TM_z case).
 *
 * @param ctx    assembly context
 * @param mesh   FEM mesh
 * @param xs,ys  source location
 * @param Js     source current amplitude
 * @return 0 on success
 */
int fem_rhs_point_source_2d(FemAssembly *ctx, const FemMesh *mesh,
                             double xs, double ys, double Js);

#endif /* FEM_ASSEMBLY_H */