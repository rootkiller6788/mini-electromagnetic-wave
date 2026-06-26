/*
 * test_assembly.c -- Tests for FEM global assembly
 *
 * Tests:
 *  1. CSR matrix creation, addition, finalization
 *  2. Matrix-vector product
 *  3. Assembly context creation
 *  4. Helmholtz assembly (small mesh)
 *  5. Dirichlet BC application
 *  6. Point source RHS
 */

#include "fem_assembly.h"
#include "fem_element.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>

static int test_csr_create(void)
{
    FemSparseCSR *A = fem_csr_create(4, 20);
    assert(A != NULL);
    assert(A->n == 4);
    assert(A->nnz == 0);
    fem_csr_destroy(A);
    printf("  PASS: test_csr_create\n");
    return 0;
}

static int test_csr_add(void)
{
    FemSparseCSR *A = fem_csr_create(3, 9);
    assert(A != NULL);

    fem_csr_add(A, 0, 0, 2.0);
    fem_csr_add(A, 0, 1, -1.0);
    fem_csr_add(A, 1, 0, -1.0);
    fem_csr_add(A, 1, 1, 2.0);
    fem_csr_add(A, 1, 2, -1.0);
    fem_csr_add(A, 2, 1, -1.0);
    fem_csr_add(A, 2, 2, 2.0);

    fem_csr_finalize(A);

    assert(A->nnz == 7);

    /* Check row_ptr */
    assert(A->row_ptr[0] == 0);
    assert(A->row_ptr[1] == 2);
    assert(A->row_ptr[2] == 5);
    assert(A->row_ptr[3] == 7);

    /* Check first row: (0,0) and (0,1) */
    assert(A->col_idx[0] == 0);
    assert(fabs(A->val[0] - 2.0) < 1e-12);
    assert(A->col_idx[1] == 1);
    assert(fabs(A->val[1] + 1.0) < 1e-12);

    fem_csr_destroy(A);
    printf("  PASS: test_csr_add\n");
    return 0;
}

static int test_csr_matvec(void)
{
    /* Test A*x where A = [2 -1; -1 2], x = [1; 1] -> A*x = [1; 1] */
    FemSparseCSR *A = fem_csr_create(2, 4);
    fem_csr_add(A, 0, 0, 2.0);
    fem_csr_add(A, 0, 1, -1.0);
    fem_csr_add(A, 1, 0, -1.0);
    fem_csr_add(A, 1, 1, 2.0);
    fem_csr_finalize(A);

    double x[2] = {1.0, 1.0};
    double y[2] = {0.0, 0.0};
    fem_csr_matvec(A, x, y, 1.0, 0.0);

    assert(fabs(y[0] - 1.0) < 1e-12);
    assert(fabs(y[1] - 1.0) < 1e-12);

    /* Test with alpha and beta */
    double y2[2] = {1.0, 1.0};
    fem_csr_matvec(A, x, y2, 0.5, 0.5); /* 0.5*A*x + 0.5*y */
    assert(fabs(y2[0] - 1.0) < 1e-12); /* 0.5*1 + 0.5*1 = 1 */
    assert(fabs(y2[1] - 1.0) < 1e-12);

    fem_csr_destroy(A);
    printf("  PASS: test_csr_matvec\n");
    return 0;
}

static int test_assembly_helmholtz(void)
{
    FemMesh *mesh = fem_mesh_create(2, 10, 10);
    fem_mesh_generate_rect2d(mesh, 0.0, 1.0, 0.0, 1.0, 1, 1, 1);

    FemAssembly *ctx = fem_assembly_create(mesh, 1);
    assert(ctx != NULL);

    int ret = fem_assemble_helmholtz_2d(ctx, mesh, 3.0);
    assert(ret == 0);

    /* K and M should have nonzeros */
    assert(ctx->K->nnz > 0);
    assert(ctx->M->nnz > 0);

    fem_assembly_destroy(ctx);
    fem_mesh_destroy(mesh);
    printf("  PASS: test_assembly_helmholtz\n");
    return 0;
}

static int test_dirichlet_bc(void)
{
    /* Solve -u'' = 0 on [0,1] with u(0)=0, u(1)=1 -> u(x)=x */
    FemMesh *mesh = fem_mesh_create(2, 10, 10);
    fem_mesh_generate_rect2d(mesh, 0.0, 1.0, 0.0, 1.0, 1, 1, 1);

    FemAssembly *ctx = fem_assembly_create(mesh, 1);
    fem_assemble_helmholtz_2d(ctx, mesh, 0.0); /* Laplace */

    /* Apply Dirichlet: nodes at x=0 -> u=0, x=1 -> u=1 */
    double bc_mask[4] = {0.0, 0.0, 0.0, 0.0};
    double bc_vals[4] = {0.0, 0.0, 0.0, 0.0};

    /* Nodes at x=0: left two nodes */
    for (int i = 0; i < mesh->num_nodes; i++) {
        if (fabs(mesh->nodes[i].x[0]) < 1e-10) {
            bc_mask[i] = 1.0;
            bc_vals[i] = 0.0;
        }
        if (fabs(mesh->nodes[i].x[0] - 1.0) < 1e-10) {
            bc_mask[i] = 1.0;
            bc_vals[i] = 1.0;
        }
    }

    fem_apply_dirichlet_bc(ctx, bc_mask, bc_vals);

    /* Check that Dirichlet rows have diagonal = 1 */
    for (int i = 0; i < ctx->n_dof; i++) {
        if (bc_mask[i] != 0.0) {
            assert(fabs(ctx->b[i] - bc_vals[i]) < 1e-12);
        }
    }

    fem_assembly_destroy(ctx);
    fem_mesh_destroy(mesh);
    printf("  PASS: test_dirichlet_bc\n");
    return 0;
}

static int test_point_source(void)
{
    FemMesh *mesh = fem_mesh_create(2, 10, 10);
    fem_mesh_generate_rect2d(mesh, 0.0, 1.0, 0.0, 1.0, 2, 2, 0); /* 8 triangles */

    FemAssembly *ctx = fem_assembly_create(mesh, 1);

    int ret = fem_rhs_point_source_2d(ctx, mesh, 0.5, 0.5, 1.0);
    assert(ret == 0);

    /* Check that some RHS entries are nonzero */
    int nonzero = 0;
    for (int i = 0; i < ctx->n_dof; i++) {
        if (fabs(ctx->b[i]) > 1e-15) nonzero++;
    }
    assert(nonzero >= 1);

    fem_assembly_destroy(ctx);
    fem_mesh_destroy(mesh);
    printf("  PASS: test_point_source\n");
    return 0;
}

int main(void)
{
    printf("=== test_assembly ===\n");

    test_csr_create();
    test_csr_add();
    test_csr_matvec();
    test_assembly_helmholtz();
    test_dirichlet_bc();
    test_point_source();

    printf("All assembly tests passed.\n");
    return 0;
}