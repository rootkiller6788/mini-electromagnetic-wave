/*
 * test_mesh.c -- Unit tests for FEM mesh generation and manipulation
 *
 * Tests:
 *  1. Mesh creation and destruction
 *  2. 2D rectangular structured mesh (triangles)
 *  3. 2D rectangular structured mesh (quadrilaterals)
 *  4. 3D box mesh
 *  5. Element quality computation
 *  6. Uniform mesh refinement
 *  7. Material region assignment
 *  8. Element type counting functions
 */

#include "fem_mesh.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>

static int test_create_destroy(void)
{
    FemMesh *mesh = fem_mesh_create(2, 100, 200);
    assert(mesh != NULL);
    assert(mesh->dim == 2);
    assert(mesh->num_nodes == 0);
    assert(mesh->num_elements == 0);
    fem_mesh_destroy(mesh);
    printf("  PASS: test_create_destroy\n");
    return 0;
}

static int test_rect2d_tri(void)
{
    FemMesh *mesh = fem_mesh_create(2, 100, 100);
    assert(mesh != NULL);

    int ret = fem_mesh_generate_rect2d(mesh, 0.0, 1.0, 0.0, 0.5, 4, 2, 0);
    assert(ret == 0);

    /* 4x2 quads split into 2 triangles each = 16 triangles */
    assert(mesh->num_elements == 16);
    /* 5x3 = 15 nodes */
    assert(mesh->num_nodes == 15);

    /* Check first triangle nodes */
    assert(mesh->elements[0].type == FEM_ELEM_TRI3);
    assert(mesh->elements[0].num_nodes == 3);

    /* Check bounding box */
    assert(fabs(mesh->xmin - 0.0) < 1e-10);
    assert(fabs(mesh->xmax - 1.0) < 1e-10);
    assert(fabs(mesh->ymin - 0.0) < 1e-10);
    assert(fabs(mesh->ymax - 0.5) < 1e-10);

    fem_mesh_destroy(mesh);
    printf("  PASS: test_rect2d_tri\n");
    return 0;
}

static int test_rect2d_quad(void)
{
    FemMesh *mesh = fem_mesh_create(2, 100, 100);
    int ret = fem_mesh_generate_rect2d(mesh, -1.0, 1.0, -1.0, 1.0, 3, 3, 1);
    assert(ret == 0);

    /* 3x3 = 9 quads */
    assert(mesh->num_elements == 9);
    /* 4x4 = 16 nodes */
    assert(mesh->num_nodes == 16);

    assert(mesh->elements[0].type == FEM_ELEM_QUAD4);
    assert(mesh->elements[0].num_nodes == 4);

    fem_mesh_destroy(mesh);
    printf("  PASS: test_rect2d_quad\n");
    return 0;
}

static int test_box3d(void)
{
    FemMesh *mesh = fem_mesh_create(3, 200, 200);
    int ret = fem_mesh_generate_box3d(mesh, 0.0, 1.0, 0.0, 1.0, 0.0, 2.0, 2, 2, 4);
    assert(ret == 0);

    /* 2*2*4 = 16 hexahedra */
    assert(mesh->num_elements == 16);
    /* 3*3*5 = 45 nodes */
    assert(mesh->num_nodes == 45);

    assert(mesh->elements[0].type == FEM_ELEM_HEX8);
    assert(mesh->elements[0].num_nodes == 8);

    fem_mesh_destroy(mesh);
    printf("  PASS: test_box3d\n");
    return 0;
}

static int test_quality(void)
{
    FemMesh *mesh = fem_mesh_create(2, 100, 100);
    fem_mesh_generate_rect2d(mesh, 0.0, 1.0, 0.0, 1.0, 1, 1, 0);
    fem_mesh_compute_quality(mesh);

    /* Perfect square split into 2 right triangles: quality should be > 0 */
    for (int e = 0; e < mesh->num_elements; e++) {
        assert(mesh->elements[e].quality_metric > 0.0);
        assert(mesh->elements[e].quality_metric <= 1.0);
    }

    fem_mesh_destroy(mesh);
    printf("  PASS: test_quality\n");
    return 0;
}

static int test_refine(void)
{
    FemMesh *mesh = fem_mesh_create(2, 200, 200);
    fem_mesh_generate_rect2d(mesh, 0.0, 1.0, 0.0, 1.0, 2, 2, 0);

    int old_n_elem = mesh->num_elements;
    int old_n_nodes = mesh->num_nodes;

    int ret = fem_mesh_refine_uniform(mesh);
    assert(ret == 0);
    assert(mesh->num_elements == 4 * old_n_elem);
    assert(mesh->num_nodes > old_n_nodes);

    /* h should halve */
    double old_h = 0.5; /* nx=2 on [0,1] */
    assert(fabs(mesh->h_avg - old_h / 2.0) < 1e-10);

    fem_mesh_destroy(mesh);
    printf("  PASS: test_refine\n");
    return 0;
}

static int test_material_region(void)
{
    FemMesh *mesh = fem_mesh_create(2, 100, 100);
    fem_mesh_generate_rect2d(mesh, -1.0, 1.0, -1.0, 1.0, 4, 4, 1);

    FemMaterial mat;
    mat.id = 0;
    mat.epsilon_r = 4.5;
    mat.mu_r = 1.0;
    mat.sigma_e = 0.02;
    mat.sigma_m = 0.0;
    mat.tan_delta = 0.001;
    snprintf(mat.label, sizeof(mat.label), "Silicon");

    int mat_id = fem_mesh_add_material(mesh, &mat);
    assert(mat_id >= 0);

    int count = fem_mesh_set_material_region(mesh, -0.5, 0.5, -0.5, 0.5, -1.0, 1.0, mat_id);
    assert(count > 0);

    /* Verify that elements inside the region have the correct material */
    for (int e = 0; e < mesh->num_elements; e++) {
        double cx = 0.0, cy = 0.0;
        for (int i = 0; i < mesh->elements[e].num_nodes; i++) {
            cx += mesh->nodes[mesh->elements[e].nodes[i]].x[0];
            cy += mesh->nodes[mesh->elements[e].nodes[i]].x[1];
        }
        cx /= mesh->elements[e].num_nodes;
        cy /= mesh->elements[e].num_nodes;

        if (cx > -0.5 && cx < 0.5 && cy > -0.5 && cy < 0.5) {
            assert(mesh->elements[e].material_id == mat_id);
        }
    }

    fem_mesh_destroy(mesh);
    printf("  PASS: test_material_region\n");
    return 0;
}

static int test_element_counts(void)
{
    assert(fem_element_node_count(FEM_ELEM_TRI3) == 3);
    assert(fem_element_node_count(FEM_ELEM_TRI6) == 6);
    assert(fem_element_node_count(FEM_ELEM_QUAD4) == 4);
    assert(fem_element_node_count(FEM_ELEM_TET4) == 4);
    assert(fem_element_node_count(FEM_ELEM_HEX8) == 8);
    assert(fem_element_node_count(FEM_ELEM_WEDGE6) == 6);

    assert(fem_element_edge_count(FEM_ELEM_TRI3) == 3);
    assert(fem_element_edge_count(FEM_ELEM_QUAD4) == 4);
    assert(fem_element_edge_count(FEM_ELEM_TET4) == 6);
    assert(fem_element_edge_count(FEM_ELEM_HEX8) == 12);
    assert(fem_element_edge_count(FEM_ELEM_WEDGE6) == 9);

    assert(fem_element_face_count(FEM_ELEM_TET4) == 4);
    assert(fem_element_face_count(FEM_ELEM_HEX8) == 6);
    assert(fem_element_face_count(FEM_ELEM_WEDGE6) == 5);

    printf("  PASS: test_element_counts\n");
    return 0;
}

int main(void)
{
    printf("=== test_mesh ===\n");

    test_create_destroy();
    test_rect2d_tri();
    test_rect2d_quad();
    test_box3d();
    test_quality();
    test_refine();
    test_material_region();
    test_element_counts();

    printf("All mesh tests passed.\n");
    return 0;
}
