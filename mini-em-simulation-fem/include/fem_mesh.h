/**
 * fem_mesh.h - Finite Element Mesh Data Structures
 *
 * Defines the fundamental topological and geometric entities for FEM:
 * nodes, edges, faces, and elements in 2D/3D meshes.
 *
 * Level: L1 (Definitions) -- core data types for discretization
 * Reference: Jin, "The Finite Element Method in Electromagnetics", 3rd ed., Ch.2
 *            Zienkiewicz & Taylor, "The Finite Element Method", 7th ed., Ch.3
 *
 * Course alignment:
 *  - MIT 6.630 EM Waves: finite element discretization
 *  - ETH 227-0455 EM: Whitney elements
 *  - Berkeley EE117 EM: numerical methods for fields
 */

#ifndef FEM_MESH_H
#define FEM_MESH_H

#include <stdint.h>
#include <stddef.h>
#include <math.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ---------- Constants ---------- */
#define FEM_MAX_DIM 3
#define FEM_MAX_NODES_PER_ELEM 8
#define FEM_MAX_EDGES_PER_ELEM 12
#define FEM_MAX_FACES_PER_ELEM 6
#define FEM_MAX_NEIGHBORS 6

/* ---------- Element Type Enumeration ---------- */
/**
 * FEM element topology types.
 *
 * For electromagnetic problems, edge elements (Whitney forms) are preferred
 * because they eliminate spurious modes in eigenvalue analysis.
 *
 * Reference: Bossavit, "Computational Electromagnetism", Academic Press, 1998.
 */
typedef enum {
    FEM_ELEM_NODE            = 0,
    FEM_ELEM_LINE2           = 1,
    FEM_ELEM_LINE3           = 2,
    FEM_ELEM_TRI3            = 10,
    FEM_ELEM_TRI6            = 11,
    FEM_ELEM_QUAD4           = 20,
    FEM_ELEM_QUAD8           = 21,
    FEM_ELEM_QUAD9           = 22,
    FEM_ELEM_TET4            = 30,
    FEM_ELEM_TET10           = 31,
    FEM_ELEM_HEX8            = 40,
    FEM_ELEM_HEX20           = 41,
    FEM_ELEM_HEX27           = 42,
    FEM_ELEM_WEDGE6          = 50,
    FEM_ELEM_PYRAMID5        = 60,
    FEM_ELEM_EDGE4           = 100,
    FEM_ELEM_EDGE6           = 101,
} FemElementType;

typedef enum {
    FEM_BASIS_SCALAR_LAGRANGE = 0,
    FEM_BASIS_VECTOR_WHITNEY  = 1,
    FEM_BASIS_HIERARCHICAL    = 2,
} FemBasisType;

typedef enum {
    FEM_BC_NONE          = 0,
    FEM_BC_PEC           = 1,
    FEM_BC_PMC           = 2,
    FEM_BC_IMPEDANCE     = 3,
    FEM_BC_RADIATION_1ST = 4,
    FEM_BC_RADIATION_2ND = 5,
    FEM_BC_PML           = 6,
    FEM_BC_PERIODIC      = 7,
    FEM_BC_PORT          = 8,
} FemBoundaryType;

typedef struct {
    double x[FEM_MAX_DIM];
} FemNode;

typedef struct {
    int32_t nodes[2];
    int32_t element;
    int32_t local_index;
    int32_t orientation;
    double length;
} FemEdge;

typedef struct {
    int32_t nodes[4];
    int32_t num_nodes;
    int32_t elements[2];
    int32_t bc_type;
    double area;
    double length;
    double normal[FEM_MAX_DIM];
} FemFace;

typedef struct {
    FemElementType type;
    int32_t nodes[FEM_MAX_NODES_PER_ELEM];
    int32_t num_nodes;
    int32_t edges[FEM_MAX_EDGES_PER_ELEM];
    int32_t num_edges;
    int32_t faces[FEM_MAX_FACES_PER_ELEM];
    int32_t num_faces;
    int32_t material_id;
    int32_t region_id;
    double epsilon_r;
    double mu_r;
    double sigma;
    double jacobian_det;
    double quality_metric;
} FemElement;

typedef struct {
    int32_t id;
    double epsilon_r;
    double mu_r;
    double sigma_e;
    double sigma_m;
    double tan_delta;
    char label[32];
} FemMaterial;

typedef struct {
    int32_t dim;
    int32_t num_nodes;
    int32_t num_edges;
    int32_t num_faces;
    int32_t num_elements;
    int32_t num_materials;
    int32_t num_boundaries;
    FemNode     *nodes;
    FemEdge     *edges;
    FemFace     *faces;
    FemElement  *elements;
    FemMaterial *materials;
    double xmin, xmax, ymin, ymax, zmin, zmax;
    double h_min, h_max, h_avg, total_volume;
} FemMesh;

FemMesh* fem_mesh_create(int dim, int max_nodes, int max_elements);
void fem_mesh_destroy(FemMesh *mesh);
int fem_mesh_generate_rect2d(FemMesh *mesh,
                              double x0, double x1, double y0, double y1,
                              int nx, int ny, int use_quads);
int fem_mesh_generate_box3d(FemMesh *mesh,
                             double x0, double x1, double y0, double y1,
                             double z0, double z1, int nx, int ny, int nz);
void fem_mesh_compute_edge_lengths(FemMesh *mesh);
void fem_mesh_compute_quality(FemMesh *mesh);
int fem_mesh_refine_uniform(FemMesh *mesh);
int fem_mesh_add_material(FemMesh *mesh, const FemMaterial *mat);
int fem_mesh_set_material_region(FemMesh *mesh,
                                  double x0, double x1, double y0, double y1,
                                  double z0, double z1, int material_id);
int fem_mesh_mark_boundary(FemMesh *mesh,
                            double x0, double x1, double y0, double y1,
                            double z0, double z1, FemBoundaryType bc_type);
int fem_element_node_count(FemElementType type);
int fem_element_edge_count(FemElementType type);
int fem_element_face_count(FemElementType type);
void fem_mesh_print_stats(const FemMesh *mesh);

#endif /* FEM_MESH_H */