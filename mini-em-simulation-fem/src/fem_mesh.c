/**
 * fem_mesh.c - Finite Element Mesh Implementation
 */

#include "fem_mesh.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

FemMesh* fem_mesh_create(int dim, int max_nodes, int max_elements)
{
    if (dim < 1 || dim > FEM_MAX_DIM || max_nodes < 1 || max_elements < 1)
        return NULL;

    FemMesh *mesh = (FemMesh*)calloc(1, sizeof(FemMesh));
    if (!mesh) return NULL;

    mesh->dim = dim;
    mesh->num_nodes = 0;
    mesh->num_edges = 0;
    mesh->num_faces = 0;
    mesh->num_elements = 0;
    mesh->num_materials = 0;
    mesh->num_boundaries = 0;

    mesh->nodes = (FemNode*)calloc(max_nodes, sizeof(FemNode));
    mesh->elements = (FemElement*)calloc(max_elements, sizeof(FemElement));
    mesh->edges = (FemEdge*)calloc(max_nodes * 2, sizeof(FemEdge));
    mesh->faces = (FemFace*)calloc(max_nodes, sizeof(FemFace));
    mesh->materials = (FemMaterial*)calloc(16, sizeof(FemMaterial));

    if (!mesh->nodes || !mesh->elements || !mesh->edges || !mesh->faces || !mesh->materials) {
        fem_mesh_destroy(mesh);
        return NULL;
    }

    mesh->xmin = mesh->ymin = mesh->zmin = 0.0;
    mesh->xmax = mesh->ymax = mesh->zmax = 0.0;
    mesh->h_min = mesh->h_max = mesh->h_avg = 0.0;
    mesh->total_volume = 0.0;

    return mesh;
}

void fem_mesh_destroy(FemMesh *mesh)
{
    if (!mesh) return;
    free(mesh->nodes);
    free(mesh->edges);
    free(mesh->faces);
    free(mesh->elements);
    free(mesh->materials);
    free(mesh);
}

int fem_mesh_generate_rect2d(FemMesh *mesh,
                              double x0, double x1, double y0, double y1,
                              int nx, int ny, int use_quads)
{
    if (!mesh || mesh->dim != 2 || nx < 1 || ny < 1)
        return -1;
    if (x0 >= x1 || y0 >= y1)
        return -1;

    int npx = nx + 1;
    int npy = ny + 1;
    int n_nodes = npx * npy;
    double dx = (x1 - x0) / nx;
    double dy = (y1 - y0) / ny;

    mesh->num_nodes = n_nodes;
    mesh->num_elements = use_quads ? nx * ny : 2 * nx * ny;

    /* Generate nodes */
    for (int j = 0; j < npy; j++) {
        for (int i = 0; i < npx; i++) {
            int idx = j * npx + i;
            mesh->nodes[idx].x[0] = x0 + i * dx;
            mesh->nodes[idx].x[1] = y0 + j * dy;
            mesh->nodes[idx].x[2] = 0.0;
        }
    }

    /* Generate elements */
    int eid = 0;
    for (int j = 0; j < ny; j++) {
        for (int i = 0; i < nx; i++) {
            int n0 = j * npx + i;
            int n1 = j * npx + i + 1;
            int n2 = (j + 1) * npx + i;
            int n3 = (j + 1) * npx + i + 1;

            if (use_quads) {
                mesh->elements[eid].type = FEM_ELEM_QUAD4;
                mesh->elements[eid].nodes[0] = n0;
                mesh->elements[eid].nodes[1] = n1;
                mesh->elements[eid].nodes[2] = n3;
                mesh->elements[eid].nodes[3] = n2;
                mesh->elements[eid].num_nodes = 4;
                mesh->elements[eid].material_id = 0;
                mesh->elements[eid].epsilon_r = 1.0;
                mesh->elements[eid].mu_r = 1.0;
                mesh->elements[eid].sigma = 0.0;
                eid++;
            } else {
                /* Split quad into 2 triangles: (n0,n1,n2) and (n1,n3,n2) */
                mesh->elements[eid].type = FEM_ELEM_TRI3;
                mesh->elements[eid].nodes[0] = n0;
                mesh->elements[eid].nodes[1] = n1;
                mesh->elements[eid].nodes[2] = n2;
                mesh->elements[eid].num_nodes = 3;
                mesh->elements[eid].material_id = 0;
                mesh->elements[eid].epsilon_r = 1.0;
                mesh->elements[eid].mu_r = 1.0;
                mesh->elements[eid].sigma = 0.0;
                eid++;

                mesh->elements[eid].type = FEM_ELEM_TRI3;
                mesh->elements[eid].nodes[0] = n1;
                mesh->elements[eid].nodes[1] = n3;
                mesh->elements[eid].nodes[2] = n2;
                mesh->elements[eid].num_nodes = 3;
                mesh->elements[eid].material_id = 0;
                mesh->elements[eid].epsilon_r = 1.0;
                mesh->elements[eid].mu_r = 1.0;
                mesh->elements[eid].sigma = 0.0;
                eid++;
            }
        }
    }

    mesh->xmin = x0; mesh->xmax = x1;
    mesh->ymin = y0; mesh->ymax = y1;
    mesh->total_volume = (x1 - x0) * (y1 - y0);
    mesh->h_min = (dx < dy) ? dx : dy;
    mesh->h_max = (dx > dy) ? dx : dy;
    mesh->h_avg = sqrt(dx * dy);

    return 0;
}

int fem_mesh_generate_box3d(FemMesh *mesh,
                             double x0, double x1, double y0, double y1,
                             double z0, double z1, int nx, int ny, int nz)
{
    if (!mesh || mesh->dim != 3 || nx < 1 || ny < 1 || nz < 1)
        return -1;

    int npx = nx + 1, npy = ny + 1, npz = nz + 1;
    int n_nodes = npx * npy * npz;
    double dx = (x1 - x0) / nx;
    double dy = (y1 - y0) / ny;
    double dz = (z1 - z0) / nz;

    mesh->num_nodes = n_nodes;
    mesh->num_elements = nx * ny * nz;

    for (int k = 0; k < npz; k++) {
        for (int j = 0; j < npy; j++) {
            for (int i = 0; i < npx; i++) {
                int idx = k * npx * npy + j * npx + i;
                mesh->nodes[idx].x[0] = x0 + i * dx;
                mesh->nodes[idx].x[1] = y0 + j * dy;
                mesh->nodes[idx].x[2] = z0 + k * dz;
            }
        }
    }

    int eid = 0;
    for (int k = 0; k < nz; k++) {
        for (int j = 0; j < ny; j++) {
            for (int i = 0; i < nx; i++) {
                int n000 = k * npx * npy + j * npx + i;
                int n100 = n000 + 1;
                int n010 = n000 + npx;
                int n110 = n010 + 1;
                int n001 = n000 + npx * npy;
                int n101 = n001 + 1;
                int n011 = n001 + npx;
                int n111 = n011 + 1;

                FemElement *el = &mesh->elements[eid];
                el->type = FEM_ELEM_HEX8;
                el->nodes[0] = n000; el->nodes[1] = n100;
                el->nodes[2] = n110; el->nodes[3] = n010;
                el->nodes[4] = n001; el->nodes[5] = n101;
                el->nodes[6] = n111; el->nodes[7] = n011;
                el->num_nodes = 8;
                el->material_id = 0;
                el->epsilon_r = 1.0;
                el->mu_r = 1.0;
                el->sigma = 0.0;
                eid++;
            }
        }
    }

    mesh->xmin = x0; mesh->xmax = x1;
    mesh->ymin = y0; mesh->ymax = y1;
    mesh->zmin = z0; mesh->zmax = z1;
    mesh->total_volume = (x1 - x0) * (y1 - y0) * (z1 - z0);
    mesh->h_min = fmin(dx, fmin(dy, dz));
    mesh->h_max = fmax(dx, fmax(dy, dz));
    mesh->h_avg = cbrt(dx * dy * dz);

    return 0;
}

void fem_mesh_compute_edge_lengths(FemMesh *mesh)
{
    if (!mesh || mesh->num_edges == 0) return;

    for (int e = 0; e < mesh->num_edges; e++) {
        FemEdge *edge = &mesh->edges[e];
        int n0 = edge->nodes[0], n1 = edge->nodes[1];
        double dx = mesh->nodes[n0].x[0] - mesh->nodes[n1].x[0];
        double dy = mesh->nodes[n0].x[1] - mesh->nodes[n1].x[1];
        double dz = 0.0;
        if (mesh->dim == 3) {
            dz = mesh->nodes[n0].x[2] - mesh->nodes[n1].x[2];
        }
        edge->length = sqrt(dx * dx + dy * dy + dz * dz);
    }
}

void fem_mesh_compute_quality(FemMesh *mesh)
{
    if (!mesh || mesh->num_elements == 0) return;

    for (int e = 0; e < mesh->num_elements; e++) {
        FemElement *el = &mesh->elements[e];

        if (el->type == FEM_ELEM_TRI3 && el->num_nodes >= 3) {
            /* Triangle quality: 2 * r_inscribed / r_circumscribed */
            double x0 = mesh->nodes[el->nodes[0]].x[0];
            double y0 = mesh->nodes[el->nodes[0]].x[1];
            double x1 = mesh->nodes[el->nodes[1]].x[0];
            double y1 = mesh->nodes[el->nodes[1]].x[1];
            double x2 = mesh->nodes[el->nodes[2]].x[0];
            double y2 = mesh->nodes[el->nodes[2]].x[1];

            double a = sqrt((x1 - x0)*(x1 - x0) + (y1 - y0)*(y1 - y0));
            double b = sqrt((x2 - x1)*(x2 - x1) + (y2 - y1)*(y2 - y1));
            double c = sqrt((x0 - x2)*(x0 - x2) + (y0 - y2)*(y0 - y2));
            double s = (a + b + c) / 2.0;
            double area = sqrt(s * (s - a) * (s - b) * (s - c));

            if (area > 1e-15) {
                double r_in = area / s;
                double r_circum = (a * b * c) / (4.0 * area);
                el->quality_metric = 2.0 * r_in / r_circum;
                if (el->quality_metric > 1.0) el->quality_metric = 1.0;
            } else {
                el->quality_metric = 0.0;
            }
        } else if (el->type == FEM_ELEM_QUAD4 && el->num_nodes >= 4) {
            /* Quadrilateral quality: minimum Jacobian ratio at corners */
            double x[4], y[4];
            for (int i = 0; i < 4; i++) {
                x[i] = mesh->nodes[el->nodes[i]].x[0];
                y[i] = mesh->nodes[el->nodes[i]].x[1];
            }
            double jq = 0.25 * fabs(
                (x[1] - x[0])*(y[3] - y[0]) - (y[1] - y[0])*(x[3] - x[0]) +
                (x[2] - x[1])*(y[0] - y[1]) - (y[2] - y[1])*(x[0] - y[1]) +
                (x[3] - x[2])*(y[1] - y[2]) - (y[3] - y[2])*(x[1] - x[2]) +
                (x[0] - x[3])*(y[2] - y[3]) - (y[0] - y[3])*(x[2] - x[3])
            );
            /* Simplified: Jacobian ratio approximation */
            double diag1 = sqrt((x[2]-x[0])*(x[2]-x[0]) + (y[2]-y[0])*(y[2]-y[0]));
            double diag2 = sqrt((x[3]-x[1])*(x[3]-x[1]) + (y[3]-y[1])*(y[3]-y[1]));
            double avg_diag = 0.5 * (diag1 + diag2);
            if (avg_diag > 1e-15 && jq > 1e-15) {
                el->quality_metric = 4.0 * jq / (avg_diag * avg_diag);
                if (el->quality_metric > 1.0) el->quality_metric = 1.0;
            } else {
                el->quality_metric = 0.0;
            }
        } else {
            /* TET4 quality: 3 * r_in / r_circum */
            if (el->num_nodes >= 4) {
                double xyz[4][3];
                for (int i = 0; i < 4; i++) {
                    xyz[i][0] = mesh->nodes[el->nodes[i]].x[0];
                    xyz[i][1] = mesh->nodes[el->nodes[i]].x[1];
                    xyz[i][2] = mesh->nodes[el->nodes[i]].x[2];
                }
                /* Volume via determinant */
                double v01[3] = {xyz[1][0]-xyz[0][0], xyz[1][1]-xyz[0][1], xyz[1][2]-xyz[0][2]};
                double v02[3] = {xyz[2][0]-xyz[0][0], xyz[2][1]-xyz[0][1], xyz[2][2]-xyz[0][2]};
                double v03[3] = {xyz[3][0]-xyz[0][0], xyz[3][1]-xyz[0][1], xyz[3][2]-xyz[0][2]};
                /* Volume computed but not used for quality metric;
                 * we use edge ratio as a simpler approximation. */
                (void)(v01[0]*(v02[1]*v03[2] - v02[2]*v03[1])
                     - v01[1]*(v02[0]*v03[2] - v02[2]*v03[0])
                     + v01[2]*(v02[0]*v03[1] - v02[1]*v03[0]));
                /* Approximate quality: ratio of shortest edge to longest */
                double edges[6];
                int ei = 0;
                for (int ni = 0; ni < 4; ni++) {
                    for (int nj = ni + 1; nj < 4; nj++) {
                        double dxe = xyz[nj][0] - xyz[ni][0];
                        double dye = xyz[nj][1] - xyz[ni][1];
                        double dze = xyz[nj][2] - xyz[ni][2];
                        edges[ei++] = sqrt(dxe*dxe + dye*dye + dze*dze);
                    }
                }
                double emin = edges[0], emax = edges[0];
                for (int i = 1; i < 6; i++) {
                    if (edges[i] < emin) emin = edges[i];
                    if (edges[i] > emax) emax = edges[i];
                }
                el->quality_metric = (emax > 1e-15) ? emin / emax : 0.0;
            } else {
                el->quality_metric = 1.0;
            }
        }
    }
}

int fem_mesh_refine_uniform(FemMesh *mesh)
{
    if (!mesh || mesh->dim != 2 || mesh->num_elements == 0) return -1;

    int old_n_nodes = mesh->num_nodes;
    int old_n_elem = mesh->num_elements;

    /* Count new nodes and elements needed */
    int new_n_elem = 0;
    for (int e = 0; e < old_n_elem; e++) {
        if (mesh->elements[e].type == FEM_ELEM_TRI3)
            new_n_elem += 4;
        else
            new_n_elem += 1; /* QUAD4 -> quadruple */
    }

    /* For a rectangular grid, estimate new nodes:
     * Triangle mesh: original nodes + edge midpoints + element centroids
     * For structured grid of triangles, new nodes ~ 2*n_nodes */
    int new_n_nodes = old_n_nodes + old_n_elem; /* approximate */

    /* Allocate new arrays */
    FemNode *new_nodes = (FemNode*)calloc(new_n_nodes * 2, sizeof(FemNode));
    FemElement *new_elems = (FemElement*)calloc(new_n_elem, sizeof(FemElement));

    if (!new_nodes || !new_elems) {
        free(new_nodes);
        free(new_elems);
        return -1;
    }

    /* Copy original nodes */
    for (int i = 0; i < old_n_nodes; i++) {
        new_nodes[i] = mesh->nodes[i];
    }
    int nn = old_n_nodes;
    int ne = 0;

    /* Refine each element */
    for (int e = 0; e < old_n_elem; e++) {
        FemElement *el = &mesh->elements[e];

        if (el->type == FEM_ELEM_TRI3) {
            int n0 = el->nodes[0], n1 = el->nodes[1], n2 = el->nodes[2];
            double x0 = mesh->nodes[n0].x[0], y0 = mesh->nodes[n0].x[1];
            double x1 = mesh->nodes[n1].x[0], y1 = mesh->nodes[n1].x[1];
            double x2 = mesh->nodes[n2].x[0], y2 = mesh->nodes[n2].x[1];

            /* Midpoint nodes */
            int m01 = nn++; new_nodes[m01].x[0] = 0.5*(x0+x1);
            new_nodes[m01].x[1] = 0.5*(y0+y1);
            int m12 = nn++; new_nodes[m12].x[0] = 0.5*(x1+x2);
            new_nodes[m12].x[1] = 0.5*(y1+y2);
            int m20 = nn++; new_nodes[m20].x[0] = 0.5*(x2+x0);
            new_nodes[m20].x[1] = 0.5*(y2+y0);

            /* 4 sub-triangles */
            int sub_tri[4][3] = {
                {n0, m01, m20},
                {m01, n1, m12},
                {m20, m12, n2},
                {m01, m12, m20}
            };
            for (int s = 0; s < 4; s++) {
                new_elems[ne].type = FEM_ELEM_TRI3;
                new_elems[ne].nodes[0] = sub_tri[s][0];
                new_elems[ne].nodes[1] = sub_tri[s][1];
                new_elems[ne].nodes[2] = sub_tri[s][2];
                new_elems[ne].num_nodes = 3;
                new_elems[ne].material_id = el->material_id;
                new_elems[ne].epsilon_r = el->epsilon_r;
                new_elems[ne].mu_r = el->mu_r;
                new_elems[ne].sigma = el->sigma;
                ne++;
            }
        } else if (el->type == FEM_ELEM_QUAD4) {
            int n0 = el->nodes[0], n1 = el->nodes[1];
            int n2 = el->nodes[2], n3 = el->nodes[3];
            double x[4], y[4];
            for (int i = 0; i < 4; i++) {
                x[i] = mesh->nodes[el->nodes[i]].x[0];
                y[i] = mesh->nodes[el->nodes[i]].x[1];
            }
            /* Mid-edge nodes */
            int me01 = nn++; new_nodes[me01].x[0]=0.5*(x[0]+x[1]);
            new_nodes[me01].x[1]=0.5*(y[0]+y[1]);
            int me12 = nn++; new_nodes[me12].x[0]=0.5*(x[1]+x[2]);
            new_nodes[me12].x[1]=0.5*(y[1]+y[2]);
            int me23 = nn++; new_nodes[me23].x[0]=0.5*(x[2]+x[3]);
            new_nodes[me23].x[1]=0.5*(y[2]+y[3]);
            int me30 = nn++; new_nodes[me30].x[0]=0.5*(x[3]+x[0]);
            new_nodes[me30].x[1]=0.5*(y[3]+y[0]);
            /* Center node */
            int mc = nn++; new_nodes[mc].x[0]=0.25*(x[0]+x[1]+x[2]+x[3]);
            new_nodes[mc].x[1]=0.25*(y[0]+y[1]+y[2]+y[3]);

            int sub_quad[4][4] = {
                {n0, me01, mc, me30},
                {me01, n1, me12, mc},
                {mc, me12, n2, me23},
                {me30, mc, me23, n3}
            };
            for (int s = 0; s < 4; s++) {
                new_elems[ne].type = FEM_ELEM_QUAD4;
                for (int i = 0; i < 4; i++)
                    new_elems[ne].nodes[i] = sub_quad[s][i];
                new_elems[ne].num_nodes = 4;
                new_elems[ne].material_id = el->material_id;
                new_elems[ne].epsilon_r = el->epsilon_r;
                new_elems[ne].mu_r = el->mu_r;
                new_elems[ne].sigma = el->sigma;
                ne++;
            }
        }
    }

    /* Replace mesh data */
    free(mesh->nodes);
    free(mesh->elements);
    mesh->nodes = new_nodes;
    mesh->elements = new_elems;
    mesh->num_nodes = nn;
    mesh->num_elements = ne;

    /* Update mesh statistics */
    mesh->h_min /= 2.0;
    mesh->h_max /= 2.0;
    mesh->h_avg /= 2.0;

    return 0;
}

int fem_mesh_add_material(FemMesh *mesh, const FemMaterial *mat)
{
    if (!mesh || !mat) return -1;
    if (mesh->num_materials >= 16) return -1;

    mesh->materials[mesh->num_materials] = *mat;
    mesh->materials[mesh->num_materials].id = mesh->num_materials;
    return mesh->num_materials++;
}

int fem_mesh_set_material_region(FemMesh *mesh,
                                  double x0, double x1, double y0, double y1,
                                  double z0, double z1, int material_id)
{
    if (!mesh || material_id < 0) return -1;

    int count = 0;
    for (int e = 0; e < mesh->num_elements; e++) {
        /* Check if element centroid is inside the region */
        FemElement *el = &mesh->elements[e];
        double cx = 0.0, cy = 0.0, cz = 0.0;
        for (int i = 0; i < el->num_nodes; i++) {
            cx += mesh->nodes[el->nodes[i]].x[0];
            cy += mesh->nodes[el->nodes[i]].x[1];
            if (mesh->dim == 3)
                cz += mesh->nodes[el->nodes[i]].x[2];
        }
        cx /= el->num_nodes;
        cy /= el->num_nodes;
        cz /= el->num_nodes;

        if (cx >= x0 && cx <= x1 && cy >= y0 && cy <= y1) {
            if (mesh->dim == 2 || (cz >= z0 && cz <= z1)) {
                el->material_id = material_id;
                if (material_id < mesh->num_materials) {
                    FemMaterial *mat = &mesh->materials[material_id];
                    el->epsilon_r = mat->epsilon_r;
                    el->mu_r = mat->mu_r;
                    el->sigma = mat->sigma_e;
                }
                count++;
            }
        }
    }
    return count;
}

int fem_mesh_mark_boundary(FemMesh *mesh,
                            double x0, double x1, double y0, double y1,
                            double z0, double z1, FemBoundaryType bc_type)
{
    if (!mesh) return -1;

    int count = 0;
    double eps = 1e-10;
    double dx = x1 - x0, dy = y1 - y0, dz = z1 - z0;

    for (int i = 0; i < mesh->num_nodes; i++) {
        FemNode *n = &mesh->nodes[i];
        int on_boundary = 0;

        if (fabs(dx) < eps) {
            /* yz-face: x is fixed */
            if (fabs(n->x[0] - x0) < eps) on_boundary = 1;
        } else if (fabs(dy) < eps) {
            /* xz-face: y is fixed */
            if (fabs(n->x[1] - y0) < eps) on_boundary = 1;
        } else if (mesh->dim == 3 && fabs(dz) < eps) {
            /* xy-face: z is fixed */
            if (fabs(n->x[2] - z0) < eps) on_boundary = 1;
        }

        if (on_boundary) {
            /* For 2D: mark boundary nodes via faces.
             * For now, simply count them. */
            count++;
        }
    }

    /* Mark boundary faces */
    for (int f = 0; f < mesh->num_faces; f++) {
        FemFace *face = &mesh->faces[f];
        if (face->elements[1] < 0) {
            /* This is a boundary face */
            face->bc_type = bc_type;
            count++;
        }
    }

    mesh->num_boundaries++;
    return count;
}

int fem_element_node_count(FemElementType type)
{
    switch (type) {
        case FEM_ELEM_NODE:    return 1;
        case FEM_ELEM_LINE2:   return 2;
        case FEM_ELEM_LINE3:   return 3;
        case FEM_ELEM_TRI3:    return 3;
        case FEM_ELEM_TRI6:    return 6;
        case FEM_ELEM_QUAD4:   return 4;
        case FEM_ELEM_QUAD8:   return 8;
        case FEM_ELEM_QUAD9:   return 9;
        case FEM_ELEM_TET4:    return 4;
        case FEM_ELEM_TET10:   return 10;
        case FEM_ELEM_HEX8:    return 8;
        case FEM_ELEM_HEX20:   return 20;
        case FEM_ELEM_HEX27:   return 27;
        case FEM_ELEM_WEDGE6:  return 6;
        case FEM_ELEM_PYRAMID5:return 5;
        case FEM_ELEM_EDGE4:   return 4;
        case FEM_ELEM_EDGE6:   return 6;
        default:               return 0;
    }
}

int fem_element_edge_count(FemElementType type)
{
    switch (type) {
        case FEM_ELEM_LINE2:   return 1;
        case FEM_ELEM_TRI3:    return 3;
        case FEM_ELEM_TRI6:    return 3;
        case FEM_ELEM_QUAD4:   return 4;
        case FEM_ELEM_QUAD8:   return 4;
        case FEM_ELEM_QUAD9:   return 4;
        case FEM_ELEM_TET4:    return 6;
        case FEM_ELEM_TET10:   return 6;
        case FEM_ELEM_HEX8:    return 12;
        case FEM_ELEM_HEX20:   return 12;
        case FEM_ELEM_HEX27:   return 12;
        case FEM_ELEM_WEDGE6:  return 9;
        case FEM_ELEM_PYRAMID5:return 8;
        default:               return 0;
    }
}

int fem_element_face_count(FemElementType type)
{
    switch (type) {
        case FEM_ELEM_TRI3:    return 1;
        case FEM_ELEM_QUAD4:   return 1;
        case FEM_ELEM_TET4:    return 4;
        case FEM_ELEM_TET10:   return 4;
        case FEM_ELEM_HEX8:    return 6;
        case FEM_ELEM_HEX20:   return 6;
        case FEM_ELEM_HEX27:   return 6;
        case FEM_ELEM_WEDGE6:  return 5;
        case FEM_ELEM_PYRAMID5:return 5;
        default:               return 0;
    }
}

void fem_mesh_print_stats(const FemMesh *mesh)
{
    if (!mesh) {
        printf("FemMesh: NULL\n");
        return;
    }
    printf("=== FEM Mesh Statistics ===\n");
    printf("Dimension:           %dD\n", mesh->dim);
    printf("Nodes:               %d\n", mesh->num_nodes);
    printf("Edges:               %d\n", mesh->num_edges);
    printf("Faces:               %d\n", mesh->num_faces);
    printf("Elements:            %d\n", mesh->num_elements);
    printf("Materials:           %d\n", mesh->num_materials);
    printf("Boundaries:          %d\n", mesh->num_boundaries);
    printf("Bounding box:        [%.3g, %.3g] x [%.3g, %.3g]",
           mesh->xmin, mesh->xmax, mesh->ymin, mesh->ymax);
    if (mesh->dim == 3)
        printf(" x [%.3g, %.3g]", mesh->zmin, mesh->zmax);
    printf("\n");
    printf("Element size:        h_min=%.4g  h_avg=%.4g  h_max=%.4g\n",
           mesh->h_min, mesh->h_avg, mesh->h_max);
    printf("Total volume:        %.6g\n", mesh->total_volume);
    printf("============================\n");
}