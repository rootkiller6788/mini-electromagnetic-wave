/*
 * ex_waveguide_2d.c -- Example: 2D waveguide analysis with FEM
 *
 * Problem: Analyze a 2D parallel-plate waveguide with a dielectric obstacle.
 *
 * The domain is a rectangular waveguide of width a, with an incident
 * TE10 mode. A dielectric obstacle (epsilon_r > 1) is placed inside,
 * and FEM computes the scattered field.
 *
 * This demonstrates the canonical scattering problem in FEM.
 *
 * Level: L6 (Canonical Problems) -- scattering from dielectric obstacle
 * Reference: Jin, "FEM in EM", Ch.8 "Scattering Analysis"
 *            Harrington, "Time-Harmonic EM Fields", Ch.4
 */

#include "fem_mesh.h"
#include "fem_element.h"
#include "fem_assembly.h"
#include "fem_solver.h"
#include "fem_boundary.h"
#include "fem_postprocess.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void)
{
    printf("============================================================\n");
    printf(" 2D Waveguide with Dielectric Obstacle\n");
    printf(" FEM Scattering Analysis\n");
    printf("============================================================\n\n");

    /* Waveguide parameters */
    double a = 1.0;      /* waveguide width [m] */
    double L = 3.0;      /* waveguide length [m] */
    double freq = 300e6; /* frequency [Hz] */
    double c0 = 299792458.0;
    double k0 = 2.0 * M_PI * freq / c0;
    double lambda0 = c0 / freq;

    printf("Waveguide width:  %.2f m\n", a);
    printf("Frequency:        %.1f MHz\n", freq / 1e6);
    printf("Free-space lambda: %.3f m\n", lambda0);
    printf("Wavenumber k0:    %.4f rad/m\n", k0);

    /* TE10 cutoff: k_c = pi/a, f_c = c0/(2a) */
    double fc = c0 / (2.0 * a);
    printf("TE10 cutoff:      %.1f MHz\n", fc / 1e6);
    if (freq <= fc) {
        printf("WARNING: Frequency below cutoff. No propagating mode.\n");
        printf("Increase frequency above %.1f MHz.\n", fc / 1e6);
        return 0;
    }

    /* Propagation constant: beta = sqrt(k0^2 - (pi/a)^2) */
    double beta = sqrt(k0*k0 - (M_PI/a)*(M_PI/a));
    printf("Propagation const: %.4f rad/m\n", beta);
    printf("\n");

    /* Mesh: rectangular domain with nx*ny elements */
    int nx = 30, ny = 8;
    int n_nodes_est = (nx + 1) * (ny + 1);
    FemMesh *mesh = fem_mesh_create(2, n_nodes_est, nx * ny * 2);
    fem_mesh_generate_rect2d(mesh, 0.0, L, 0.0, a, nx, ny, 1);

    /* Add a dielectric obstacle in region [L/3, 2L/3] x [a/3, 2a/3] */
    FemMaterial dielectric;
    dielectric.epsilon_r = 4.0;
    dielectric.mu_r = 1.0;
    dielectric.sigma_e = 0.0;
    dielectric.sigma_m = 0.0;
    dielectric.tan_delta = 0.001;
    snprintf(dielectric.label, sizeof(dielectric.label), "Dielectric_er4");

    int mat_id = fem_mesh_add_material(mesh, &dielectric);
    int count = fem_mesh_set_material_region(mesh,
                      L/3.0, 2.0*L/3.0, a/3.0, 2.0*a/3.0, -1.0, 1.0, mat_id);
    printf("Dielectric obstacle: %d elements assigned (er=%.1f)\n\n",
           count, dielectric.epsilon_r);

    /* Assembly */
    FemAssembly *ctx = fem_assembly_create(mesh, 1);
    fem_assemble_helmholtz_2d(ctx, mesh, k0);

    printf("System matrix: %d x %d, nnz(K)=%d\n",
           ctx->n_dof, ctx->n_dof, ctx->K->nnz);

    /* Boundary conditions:
     * Top and bottom walls (y=0, y=a): PEC (Ez=0)
     * Input port (x=0): incident TE10 mode Ez(x=0,y) = sin(pi*y/a)
     * Output port (x=L): absorbing BC or match
     */

    double *bc_mask = (double*)calloc(ctx->n_dof, sizeof(double));
    double *bc_vals = (double*)calloc(ctx->n_dof, sizeof(double));

    for (int i = 0; i < mesh->num_nodes; i++) {
        double x = mesh->nodes[i].x[0];
        double y = mesh->nodes[i].x[1];

        /* PEC walls */
        if (fabs(y) < 1e-10 || fabs(y - a) < 1e-10) {
            bc_mask[i] = 1.0;
            bc_vals[i] = 0.0;
        }

        /* Input port excitation: TE10 mode pattern */
        if (fabs(x) < 1e-10) {
            bc_mask[i] = 1.0;
            bc_vals[i] = sin(M_PI * y / a);
        }
    }

    fem_apply_dirichlet_bc(ctx, bc_mask, bc_vals);

    /* Apply 1st-order radiation BC at output port (x=L) */
    /* Find boundary faces at x=L */
    int bc_faces[64];
    int n_bc = 0;
    for (int f = 0; f < mesh->num_faces && n_bc < 64; f++) {
        FemFace *face = &mesh->faces[f];
        if (face->elements[1] >= 0) continue;
        for (int ni = 0; ni < face->num_nodes; ni++) {
            if (fabs(mesh->nodes[face->nodes[ni]].x[0] - L) < 1e-10) {
                bc_faces[n_bc++] = f;
                break;
            }
        }
    }

    if (n_bc > 0) {
        double R_equiv = a; /* approximate radius for ABC */
        fem_bc_radiation_1st_2d(ctx, mesh, bc_faces, n_bc, k0, R_equiv);
        printf("Applied 1st-order radiation BC on %d output faces\n", n_bc);
    }

    /* Solve */
    FemSolverParams params;
    fem_solver_params_init(&params);
    params.tol = 1e-8;
    params.max_iter = 10000;

    printf("Solving with CG...\n");
    int iter = fem_solve_csr(ctx->K, ctx->b, ctx->u, &params, ctx->n_dof);
    printf("CG converged in %d iterations\n", iter);

    double residual = fem_residual_norm(ctx->K, ctx->b, ctx->u, ctx->n_dof);
    printf("Residual: %.3e\n\n", residual);

    /* Compute energies */
    double We = fem_compute_electric_energy(mesh, ctx->u, freq);
    double Wm = fem_compute_magnetic_energy(mesh, ctx->u, k0);
    printf("Stored electric energy:  %.6e J/m\n", We);
    printf("Stored magnetic energy:  %.6e J/m\n", Wm);
    printf("Energy imbalance:        %.3e\n\n", fabs(We - Wm));

    /* Field along centerline */
    printf("Field E_z along waveguide centerline (y=a/2):\n");
    printf("  x        E_z(x)\n");
    printf("  -------  ----------\n");
    for (int i = 0; i <= 30; i++) {
        double x = i * L / 30.0;
        double val;
        int ret = fem_evaluate_field(mesh, ctx->u, x, a/2.0, &val);
        if (ret == 0)
            printf("  %.4f  % .6e\n", x, val);
    }

    /* Compute far-field / scattered field at output */
    printf("\n=== Far-field at output (x=L) ===\n");
    for (int j = 0; j <= 8; j++) {
        double y = j * a / 8.0;
        double val;
        fem_evaluate_field(mesh, ctx->u, L, y, &val);
        printf("  y=%.4f: Ez=% .6e\n", y, val);
    }

    /* ZZ error estimate */
    double *error_elem = (double*)calloc(mesh->num_elements, sizeof(double));
    fem_error_estimator_zz(mesh, ctx->u, error_elem);

    double max_error = 0.0, total_error = 0.0;
    for (int e = 0; e < mesh->num_elements; e++) {
        if (error_elem[e] > max_error) max_error = error_elem[e];
        total_error += error_elem[e];
    }
    printf("\nZienkiewicz-Zhu error estimate:\n");
    printf("  Max element error:  %.3e\n", max_error);
    printf("  Total error:        %.3e\n", total_error);

    printf("\n============================================================\n");
    printf("Waveguide scattering analysis completed.\n");
    printf("============================================================\n");

    free(error_elem);
    free(bc_mask);
    free(bc_vals);
    fem_assembly_destroy(ctx);
    fem_mesh_destroy(mesh);

    return 0;
}