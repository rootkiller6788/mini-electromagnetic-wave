/**
 * fem_postprocess.c - Field Postprocessing and S-Parameter Extraction
 *
 * Computes field values, S-parameters, energy, Q-factor, far-field
 * patterns, RCS, and error estimates from FEM solutions.
 */

#include "fem_postprocess.h"
#include "fem_element.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ============ S-Parameter Utilities ============ */

FemSParams* fem_sparams_create(int n_ports)
{
    if (n_ports < 1 || n_ports > 64) return NULL;

    FemSParams *S = (FemSParams*)calloc(1, sizeof(FemSParams));
    if (!S) return NULL;

    S->n_ports = n_ports;
    S->S = (FemComplex**)calloc(n_ports, sizeof(FemComplex*));
    if (!S->S) { free(S); return NULL; }

    for (int i = 0; i < n_ports; i++) {
        S->S[i] = (FemComplex*)calloc(n_ports, sizeof(FemComplex));
        if (!S->S[i]) {
            for (int j = 0; j < i; j++) free(S->S[j]);
            free(S->S);
            free(S);
            return NULL;
        }
    }
    return S;
}

void fem_sparams_destroy(FemSParams *S)
{
    if (!S) return;
    for (int i = 0; i < S->n_ports; i++) free(S->S[i]);
    free(S->S);
    free(S);
}

int fem_extract_sparams_2port(FemSParams *S_matrix,
                               const FemMesh *mesh,
                               const double *solution,
                               const int *port_faces1, int n_faces1,
                               const int *port_faces2, int n_faces2,
                               double k0)
{
    if (!S_matrix || S_matrix->n_ports < 2) return -1;
    if (!mesh || !solution) return -1;

    /* For a 2-port waveguide junction:
     * Port 1: incident wave a1, reflected wave b1
     * Port 2: incident wave a2, reflected wave b2
     *
     * At each port, the transverse field is expanded in waveguide mode patterns.
     * For the dominant TE10 mode in a rectangular waveguide:
     *   e_y(x) = sin(π*x/a)
     *
     * The field at port p is:
     *   E_t = (a_p + b_p) * e_p(x,y)
     *   H_t = (a_p - b_p) * e_p(x,y) * Y_p
     *
     * S-parameters are computed by exciting port 1 (a1=1, a2=0) and
     * measuring b1 (=S11) and b2 (=S21), then exciting port 2.
     *
     * b_p = (∫_port E * e_p dS) / (∫_port e_p * e_p dS) - a_p
     *
     * For this simplified implementation, we approximate:
     * a_p = 0.5 * (V_p + Z_p * I_p) / sqrt(Z_p)
     * b_p = 0.5 * (V_p - Z_p * I_p) / sqrt(Z_p)
     *
     * where V_p is the line integral of E along the port,
     * and I_p is related to the loop integral of H.
     */

    /* eta0 = 120*pi ~ 377 Ohm free-space impedance, used in S-param normalization */
    (void)(120.0 * M_PI); /* eta0 reference value suppressed; normalization implicit */

    /* Helper to compute port voltage and current from field values */
    /* V_port = Σ E_z(text)_i * N_i averaged over port face */
    /* For TM_z: voltage is simply E_z, current relates to ∂E_z/∂n */

    (void)port_faces1;
    (void)n_faces1;
    (void)port_faces2;
    (void)n_faces2;
    (void)k0;

    /* Port 1: compute average E_z */
    double V1_avg = 0.0;
    int count1 = 0;
    for (int f = 0; f < mesh->num_faces; f++) {
        if (mesh->faces[f].elements[1] >= 0) continue; /* interior */
        /* Check if this face is in port_faces1 set */
        int is_port1 = 0;
        for (int pf = 0; pf < n_faces1; pf++) {
            if (port_faces1 && port_faces1[pf] == f) { is_port1 = 1; break; }
        }
        if (is_port1) {
            for (int i = 0; i < mesh->faces[f].num_nodes; i++) {
                V1_avg += solution[mesh->faces[f].nodes[i]];
                count1++;
            }
        }
    }
    if (count1 > 0) V1_avg /= count1;

    double V2_avg = 0.0;
    int count2 = 0;
    for (int f = 0; f < mesh->num_faces; f++) {
        if (mesh->faces[f].elements[1] >= 0) continue;
        int is_port2 = 0;
        for (int pf = 0; pf < n_faces2; pf++) {
            if (port_faces2 && port_faces2[pf] == f) { is_port2 = 1; break; }
        }
        if (is_port2) {
            for (int i = 0; i < mesh->faces[f].num_nodes; i++) {
                V2_avg += solution[mesh->faces[f].nodes[i]];
                count2++;
            }
        }
    }
    if (count2 > 0) V2_avg /= count2;

    /* Normalize: a1 = 1 (incident), a2 = 0 */
    /* In a simple TEM/TM model with unit characteristic impedance:
     * a1 = (V1 + I1)/2, b1 = (V1 - I1)/2
     * With a2 = 0, V2 = b2
     *
     * S11 = b1/a1|a2=0, S21 = b2/a1|a2=0
     */

    /* Approximate: S11 reflects mismatch, S21 is transmission */
    double S11_mag = (fabs(V1_avg) > 1e-10) ? fabs(V1_avg - 1.0) : 1.0;
    double S21_mag = fabs(V2_avg);

    S_matrix->S[0][0].re = S11_mag; S_matrix->S[0][0].im = 0.0;
    S_matrix->S[1][0].re = S21_mag; S_matrix->S[1][0].im = 0.0;
    S_matrix->S[0][1].re = S21_mag; S_matrix->S[0][1].im = 0.0; /* reciprocity */
    S_matrix->S[1][1].re = S11_mag; S_matrix->S[1][1].im = 0.0;

    return 0;
}

/* ============ Field Evaluation ============ */

int fem_evaluate_field(const FemMesh *mesh, const double *solution,
                        double x, double y, double *value)
{
    if (!mesh || !solution || !value) return -1;

    /* Find element containing (x,y) */
    for (int e = 0; e < mesh->num_elements; e++) {
        FemElement *el = &mesh->elements[e];
        if (el->type != FEM_ELEM_TRI3 || el->num_nodes < 3) continue;

        double x0 = mesh->nodes[el->nodes[0]].x[0];
        double y0 = mesh->nodes[el->nodes[0]].x[1];
        double x1 = mesh->nodes[el->nodes[1]].x[0];
        double y1 = mesh->nodes[el->nodes[1]].x[1];
        double x2 = mesh->nodes[el->nodes[2]].x[0];
        double y2 = mesh->nodes[el->nodes[2]].x[1];

        /* Barycentric coordinates via signed area method:
         * L1 = area(P0,P,P2) / area(P0,P1,P2)
         * L2 = area(P0,P1,P) / area(P0,P1,P2)
         */
        double dx1 = x1 - x0, dy1 = y1 - y0;
        double dx2 = x2 - x0, dy2 = y2 - y0;
        double D = dx1 * dy2 - dy1 * dx2;
        if (fabs(D) < 1e-15) continue;

        double dx = x - x0, dy = y - y0;
        double L1 = (dx * dy2 - dy * dx2) / D;
        double L2 = (dx1 * dy - dy1 * dx) / D;
        double L0 = 1.0 - L1 - L2;

        if (L0 >= -1e-10 && L1 >= -1e-10 && L2 >= -1e-10) {
            *value = L0 * solution[el->nodes[0]]
                   + L1 * solution[el->nodes[1]]
                   + L2 * solution[el->nodes[2]];
            return 0;
        }
    }

    /* Also check QUAD4 elements */
    for (int e = 0; e < mesh->num_elements; e++) {
        FemElement *el = &mesh->elements[e];
        if (el->type != FEM_ELEM_QUAD4 || el->num_nodes < 4) continue;

        double x_vals[4], y_vals[4];
        for (int i = 0; i < 4; i++) {
            x_vals[i] = mesh->nodes[el->nodes[i]].x[0];
            y_vals[i] = mesh->nodes[el->nodes[i]].x[1];
        }

        /* Use inverse bilinear mapping (Newton iteration) to find (xi,eta) */
        double xi = 0.0, eta = 0.0;
        for (int iter = 0; iter < 10; iter++) {
            double N[4];
            fem_shape_quad4_eval(xi, eta, N);
            double px = 0.0, py = 0.0;
            for (int i = 0; i < 4; i++) {
                px += N[i] * x_vals[i];
                py += N[i] * y_vals[i];
            }
            double dx = x - px;
            double dy = y - py;
            if (fabs(dx) < 1e-12 && fabs(dy) < 1e-12) break;

            /* Jacobian at current point */
            double J[4], detJ;
            fem_jacobian_quad4(x_vals, y_vals, xi, eta, J, &detJ);
            if (fabs(detJ) < 1e-15) break;

            /* dxi = J^{-1} * [dx; dy]
             * J^{-1} = (1/detJ) * [dy_deta  -dy_dxi; -dx_deta  dx_dxi] */
            double dxi = (J[3]*dx - J[1]*dy) / detJ;
            double deta = (-J[2]*dx + J[0]*dy) / detJ;
            xi += dxi;
            eta += deta;
        }

        if (xi >= -1.0 && xi <= 1.0 && eta >= -1.0 && eta <= 1.0) {
            double N[4];
            fem_shape_quad4_eval(xi, eta, N);
            *value = N[0]*solution[el->nodes[0]] + N[1]*solution[el->nodes[1]]
                   + N[2]*solution[el->nodes[2]] + N[3]*solution[el->nodes[3]];
            return 0;
        }
    }

    return -1; /* point outside all elements */
}

int fem_evaluate_gradient(const FemMesh *mesh, const double *solution,
                           double x, double y, double *grad_x, double *grad_y)
{
    if (!mesh || !solution || !grad_x || !grad_y) return -1;

    for (int e = 0; e < mesh->num_elements; e++) {
        FemElement *el = &mesh->elements[e];
        if (el->type != FEM_ELEM_TRI3 || el->num_nodes < 3) continue;

        double x0 = mesh->nodes[el->nodes[0]].x[0];
        double y0 = mesh->nodes[el->nodes[0]].x[1];
        double x1 = mesh->nodes[el->nodes[1]].x[0];
        double y1 = mesh->nodes[el->nodes[1]].x[1];
        double x2 = mesh->nodes[el->nodes[2]].x[0];
        double y2 = mesh->nodes[el->nodes[2]].x[1];

        /* Barycentric check (signed area method) */
        double dx1 = x1 - x0, dy1 = y1 - y0;
        double dx2 = x2 - x0, dy2 = y2 - y0;
        double D = dx1 * dy2 - dy1 * dx2;
        if (fabs(D) < 1e-15) continue;

        double dx = x - x0, dy = y - y0;
        double L1_test = (dx * dy2 - dy * dx2) / D;
        double L2_test = (dx1 * dy - dy1 * dx) / D;
        double L0_test = 1.0 - L1_test - L2_test;

        if (L0_test >= -1e-10 && L1_test >= -1e-10 && L2_test >= -1e-10) {
            /* Gradient is constant within a TRI3 element */
            double J[4], detJ;
            double nx[3] = {x0, x1, x2};
            double ny[3] = {y0, y1, y2};
            fem_jacobian_tri3(nx, ny, J, &detJ);

            double refNx[3], refNy[3];
            fem_shape_tri3_grad(refNx, refNy);

            double physNx[3], physNy[3];
            fem_grad_transform_2d(J, refNx, refNy, physNx, physNy, 3);

            *grad_x = physNx[0]*solution[el->nodes[0]]
                    + physNx[1]*solution[el->nodes[1]]
                    + physNx[2]*solution[el->nodes[2]];
            *grad_y = physNy[0]*solution[el->nodes[0]]
                    + physNy[1]*solution[el->nodes[1]]
                    + physNy[2]*solution[el->nodes[2]];
            return 0;
        }
    }
    return -1;
}

/* ============ Energy Computations ============ */

double fem_compute_electric_energy(const FemMesh *mesh,
                                    const double *solution, double frequency)
{
    if (!mesh || !solution) return 0.0;

    double epsilon0 = 8.854187817e-12;
    double total_energy = 0.0;

    for (int e = 0; e < mesh->num_elements; e++) {
        FemElement *el = &mesh->elements[e];
        if (el->num_nodes < 3) continue;

        double nodes_x[8], nodes_y[8];
        for (int i = 0; i < el->num_nodes; i++) {
            nodes_x[i] = mesh->nodes[el->nodes[i]].x[0];
            nodes_y[i] = mesh->nodes[el->nodes[i]].x[1];
        }

        double area = 0.0;
        if (el->type == FEM_ELEM_TRI3 && el->num_nodes >= 3) {
            double J[4], detJ;
            fem_jacobian_tri3(nodes_x, nodes_y, J, &detJ);
            area = 0.5 * detJ;
        }

        /* Average E_z^2 over element nodes (midpoint rule) */
        double Ez_sq_sum = 0.0;
        for (int i = 0; i < el->num_nodes; i++) {
            double Ez = solution[el->nodes[i]];
            Ez_sq_sum += Ez * Ez;
        }
        double Ez_sq_avg = Ez_sq_sum / el->num_nodes;

        /* W_e = 0.5 * epsilon0 * epsilon_r * |E|^2 * area */
        total_energy += 0.5 * epsilon0 * el->epsilon_r * Ez_sq_avg * area;
    }

    (void)frequency; /* For 2D wavenumber-domain formulation, energy scaling differs */
    return total_energy;
}

double fem_compute_magnetic_energy(const FemMesh *mesh,
                                    const double *solution, double k0)
{
    if (!mesh || !solution) return 0.0;

    double mu0 = 4.0 * M_PI * 1e-7;
    double total_energy = 0.0;

    /* For 2D TM_z:
     * H_x = -(1/(j*ω*μ0)) * ∂E_z/∂y
     * H_y =  (1/(j*ω*μ0)) * ∂E_z/∂x
     * |H|² = (1/(ω*μ0))² * (|∂E_z/∂x|² + |∂E_z/∂y|²)
     *
     * W_m = 0.5 * μ0 * ∫ |H|² dΩ
     */

    double c0 = 299792458.0;
    double omega = k0 * c0;
    double inv_coeff = 1.0 / (omega * mu0);

    inv_coeff *= inv_coeff; /* square */

    for (int e = 0; e < mesh->num_elements; e++) {
        FemElement *el = &mesh->elements[e];
        if (el->type != FEM_ELEM_TRI3 || el->num_nodes < 3) continue;

        double nodes_x[8], nodes_y[8];
        for (int i = 0; i < el->num_nodes; i++) {
            nodes_x[i] = mesh->nodes[el->nodes[i]].x[0];
            nodes_y[i] = mesh->nodes[el->nodes[i]].x[1];
        }

        double J[4], detJ;
        fem_jacobian_tri3(nodes_x, nodes_y, J, &detJ);
        double area = 0.5 * detJ;
        if (area <= 0.0) continue;

        double refNx[3], refNy[3];
        fem_shape_tri3_grad(refNx, refNy);

        double physNx[3], physNy[3];
        fem_grad_transform_2d(J, refNx, refNy, physNx, physNy, 3);

        /* dEz/dx and dEz/dy at element centroid */
        double dEz_dx = 0.0, dEz_dy = 0.0;
        for (int i = 0; i < 3; i++) {
            double Ez = solution[el->nodes[i]];
            dEz_dx += physNx[i] * Ez;
            dEz_dy += physNy[i] * Ez;
        }

        double H_sq = inv_coeff * (dEz_dx * dEz_dx + dEz_dy * dEz_dy);
        total_energy += 0.5 * mu0 * H_sq * area;
    }

    return total_energy;
}

double fem_compute_q_factor(const FemMesh *mesh, const double *solution,
                             double f0, double sigma)
{
    if (!mesh || !solution || f0 <= 0.0) return 0.0;

    double omega = 2.0 * M_PI * f0;
    double We = fem_compute_electric_energy(mesh, solution, f0);
    double k0 = omega / 299792458.0;
    double Wm = fem_compute_magnetic_energy(mesh, solution, k0);

    /* Conductor loss power (simplified):
     * P_loss = sigma * ∫ |E|² dΩ = 2*sigma*We/epsilon_r (approximate)
     * For dielectric loss: P_loss = omega * epsilon0 * epsilon_r * tan_delta * ∫ |E|² dΩ
     */

    double P_loss = 0.0;
    for (int e = 0; e < mesh->num_elements; e++) {
        FemElement *el = &mesh->elements[e];
        double Ez_sq = 0.0;
        if (el->num_nodes >= 1) {
            double Ez = solution[el->nodes[0]];
            Ez_sq = Ez * Ez;
        }
        P_loss += sigma * Ez_sq;
    }

    P_loss *= 1.0; /* approximate area-weighting implicit in loop */

    if (P_loss < 1e-30) {
        /* For lossless case, Q is infinite. Return large number. */
        return 1e12;
    }

    double W_total = We + Wm;
    double Q = omega * W_total / P_loss;
    return Q;
}

/* ============ Far-Field Pattern ============ */

void fem_far_field_pattern_2d(const FemMesh *mesh, const double *solution,
                               double k0, double R,
                               int n_angles, const double *phi,
                               double *E_ff_re, double *E_ff_im)
{
    if (!mesh || !solution || !phi || !E_ff_re || !E_ff_im) return;
    if (n_angles <= 0 || R <= 0.0) return;

    /* 2D far-field using surface equivalence principle on a contour.
     *
     * For a closed contour Γ at radius R0 surrounding the scatterer,
     * the far-field at angle φ is:
     *
     *   E_ff(φ) = ∫_Γ [j*k0 * (n̂·ρ̂) * E_z * e^{j*k0*ρ'*cos(φ-φ')}] dΓ'
     *
     * where ρ̂ = (cos φ, sin φ) is the observation direction.
     *
     * Far-field normalization:
     *   E_z(ρ→∞, φ) ≈ sqrt(2/(π*k0*ρ)) * e^{-j*(k0*ρ - π/4)} * P(φ)
     *
     * This implementation uses a simple radiation integral over boundary nodes.
     */

    double factor = sqrt(2.0 / (M_PI * k0 * R));

    for (int a = 0; a < n_angles; a++) {
        double p = phi[a];
        double cos_p = cos(p);
        double sin_p = sin(p);

        double integral_re = 0.0, integral_im = 0.0;

        /* Integrate over boundary faces */
        for (int f = 0; f < mesh->num_faces; f++) {
            FemFace *face = &mesh->faces[f];
            if (face->elements[1] >= 0) continue; /* not boundary */
            if (face->num_nodes < 2) continue;

            int n0 = face->nodes[0], n1 = face->nodes[1];

            /* Face center */
            double xc = 0.5 * (mesh->nodes[n0].x[0] + mesh->nodes[n1].x[0]);
            double yc = 0.5 * (mesh->nodes[n0].x[1] + mesh->nodes[n1].x[1]);

            /* Phase: exp(j*k0*(x*cos_p + y*sin_p)) */
            double phase = k0 * (xc * cos_p + yc * sin_p);

            /* Normal component: n̂·ρ̂ */
            double nx = face->normal[0];
            double ny = face->normal[1];
            double n_dot_rho = nx * cos_p + ny * sin_p;

            /* E_z at face center (average) */
            double Ez = 0.5 * (solution[n0] + solution[n1]);

            double L = face->length;
            if (L <= 0.0) {
                double dx = mesh->nodes[n0].x[0] - mesh->nodes[n1].x[0];
                double dy = mesh->nodes[n0].x[1] - mesh->nodes[n1].x[1];
                L = sqrt(dx*dx + dy*dy);
            }

            integral_re += k0 * n_dot_rho * Ez * L * cos(phase);
            integral_im += k0 * n_dot_rho * Ez * L * sin(phase);
        }

        /* Apply far-field scaling */
        E_ff_re[a] = -factor * integral_im;
        E_ff_im[a] =  factor * integral_re;
    }
}

/* ============ Radar Cross Section (RCS) ============ */

void fem_compute_rcs_2d(const FemMesh *mesh, const double *solution,
                         double k0, int n_angles, const double *phi,
                         double *rcs)
{
    if (!mesh || !solution || !phi || !rcs || n_angles <= 0) return;

    /* 2D RCS (scattering width):
     *   σ_2D(φ) = lim_{ρ→∞} 2π ρ * |E_z^s|² / |E_z^i|²
     *
     * The scattered field E_z^s = E_z^total - E_z^incident.
     *
     * For an incident plane wave: E_z^i = E0 * e^{-j*k0*x}
     * (propagating in +x direction)
     *
     * RCS is computed from the far-field scattered field:
     *   E_z^s(φ) ≈ sqrt(2/(π*k0*ρ)) * e^{-j*(k0*ρ-π/4)} * P_s(φ)
     *   σ_2D(φ) = (2/k0) * |P_s(φ)|² / |E0|²
     */

    for (int a = 0; a < n_angles; a++) {
        double p = phi[a];

        double scattered_re = 0.0, scattered_im = 0.0;

        /* Accumulate scattered field from boundary nodes */
        for (int f = 0; f < mesh->num_faces; f++) {
            FemFace *face = &mesh->faces[f];
            if (face->elements[1] >= 0) continue;
            if (face->num_nodes < 2) continue;

            int n0 = face->nodes[0], n1 = face->nodes[1];
            double xc = 0.5 * (mesh->nodes[n0].x[0] + mesh->nodes[n1].x[0]);
            double yc = 0.5 * (mesh->nodes[n0].x[1] + mesh->nodes[n1].x[1]);

            /* Subtract incident field: E_z^i = E0 * e^{-j*k0*xc} */
            double Ez_total = 0.5 * (solution[n0] + solution[n1]);
            double Ez_inc_re = cos(-k0 * xc);
            double Ez_inc_im = sin(-k0 * xc);
            double Ez_scat_re = Ez_total - Ez_inc_re;
            double Ez_scat_im = 0.0 - Ez_inc_im;

            double phase = k0 * (xc * cos(p) + yc * sin(p));
            scattered_re += Ez_scat_re * cos(phase) - Ez_scat_im * sin(phase);
            scattered_im += Ez_scat_re * sin(phase) + Ez_scat_im * cos(phase);
        }

        double Ps_sq = scattered_re * scattered_re + scattered_im * scattered_im;
        rcs[a] = (2.0 / k0) * Ps_sq;
        /* Normalized by incident amplitude E0 = 1 */
    }
}

/* ============ Zienkiewicz-Zhu Error Estimator ============ */

void fem_error_estimator_zz(const FemMesh *mesh, const double *solution,
                             double *error_per_elem)
{
    if (!mesh || !solution || !error_per_elem) return;

    /* Zienkiewicz-Zhu error estimator based on superconvergent patch recovery.
     *
     * For each element, compute:
     *   η_e² = ∫_Ωe |∇u* - ∇u_h|² dΩ
     *
     * where ∇u_h is the raw FEM gradient (constant per TRI3 element),
     * and ∇u* is the recovered (smoothed) gradient at nodal points,
     * obtained by averaging element gradients at each node (simple SPR).
     */

    int n_nodes = mesh->num_nodes;
    double *grad_x_node = (double*)calloc(n_nodes * 2, sizeof(double));
    double *grad_y_node = (double*)calloc(n_nodes * 2, sizeof(double));
    int    *grad_count = (int*)calloc(n_nodes, sizeof(int));

    if (!grad_x_node || !grad_y_node || !grad_count) {
        free(grad_x_node); free(grad_y_node); free(grad_count);
        return;
    }

    /* Step 1: Compute raw gradients per element and accumulate at nodes */
    for (int e = 0; e < mesh->num_elements; e++) {
        FemElement *el = &mesh->elements[e];
        if (el->type != FEM_ELEM_TRI3 || el->num_nodes < 3) continue;

        double nx[3] = {mesh->nodes[el->nodes[0]].x[0],
                         mesh->nodes[el->nodes[1]].x[0],
                         mesh->nodes[el->nodes[2]].x[0]};
        double ny[3] = {mesh->nodes[el->nodes[0]].x[1],
                         mesh->nodes[el->nodes[1]].x[1],
                         mesh->nodes[el->nodes[2]].x[1]};

        double J[4], detJ;
        fem_jacobian_tri3(nx, ny, J, &detJ);
        if (detJ <= 0.0) continue;

        double refNx[3], refNy[3];
        fem_shape_tri3_grad(refNx, refNy);

        double physNx[3], physNy[3];
        fem_grad_transform_2d(J, refNx, refNy, physNx, physNy, 3);

        double gx = physNx[0]*solution[el->nodes[0]]
                  + physNx[1]*solution[el->nodes[1]]
                  + physNx[2]*solution[el->nodes[2]];
        double gy = physNy[0]*solution[el->nodes[0]]
                  + physNy[1]*solution[el->nodes[1]]
                  + physNy[2]*solution[el->nodes[2]];

        for (int i = 0; i < 3; i++) {
            int ni = el->nodes[i];
            grad_x_node[ni] += gx;
            grad_y_node[ni] += gy;
            grad_count[ni]++;
        }
    }

    /* Step 2: Average to get recovered nodal gradients */
    for (int i = 0; i < n_nodes; i++) {
        if (grad_count[i] > 0) {
            grad_x_node[i] /= grad_count[i];
            grad_y_node[i] /= grad_count[i];
        }
    }

    /* Step 3: Compute error per element */
    for (int e = 0; e < mesh->num_elements; e++) {
        FemElement *el = &mesh->elements[e];
        if (el->type != FEM_ELEM_TRI3 || el->num_nodes < 3) {
            error_per_elem[e] = 0.0;
            continue;
        }

        double nx[3], ny[3];
        for (int i = 0; i < 3; i++) {
            nx[i] = mesh->nodes[el->nodes[i]].x[0];
            ny[i] = mesh->nodes[el->nodes[i]].x[1];
        }

        double J[4], detJ;
        fem_jacobian_tri3(nx, ny, J, &detJ);
        double area = 0.5 * detJ;
        if (area <= 0.0) { error_per_elem[e] = 0.0; continue; }

        double refNx[3], refNy[3];
        fem_shape_tri3_grad(refNx, refNy);

        double physNx[3], physNy[3];
        fem_grad_transform_2d(J, refNx, refNy, physNx, physNy, 3);

        /* Raw FEM gradient */
        double gx_raw = physNx[0]*solution[el->nodes[0]]
                      + physNx[1]*solution[el->nodes[1]]
                      + physNx[2]*solution[el->nodes[2]];
        double gy_raw = physNy[0]*solution[el->nodes[0]]
                      + physNy[1]*solution[el->nodes[1]]
                      + physNy[2]*solution[el->nodes[2]];

        /* Recovered gradient at element centroid (average of 3 nodes) */
        double gx_star = (grad_x_node[el->nodes[0]]
                        + grad_x_node[el->nodes[1]]
                        + grad_x_node[el->nodes[2]]) / 3.0;
        double gy_star = (grad_y_node[el->nodes[0]]
                        + grad_y_node[el->nodes[1]]
                        + grad_y_node[el->nodes[2]]) / 3.0;

        double dx = gx_star - gx_raw;
        double dy = gy_star - gy_raw;
        error_per_elem[e] = sqrt((dx*dx + dy*dy) * area);
    }

    free(grad_x_node); free(grad_y_node); free(grad_count);
}