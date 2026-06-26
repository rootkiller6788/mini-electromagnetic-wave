/**
 * @file    multipole.c
 * @brief   Multipole expansion implementation — Legendre polynomials,
 *          spherical harmonics, multipole moments, far-field computation.
 *
 * @details Implements the mathematical machinery for multipole expansion
 *          of electrostatic and magnetostatic fields:
 *          - Legendre polynomials and associated Legendre functions
 *          - Real spherical harmonics Y_{ℓm}(θ, φ)
 *          - Cartesian multipole moments from point charges and distributions
 *          - Far-field potential and field from multipole moments
 *          - Dipole-dipole interaction energy and force
 *
 * Knowledge covered:
 *   L3: Legendre polynomials, spherical harmonics, spherical coordinates
 *   L1: Monopole, dipole, quadrupole moments
 *   L5: Multipole computation, M2M translation, truncation error
 *   L6: Dipole-dipole interaction
 *
 * Reference: Jackson (1999), Ch.4
 *            Arfken & Weber (2005), Ch.12
 *            Greengard & Rokhlin (1987)
 */

#include "multipole.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ─── L3: Legendre Polynomials ────────────────────────────────────────────── */

double legendre_P(int ell, double x)
{
    if (ell < 0) return 0.0;
    if (ell == 0) return 1.0;
    if (ell == 1) return x;

    /* Recurrence: P_{ℓ+1}(x) = [(2ℓ+1)·x·P_ℓ(x) - ℓ·P_{ℓ-1}(x)] / (ℓ+1) */
    double P_prev = 1.0;   /* P_0(x) */
    double P_curr = x;     /* P_1(x) */

    for (int n = 1; n < ell; n++) {
        double P_next = ((2.0 * n + 1.0) * x * P_curr - n * P_prev) / (n + 1.0);
        P_prev = P_curr;
        P_curr = P_next;
    }
    return P_curr;
}

double legendre_P_assoc(int ell, int m, double x)
{
    if (ell < 0 || m < 0 || m > ell) return 0.0;

    /* P_ℓ^m(x) = (-1)^m · (1-x²)^{m/2} · d^m/dx^m P_ℓ(x) */
    /* Use recurrence in ℓ for fixed m:
       P_m^m(x) = (-1)^m · (2m-1)!! · (1-x²)^{m/2}
       P_{m+1}^m(x) = x·(2m+1)·P_m^m(x)
       P_{ℓ+1}^m(x) = [(2ℓ+1)·x·P_ℓ^m(x) - (ℓ+m)·P_{ℓ-1}^m(x)] / (ℓ-m+1)
    */

    /* Precompute (1-x²)^{m/2} */
    double factor = pow(1.0 - x * x, m / 2.0);

    /* (2m-1)!! = product of odd numbers up to (2m-1) */
    double double_fact = 1.0;
    for (int k = 1; k <= m; k++) {
        double_fact *= (2.0 * k - 1.0);
    }

    /* P_m^m(x) */
    double P_mm = ((m % 2 == 1) ? -1.0 : 1.0) * double_fact * factor;

    if (ell == m) return P_mm;

    /* P_{m+1}^m(x) */
    double P_prev = P_mm;
    double P_curr = x * (2.0 * m + 1.0) * P_mm;

    if (ell == m + 1) return P_curr;

    /* Recurrence for ℓ = m+1 .. ell-1 */
    for (int l = m + 1; l < ell; l++) {
        double P_next = ((2.0 * l + 1.0) * x * P_curr - (l + m) * P_prev) / (l - m + 1.0);
        P_prev = P_curr;
        P_curr = P_next;
    }

    return P_curr;
}

/* ─── L3: Real Spherical Harmonics ─────────────────────────────────────────── */

double spherical_harmonic_norm(int ell, int m)
{
    if (ell < 0 || abs(m) > ell) return 0.0;

    int abs_m = abs(m);
    /* N_{ℓm} = √[(2ℓ+1)·(ℓ-|m|)! / (2π·(1+δ_{m0})·(ℓ+|m|)!)] */
    /* δ_{m0} = 1 if m=0, else 0 → factor 2 if m=0, 1 otherwise */

    /* Compute (ℓ+|m|)! / (ℓ-|m|)! as a product to avoid overflow */
    double ratio = 1.0;
    for (int k = ell - abs_m + 1; k <= ell + abs_m; k++) {
        ratio *= (double)k;
    }

    double delta = (m == 0) ? 2.0 : 1.0;
    double norm_sq = (2.0 * ell + 1.0) / (2.0 * M_PI * delta * ratio);

    return sqrt(norm_sq);
}

double spherical_harmonic_real(int ell, int m, double theta, double phi)
{
    if (ell < 0 || abs(m) > ell) return 0.0;

    double N = spherical_harmonic_norm(ell, m);
    int abs_m = abs(m);
    double P = legendre_P_assoc(ell, abs_m, cos(theta));

    if (m >= 0) {
        return N * P * cos(m * phi);
    } else {
        return N * P * sin(abs_m * phi);
    }
}

/* ─── L1: Electrostatic Multipole Moments ──────────────────────────────────── */

void multipole_compute_electrostatic(const PointCharge *charges,
                                      size_t N, int max_order,
                                      MultipoleMoments *result)
{
    if (!charges || !result) return;
    memset(result, 0, sizeof(*result));
    if (N == 0) return;

    if (max_order > 3) max_order = 3;  /* we support up to octupole */
    result->order = max_order;

    /* Choose a charge-weighted center as origin for the expansion */
    double Q_total = 0.0;
    Vec3 center = {0.0, 0.0, 0.0};
    for (size_t i = 0; i < N; i++) {
        Q_total += charges[i].charge;
        center.x += charges[i].charge * charges[i].position.x;
        center.y += charges[i].charge * charges[i].position.y;
        center.z += charges[i].charge * charges[i].position.z;
    }
    if (fabs(Q_total) > 1e-30) {
        center.x /= Q_total;
        center.y /= Q_total;
        center.z /= Q_total;
    }

    /* Compute moments about the charge center */
    for (size_t i = 0; i < N; i++) {
        double q = charges[i].charge;
        double x = charges[i].position.x - center.x;
        double y = charges[i].position.y - center.y;
        double z = charges[i].position.z - center.z;
        double r2 = x * x + y * y + z * z;

        /* Monopole: total charge */
        result->monopole += q;

        if (max_order >= 1) {
            /* Dipole: p_α = Σ q_i · r_iα */
            result->dipole.x += q * x;
            result->dipole.y += q * y;
            result->dipole.z += q * z;
        }

        if (max_order >= 2) {
            /* Quadrupole: Q_{αβ} = Σ q_i · (3·r_iα·r_iβ - r_i²·δ_{αβ}) */
            result->quadrupole[0][0] += q * (3.0 * x * x - r2);
            result->quadrupole[1][1] += q * (3.0 * y * y - r2);
            result->quadrupole[2][2] += q * (3.0 * z * z - r2);
            result->quadrupole[0][1] += q * (3.0 * x * y);
            result->quadrupole[0][2] += q * (3.0 * x * z);
            result->quadrupole[1][2] += q * (3.0 * y * z);
        }

        if (max_order >= 3) {
            /* Octupole: O_{αβγ} = Σ q_i·[15·r_iα·r_iβ·r_iγ - 3·r_i²·(δ_{αβ}·r_iγ + ...)] */
            /* Diagonal */
            result->octupole[0][0][0] += q * (15.0 * x * x * x - 9.0 * x * r2);
            result->octupole[1][1][1] += q * (15.0 * y * y * y - 9.0 * y * r2);
            result->octupole[2][2][2] += q * (15.0 * z * z * z - 9.0 * z * r2);
        }
    }

    /* Symmetrize the quadrupole tensor (it's symmetric by construction but fill in) */
    if (max_order >= 2) {
        result->quadrupole[1][0] = result->quadrupole[0][1];
        result->quadrupole[2][0] = result->quadrupole[0][2];
        result->quadrupole[2][1] = result->quadrupole[1][2];
    }
}

void multipole_compute_volume(const ChargeDistribution *dist,
                               int max_order,
                               MultipoleMoments *result)
{
    if (!dist || !dist->rho || !result) return;
    memset(result, 0, sizeof(*result));
    if (dist->nx == 0 || dist->ny == 0 || dist->nz == 0) return;

    if (max_order > 2) max_order = 2;
    result->order = max_order;

    double dV = dist->dx * dist->dy * dist->dz;

    for (size_t iz = 0; iz < dist->nz; iz++) {
        double z = dist->origin.z + (iz + 0.5) * dist->dz;
        for (size_t iy = 0; iy < dist->ny; iy++) {
            double y = dist->origin.y + (iy + 0.5) * dist->dy;
            for (size_t ix = 0; ix < dist->nx; ix++) {
                double x = dist->origin.x + (ix + 0.5) * dist->dx;
                size_t idx = ix + iy * dist->nx + iz * dist->nx * dist->ny;
                double rho_val = dist->rho[idx];
                if (fabs(rho_val) < 1e-30) continue;

                double r2 = x * x + y * y + z * z;
                double dq = rho_val * dV;

                result->monopole += dq;

                if (max_order >= 1) {
                    result->dipole.x += dq * x;
                    result->dipole.y += dq * y;
                    result->dipole.z += dq * z;
                }

                if (max_order >= 2) {
                    result->quadrupole[0][0] += dq * (3.0 * x * x - r2);
                    result->quadrupole[1][1] += dq * (3.0 * y * y - r2);
                    result->quadrupole[2][2] += dq * (3.0 * z * z - r2);
                    result->quadrupole[0][1] += dq * (3.0 * x * y);
                    result->quadrupole[0][2] += dq * (3.0 * x * z);
                    result->quadrupole[1][2] += dq * (3.0 * y * z);
                }
            }
        }
    }

    if (max_order >= 2) {
        result->quadrupole[1][0] = result->quadrupole[0][1];
        result->quadrupole[2][0] = result->quadrupole[0][2];
        result->quadrupole[2][1] = result->quadrupole[1][2];
    }
}

/* ─── L5: Multipole Translation (M2M) ──────────────────────────────────────── */

void multipole_translate(const MultipoleMoments *moments,
                          Vec3 translation,
                          MultipoleMoments *result)
{
    if (!moments || !result) return;
    memset(result, 0, sizeof(*result));

    int order = moments->order;
    if (order > 3) order = 3;
    result->order = order;

    double dx = translation.x, dy = translation.y, dz = translation.z;

    /* Monopole is invariant under translation */
    result->monopole = moments->monopole;

    /* Dipole translation: p' = p + Q·d */
    if (order >= 1) {
        result->dipole.x = moments->dipole.x + moments->monopole * dx;
        result->dipole.y = moments->dipole.y + moments->monopole * dy;
        result->dipole.z = moments->dipole.z + moments->monopole * dz;
    }

    /* Quadrupole translation: Q'_{αβ} = Q_{αβ} + 3(p_α·d_β + p_β·d_α) - 2(p·d)·δ_{αβ}
                                 + Q·(3·d_α·d_β - d²·δ_{αβ}) */
    if (order >= 2) {
        double d2 = dx * dx + dy * dy + dz * dz;
        double p_dot_d = moments->dipole.x * dx + moments->dipole.y * dy + moments->dipole.z * dz;

        for (int a = 0; a < 3; a++) {
            for (int b = 0; b < 3; b++) {
                double d_a = (a == 0) ? dx : ((a == 1) ? dy : dz);
                double d_b = (b == 0) ? dx : ((b == 1) ? dy : dz);
                double delta_ab = (a == b) ? 1.0 : 0.0;
                double p_a = (a == 0) ? moments->dipole.x : ((a == 1) ? moments->dipole.y : moments->dipole.z);
                double p_b = (b == 0) ? moments->dipole.x : ((b == 1) ? moments->dipole.y : moments->dipole.z);

                result->quadrupole[a][b] = moments->quadrupole[a][b]
                    + 3.0 * (p_a * d_b + p_b * d_a) - 2.0 * p_dot_d * delta_ab
                    + moments->monopole * (3.0 * d_a * d_b - d2 * delta_ab);
            }
        }
    }
}

/* ─── L5: Far-Field Potential from Multipole Moments ──────────────────────── */

double multipole_potential(const MultipoleMoments *moments,
                            Vec3 field_pt,
                            double epsilon_r)
{
    if (!moments || epsilon_r <= 0.0) return 0.0;

    double r = vec3_magnitude(field_pt);
    if (r < 1e-20) return 0.0;

    Vec3 r_hat = vec3_scale(field_pt, 1.0 / r);
    double factor = 1.0 / (4.0 * M_PI * EPSILON_0 * epsilon_r);

    double V = 0.0;

    /* Monopole term: Q/r */
    V += moments->monopole / r;

    /* Dipole term: p·r̂ / r² */
    if (moments->order >= 1) {
        double p_dot_r = vec3_dot(moments->dipole, r_hat);
        V += p_dot_r / (r * r);
    }

    /* Quadrupole term: ½ Σ_{ij} Q_{ij}·r̂_i·r̂_j / r³ */
    if (moments->order >= 2) {
        double quad_sum = 0.0;
        for (int i = 0; i < 3; i++) {
            for (int j = 0; j < 3; j++) {
                double r_i = (i == 0) ? r_hat.x : ((i == 1) ? r_hat.y : r_hat.z);
                double r_j = (j == 0) ? r_hat.x : ((j == 1) ? r_hat.y : r_hat.z);
                quad_sum += moments->quadrupole[i][j] * r_i * r_j;
            }
        }
        V += 0.5 * quad_sum / (r * r * r);
    }

    return factor * V;
}

ElectricField multipole_electric_field(const MultipoleMoments *moments,
                                        Vec3 field_pt,
                                        double epsilon_r)
{
    ElectricField E;
    memset(&E, 0, sizeof(E));

    if (!moments || epsilon_r <= 0.0) return E;

    double r = vec3_magnitude(field_pt);
    if (r < 1e-20) return E;

    Vec3 r_hat = vec3_scale(field_pt, 1.0 / r);
    double factor = 1.0 / (4.0 * M_PI * EPSILON_0 * epsilon_r);

    /* E = -∇V. For monopole: E = (Q/4πε₀)·r̂/r² */
    E.vector = vec3_scale(r_hat, factor * moments->monopole / (r * r));

    /* Dipole contribution: E = (1/4πε₀)·[3(p·r̂)r̂ - p]/r³ */
    if (moments->order >= 1) {
        double p_dot_r = vec3_dot(moments->dipole, r_hat);
        double contrib = factor / (r * r * r);
        E.vector.x += contrib * (3.0 * p_dot_r * r_hat.x - moments->dipole.x);
        E.vector.y += contrib * (3.0 * p_dot_r * r_hat.y - moments->dipole.y);
        E.vector.z += contrib * (3.0 * p_dot_r * r_hat.z - moments->dipole.z);
    }

    E.magnitude = vec3_magnitude(E.vector);
    E.unit_direction = vec3_unit(E.vector);

    return E;
}

/* ─── L5: Truncation Error Estimation ──────────────────────────────────────── */

double multipole_truncation_error(double extent, double distance,
                                   int order)
{
    if (distance <= extent || order < 0) return 1.0;
    return pow(extent / distance, order + 1);
}

/* ─── L6: Dipole-Dipole Interaction ────────────────────────────────────────── */

double dipole_dipole_interaction_energy(const ElectricDipole *d1,
                                         const ElectricDipole *d2,
                                         double epsilon_r)
{
    if (!d1 || !d2 || epsilon_r <= 0.0) return 0.0;

    Vec3 r_vec = vec3_from_to(d2->position, d1->position);
    double r = vec3_magnitude(r_vec);
    if (r < 1e-20) return 0.0;

    Vec3 r_hat = vec3_scale(r_vec, 1.0 / r);
    double p1_dot_r = vec3_dot(d1->moment, r_hat);
    double p2_dot_r = vec3_dot(d2->moment, r_hat);
    double p1_dot_p2 = vec3_dot(d1->moment, d2->moment);

    /* U = (1/4πε)·[p₁·p₂ - 3(p₁·r̂)(p₂·r̂)] / r³ */
    double factor = 1.0 / (4.0 * M_PI * EPSILON_0 * epsilon_r);
    return factor * (p1_dot_p2 - 3.0 * p1_dot_r * p2_dot_r) / (r * r * r);
}

Vec3 dipole_dipole_force(const ElectricDipole *d1,
                          const ElectricDipole *d2,
                          double epsilon_r)
{
    Vec3 zero = {0.0, 0.0, 0.0};
    if (!d1 || !d2 || epsilon_r <= 0.0) return zero;

    Vec3 r_vec = vec3_from_to(d2->position, d1->position);
    double r = vec3_magnitude(r_vec);
    if (r < 1e-20) return zero;

    Vec3 r_hat = vec3_scale(r_vec, 1.0 / r);
    double p1_dot_r = vec3_dot(d1->moment, r_hat);
    double p2_dot_r = vec3_dot(d2->moment, r_hat);
    double p1_dot_p2 = vec3_dot(d1->moment, d2->moment);

    /* F = -∇U = (3/4πε₀r⁴)·[(p₁·p₂)r̂ + (p₁·r̂)p₂ + (p₂·r̂)p₁ - 5(p₁·r̂)(p₂·r̂)r̂] */
    double factor = 3.0 / (4.0 * M_PI * EPSILON_0 * epsilon_r * r * r * r * r);

    Vec3 F;
    F.x = factor * (p1_dot_p2 * r_hat.x + p1_dot_r * d2->moment.x
                    + p2_dot_r * d1->moment.x
                    - 5.0 * p1_dot_r * p2_dot_r * r_hat.x);
    F.y = factor * (p1_dot_p2 * r_hat.y + p1_dot_r * d2->moment.y
                    + p2_dot_r * d1->moment.y
                    - 5.0 * p1_dot_r * p2_dot_r * r_hat.y);
    F.z = factor * (p1_dot_p2 * r_hat.z + p1_dot_r * d2->moment.z
                    + p2_dot_r * d1->moment.z
                    - 5.0 * p1_dot_r * p2_dot_r * r_hat.z);

    return F;
}
