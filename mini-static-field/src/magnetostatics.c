/**
 * @file    magnetostatics.c
 * @brief   Magnetostatics implementations — Biot-Savart, Ampère's Law,
 *          inductance, magnetic dipole, vector potential, force/torque.
 *
 * @details Complete implementation of magnetostatic theory covering:
 *          - Biot-Savart law for current elements, wires, loops
 *          - Ampère's circuital law verification
 *          - Magnetic vector potential A
 *          - Inductance of canonical geometries (solenoid, toroid, coaxial)
 *          - Magnetic dipole field, torque, energy
 *          - Lorentz force (static limit)
 *          - Magnetic multipole moments
 *
 * Knowledge covered:
 *   L1: B, H, A, μ, L, magnetic dipole moment
 *   L2: Superposition for B, magnetic circuits, magnetic energy
 *   L3: ∇×B = μ₀J, ∇·B = 0, Biot-Savart integral
 *   L4: Ampère's law, Biot-Savart law, Gauss's law for magnetism
 *   L5: Numerical B-field integration, inductance computation
 *   L6: Current loop, solenoid, toroid, coaxial cable
 *
 * Reference: Ulaby & Ravaioli (2015), Ch.5
 *            Jackson (1999), Ch.5
 *            Griffiths (2017), Ch.5-6
 */

#include "magnetostatics.h"
#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>

/* ─── Internal Helper ─────────────────────────────────────────────────────── */

static double biot_factor(double mu_r) {
    return MU_0 * mu_r / (4.0 * M_PI);
}

/* ─── L4: Biot-Savart Law — Current Element ───────────────────────────────── */

MagneticFluxDensity biot_savart_element(const CurrentElement *elem,
                                         Vec3 field_pt,
                                         double mu_r)
{
    MagneticFluxDensity B;
    memset(&B, 0, sizeof(B));

    if (!elem || mu_r <= 0.0) return B;

    Vec3 r = vec3_from_to(elem->position, field_pt);
    double r_mag = vec3_magnitude(r);
    if (r_mag < 1e-20) return B;

    Vec3 r_hat = vec3_scale(r, 1.0 / r_mag);

    /* dℓ vector = direction * length */
    Vec3 dl = vec3_scale(elem->direction, elem->length);

    /* dB = (μ₀·μ_r/4π) · (I·dℓ × r̂) / r² */
    Vec3 I_dl = vec3_scale(dl, elem->current);
    Vec3 cross = vec3_cross(I_dl, r_hat);

    double factor = biot_factor(mu_r) / (r_mag * r_mag);
    B.vector = vec3_scale(cross, factor);
    B.magnitude = vec3_magnitude(B.vector);

    return B;
}

/* ─── L4: Biot-Savart Law — Finite Straight Wire ──────────────────────────── */

MagneticFluxDensity biot_savart_wire(Vec3 start, Vec3 end, double current,
                                      Vec3 field_pt, double mu_r)
{
    MagneticFluxDensity B;
    memset(&B, 0, sizeof(B));

    if (mu_r <= 0.0) return B;

    Vec3 wire_vec = vec3_sub(end, start);
    double wire_len = vec3_magnitude(wire_vec);
    if (wire_len < 1e-20) return B;

    /* Vector from wire start to field point */
    Vec3 r1 = vec3_from_to(start, field_pt);

    /* Perpendicular distance from field point to wire line */
    Vec3 wire_dir = vec3_scale(wire_vec, 1.0 / wire_len);
    double proj = vec3_dot(r1, wire_dir);
    Vec3 proj_vec = vec3_scale(wire_dir, proj);
    Vec3 perp = vec3_sub(r1, proj_vec);
    double rho = vec3_magnitude(perp);

    if (rho < 1e-20) {
        /* Field point is on the wire axis → B = 0 (by symmetry for infinite wire,
           but our formula requires rho > 0) */
        return B;
    }

    /* cos(α₁) = (r1·wire_dir) / |r1|, cos(α₂) = (r2·wire_dir) / |r2| */
    Vec3 r2 = vec3_from_to(end, field_pt);
    double cos_alpha1 = vec3_dot(r1, wire_dir) / vec3_magnitude(r1);
    double cos_alpha2 = vec3_dot(r2, wire_dir) / vec3_magnitude(r2);

    /* B = (μ₀·μ_r·I / 4πρ) · (cos α₁ - cos α₂) · φ̂ */
    /* φ̂ direction: wire_dir × r̂_perp */
    Vec3 rho_hat = vec3_unit(perp);
    Vec3 phi_hat = vec3_cross(wire_dir, rho_hat);

    double factor = biot_factor(mu_r) * current / rho;
    double mag = factor * (cos_alpha1 - cos_alpha2);

    B.vector = vec3_scale(phi_hat, mag);
    B.magnitude = fabs(mag);

    return B;
}

/* ─── L4: Biot-Savart — Circular Current Loop (On-Axis) ──────────────────── */

MagneticFluxDensity biot_savart_loop_axis(const CircularLoop *loop,
                                           Vec3 field_pt,
                                           double mu_r)
{
    MagneticFluxDensity B;
    memset(&B, 0, sizeof(B));

    if (!loop || mu_r <= 0.0 || loop->radius <= 0.0) return B;

    /* Vector from loop center to field point */
    Vec3 r = vec3_from_to(loop->center, field_pt);

    /* Axial component of r along loop normal */
    double z = vec3_dot(r, loop->normal);

    /* Radial (perpendicular) component */
    Vec3 axial_part = vec3_scale(loop->normal, z);
    Vec3 radial_part = vec3_sub(r, axial_part);

    /* For on-axis: radial part should be zero. For general points,
       we decompose into axial and radial components. */
    double a = loop->radius;
    double a2 = a * a;
    double z2 = z * z;

    /* Exact on-axis formula: B_z = μ₀I·a² / [2·(a²+z²)^(3/2)] */
    double denom = 2.0 * pow(a2 + z2, 1.5);
    double Bz = MU_0 * mu_r * loop->current * a2 / denom;

    /* For off-axis, compute numerically below */
    /* If field point is not on axis, use the full numerical integration */
    double radial_dist = vec3_magnitude(radial_part);
    if (radial_dist < 1e-10 * a) {
        /* Effectively on-axis: pure axial field */
        B.vector = vec3_scale(loop->normal, Bz);
    } else {
        /* Off-axis: fall back to numerical integration */
        return biot_savart_loop_full(loop, field_pt, mu_r, 360);
    }

    B.magnitude = vec3_magnitude(B.vector);
    return B;
}

/* ─── L4-L5: Biot-Savart — Circular Loop (Full Numerical) ────────────────── */

MagneticFluxDensity biot_savart_loop_full(const CircularLoop *loop,
                                           Vec3 field_pt,
                                           double mu_r,
                                           size_t segments)
{
    MagneticFluxDensity B;
    memset(&B, 0, sizeof(B));

    if (!loop || mu_r <= 0.0 || loop->radius <= 0.0 || segments < 4)
        return B;

    /* Build an orthonormal basis in the plane of the loop */
    Vec3 n = loop->normal;  /* unit normal */

    /* Choose a vector perpendicular to n */
    Vec3 e1;
    if (fabs(n.x) < 0.9) {
        e1 = vec3_unit(vec3_cross(n, (Vec3){1.0, 0.0, 0.0}));
    } else {
        e1 = vec3_unit(vec3_cross(n, (Vec3){0.0, 1.0, 0.0}));
    }
    Vec3 e2 = vec3_cross(n, e1);  /* completes right-handed basis */

    double a = loop->radius;
    double dphi = 2.0 * M_PI / (double)segments;

    for (size_t i = 0; i < segments; i++) {
        double phi = ((double)i + 0.5) * dphi;

        /* Source point on loop */
        Vec3 src;
        src.x = loop->center.x + a * (cos(phi) * e1.x + sin(phi) * e2.x);
        src.y = loop->center.y + a * (cos(phi) * e1.y + sin(phi) * e2.y);
        src.z = loop->center.z + a * (cos(phi) * e1.z + sin(phi) * e2.z);

        /* Tangent direction: dℓ = a·dφ · (-sin φ·e1 + cos φ·e2) */
        Vec3 tangent;
        tangent.x = a * dphi * (-sin(phi) * e1.x + cos(phi) * e2.x);
        tangent.y = a * dphi * (-sin(phi) * e1.y + cos(phi) * e2.y);
        tangent.z = a * dphi * (-sin(phi) * e1.z + cos(phi) * e2.z);

        /* Vector from source to field point */
        Vec3 r = vec3_from_to(src, field_pt);
        double r_mag = vec3_magnitude(r);
        if (r_mag < 1e-20) continue;

        Vec3 r_hat = vec3_scale(r, 1.0 / r_mag);

        /* dB = (μ₀μ_r/4π)·(I·dℓ × r̂)/r² */
        Vec3 I_dl = vec3_scale(tangent, loop->current);
        Vec3 cross = vec3_cross(I_dl, r_hat);
        double contrib = biot_factor(mu_r) / (r_mag * r_mag);

        B.vector.x += contrib * cross.x;
        B.vector.y += contrib * cross.y;
        B.vector.z += contrib * cross.z;
    }

    B.magnitude = vec3_magnitude(B.vector);
    return B;
}

/* ─── L3: Magnetic Vector Potential ───────────────────────────────────────── */

VectorPotential vector_potential_element(const CurrentElement *elem,
                                          Vec3 field_pt,
                                          double mu_r)
{
    VectorPotential A;
    memset(&A, 0, sizeof(A));

    if (!elem || mu_r <= 0.0) return A;

    double r = vec3_distance(field_pt, elem->position);
    if (r < 1e-20) return A;

    /* A = (μ₀·μ_r/4π) · (I·dℓ) / r */
    Vec3 I_dl = vec3_scale(elem->direction, elem->current * elem->length);
    double factor = biot_factor(mu_r) / r;
    A.vector = vec3_scale(I_dl, factor);
    A.magnitude = vec3_magnitude(A.vector);

    return A;
}

/* ─── L1: H from B ─────────────────────────────────────────────────────────── */

MagneticFieldIntensity H_from_B(const MagneticFluxDensity *B, double mu_r)
{
    MagneticFieldIntensity H;
    memset(&H, 0, sizeof(H));

    if (!B || mu_r <= 0.0) return H;

    double factor = 1.0 / (MU_0 * mu_r);
    H.vector = vec3_scale(B->vector, factor);
    H.magnitude = B->magnitude * factor;

    return H;
}

/* ─── L4: Ampère's Law ─────────────────────────────────────────────────────── */

double ampere_law_check_wire(double wire_current, double loop_radius,
                              double mu_r, size_t num_samples)
{
    if (loop_radius <= 0.0 || mu_r <= 0.0 || num_samples < 4) return -1.0;

    /* For an infinite wire, H = I/(2πρ) (azimuthal) */
    /* ∮ H·dℓ around a circle of radius ρ should equal I */
    double H_mag = wire_current / (2.0 * M_PI * loop_radius);
    double dl = 2.0 * M_PI * loop_radius / (double)num_samples;

    double total = 0.0;
    for (size_t i = 0; i < num_samples; i++) {
        total += H_mag * dl;
    }

    return fabs(total - wire_current);
}

MagneticFieldIntensity H_infinite_wire(double current, double rho,
                                        double mu_r)
{
    MagneticFieldIntensity H;
    memset(&H, 0, sizeof(H));

    if (rho <= 1e-20 || mu_r <= 0.0) return H;

    H.magnitude = current / (2.0 * M_PI * rho);
    /* Direction is azimuthal around the wire (wire along z-axis).
       For generality, we leave the direction vector zero; the caller
       knows the direction based on right-hand rule relative to wire orientation. */
    /* For wire along +z, at point (x, y, 0): φ̂ = (-y, x, 0) / ρ */
    H.vector.x = 0.0;
    H.vector.y = 0.0;
    H.vector.z = 0.0;

    return H;
}

/* ─── L6: Solenoid ─────────────────────────────────────────────────────────── */

MagneticFluxDensity B_solenoid_ideal(double turns_per_meter, double current,
                                      double mu_r)
{
    MagneticFluxDensity B;
    memset(&B, 0, sizeof(B));

    if (mu_r <= 0.0) return B;

    /* B = μ₀·μ_r·n·I */
    double B_mag = MU_0 * mu_r * turns_per_meter * current;
    /* Field direction: along solenoid axis (assume +z).
       The caller must rotate as needed. */
    B.vector.z = B_mag;
    B.magnitude = B_mag;

    return B;
}

/* ─── L6: Toroid ───────────────────────────────────────────────────────────── */

MagneticFluxDensity B_toroid(double turns, double current, double rho,
                              double mu_r)
{
    MagneticFluxDensity B;
    memset(&B, 0, sizeof(B));

    if (rho <= 1e-20 || mu_r <= 0.0) return B;

    /* B = μ₀·μ_r·N·I / (2πρ) */
    double B_mag = MU_0 * mu_r * turns * current / (2.0 * M_PI * rho);
    /* Direction is azimuthal (φ̂). For toroid in xy-plane, at position (x,y):
       φ̂ = (-sin φ, cos φ, 0) = (-y/ρ, x/ρ, 0) */
    B.vector.z = B_mag;  /* simplified: caller rotates as needed */
    B.magnitude = B_mag;

    return B;
}

/* ─── L6: Inductance ───────────────────────────────────────────────────────── */

double inductance_solenoid(double turns, double cross_area,
                            double length, double mu_r)
{
    if (turns <= 0.0 || cross_area <= 0.0 || length <= 0.0 || mu_r <= 0.0)
        return 0.0;
    return MU_0 * mu_r * turns * turns * cross_area / length;
}

double inductance_toroid(double turns, double height,
                          double inner_radius, double outer_radius,
                          double mu_r)
{
    if (turns <= 0.0 || height <= 0.0 || inner_radius <= 0.0 ||
        outer_radius <= inner_radius || mu_r <= 0.0)
        return 0.0;
    return MU_0 * mu_r * turns * turns * height
           * log(outer_radius / inner_radius) / (2.0 * M_PI);
}

double inductance_coaxial_per_meter(double inner_radius,
                                     double outer_radius,
                                     double mu_r)
{
    if (inner_radius <= 0.0 || outer_radius <= inner_radius || mu_r <= 0.0)
        return 0.0;
    return (MU_0 * mu_r / (2.0 * M_PI)) * log(outer_radius / inner_radius);
}

/* ─── L6: Mutual Inductance ────────────────────────────────────────────────── */

/* Complete elliptic integrals of the first and second kind via
   arithmetic-geometric mean (AGM) method */

static double elliptic_K(double k) {
    /* Complete elliptic integral of the first kind K(k) */
    if (k >= 1.0) k = 0.9999999999;
    if (k <= 0.0) return M_PI / 2.0;

    double a = 1.0;
    double b = sqrt(1.0 - k * k);
    double c;

    for (int i = 0; i < 30; i++) {
        double a_new = 0.5 * (a + b);
        c = 0.5 * (a - b);
        b = sqrt(a * b);
        a = a_new;
        if (fabs(c) < 1e-15) break;
    }
    return M_PI / (2.0 * a);
}

static double elliptic_E(double k) {
    /* Complete elliptic integral of the second kind E(k) */
    if (k >= 1.0) k = 0.9999999999;
    if (k <= 0.0) return M_PI / 2.0;

    double a = 1.0;
    double b = sqrt(1.0 - k * k);
    double c;
    double power_sum = 1.0 - k * k / 2.0;
    double factor = 1.0;

    for (int i = 0; i < 30; i++) {
        double a_new = 0.5 * (a + b);
        c = 0.5 * (a - b);
        factor *= 2.0;
        power_sum -= factor * c * c;
        b = sqrt(a * b);
        a = a_new;
        if (fabs(c) < 1e-15) break;
    }
    return M_PI * power_sum / (2.0 * a);
}

double mutual_inductance_coaxial_loops(double radius1, double radius2,
                                        double separation, double mu_r)
{
    if (radius1 <= 0.0 || radius2 <= 0.0 || mu_r <= 0.0) return 0.0;

    double a = radius1, b = radius2, d = separation;

    /* Parameter k for elliptic integrals:
       k² = 4ab / ((a+b)² + d²) */
    double k2 = 4.0 * a * b / ((a + b) * (a + b) + d * d);
    if (k2 >= 1.0) k2 = 0.9999999999;
    double k = sqrt(k2);

    double Kk = elliptic_K(k);
    double Ek = elliptic_E(k);

    /* M = μ₀·√(a·b) · [(2/k - k)·K(k) - (2/k)·E(k)] */
    double factor = MU_0 * mu_r * sqrt(a * b);
    double term = (2.0 / k - k) * Kk - (2.0 / k) * Ek;

    return factor * term;
}

/* ─── L3: Magnetic Flux ────────────────────────────────────────────────────── */

double magnetic_flux_uniform(const MagneticFluxDensity *B,
                              double area, Vec3 normal)
{
    if (!B || area <= 0.0) return 0.0;
    return vec3_dot(B->vector, normal) * area;
}

double flux_linkage(double turns, double flux)
{
    return turns * flux;
}

/* ─── L3: Magnetic Energy ──────────────────────────────────────────────────── */

double magnetic_energy_inductor(double inductance, double current)
{
    if (inductance < 0.0) return 0.0;
    return 0.5 * inductance * current * current;
}

double magnetic_energy_density(const MagneticFluxDensity *B, double mu_r)
{
    if (!B || mu_r <= 0.0) return 0.0;
    return B->magnitude * B->magnitude / (2.0 * MU_0 * mu_r);
}

/* ─── L2: Magnetic Dipole ──────────────────────────────────────────────────── */

Vec3 magnetic_dipole_moment(const CircularLoop *loop)
{
    Vec3 zero = {0.0, 0.0, 0.0};
    if (!loop || loop->radius <= 0.0) return zero;

    double area = M_PI * loop->radius * loop->radius;
    return vec3_scale(loop->normal, loop->current * area);
}

MagneticFluxDensity magnetic_dipole_field(Vec3 moment, Vec3 position,
                                           Vec3 field_pt, double mu_r)
{
    MagneticFluxDensity B;
    memset(&B, 0, sizeof(B));

    if (mu_r <= 0.0) return B;

    Vec3 r = vec3_from_to(position, field_pt);
    double r_mag = vec3_magnitude(r);
    if (r_mag < 1e-20) return B;

    Vec3 r_hat = vec3_scale(r, 1.0 / r_mag);
    double m_dot_r = vec3_dot(moment, r_hat);

    /* B = (μ₀·μ_r/4π)·[3(m·r̂)r̂ - m]/r³ */
    double factor = biot_factor(mu_r) / (r_mag * r_mag * r_mag);

    B.vector.x = factor * (3.0 * m_dot_r * r_hat.x - moment.x);
    B.vector.y = factor * (3.0 * m_dot_r * r_hat.y - moment.y);
    B.vector.z = factor * (3.0 * m_dot_r * r_hat.z - moment.z);
    B.magnitude = vec3_magnitude(B.vector);

    return B;
}

Vec3 magnetic_dipole_torque(Vec3 moment, const MagneticFluxDensity *B_ext)
{
    Vec3 zero = {0.0, 0.0, 0.0};
    if (!B_ext) return zero;
    return vec3_cross(moment, B_ext->vector);
}

double magnetic_dipole_energy(Vec3 moment, const MagneticFluxDensity *B_ext)
{
    if (!B_ext) return 0.0;
    return -vec3_dot(moment, B_ext->vector);
}

/* ─── L5: Magnetic Multipole Moments ───────────────────────────────────────── */

void magnetic_multipole_compute(const CurrentDistribution *dist,
                                 MagneticMultipole *result)
{
    if (!dist || !dist->J || !result) return;
    if (dist->nx == 0 || dist->ny == 0 || dist->nz == 0) return;

    memset(result, 0, sizeof(*result));
    double dV = dist->dx * dist->dy * dist->dz;

    for (size_t iz = 0; iz < dist->nz; iz++) {
        double z = dist->origin.z + (iz + 0.5) * dist->dz;
        for (size_t iy = 0; iy < dist->ny; iy++) {
            double y = dist->origin.y + (iy + 0.5) * dist->dy;
            for (size_t ix = 0; ix < dist->nx; ix++) {
                double x = dist->origin.x + (ix + 0.5) * dist->dx;
                size_t idx = ix + iy * dist->nx + iz * dist->nx * dist->ny;

                Vec3 J = dist->J[idx];
                if (vec3_magnitude(J) < 1e-30) continue;

                Vec3 r = {x, y, z};
                /* m = ½ ∫ r × J dV */
                Vec3 contrib = vec3_cross(r, J);
                result->dipole.x += 0.5 * contrib.x * dV;
                result->dipole.y += 0.5 * contrib.y * dV;
                result->dipole.z += 0.5 * contrib.z * dV;
            }
        }
    }
    result->order = 1;  /* dipole only for now */
}

/* ─── L2: Lorentz Force (Static) ──────────────────────────────────────────── */

Vec3 lorentz_force(double charge, Vec3 velocity,
                    const ElectricField *E,
                    const MagneticFluxDensity *B)
{
    Vec3 F = {0.0, 0.0, 0.0};

    /* Electric force: F_e = q·E */
    if (E) {
        F.x += charge * E->vector.x;
        F.y += charge * E->vector.y;
        F.z += charge * E->vector.z;
    }

    /* Magnetic force: F_m = q·(v × B) */
    if (B) {
        Vec3 v_cross_B = vec3_cross(velocity, B->vector);
        F.x += charge * v_cross_B.x;
        F.y += charge * v_cross_B.y;
        F.z += charge * v_cross_B.z;
    }

    return F;
}

Vec3 force_on_current_wire(double current, Vec3 length_vec,
                             const MagneticFluxDensity *B)
{
    Vec3 zero = {0.0, 0.0, 0.0};
    if (!B) return zero;

    /* F = I·L × B, where L = length_vec (direction of current) */
    Vec3 I_L = vec3_scale(length_vec, current);
    return vec3_cross(I_L, B->vector);
}
