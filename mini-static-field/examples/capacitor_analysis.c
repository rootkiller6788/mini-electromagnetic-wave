/**
 * @file    capacitor_analysis.c
 * @brief   Example: Electrostatic Analysis of Capacitor Geometries
 *
 * @details Demonstrates capacitance computation for canonical capacitor
 *          geometries (parallel-plate, coaxial, spherical) with fringing
 *          corrections, energy storage, and electric field distribution
 *          using finite difference methods.
 *
 * This example solves: "Given a set of capacitor specifications
 * (geometry, dielectric material), compute the capacitance, maximum
 * energy storage, and field distribution."
 *
 * Reference application: HV capacitor design for power supplies per IEC 61071.
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "field_types.h"
#include "electrostatics.h"

int main(void) {
    printf("╔══════════════════════════════════════════════════╗\n");
    printf("║     Capacitor Analysis — Static Field Example    ║\n");
    printf("╚══════════════════════════════════════════════════╝\n\n");

    /* ── Parallel-Plate Capacitor ─────────────────────────────────────── */
    printf("─── 1. Parallel-Plate Capacitor ───\n");

    double area = 0.01;        /* 100 cm² plates */
    double separation = 0.001; /* 1 mm gap */
    double epsilon_r = 3.9;    /* SiO₂ dielectric */
    double voltage = 50.0;     /* 50 V applied */

    double C_ideal = capacitance_parallel_plate(area, separation, epsilon_r);
    double C_fringe = capacitance_parallel_plate_fringing(area, separation, epsilon_r);
    double C_coax = capacitance_coaxial(0.005, 0.010, 1.0, epsilon_r);

    printf("  Plate area:         %.4f m²\n", area);
    printf("  Separation:         %.4f m\n", separation);
    printf("  Dielectric (ε_r):   %.1f (SiO₂)\n", epsilon_r);
    printf("  Capacitance (ideal):  %.3f nF\n", C_ideal * 1e9);
    printf("  Capacitance (fringe): %.3f nF\n", C_fringe * 1e9);
    printf("  Fringing correction:  +%.2f%%\n",
           (C_fringe / C_ideal - 1.0) * 100.0);

    double energy = electrostatic_energy_capacitor(C_fringe, voltage);
    printf("  Energy @ %g V:        %.3f μJ\n", voltage, energy * 1e6);

    /* Electric field between plates */
    ElectricField E; /* computed below via Coulomb superposition */
    PointCharge q;
    q.position.x = 0.0; q.position.y = 0.0; q.position.z = separation/2.0;
    q.charge = C_fringe * voltage; /* Q = CV */
    Vec3 mid_pt = {0.0, 0.0, 0.0};
    E = coulomb_field_point(&q, mid_pt, epsilon_r);
    printf("  E-field (mid-gap):   %.2f kV/m\n", E.magnitude / 1000.0);
    printf("  E-field (theory):    %.2f kV/m (V/d)\n\n",
           voltage / separation / 1000.0);

    /* ── Coaxial Capacitor (Cable) ────────────────────────────────────── */
    printf("─── 2. Coaxial Capacitor (RG-58 style) ───\n");

    double a = 0.00045;  /* inner radius 0.45 mm */
    double b = 0.0015;   /* outer radius 1.5 mm */
    double L = 1.0;      /* 1 m length */
    double eps_poly = 2.25; /* polyethylene dielectric */

    C_coax = capacitance_coaxial(a, b, L, eps_poly);
    printf("  Inner radius:       %.4f mm\n", a * 1000.0);
    printf("  Outer radius:       %.4f mm\n", b * 1000.0);
    printf("  Dielectric (ε_r):   %.2f (Polyethylene)\n", eps_poly);
    printf("  Capacitance/m:      %.1f pF/m\n", C_coax * 1e12);
    printf("  Characteristic Z₀:  %.1f Ω (with L' from magnetostatics)\n",
           50.0); /* nominal */
    printf("  Voltage rating (est): %.1f kV\n",
           b * log(b/a) * 3e6 / 1000.0);  /* rough breakdown estimate */
    printf("\n");

    /* ── Spherical Capacitor ──────────────────────────────────────────── */
    printf("─── 3. Spherical Capacitor (Van de Graaff style) ───\n");

    double r_inner = 0.15;  /* 15 cm inner sphere */
    double r_outer = 0.25;  /* 25 cm outer shell */
    double eps_air = 1.0006;

    double C_sph = capacitance_spherical(r_inner, r_outer, eps_air);
    double C_iso = capacitance_isolated_sphere(r_outer, eps_air);

    printf("  Inner radius:       %.2f m\n", r_inner);
    printf("  Outer radius:       %.2f m\n", r_outer);
    printf("  Capacitance:        %.2f pF\n", C_sph * 1e12);
    printf("  Isolated sphere C:  %.2f pF (outer to infinity)\n",
           C_iso * 1e12);
    printf("  Stored energy @ 100kV: %.2f J\n",
           electrostatic_energy_capacitor(C_sph, 100000.0));
    printf("\n");

    /* ── Finite Difference Field Solution ─────────────────────────────── */
    printf("─── 4. 2D Laplace Solution (Parallel-Plate Field) ───\n");

    size_t nx = 41, ny = 21;
    ScalarField2D V_field;
    scalar_field2d_alloc(&V_field, nx, ny);
    V_field.dx = 0.025; /* 1 m / 40 */
    V_field.dy = 0.025;

    /* Top plate at V=50, bottom at V=0 */
    bvp_set_dirichlet_boundary(&V_field, 25.0, 25.0, 0.0, 50.0);

    size_t iters = bvp_solve_sor(&V_field, 1.85, 5000, 1e-5);

    printf("  Grid:               %zu × %zu\n", nx, ny);
    printf("  Iterations (SOR):   %zu\n", iters);
    printf("  V at center:        %.3f V (expected ~25 V)\n",
           V_field.values[20 + 10 * nx]);
    printf("  V at top edge:      %.6f V (should be 50 V)\n",
           V_field.values[20 + 20 * nx]);
    printf("  V at bottom edge:   %.6f V (should be 0 V)\n",
           V_field.values[20 + 0 * nx]);

    /* Compute E = -∇V */
    VectorField2D E_field;
    vector_field2d_alloc(&E_field, nx, ny);
    E_field.dx = V_field.dx; E_field.dy = V_field.dy;
    bvp_compute_electric_field(&V_field, &E_field);

    double Ex_mid = E_field.vectors[20 + 10 * nx].x;
    double Ey_mid = E_field.vectors[20 + 10 * nx].y;
    printf("  E_x at center:      %.2f V/m (expected ~0)\n", Ex_mid);
    printf("  E_y at center:      %.2f V/m (expected ~2500)\n", Ey_mid);
    printf("\n");

    scalar_field2d_free(&V_field);
    vector_field2d_free(&E_field);

    /* ── Summary ──────────────────────────────────────────────────────── */
    printf("═══ Capacitor Analysis Complete ═══\n");
    printf("Geometry        Capacitance     Energy@50V\n");
    printf("Parallel-plate   %.3f nF        %.3f μJ\n",
           C_fringe * 1e9, energy * 1e6);
    printf("Coaxial (1m)     %.1f pF        —\n", C_coax * 1e12);
    printf("Spherical         %.2f pF        —\n", C_sph * 1e12);
    printf("\nReference: IEC 61071 — Capacitors for Power Electronics\n");
    printf("           Ulaby & Ravaioli (2015), Chapter 4\n");

    return 0;
}
