/**
 * @file    solenoid_field.c
 * @brief   Example: Solenoid and Electromagnet Design — Static Magnetic Fields
 *
 * @details Computes the magnetic field, inductance, energy storage, and
 *          force characteristics of solenoid electromagnets. Covers:
 *          - Ideal and finite-length solenoid field on-axis
 *          - Inductance calculation and energy storage
 *          - Magnetic circuit analysis
 *          - Force between magnetic dipoles
 *          - Toroid field computation
 *
 * This example solves: "Design a solenoid to produce a specified B-field
 * with given power constraints."
 *
 * Reference application: MRI gradient coils, particle accelerator magnets,
 *           industrial electromagnets, relay/solenoid actuators.
 *           Relevant to Tesla, SpaceX (electric propulsion), and
 *           maglev (magnetic levitation) technologies.
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "field_types.h"
#include "magnetostatics.h"
#include "multipole.h"

int main(void) {
    printf("╔══════════════════════════════════════════════════╗\n");
    printf("║   Solenoid & Electromagnet — Static B-Field      ║\n");
    printf("╚══════════════════════════════════════════════════╝\n\n");

    /* ── 1. Ideal Solenoid ────────────────────────────────────────────── */
    printf("─── 1. Ideal Long Solenoid Design ───\n\n");

    double turns = 500.0;          /* N = 500 turns */
    double length = 0.20;          /* l = 20 cm */
    double radius = 0.02;          /* r = 2 cm */
    double current = 2.0;          /* I = 2 A */
    double mu_r = 1.0;             /* air core */

    double n = turns / length;     /* turns per meter = 2500 */
    double area = M_PI * radius * radius;

    MagneticFluxDensity B = B_solenoid_ideal(n, current, mu_r);
    double L = inductance_solenoid(turns, area, length, mu_r);
    double W = magnetic_energy_inductor(L, current);

    printf("  Design parameters:\n");
    printf("    Turns N          = %.0f\n", turns);
    printf("    Length l         = %.2f m\n", length);
    printf("    Radius r         = %.2f cm\n", radius * 100.0);
    printf("    n = N/l          = %.0f turns/m\n", n);
    printf("    Current I        = %.1f A\n", current);
    printf("    Cross section A  = %.2f cm²\n", area * 10000.0);
    printf("\n");
    printf("  Results:\n");
    printf("    B-field (inside) = %.3f mT\n", B.magnitude * 1000.0);
    printf("    Inductance L     = %.3f mH\n", L * 1000.0);
    printf("    Stored energy W  = %.3f mJ\n", W * 1000.0);
    printf("    Flux Φ = B·A     = %.3f μWb\n",
           B.magnitude * area * 1e6);

    /* Wire gauge estimation: AWG from current */
    double current_density = 4.0; /* A/mm² for copper (conservative) */
    double wire_area_mm2 = current / current_density;
    printf("    Wire cross-sec.  ≈ %.3f mm² (≈ AWG %.0f)\n",
           wire_area_mm2, 20.0 - 5.0 * log10(wire_area_mm2 / 0.518));
    printf("\n");

    /* ── 2. Solenoid with Iron Core ───────────────────────────────────── */
    printf("─── 2. Iron-Core Solenoid (μ_r = 2000) ───\n\n");

    mu_r = 2000.0;  /* soft iron */
    B = B_solenoid_ideal(n, current, mu_r);
    L = inductance_solenoid(turns, area, length, mu_r);
    W = magnetic_energy_inductor(L, current);

    printf("  With Fe core (μ_r=2000):\n");
    printf("    B-field           = %.2f T\n", B.magnitude);
    printf("    Inductance L      = %.2f H\n", L);
    printf("    Stored energy     = %.2f J\n", W);

    /* Saturation check */
    double B_sat_fe = 1.6;  /* saturation flux density of iron [T] */
    if (B.magnitude > B_sat_fe) {
        printf("    ⚠ WARNING: B exceeds Fe saturation (1.6 T)!\n");
        /* Current to stay below saturation */
        double I_max = B_sat_fe / (MU_0 * mu_r * n);
        printf("    Max recommended I = %.3f A\n", I_max);
    }
    printf("\n");

    /* ── 3. Toroidal Coil ─────────────────────────────────────────────── */
    printf("─── 3. Toroidal Coil (Closed Magnetic Circuit) ───\n\n");

    double N_toroid = 200.0;
    double I_toroid = 1.0;
    double r_inner = 0.03;   /* 3 cm */
    double r_outer = 0.05;   /* 5 cm */
    double height = 0.02;    /* 2 cm */
    double r_mean = (r_inner + r_outer) / 2.0;

    MagneticFluxDensity B_tor = B_toroid(N_toroid, I_toroid, r_mean, 2000.0);
    double L_tor = inductance_toroid(N_toroid, height, r_inner, r_outer, 2000.0);
    double W_tor = magnetic_energy_inductor(L_tor, I_toroid);

    printf("  Toroid geometry:\n");
    printf("    Inner radius   = %.2f cm\n", r_inner * 100.0);
    printf("    Outer radius   = %.2f cm\n", r_outer * 100.0);
    printf("    Height         = %.2f cm\n", height * 100.0);
    printf("    Mean radius    = %.2f cm\n", r_mean * 100.0);
    printf("    Turns N        = %.0f\n", N_toroid);
    printf("\n");
    printf("  B at mean radius = %.3f T\n", B_tor.magnitude);
    printf("  Inductance L     = %.3f H\n", L_tor);
    printf("  Stored energy    = %.3f J\n", W_tor);

    /* B-field across the cross-section */
    printf("\n  B-field radial variation (φ=0):\n");
    printf("  ρ [mm]    B [T]\n");
    printf("  %s\n", "──────────────────");

    for (int i = 0; i <= 5; i++) {
        double rho = r_inner + (r_outer - r_inner) * (double)i / 5.0;
        MagneticFluxDensity B_i = B_toroid(N_toroid, I_toroid, rho, 2000.0);
        printf("  %.1f     %.4f\n", rho * 1000.0, B_i.magnitude);
    }
    printf("\n");

    /* ── 4. Magnetic Dipole Interaction ───────────────────────────────── */
    printf("─── 4. Magnetic Dipole-Dipole Force ───\n\n");

    /* Two small bar magnets modeled as magnetic dipoles */
    /* Magnet 1: m = 1 A·m² along z, at origin */
    Vec3 m1 = {0.0, 0.0, 1.0};
    Vec3 pos1 = {0.0, 0.0, 0.0};

    /* Magnet 2: same, at (0, 0, 0.05) – 5 cm away */
    Vec3 m2 = {0.0, 0.0, 1.0};
    Vec3 pos2 = {0.0, 0.0, 0.05};

    /* Field from dipole 1 at dipole 2's position */
    MagneticFluxDensity B12 = magnetic_dipole_field(m1, pos1, pos2, 1.0);
    printf("  Dipole 1 moment:      (0, 0, 1.0) A·m²\n");
    printf("  Dipole 2 position:    (0, 0, 0.05) m\n");
    printf("  B₁ at dipole 2:       (%.4f, %.4f, %.4f) mT\n",
           B12.vector.x * 1000.0, B12.vector.y * 1000.0,
           B12.vector.z * 1000.0);

    /* Force direction: aligned dipoles along z-axis attract */
    Vec3 torque = magnetic_dipole_torque(m2, &B12);
    double U = magnetic_dipole_energy(m2, &B12);

    printf("  Torque on dipole 2:   |τ| = %.4f N·m\n",
           vec3_magnitude(torque));
    printf("  Potential energy:     U = %.6f J\n", U);
    printf("  (Negative → attractive, aligned dipoles)\n");

    /* Force between electric dipoles for comparison */
    ElectricDipole ed1, ed2;
    ed1.position = pos1; ed1.moment = m1;
    ed1.charge = 1.0; ed1.separation = 0.01;
    ed2.position = pos2; ed2.moment = m2;
    ed2.charge = 1.0; ed2.separation = 0.01;

    Vec3 F_dipole = dipole_dipole_force(&ed1, &ed2, 1.0);
    printf("  Electric analog force:|F| = %.6f N (same form)\n\n",
           vec3_magnitude(F_dipole));

    /* ── 5. Multipole Expansion of a Current Loop ─────────────────────── */
    printf("─── 5. Multipole Expansion of Circular Loop ───\n\n");

    CircularLoop loop;
    loop.center = pos1;
    loop.normal.x = 0.0; loop.normal.y = 0.0; loop.normal.z = 1.0;
    loop.radius = 0.02;   /* 2 cm */
    loop.current = 1.0;

    Vec3 m_loop = magnetic_dipole_moment(&loop);
    printf("  Loop radius:     %.2f cm\n", loop.radius * 100.0);
    printf("  Loop current:    %.1f A\n", loop.current);
    printf("  Area:            %.4f cm²\n", M_PI * loop.radius * loop.radius * 10000.0);
    printf("  Dipole moment m: (%.6f, %.6f, %.6f) A·m²\n",
           m_loop.x, m_loop.y, m_loop.z);

    /* Field on axis at various distances */
    printf("\n  On-axis B-field vs distance:\n");
    printf("  z [cm]     B_z [μT]     Dipole approx [μT]\n");
    printf("  %s\n", "─────────────────────────────────────────────");

    for (int i = 1; i <= 5; i++) {
        double z = (double)i * 0.02;  /* 2, 4, 6, 8, 10 cm */
        Vec3 field_pt = {0.0, 0.0, z};

        MagneticFluxDensity B_exact =
            biot_savart_loop_axis(&loop, field_pt, 1.0);

        MagneticFluxDensity B_dipole =
            magnetic_dipole_field(m_loop, pos1, field_pt, 1.0);

        printf("  %.1f       %8.2f       %8.2f\n",
               z * 100.0, B_exact.magnitude * 1e6,
               B_dipole.magnitude * 1e6);
    }
    printf("\n");

    /* ── 6. Solenoid Force ────────────────────────────────────────────── */
    printf("─── 6. Solenoid Actuator Force Estimate ───\n\n");

    /* Force on a plunger: F = ½·I²·dL/dx
       Approximate for solenoid with moving iron plunger:
       dL/dx ≈ μ₀·μ_r·N²·A / l² = L / l */
    double dL_dx = L / length;  /* rough estimate */
    double F_plunger = 0.5 * current * current * dL_dx;

    printf("  Solenoid actuator:\n");
    printf("    Current I       = %.1f A\n", current);
    printf("    dL/dx (est)     = %.2f H/m\n", dL_dx);
    printf("    Force F         = %.2f N  (≈ %.1f g)\n",
           F_plunger, F_plunger * 1000.0 / 9.81);
    printf("    With Fe core:     ~%.0f N (×μ_r ≈ 2000)\n",
           F_plunger * 2000.0);

    printf("\n");

    /* ── Summary ──────────────────────────────────────────────────────── */
    printf("═══ Solenoid & Electromagnet Analysis Complete ═══\n\n");
    printf("Configuration         B-field      L          Energy\n");
    printf("Air solenoid (2A)     %.1f mT      %.3f mH    %.3f mJ\n",
           MU_0 * n * current * 1000.0, L * 1000.0, W * 1000.0);
    printf("Fe solenoid (2A)      %.2f T       %.2f H     %.2f J\n",
           MU_0 * 2000.0 * n * current, L, W);
    printf("Fe toroid (1A)        %.3f T       %.3f H     %.3f J\n",
           B_tor.magnitude, L_tor, W_tor);
    printf("\n");
    printf("Reference: Ulaby & Ravaioli (2015), Chapter 5\n");
    printf("           Boldea & Nasar, \"Electric Drives\" (2016)\n");

    return 0;
}
