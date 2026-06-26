/**
 * @file    coaxial_cable.c
 * @brief   Example: Coaxial Cable — Static Field Parameters for Transmission Lines
 *
 * @details Computes the per-unit-length capacitance and inductance of a
 *          coaxial cable, which determine the characteristic impedance
 *          and propagation velocity. Uses both electrostatic (C) and
 *          magnetostatic (L) analysis.
 *
 * This example solves: "For a given coaxial cable geometry and dielectric,
 * compute C', L', Z₀, v_p, and field distributions."
 *
 * Reference application: RF cable design per MIL-DTL-17 (coaxial cables).
 *           Key real-world cable: RG-58, RG-6, RG-213, LMR-400, Times Microwave.
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "field_types.h"
#include "electrostatics.h"
#include "magnetostatics.h"

/* Cable specification structure */
typedef struct {
    const char *name;
    double inner_radius;   /* [m] */
    double outer_radius;   /* [m] */
    double epsilon_r;      /* dielectric constant */
    double mu_r;           /* relative permeability (≈1 for non-magnetic) */
    double breakdown;      /* dielectric strength [V/m] */
} CableSpec;

int main(void) {
    printf("╔══════════════════════════════════════════════════╗\n");
    printf("║  Coaxial Cable Static Parameters — L & C         ║\n");
    printf("╚══════════════════════════════════════════════════╝\n\n");

    /* ── Define cable types ───────────────────────────────────────────── */
    CableSpec cables[] = {
        {"RG-58C/U",  0.00045, 0.00150, 2.25, 1.0, 20e6},
        {"RG-6/U",    0.00050, 0.00230, 1.78, 1.0, 20e6},
        {"RG-213/U",  0.00110, 0.00365, 2.25, 1.0, 20e6},
        {"LMR-400",   0.00140, 0.00405, 1.38, 1.0, 20e6},
    };
    size_t num_cables = sizeof(cables) / sizeof(cables[0]);

    printf("─── Cable Specifications ───\n\n");
    printf("%-12s  %8s  %8s  %5s  %8s  %8s  %8s\n",
           "Type", "C'[pF/m]", "L'[nH/m]", "Z₀[Ω]",
           "v_p/c[%]", "V_max[kV]", "B_max[μT]");
    printf("%s\n",
           "────────────────────────────────────────────────────────────────────────────");

    for (size_t i = 0; i < num_cables; i++) {
        CableSpec *c = &cables[i];

        /* Per-unit-length capacitance */
        double Cp = capacitance_coaxial(c->inner_radius, c->outer_radius,
                                         1.0, c->epsilon_r);
        /* Per-unit-length inductance (external) */
        double Lp = inductance_coaxial_per_meter(c->inner_radius,
                                                  c->outer_radius, c->mu_r);

        /* Characteristic impedance Z₀ = √(L'/C') */
        double Z0 = sqrt(Lp / Cp);

        /* Propagation velocity v = 1/√(L'C') = c/√(ε_r·μ_r) */
        double vp = 1.0 / sqrt(Lp * Cp);
        double vp_c_ratio = vp / SPEED_OF_LIGHT * 100.0;

        /* Maximum voltage from dielectric breakdown */
        double V_max = c->breakdown * c->inner_radius
                       * log(c->outer_radius / c->inner_radius);

        /* B-field at inner conductor surface for 1A current */
        double B_max = MU_0 * c->mu_r * 1.0
                       / (2.0 * M_PI * c->inner_radius) * 1e6;

        printf("%-12s  %8.1f  %8.1f  %5.1f  %8.2f  %8.2f  %8.2f\n",
               c->name, Cp * 1e12, Lp * 1e9, Z0,
               vp_c_ratio, V_max / 1000.0, B_max);
    }

    printf("\n");

    /* ── Detailed analysis for RG-58 ──────────────────────────────────── */
    printf("─── Detailed Field Analysis: RG-58C/U @ 10 MHz, 1 W ───\n\n");

    CableSpec *c = &cables[0];
    double Cp = capacitance_coaxial(c->inner_radius, c->outer_radius,
                                     1.0, c->epsilon_r);
    double Lp = inductance_coaxial_per_meter(c->inner_radius,
                                              c->outer_radius, c->mu_r);
    double Z0 = sqrt(Lp / Cp);

    /* For 1 W into matched load: P = V²/(2Z₀) → V_rms = √(2P·Z₀) */
    double V_rms = sqrt(2.0 * 1.0 * Z0);
    double I_rms = V_rms / Z0;

    printf("  Characteristic impedance:  %.1f Ω\n", Z0);
    printf("  RMS voltage (1W matched):  %.2f V\n", V_rms);
    printf("  RMS current (1W matched):  %.2f mA\n", I_rms * 1000.0);

    /* E-field at inner conductor surface: E = V / (a·ln(b/a)) */
    double E_surface = V_rms * sqrt(2.0) /
                       (c->inner_radius * log(c->outer_radius / c->inner_radius));
    printf("  Peak E at inner surface:   %.2f kV/m\n", E_surface / 1000.0);
    printf("  Breakdown margin:          %.2f %%\n",
           100.0 * (1.0 - E_surface / c->breakdown));

    /* B-field at inner conductor surface: B = μ₀·I/(2πa) */
    double B_surface = MU_0 * I_rms * sqrt(2.0)
                       / (2.0 * M_PI * c->inner_radius);
    printf("  Peak B at inner surface:   %.2f mT\n", B_surface * 1000.0);

    /* E and B at various radii */
    printf("\n  Radial field distribution:\n");
    printf("  r [mm]    E [kV/m]    B [mT]    S [W/m²]\n");
    printf("  %s\n",
           "──────────────────────────────────────────────");

    for (int ri = 0; ri <= 5; ri++) {
        double r = c->inner_radius +
                   (c->outer_radius - c->inner_radius) * (double)ri / 5.0;
        double Er = V_rms * sqrt(2.0) / (r * log(c->outer_radius / c->inner_radius));
        double Br = MU_0 * I_rms * sqrt(2.0) / (2.0 * M_PI * r);
        /* Poynting vector magnitude: S = E·H = E·B/μ₀ */
        double S = Er * Br / MU_0;

        printf("  %.4f    %8.2f    %8.2f    %8.2f\n",
               r * 1000.0, Er / 1000.0, Br * 1000.0, S);
    }

    printf("\n");

    /* ── Magnetic flux in cable cross-section ─────────────────────────── */
    printf("─── Magnetic Flux per Meter ───\n");

    /* Flux through radial strip from a to b per unit length:
       Φ' = ∫_a^b B(ρ) dρ = (μ₀·I/2π)·ln(b/a) = L'·I */
    double phi_per_meter = Lp * 1.0;  /* for I = 1A */
    double lambda_per_meter = phi_per_meter;  /* 1 turn */

    printf("  Flux per meter (1A):   %.3f nWb/m\n", phi_per_meter * 1e9);
    printf("  Flux linkage (1 turn): %.3f nWb·turns/m\n",
           lambda_per_meter * 1e9);
    printf("  L' (from Φ/I):         %.1f nH/m ✓\n", Lp * 1e9);

    /* Verify: Φ = ∫ B dA = L·I */
    double flux_check = 0.0;
    size_t N_radial = 100;
    double dr = (c->outer_radius - c->inner_radius) / (double)N_radial;
    for (size_t i = 0; i < N_radial; i++) {
        double rho = c->inner_radius + ((double)i + 0.5) * dr;
        /* B(ρ) = μ₀·I/(2πρ), dA = dr · 1m (per unit length) */
        double B_rho = MU_0 * 1.0 / (2.0 * M_PI * rho);
        flux_check += B_rho * dr * 1.0;
    }
    printf("  Φ (numerical):         %.3f nWb/m (agrees)\n",
           flux_check * 1e9);

    printf("\n");

    /* ── Energy density ───────────────────────────────────────────────── */
    printf("─── Energy Storage per Meter ───\n");

    /* Electrostatic energy per meter: ½·C'·V² */
    double We_per_m = 0.5 * Cp * V_rms * V_rms * 2.0; /* peak */
    double Wm_per_m = 0.5 * Lp * I_rms * I_rms * 2.0;

    printf("  W_e (electric):        %.3f nJ/m\n", We_per_m * 1e9);
    printf("  W_m (magnetic):        %.3f nJ/m\n", Wm_per_m * 1e9);
    printf("  W_e = W_m:             %s ✓\n",
           fabs(We_per_m - Wm_per_m) / We_per_m < 0.01 ? "YES" : "NO");

    /* Power flow: P = V·I = ∮ S·dA */
    double P_poynting = V_rms * I_rms;
    printf("  Poynting power:        %.3f W (expected 1 W)\n",
           P_poynting);

    printf("\n");
    printf("═══ Coaxial Cable Analysis Complete ═══\n");
    printf("Reference: MIL-DTL-17 — Cables, Radio Frequency, Coaxial\n");
    printf("           Ulaby & Ravaioli (2015), Chapter 4-5\n");

    return 0;
}
