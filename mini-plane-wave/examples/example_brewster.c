/**
 * @file    example_brewster.c
 * @brief   Example: Brewster Angle — TM Reflection Vanishes
 *
 * Demonstrates the Brewster angle phenomenon where TM-polarized light
 * has zero reflection at a dielectric interface.
 *
 * Application: Brewster windows in lasers, polarizing beam splitters.
 *
 * L6: Canonical Problem — Fresnel equations at Brewster angle
 * L7: Application — Laser cavity Brewster window design
 *
 * Reference: Hecht §4.6, Ulaby §8-3
 */

#include "fresnel.h"
#include "plane_wave.h"
#include <complex.h>
#include <math.h>
#include <stdio.h>

int main(void) {
    printf("=== Brewster Angle Demonstration ===\n\n");

    /* Air (n₁=1.0) to Glass (n₂=1.5) */
    double n1 = 1.0;
    double n2 = 1.5;
    double theta_B = brewster_angle(n1, n2);
    double theta_B_deg = theta_B * 180.0 / M_PI;

    printf("Interface: air (n=%.1f) → glass (n=%.1f)\n", n1, n2);
    printf("Brewster angle θ_B = %.2f°\n", theta_B_deg);
    printf("tan(θ_B) = n₂/n₁ = %.3f (expected: %.3f)\n\n", tan(theta_B), n2/n1);

    /* Compute Fresnel coefficients for a range of angles */
    printf("%-10s %-12s %-12s %-12s %-12s\n",
           "θ_i (°)", "R_TE", "T_TE", "R_TM", "T_TM");
    printf("--------------------------------------------------------------\n");

    for (int i = 0; i <= 18; i++) {
        double theta_deg = 5.0 * i;
        double theta_i = theta_deg * M_PI / 180.0;
        double theta_t;
        snells_law(n1, n2, theta_i, &theta_t);

        double complex eta1 = ETA_0 / n1;
        double complex eta2 = ETA_0 / n2;

        double R_te = fresnel_R_te(eta1, eta2, theta_i, theta_t);
        double T_te = fresnel_T_te(eta1, eta2, theta_i, theta_t);
        double R_tm = fresnel_R_tm(eta1, eta2, theta_i, theta_t);
        double T_tm = fresnel_T_tm(eta1, eta2, theta_i, theta_t);

        printf("%-10.1f %-12.6f %-12.6f %-12.6f %-12.6f\n",
               theta_deg, R_te, T_te, R_tm, T_tm);
    }

    /* Verification: TM reflection should be ~0 at Brewster angle */
    double theta_t_B;
    snells_law(n1, n2, theta_B, &theta_t_B);
    double complex eta1 = ETA_0 / n1;
    double complex eta2 = ETA_0 / n2;
    double R_tm_at_B = fresnel_R_tm(eta1, eta2, theta_B, theta_t_B);

    printf("\nVerification:\n");
    printf("  TM reflectance at θ_B: %.2e (expected: ~0)\n", R_tm_at_B);
    printf("  → TM-polarized light passes WITHOUT reflection at Brewster angle!\n");

    /* Application: Brewster window in a He-Ne laser */
    printf("\n--- Application: He-Ne Laser Brewster Window ---\n");
    printf("  Laser tube sealed with glass windows at Brewster angle.\n");
    printf("  TM-polarized laser light passes with zero loss.\n");
    printf("  This enforces linear polarization of the laser output.\n");

    double n_glass = 1.5;
    double theta_B_glass = brewster_angle(1.0, n_glass);
    printf("  θ_B(glass) = %.2f° — typical He-Ne laser tube window angle\n",
           theta_B_glass * 180.0 / M_PI);

    return 0;
}
