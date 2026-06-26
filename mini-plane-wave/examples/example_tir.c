/**
 * @file    example_tir.c
 * @brief   Example: Total Internal Reflection & Evanescent Waves
 *
 * Demonstrates total internal reflection (TIR), the evanescent field in
 * the rarer medium, and the Goos-Hänchen phase shift.
 *
 * Applications:
 *   - Fiber optic communication (waveguiding by TIR)
 *   - Frustrated total internal reflection (FTIR) touch sensors
 *   - Attenuated total reflection (ATR) spectroscopy
 *
 * L6: Canonical Problem — Total Internal Reflection
 * L7: Application — Fiber optic waveguiding
 *
 * Reference: Hecht §4.7, Ulaby §8-5
 */

#include "fresnel.h"
#include "propagation.h"
#include <complex.h>
#include <math.h>
#include <stdio.h>

int main(void) {
    printf("=== Total Internal Reflection & Evanescent Waves ===\n\n");

    /* Glass (n₁=1.5) to Air (n₂=1.0) */
    double n1 = 1.5;
    double n2 = 1.0;
    double theta_c = critical_angle(n1, n2);
    double theta_c_deg = theta_c * 180.0 / M_PI;

    printf("Interface: glass (n=%.1f) → air (n=%.1f)\n", n1, n2);
    printf("Critical angle θ_c = %.2f°\n\n", theta_c_deg);

    /* ---------------------------------------------------------------
     * 1. Sub-critical: normal transmission
     * --------------------------------------------------------------- */
    printf("--- 1. Sub-critical Incidence ---\n");
    double theta_sub = 30.0 * M_PI / 180.0;
    FresnelResult result;
    fresnel_full_solution(n1, n2, theta_sub, &result);

    printf("  θ_i = %.0f°\n", theta_sub * 180.0 / M_PI);
    printf("  θ_t = %.2f°\n", result.theta_t * 180.0 / M_PI);
    printf("  R_TE = %.4f  T_TE = %.4f\n", result.R_te, result.T_te);
    printf("  R_TM = %.4f  T_TM = %.4f\n", result.R_tm, result.T_tm);
    printf("  Energy conserved: R+T = %.16f (TE)\n\n", result.R_te + result.T_te);

    /* ---------------------------------------------------------------
     * 2. At Critical Angle
     * --------------------------------------------------------------- */
    printf("--- 2. At Critical Angle ---\n");
    fresnel_full_solution(n1, n2, theta_c, &result);
    printf("  θ_i = θ_c = %.2f°\n", theta_c_deg);
    printf("  θ_t = 90° (grazing emergence)\n");
    printf("  R_TE = %.6f  R_TM = %.6f\n\n", result.R_te, result.R_tm);

    /* ---------------------------------------------------------------
     * 3. Above Critical: Total Internal Reflection
     * --------------------------------------------------------------- */
    printf("--- 3. Total Internal Reflection (θ_i = 60°) ---\n");
    double theta_tir = 60.0 * M_PI / 180.0;
    fresnel_full_solution(n1, n2, theta_tir, &result);
    printf("  θ_i = 60° > θ_c (%.2f°)\n", theta_c_deg);
    printf("  TIR: |r| = 1, transmitted wave is evanescent\n");
    printf("  R_TE = %.10f (should be ~1)\n", result.R_te);
    printf("  R_TM = %.10f (should be ~1)\n\n", result.R_tm);

    /* ---------------------------------------------------------------
     * 4. Goos-Hänchen Phase Shift
     * --------------------------------------------------------------- */
    printf("--- 4. Goos-Hänchen Phase Shift ---\n");
    printf("  θ_i (°)  |  φ_TE (°)  |  φ_TM (°)  |  Δφ (°)\n");
    printf("  ---------+------------+------------+---------\n");

    for (double deg = theta_c_deg + 1.0; deg <= 85.0; deg += 5.0) {
        double theta_i = deg * M_PI / 180.0;
        double phi_te, phi_tm;
        goos_hanchen_phase(n1, n2, theta_i, &phi_te, &phi_tm);

        printf("  %8.1f  |  %9.2f  |  %9.2f  |  %7.2f\n",
               deg, phi_te * 180.0 / M_PI, phi_tm * 180.0 / M_PI,
               (phi_tm - phi_te) * 180.0 / M_PI);
    }

    /* ---------------------------------------------------------------
     * 5. Fiber Optic Application
     * --------------------------------------------------------------- */
    printf("\n--- 5. Fiber Optic Waveguiding ---\n");
    double n_core = 1.48;
    double n_clad = 1.46;
    double NA = sqrt(n_core * n_core - n_clad * n_clad);
    double theta_acc = asin(NA);

    printf("  Step-index fiber:  n_core = %.2f  n_clad = %.2f\n", n_core, n_clad);
    printf("  Numerical Aperture NA = %.4f\n", NA);
    printf("  Acceptance angle = %.2f° (half-angle)\n", theta_acc * 180.0 / M_PI);

    double theta_c_fiber = critical_angle(n_core, n_clad);
    printf("  Core-cladding critical angle = %.2f°\n",
           theta_c_fiber * 180.0 / M_PI);
    printf("  → Light guided by TIR at core-cladding interface\n");

    /* Attenuation in cladding: evanescent decay constant */
    double lambda0 = 1550e-9; /* Telecom wavelength */
    double k0 = 2.0 * M_PI / lambda0;
    double sin_theta = sin(85.0 * M_PI / 180.0);
    double gamma = k0 * sqrt(n_core * n_core * sin_theta * sin_theta
                              - n_clad * n_clad);
    double penetration = 1.0 / gamma;
    printf("  Evanescent penetration depth ≈ %.2f μm (in cladding at 85°)\n",
           penetration * 1e6);

    return 0;
}
