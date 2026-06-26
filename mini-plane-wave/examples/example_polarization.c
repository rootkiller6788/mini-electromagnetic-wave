/**
 * @file    example_polarization.c
 * @brief   Example: Polarization Optics — Jones Calculus in Action
 *
 * Demonstrates the full Jones calculus for polarization manipulation:
 *   - Generation of various polarization states
 *   - Wave plate operations (λ/4, λ/2)
 *   - Stokes parameter analysis
 *   - Poincaré sphere mapping
 *
 * Application: Polarization control in optics, LCD displays,
 *              optical isolators, polarization microscopy.
 *
 * L6: Canonical Problem — Polarization state manipulation
 * L7: Application — Quarter-wave plate design
 *
 * Reference: Hecht §8.2-8.7, Collett "Polarized Light"
 */

#include "plane_wave.h"
#include "polarization.h"
#include <complex.h>
#include <math.h>
#include <stdio.h>

int main(void) {
    printf("=== Polarization Optics Demonstration ===\n\n");

    /* ---------------------------------------------------------------
     * 1. Generate Various Polarization States
     * --------------------------------------------------------------- */
    printf("--- 1. Polarization State Synthesis ---\n\n");

    /* Linear horizontal */
    JonesVector jv_h = jones_linear(0.0);
    StokesParams sp_h = jones_to_stokes(&jv_h);
    printf("  Linear Horizontal:  J = [1, 0]\n");
    printf("    Stokes: S=(%.2f, %.2f, %.2f, %.2f)\n\n", sp_h.S0, sp_h.S1, sp_h.S2, sp_h.S3);

    /* Linear at 45° */
    JonesVector jv_45 = jones_linear(M_PI_4);
    StokesParams sp_45 = jones_to_stokes(&jv_45);
    printf("  Linear 45°:  J = [1,1]/√2\n");
    printf("    Stokes: S=(%.2f, %.2f, %.2f, %.2f)\n\n", sp_45.S0, sp_45.S1, sp_45.S2, sp_45.S3);

    /* Right circular */
    JonesVector jv_rcp = jones_circular(-1);
    StokesParams sp_rcp = jones_to_stokes(&jv_rcp);
    printf("  Right Circular (RCP):  J = [1, -j]/√2\n");
    printf("    Stokes: S=(%.2f, %.2f, %.2f, %.2f)\n", sp_rcp.S0, sp_rcp.S1, sp_rcp.S2, sp_rcp.S3);
    printf("    DOP = %.6f\n\n", stokes_degree_of_polarization(&sp_rcp));

    /* Elliptical */
    JonesVector jv_ell = jones_elliptical(1.0, 0.5, M_PI / 6.0, M_PI / 3.0);
    double psi, chi, ar;
    compute_polarization_ellipse(&jv_ell, &psi, &chi, &ar);
    printf("  Elliptical:  J built from (a=1, b=0.5, φ=30°, δ=60°)\n");
    printf("    Orientation ψ = %.2f°\n", psi * 180.0 / M_PI);
    printf("    Ellipticity χ = %.2f°\n", chi * 180.0 / M_PI);
    printf("    Axial ratio AR = %.3f\n\n", ar);

    /* ---------------------------------------------------------------
     * 2. Quarter-Wave Plate Operation
     * --------------------------------------------------------------- */
    printf("--- 2. Quarter-Wave Plate: Linear 45° → Circular ---\n\n");

    JonesVector jv_in = jones_linear(M_PI_4);
    JonesVector jv_qwp = apply_quarter_wave_plate(&jv_in, 0.0);

    PolarizationType pt_in  = classify_polarization(&jv_in);
    PolarizationType pt_out = classify_polarization(&jv_qwp);
    StokesParams sp_out = jones_to_stokes(&jv_qwp);

    printf("  Input:  Linear at 45°  (type = %d)\n", pt_in);
    printf("  QWP fast axis: 0° (horizontal)\n");
    printf("  Output: type = %d (4=RCP, 5=LCP)\n", pt_out);
    printf("  Output Stokes: S=(%.2f, %.2f, %.2f, %.2f)\n\n",
           sp_out.S0, sp_out.S1, sp_out.S2, sp_out.S3);

    /* ---------------------------------------------------------------
     * 3. Half-Wave Plate: Polarization Rotation
     * --------------------------------------------------------------- */
    printf("--- 3. Half-Wave Plate: Rotates Linear by 2θ ---\n\n");

    printf("  Input: Linear at 0° (horizontal)\n");
    printf("  HWP fast axis angle vs output orientation:\n");
    printf("    θ_fast (°)  |  ψ_out (°)\n");
    printf("    ------------+-----------\n");

    for (int i = 0; i <= 90; i += 15) {
        double theta = i * M_PI / 180.0;
        JonesVector jv_out_hwp = apply_half_wave_plate(&jv_h, theta);
        double psi_out, chi_out, ar_out;
        compute_polarization_ellipse(&jv_out_hwp, &psi_out, &chi_out, &ar_out);
        printf("    %10.0f  |  %8.2f\n", (double)i, psi_out * 180.0 / M_PI);
    }

    /* ---------------------------------------------------------------
     * 4. Polarizer — Malus's Law
     * --------------------------------------------------------------- */
    printf("\n--- 4. Linear Polarizer — Malus's Law ---\n\n");
    printf("  I_out/I_in = cos²(θ) (transmission through polarizer)\n");
    printf("    θ (°)  |  Transmission\n");
    printf("    -------+--------------\n");

    /* Input: 1 W/m² linear at 0° through polarizer at angle θ */
    for (int i = 0; i <= 90; i += 10) {
        double theta = i * M_PI / 180.0;
        JonesVector jv_out_pol = apply_linear_polarizer(&jv_h, theta);
        double I_out = cabs(jv_out_pol.Ex) * cabs(jv_out_pol.Ex)
                       + cabs(jv_out_pol.Ey) * cabs(jv_out_pol.Ey);
        printf("    %6.0f  |  %12.6f  (cos² = %.6f)\n",
               (double)i, I_out, cos(theta) * cos(theta));
    }

    /* ---------------------------------------------------------------
     * 5. Poincaré Sphere Mapping
     * --------------------------------------------------------------- */
    printf("\n--- 5. Poincaré Sphere — Polarization State Map ---\n\n");

    printf("  State              |  s₁       s₂       s₃\n");
    printf("  -------------------+-------------------------\n");

    const char *labels[] = {"H (0°)", "V (90°)", "+45°", "-45°",
                            "RCP", "LCP"};
    JonesVector states[] = {
        {1.0, 0.0},        /* H */
        {0.0, 1.0},        /* V */
        {1.0/sqrt(2.0), 1.0/sqrt(2.0)},  /* +45° */
        {1.0/sqrt(2.0), -1.0/sqrt(2.0)}, /* -45° */
        {1.0/sqrt(2.0), -1.0/sqrt(2.0)*I}, /* RCP */
        {1.0/sqrt(2.0), 1.0/sqrt(2.0)*I}   /* LCP */
    };

    for (int i = 0; i < 6; i++) {
        StokesParams sp = jones_to_stokes(&states[i]);
        double s1, s2, s3;
        poincare_sphere_coords(&sp, &s1, &s2, &s3);
        printf("  %-18s | %+7.4f  %+7.4f  %+7.4f\n", labels[i], s1, s2, s3);
    }

    /* Check orthogonality: H and V should be antipodal */
    StokesParams sp_H = jones_to_stokes(&states[0]);
    StokesParams sp_V = jones_to_stokes(&states[1]);
    double sep_HV = poincare_sphere_separation(&sp_H, &sp_V);
    printf("\n  Poincaré separation H↔V = %.2f° (expected 180°)\n",
           sep_HV * 180.0 / M_PI);

    StokesParams sp_R = jones_to_stokes(&states[4]);
    StokesParams sp_L = jones_to_stokes(&states[5]);
    double sep_R_L = poincare_sphere_separation(&sp_R, &sp_L);
    printf("  Poincaré separation RCP↔LCP = %.2f° (expected 180°)\n",
           sep_R_L * 180.0 / M_PI);

    return 0;
}
