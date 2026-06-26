/**
 * @file ex2_waveguide.c
 * @brief Example 2: Rectangular Waveguide Mode Analysis (L6)
 *
 * Demonstrates:
 * - WR-90 (X-band) waveguide TE/TM mode analysis
 * - Cutoff frequency computation for TE_mn modes
 * - Propagation constant and wave impedance above cutoff
 * - Guide wavelength vs frequency
 *
 * Reference: Pozar, Microwave Engineering (2012) Ch.3
 * Build: make examples && ./build/ex2_waveguide
 */

#include "maxwell_defs.h"
#include "maxwell_solver.h"
#include "maxwell_sources.h"
#include <stdio.h>
#include <math.h>

int main(void)
{
    printf("=== Example 2: Rectangular Waveguide Analysis ===\n\n");

    /* WR-90 standard dimensions */
    double a = 0.02286; /* 0.9 inches = 22.86 mm */
    double b = 0.01016; /* 0.4 inches = 10.16 mm */

    printf("Waveguide: WR-90 (X-band)\n");
    printf("Dimensions: a=%.2f mm, b=%.2f mm\n", a*1000, b*1000);
    printf("Recommended operating range: 8.2 - 12.4 GHz\n\n");

    maxwell_material_t fs = maxwell_material_free_space();

    /* TE mode cutoff frequencies */
    printf("--- TE_mn Mode Cutoff Frequencies ---\n");
    printf("%-8s %-8s %-12s %-12s\n", "m", "n", "f_c (GHz)", "lambda_c (mm)");
    printf("------------------------------------------\n");

    for (int m = 0; m <= 2; m++) {
        for (int n = 0; n <= 2; n++) {
            if (m == 0 && n == 0) continue; /* TE_00 does not exist */

            double fc = maxwell_rect_waveguide_cutoff_freq(a, b, m, n, fs);
            double lambda_c = MAXWELL_C0 / fc;

            /* Only show modes below 30 GHz */
            if (fc < 30e9) {
                printf("TE_%d%d     fc=%-8.3f GHz  lambda_c=%-8.2f mm", m, n, fc/1e9, lambda_c*1000);
                if (fc >= 8.2e9 && fc <= 12.4e9)
                    printf("  [IN X-BAND]");
                printf("\n");
            }
        }
    }

    /* Detailed TE_10 analysis */
    printf("\n--- TE_10 Dominant Mode Analysis ---\n");
    maxwell_rect_waveguide_t wg;
    wg.a = a; wg.b = b;
    wg.fill = fs;
    maxwell_rect_waveguide_te_mode(&wg, 1, 0);

    printf("TE_10 cutoff frequency: %.3f GHz\n", wg.fc/1e9);
    printf("TE_10 cutoff wavelength: %.2f mm\n\n", MAXWELL_C0/wg.fc*1000);

    /* Sweep frequency above cutoff */
    printf("Frequency sweep (TE_10 mode):\n");
    printf("%-12s %-12s %-12s %-12s %-12s\n",
           "f (GHz)", "beta (rad/m)", "Z_TE (Ohm)", "lambda_g (mm)", "v_g/v_p");
    printf("--------------------------------------------------------------\n");

    double freqs[] = {8.0, 9.0, 10.0, 11.0, 12.0, 15.0, 20.0};
    for (int i = 0; i < 7; i++) {
        double f = freqs[i] * 1e9;
        double lambda = MAXWELL_C0 / f;
        double k = 2.0 * 3.14159265359 / lambda;
        double kc = wg.kc;
        double beta = (f > wg.fc) ? sqrt(k*k - kc*kc) : 0.0;
        double z_te = maxwell_rect_waveguide_impedance_te(MAXWELL_ETA0, wg.fc, f);
        double lambda_g = maxwell_rect_waveguide_guide_wavelength(lambda, wg.fc, f);

        if (f > wg.fc) {
            printf("%-12.1f %-12.2f %-12.1f %-12.2f %-12.3f\n",
                   f/1e9, beta, z_te, lambda_g*1000, sqrt(1-(wg.fc/f)*(wg.fc/f)));
        } else {
            printf("%-12.1f %-12s %-12s %-12s %-12s\n",
                   f/1e9, "cutoff", "N/A", "N/A", "N/A");
        }
    }

    /* TM mode analysis */
    printf("\n--- TM_11 Mode ---\n");
    maxwell_rect_waveguide_tm_mode(&wg, 1, 1);
    printf("TM_11 cutoff frequency: %.3f GHz\n", wg.fc/1e9);
    printf("TM_11 wave impedance at 15 GHz: %.1f Ohm\n",
           maxwell_rect_waveguide_impedance_tm(MAXWELL_ETA0, wg.fc, 15e9));

    /* Conductor loss estimate */
    printf("\n--- Conductor Loss (TE_10, copper walls) ---\n");
    maxwell_rect_waveguide_te_mode(&wg, 1, 0);
    double alpha_c = maxwell_rect_waveguide_conductor_loss(
        a, b, 10e9, wg.fc, 5.8e7, fs);
    printf("At 10 GHz: alpha_c = %.4f Np/m = %.3f dB/m\n",
           alpha_c, alpha_c * 8.685889638);

    printf("\n=== Example 2 Complete ===\n");
    return 0;
}
