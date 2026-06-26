/**
 * @file    example_multilayer.c
 * @brief   Example: Anti-Reflection Coating & Bragg Reflector Design
 *
 * Demonstrates the transfer matrix method for designing:
 *   1. Single-layer AR coating (V-coating)
 *   2. Bragg reflector (DBR) for high reflectance
 *   3. Broadband AR coating (W-coating)
 *
 * Application: Camera lens coating, laser mirrors, optical filters.
 *
 * L6: Canonical Problem — AR coating, Bragg reflector
 * L7: Application — Optical coating for camera lenses
 *
 * Reference: Macleod "Thin-Film Optical Filters" Ch.2-3
 */

#include "multilayer.h"
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

int main(void) {
    printf("=== Multilayer Optical Coating Design ===\n\n");

    double lambda0 = 550e-9;  /* Green light, design wavelength */
    double n_air = 1.0;
    double n_glass = 1.52;   /* BK7 glass */

    /* ---------------------------------------------------------------
     * 1. Bare Glass (No Coating)
     * --------------------------------------------------------------- */
    printf("--- 1. Bare Glass Substrate ---\n");
    MultilayerStack bare = {0, NULL, n_air, n_glass};
    double complex r, t;
    double R, T;
    multilayer_reflection_transmission(&bare, lambda0, &r, &R, &t, &T);
    printf("  R = %.2f%% (bare glass loses ~%.0f%% per surface)\n\n",
           R * 100.0, R * 100.0);

    /* ---------------------------------------------------------------
     * 2. Single-Layer AR Coating (MgF₂)
     * --------------------------------------------------------------- */
    printf("--- 2. Single-Layer AR Coating (MgF₂) ---\n");
    MultilayerStack ar = design_quarter_wave_ar(n_air, n_glass, lambda0);
    multilayer_print(&ar, lambda0);
    multilayer_reflection_transmission(&ar, lambda0, &r, &R, &t, &T);
    printf("  R at λ₀ = %.4f%% (theoretically 0%%)\n", R * 100.0);

    /* Spectrum scan */
    int n_pts = 100;
    double *R_spectrum = (double *)malloc((size_t)n_pts * sizeof(double));
    printf("\n  Wavelength scan (400-700 nm):\n");
    printf("    λ (nm)  |  R (%%)\n");
    printf("    ---------+--------\n");
    multilayer_spectrum(&ar, 400e-9, 700e-9, n_pts, R_spectrum);
    for (int i = 0; i < n_pts; i += 10) {
        double wl_nm = (400.0 + (300.0 * i / (n_pts - 1)));
        printf("    %7.1f  |  %5.2f\n", wl_nm, R_spectrum[i] * 100.0);
    }
    free(R_spectrum);
    multilayer_free(&ar);

    /* ---------------------------------------------------------------
     * 3. Bragg Reflector (TiO₂/MgF₂)
     * --------------------------------------------------------------- */
    printf("\n--- 3. Bragg Reflector (TiO₂ / MgF₂) ---\n");
    double n_H = 2.30;   /* TiO₂ (high index) */
    double n_L = 1.38;   /* MgF₂ (low index) */

    printf("  Design: (HL)^N at λ₀ = %.0f nm\n", lambda0 * 1e9);
    printf("  n_H = %.2f (TiO₂),  n_L = %.2f (MgF₂)\n\n", n_H, n_L);

    for (int N = 1; N <= 8; N++) {
        MultilayerStack dbr = design_bragg_reflector(n_H, n_L, lambda0,
                                                      N, n_air, n_air);
        multilayer_reflection_transmission(&dbr, lambda0, &r, &R, &t, &T);
        printf("  N = %d periods (%d layers):  R = %6.2f%%\n",
               N, 2*N, R * 100.0);
        multilayer_free(&dbr);
    }

    /* DBR stop-band scan for N=8 */
    printf("\n  DBR Stop-band (N=8):\n");
    MultilayerStack dbr8 = design_bragg_reflector(n_H, n_L, lambda0,
                                                   8, n_air, n_air);
    printf("    λ (nm)  |  R (%%)\n");
    printf("    ---------+--------\n");
    double *dbr_spectrum = (double *)malloc((size_t)n_pts * sizeof(double));
    multilayer_spectrum(&dbr8, 400e-9, 700e-9, n_pts, dbr_spectrum);
    for (int i = 0; i < n_pts; i += 5) {
        double wl_nm = (400.0 + (300.0 * i / (n_pts - 1)));
        printf("    %7.1f  |  %5.2f\n", wl_nm, dbr_spectrum[i] * 100.0);
    }
    free(dbr_spectrum);
    multilayer_free(&dbr8);

    /* ---------------------------------------------------------------
     * 4. Broadband AR Coating
     * --------------------------------------------------------------- */
    printf("\n--- 4. Broadband AR Coating (2-Layer) ---\n");
    MultilayerStack bbar = design_broadband_ar(n_air, n_glass, lambda0);
    multilayer_print(&bbar, lambda0);

    double *bbar_spectrum = (double *)malloc((size_t)n_pts * sizeof(double));
    multilayer_spectrum(&bbar, 400e-9, 700e-9, n_pts, bbar_spectrum);
    printf("  Wavelength scan (400-700 nm):\n");
    printf("    λ (nm)  |  R (%%)\n");
    printf("    ---------+--------\n");
    for (int i = 0; i < n_pts; i += 10) {
        double wl_nm = (400.0 + (300.0 * i / (n_pts - 1)));
        printf("    %7.1f  |  %5.2f\n", wl_nm, bbar_spectrum[i] * 100.0);
    }
    free(bbar_spectrum);
    multilayer_free(&bbar);

    printf("\n=== Design Complete ===\n");
    return 0;
}
