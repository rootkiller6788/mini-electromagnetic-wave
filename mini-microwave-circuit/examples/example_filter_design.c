/**
 * @file example_filter_design.c
 * @brief End-to-end bandpass filter design: 2.4 GHz WiFi BPF
 *
 * Demonstrates the complete microwave filter design flow:
 *   1. Choose approximation (Chebyshev, 0.1 dB ripple)
 *   2. Compute low-pass prototype values
 *   3. Transform to bandpass
 *   4. Convert to coupled-line microstrip implementation
 *   5. Analyze insertion loss vs frequency
 *
 * L6: Canonical problem — Bandpass filter design
 * L7: Application — 2.4 GHz WiFi bandpass filter (ISM band 2400-2483.5 MHz)
 */
#include <stdio.h>
#include <math.h>
#include "../include/microwave_filter.h"
#include "../include/microstrip_line.h"

int main(void) {
    printf("========================================\n");
    printf("  2.4 GHz WiFi Bandpass Filter Design\n");
    printf("========================================\n\n");

    /* Design specifications */
    double fc = 2.442e9;       /* Center frequency: 2.442 GHz */
    double bw = 83.5e6;        /* Bandwidth: 83.5 MHz (WiFi channel) */
    double ripple_db = 0.1;    /* Passband ripple: 0.1 dB */
    int order = 3;             /* 3rd order filter */
    double Z0 = 50.0;          /* System impedance */
    double er = 3.66;          /* RO4350B substrate */
    double h = 0.508e-3;       /* 20 mil substrate height */

    printf("Specifications:\n");
    printf("  Center frequency: %.3f GHz\n", fc / 1e9);
    printf("  Bandwidth: %.1f MHz\n", bw / 1e6);
    printf("  Fractional BW: %.1f%%\n", 100.0 * bw / fc);
    printf("  Order: %d (Chebyshev, %.1f dB ripple)\n", order, ripple_db);
    printf("  Substrate: RO4350B (εr=%.2f, h=%.3f mm)\n\n", er, h * 1e3);

    /* Step 1: Low-pass prototype */
    double g[6]; /* g[0..order+1] */
    int ret = chebyshev_lpf_prototype(order, ripple_db, g);
    if (!ret) {
        printf("ERROR: Prototype computation failed\n");
        return 1;
    }

    printf("Step 1: Low-Pass Prototype Values\n");
    for (int i = 0; i <= order + 1; i++) {
        printf("  g[%d] = %.4f\n", i, g[i]);
    }

    /* Step 2: Transform to bandpass */
    double L_bp[6], C_bp[6];
    lpf_to_bpf_scale(g, order, fc, bw, Z0, L_bp, C_bp);

    printf("\nStep 2: Bandpass Elements\n");
    for (int i = 0; i < 2 * order; i++) {
        if (L_bp[i] > 0.0) {
            printf("  L[%d] = %.3f nH, C[%d] = %.3f pF\n",
                   i, L_bp[i] * 1e9, i, C_bp[i] * 1e12);
        }
    }

    /* Step 3: Coupled-line design */
    double Z0e[6], Z0o[6];
    ret = coupled_line_bandpass(order, g, fc, bw, Z0, Z0e, Z0o);
    if (!ret) {
        printf("ERROR: Coupled-line design failed\n");
        return 1;
    }

    printf("\nStep 3: Coupled-Line Implementation\n");
    printf("  Section  Even-Mode Z₀e (Ω)  Odd-Mode Z₀o (Ω)  Coupling (dB)\n");
    printf("  -------  -----------------  -----------------  -------------\n");
    for (int i = 0; i <= order; i++) {
        double coupling = 20.0 * log10((Z0e[i] - Z0o[i]) / (Z0e[i] + Z0o[i]));
        printf("  %d        %.1f              %.1f              %.1f\n",
               i, Z0e[i], Z0o[i], coupling);
    }

    /* Step 4: Microstrip dimensions */
    printf("\nStep 4: Microstrip Dimensions (RO4350B, h=%.3f mm)\n", h * 1e3);
    printf("  Resonator λ/2 length at fc:\n");

    /* Estimate width for Z0=50Ω line */
    double w_50;
    microstrip_width_for_z(50.0, h, er, &w_50);
    double ereff_50 = microstrip_effective_er(w_50, h, er);
    double lambda_g = microstrip_guided_wavelength(fc, w_50, h, er);
    double half_lambda = lambda_g / 2.0;

    printf("    50Ω line width: %.2f mm\n", w_50 * 1e3);
    printf("    ε_eff: %.3f\n", ereff_50);
    printf("    λ_g/2 = %.2f mm\n\n", half_lambda * 1e3);

    /* Step 5: Frequency response */
    printf("Step 5: Frequency Response (Insertion Loss)\n");
    printf("  Frequency (GHz)  |  IL (dB)\n");
    printf("  ---------------  |  --------\n");

    double freqs[] = {2.0e9, 2.2e9, 2.35e9, 2.40e9, 2.42e9, 2.442e9,
                      2.46e9, 2.48e9, 2.5e9, 2.6e9, 2.8e9, 3.0e9};
    int n_freqs = sizeof(freqs) / sizeof(freqs[0]);

    for (int i = 0; i < n_freqs; i++) {
        double omega_norm = fabs((freqs[i] - fc) / (bw / 2.0));
        if (omega_norm < 0.01) omega_norm = 0.01;
        double il = filter_insertion_loss(omega_norm, order,
                                           FILTER_APPROX_CHEBYSHEV, ripple_db);
        printf("  %.3f            |  %.2f\n", freqs[i] / 1e9, il);
    }

    /* Step 6: Loss estimate */
    printf("\nStep 6: Loss Budget\n");
    double sigma = 5.8e7; /* Copper */
    double tand = 0.0037; /* RO4350B loss tangent */
    double alpha_cond = microstrip_conductor_loss(w_50, h, er, 50.0, sigma, fc);
    double alpha_diel = microstrip_dielectric_loss(w_50, h, er, tand, fc);

    printf("  Conductor loss: %.2f dB/m\n", alpha_cond);
    printf("  Dielectric loss: %.2f dB/m\n", alpha_diel);
    printf("  Total loss: %.2f dB/m\n", alpha_cond + alpha_diel);
    printf("  Estimated filter insertion loss: %.2f dB (unloaded Q effect)\n",
           (alpha_cond + alpha_diel) * half_lambda * order * 0.5);

    printf("\n=== Filter Design Complete ===\n");
    return 0;
}
