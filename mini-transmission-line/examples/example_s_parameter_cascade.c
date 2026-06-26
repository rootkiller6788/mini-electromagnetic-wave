/**
 * @file example_s_parameter_cascade.c
 * @brief L6 Example: S-Parameter Analysis of Cascaded Networks
 *
 * Demonstrates cascading multiple transmission line sections using
 * ABCD and T-parameter matrices, performing S-parameter conversion,
 * and computing the overall network response including frequency sweep.
 *
 * Knowledge: L6 — Network cascade analysis
 *            L5 — ABCD/T/S parameter conversion algorithms
 *            L7 — RF system design (Application — 5G, WiFi, GPS)
 *
 * Reference: Pozar §4.3–4.4
 */

#include "transmission_line.h"
#include "tl_parameters.h"
#include "tl_s_parameters.h"
#include "tl_impedance.h"
#include <stdio.h>
#include <math.h>
#include <complex.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#include <stdlib.h>

int main(void)
{
    printf("┌──────────────────────────────────────────────────┐\n");
    printf("│  S-Parameter Cascade Analysis                     │\n");
    printf("│  Reference: Pozar §4.3–4.4                       │\n");
    printf("└──────────────────────────────────────────────────┘\n\n");

    /* ------------------------------------------------------------------ */
    /* Build a three-section cascade:                                     */
    /*   [50Ω line 10mm] + [75Ω line 5mm] + [50Ω line 10mm]              */
    /* This represents an impedance step (discontinuity) section          */
    /* ------------------------------------------------------------------ */
    double freq = 5.0e9;                    /* 5 GHz operation            */
    double vp   = 1.5e8;                    /* phase velocity [m/s]       */
    double Z0_sys = 50.0;                   /* system impedance [Ω]       */

    /* Section 1: 50Ω line */
    TL_Parameters p1;
    p1.R = 0.1; p1.L = 250e-9; p1.G = 1e-5; p1.C = 100e-12; p1.freq = freq;
    TransmissionLine tl1 = tl_create(&p1, 0.010, Z0_sys, Z0_sys);

    /* Section 2: 75Ω line (wider impedance) */
    TL_Parameters p2;
    p2.R = 0.1; p2.L = 375e-9; p2.G = 1e-5; p2.C = 66.7e-12; p2.freq = freq;
    TransmissionLine tl2 = tl_create(&p2, 0.005, Z0_sys, Z0_sys);

    /* Section 3: 50Ω line */
    TransmissionLine tl3 = tl_create(&p1, 0.010, Z0_sys, Z0_sys);

    printf("Network Topology:\n");
    printf("  [Src:50Ω] → [TL1:50Ω,10mm] → [TL2:75Ω,5mm] → [TL3:50Ω,10mm] → [Load]\n\n");

    printf("Section Parameters:\n");
    printf("  TL1: Z₀=%.1fΩ, ℓ=10.0mm, γ=(%.4f+j%.4f)/m\n",
           tl1.Z0.Z0_mag, tl1.prop.alpha, tl1.prop.beta);
    printf("  TL2: Z₀=%.1fΩ, ℓ=5.0mm, γ=(%.4f+j%.4f)/m\n",
           tl2.Z0.Z0_mag, tl2.prop.alpha, tl2.prop.beta);
    printf("  TL3: Z₀=%.1fΩ, ℓ=10.0mm, γ=(%.4f+j%.4f)/m\n\n",
           tl3.Z0.Z0_mag, tl3.prop.alpha, tl3.prop.beta);

    /* ------------------------------------------------------------------ */
    /* Cascade using ABCD matrices                                        */
    /* ------------------------------------------------------------------ */
    TL_ABCDMatrix abcd1 = tl_abcd_compute(&tl1);
    TL_ABCDMatrix abcd2 = tl_abcd_compute(&tl2);
    TL_ABCDMatrix abcd3 = tl_abcd_compute(&tl3);

    TL_ABCDMatrix abcd12 = tl_abcd_cascade(&abcd1, &abcd2);
    TL_ABCDMatrix abcd_total = tl_abcd_cascade(&abcd12, &abcd3);

    printf("ABCD Matrix Cascade:\n");
    printf("  Matrix 1 (TL1): [%.4f+j%.4f  %.4f+j%.4f]\n",
           creal(abcd1.A), cimag(abcd1.A), creal(abcd1.B), cimag(abcd1.B));
    printf("                   [%.4f+j%.4f  %.4f+j%.4f]\n\n",
           creal(abcd1.C), cimag(abcd1.C), creal(abcd1.D), cimag(abcd1.D));

    printf("  Total Cascade:  [%.4f+j%.4f  %.4f+j%.4f]\n",
           creal(abcd_total.A), cimag(abcd_total.A),
           creal(abcd_total.B), cimag(abcd_total.B));
    printf("                   [%.4f+j%.4f  %.4f+j%.4f]\n\n",
           creal(abcd_total.C), cimag(abcd_total.C),
           creal(abcd_total.D), cimag(abcd_total.D));

    /* Verify reciprocity: AD − BC = 1 */
    double complex det = abcd_total.A * abcd_total.D
                       - abcd_total.B * abcd_total.C;
    printf("  Determinant (AD−BC): %.4f + j%.4f (should be 1+j0)\n\n",
           creal(det), cimag(det));

    /* ------------------------------------------------------------------ */
    /* Convert to S-parameters                                            */
    /* ------------------------------------------------------------------ */
    TL_SParameters S_total = tl_abcd_to_sparams(&abcd_total, Z0_sys);

    printf("S-Parameters of Total Cascade:\n");
    printf("  S11 = %.4f ∠ %.2f°   (|S11| = %.4f)\n",
           cabs(S_total.S11), carg(S_total.S11) * 180.0 / M_PI,
           cabs(S_total.S11));
    printf("  S21 = %.4f ∠ %.2f°   (|S21| = %.4f)\n",
           cabs(S_total.S21), carg(S_total.S21) * 180.0 / M_PI,
           cabs(S_total.S21));
    printf("  S12 = %.4f ∠ %.2f°   (|S12| = %.4f)\n",
           cabs(S_total.S12), carg(S_total.S12) * 180.0 / M_PI,
           cabs(S_total.S12));
    printf("  S22 = %.4f ∠ %.2f°   (|S22| = %.4f)\n\n",
           cabs(S_total.S22), carg(S_total.S22) * 180.0 / M_PI,
           cabs(S_total.S22));

    printf("System Performance:\n");
    printf("  |S21|² (power gain)  = %.4f (%.2f dB)\n",
           cabs(S_total.S21) * cabs(S_total.S21),
           20.0 * log10(cabs(S_total.S21)));
    printf("  Return Loss  = %.1f dB\n",
           -20.0 * log10(cabs(S_total.S11) + 1e-12));
    printf("  Insertion Loss = %.1f dB\n",
           -20.0 * log10(cabs(S_total.S21)));

    /* Stability */
    double K = tl_rollett_stability_K(&S_total);
    printf("  Stability K = %.4f (%s)\n",
           K, K > 1.0 ? "UNCONDITIONALLY STABLE" : "POTENTIALLY UNSTABLE");

    /* ------------------------------------------------------------------ */
    /* Frequency Sweep                                                    */
    /* ------------------------------------------------------------------ */
    printf("\nFrequency Sweep (0.5–10 GHz):\n");
    printf("  Freq(GHz) | |S11|(dB) | |S21|(dB) | VSWR  | Z_in(Ω)\n");
    printf("  ----------+----------+-----------+-------+---------\n");

    size_t N_sweep = 10;
    double freqs[10];
    for (size_t i = 0; i < N_sweep; i++) {
        freqs[i] = 0.5e9 + (double)i * 1.0e9;
    }

    TL_FreqSweep fs = tl_freqsweep_alloc(N_sweep);

    /* Update TLs for each frequency and re-cascade */
    for (size_t i = 0; i < N_sweep; i++) {
        p1.freq = freqs[i]; p2.freq = freqs[i];
        TransmissionLine tl1_f = tl_create(&p1, 0.010, Z0_sys, Z0_sys);
        TransmissionLine tl2_f = tl_create(&p2, 0.005, Z0_sys, Z0_sys);
        TransmissionLine tl3_f = tl_create(&p1, 0.010, Z0_sys, Z0_sys);

        TL_ABCDMatrix a1 = tl_abcd_compute(&tl1_f);
        TL_ABCDMatrix a2 = tl_abcd_compute(&tl2_f);
        TL_ABCDMatrix a3 = tl_abcd_compute(&tl3_f);
        TL_ABCDMatrix a12 = tl_abcd_cascade(&a1, &a2);
        TL_ABCDMatrix a_total = tl_abcd_cascade(&a12, &a3);

        TL_SParameters Sf = tl_abcd_to_sparams(&a_total, Z0_sys);

        double complex Zin = tl_input_impedance(&tl1_f, tl1_f.length);

        printf("  %9.2f | %9.2f | %9.2f | %5.2f | %.1f+j%.1f\n",
               freqs[i] / 1e9,
               20.0 * log10(cabs(Sf.S11) + 1e-12),
               20.0 * log10(cabs(Sf.S21)),
               (1.0 + cabs(Sf.S11)) / (1.0 - cabs(Sf.S11) + 1e-12),
               creal(Zin), cimag(Zin));
    }

    tl_freqsweep_free(&fs);

    printf("\n─── End of S-Parameter Cascade Example ───\n");
    return 0;
}
