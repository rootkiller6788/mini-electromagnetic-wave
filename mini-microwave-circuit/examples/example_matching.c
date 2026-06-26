/**
 * @file example_matching.c
 * @brief End-to-end impedance matching design: 50Ω matching for complex load
 *
 * Demonstrates complete impedance matching design using multiple techniques:
 *   1. L-network (lumped element)
 *   2. Single-stub (distributed)
 *   3. Quarter-wave transformer
 *
 * L6: Canonical problem — Impedance matching
 * L7: Application — 5G NR n78 band (3.3-3.8 GHz) PA output matching
 */
#include <stdio.h>
#include <math.h>
#include "../include/matching_network.h"
#include "../include/microstrip_line.h"
#include "../include/smith_chart.h"
#include "../include/smith_chart.h"

/* Helper: print complex impedance */
static void print_z(const char *label, complex_double Z) {
    printf("  %s: %.1f %s j%.1f Ω\n", label, creal(Z),
           cimag(Z) >= 0 ? "+" : "-", fabs(cimag(Z)));
}

int main(void) {
    printf("========================================\n");
    printf("  5G NR n78 Band PA Output Matching\n");
    printf("========================================\n\n");

    /* Design parameters */
    double freq = 3.5e9;       /* n78 center frequency: 3.5 GHz */
    double Z0 = 50.0;          /* System impedance */
    double er = 3.66;          /* RO4350B substrate */

    /* PA output impedance (from load-pull at P1dB) */
    complex_double ZL = cmplx(12.0, -8.0); /* Typical PA optimum load */
    printf("Load: Z_L = %.1f - j%.1f Ω\n", creal(ZL), fabs(cimag(ZL)));
    printf("Target: Z₀ = %.1f Ω\n", Z0);
    printf("Frequency: %.1f GHz\n\n", freq / 1e9);

    /* Step 1: Analyze load on Smith chart */
    printf("Step 1: Load Reflection Coefficient\n");
    complex_double gamma_L = smith_z_to_gamma(cmplx_div(ZL, cmplx(Z0, 0.0)));
    printf("  Γ_L = %.3f + j%.3f\n", creal(gamma_L), cimag(gamma_L));
    printf("  |Γ_L| = %.3f\n", cmplx_mag(gamma_L));
    printf("  Return loss: %.1f dB\n", return_loss_db(cmplx_mag(gamma_L)));
    printf("  VSWR: %.2f:1\n\n", vswr_from_gamma_mag(cmplx_mag(gamma_L)));

    /* Step 2: L-network matching */
    printf("Step 2: L-Network (Lumped Element) Design\n");
    l_match_config_t config;
    double L_val, C_val, rv2; int is_cap2;
    int ret = l_match_design(ZL, Z0, freq, &config, &L_val, &C_val, &rv2, &is_cap2);
    if (ret) {
        printf("  Configuration: ");
        switch (config) {
        case MATCH_L_SERIES_L_SHUNT_C: printf("Series L + Shunt C\n"); break;
        case MATCH_L_SHUNT_C_SERIES_L: printf("Shunt C + Series L\n"); break;
        case MATCH_L_SERIES_C_SHUNT_L: printf("Series C + Shunt L\n"); break;
        case MATCH_L_SHUNT_L_SERIES_C: printf("Shunt L + Series C\n"); break;
        }
        if (L_val > 1e-15) printf("  L = %.2f nH\n", L_val * 1e9);
        if (C_val > 1e-15) printf("  C = %.2f pF\n", C_val * 1e12);
        printf("\n");
    }

    /* Step 3: Single-stub matching */
    printf("Step 3: Single-Stub (Shunt) Matching\n");
    double d1, l1, d2, l2;
    int ns = single_stub_match(ZL, Z0, freq, er, STUB_SHORT, &d1, &l1, &d2, &l2);
    printf("  Using short-circuited shunt stub\n");
    if (ns >= 1) {
        printf("  Solution 1: d = %.2f mm, l_stub = %.2f mm\n", d1 * 1e3, l1 * 1e3);
    }
    if (ns >= 2) {
        printf("  Solution 2: d = %.2f mm, l_stub = %.2f mm\n", d2 * 1e3, l2 * 1e3);
    }

    /* Also try open stub */
    double d1o, l1o, d2o, l2o;
    int ns2 = single_stub_match(ZL, Z0, freq, er, STUB_OPEN, &d1o, &l1o, &d2o, &l2o);
    printf("  Using open-circuited shunt stub\n");
    if (ns2 >= 1) {
        printf("  Solution 1: d = %.2f mm, l_stub = %.2f mm\n", d1o * 1e3, l1o * 1e3);
    }
    if (ns2 >= 2) {
        printf("  Solution 2: d = %.2f mm, l_stub = %.2f mm\n\n", d2o * 1e3, l2o * 1e3);
    }

    /* Step 4: Quarter-wave transformer */
    printf("Step 4: Quarter-Wave Transformer\n");
    double Z1, QWT_len, d_offset;
    ret = quarter_wave_transformer_design(ZL, Z0, freq, er, &Z1, &QWT_len, &d_offset);
    if (ret) {
        printf("  Offset from load: %.2f mm\n", d_offset * 1e3);
        printf("  Z₁ (transformer): %.1f Ω\n", Z1);
        printf("  λ/4 length: %.2f mm\n", QWT_len * 1e3);

        /* Compute microstrip width for Z1 */
        double w_transformer;
        microstrip_width_for_z(Z1, 0.508e-3, er, &w_transformer);
        printf("  Microstrip width: %.2f mm (substrate h=0.508mm)\n\n", w_transformer * 1e3);
    }

    /* Step 5: Bode-Fano limit */
    printf("Step 5: Theoretical Matching Limit (Bode-Fano)\n");
    /* Model the load as parallel RC */
    complex_double YL = cmplx_div(cmplx(1.0, 0.0), ZL);
    double GL = creal(YL); /* Conductance */
    double CL_equiv = -cimag(YL) / (2.0 * M_PI * freq); /* Equivalent parallel C */

    if (CL_equiv > 0.0) {
        double gm_min_db;
        double bw_target = 400e6; /* 400 MHz bandwidth target */
        ret = bode_fano_limit_rc(1.0/GL, CL_equiv, 2.0*M_PI*bw_target, &gm_min_db);
        if (ret) {
            printf("  Equivalent parallel RC: R=%.1f Ω, C=%.2f pF\n",
                   1.0/GL, CL_equiv * 1e12);
            printf("  Minimum achievable |Γ| over %.0f MHz: %.1f dB return loss\n",
                   bw_target/1e6, -gm_min_db);
            printf("  (Lower is better — theoretical limit)\n");
        }
    }

    /* Step 6: Verify matching */
    printf("\nStep 6: Verification\n");
    if (ns >= 1) {
        /* Verify solution 1 */
        complex_double Z_at_stub = tl_impedance_at_distance(ZL, Z0,
            2.0 * M_PI * d1 / guided_wavelength(freq, er));
        printf("  Stub position verification:\n");
        print_z("  Z at stub plane", Z_at_stub);
    }

    printf("\n=== Matching Network Design Complete ===\n");
    return 0;
}
