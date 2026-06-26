/**
 * @file example_lna_design.c
 * @brief End-to-end LNA design example: 2.4 GHz WiFi LNA
 *
 * Demonstrates the complete microwave amplifier design flow:
 *   1. Start with transistor S-parameters and noise data
 *   2. Analyze stability
 *   3. Find optimal noise match
 *   4. Design input/output matching networks
 *   5. Verify gain and noise figure
 *
 * L6: Canonical problem — LNA design for minimum noise
 * L7: Application — 2.4 GHz WiFi front-end (802.11b/g/n)
 */
#include <stdio.h>
#include <math.h>
#include "../include/rf_amplifier.h"
#include "../include/s_parameters.h"
#include "../include/smith_chart.h"
#include "../include/microwave_common.h"

int main(void) {
    printf("========================================\n");
    printf("  2.4 GHz WiFi LNA Design Example\n");
    printf("========================================\n\n");

    /* Step 1: Define the transistor (ATF-34143 pHEMT at 2.4 GHz, Vds=4V, Ids=40mA) */
    s_params_2port_t transistor;
    transistor.s11 = cmplx(0.62, -0.68);  /* |S11| = 0.920, ang = -47.6° */
    transistor.s21 = cmplx(0.15, -4.82);   /* |S21| = 4.82, ang = -88.2° */
    transistor.s12 = cmplx(0.029, 0.038);  /* |S12| = 0.048, ang = 52.7° */
    transistor.s22 = cmplx(0.48, -0.42);   /* |S22| = 0.638, ang = -41.2° */
    transistor.Z0 = 50.0;
    transistor.freq = 2.4e9;

    /* Noise parameters at 2.4 GHz */
    noise_params_t np;
    np.Fmin_db = 0.5;          /* 0.5 dB minimum noise figure */
    np.Rn = 12.0;              /* 12 Ω noise resistance */
    np.gamma_opt = cmplx(0.62, 0.08); /* Optimal source reflection */

    printf("Step 1: Device Characteristics\n");
    printf("  Frequency: 2.4 GHz (WiFi 802.11b/g/n)\n");
    printf("  |S21| = %.2f (%.1f dB)\n", cmplx_mag(transistor.s21),
           20.0 * log10(cmplx_mag(transistor.s21)));
    printf("  |S12| = %.3f (isolation: %.1f dB)\n", cmplx_mag(transistor.s12),
           -20.0 * log10(cmplx_mag(transistor.s12)));

    /* Step 2: Stability analysis */
    printf("\nStep 2: Stability Analysis\n");
    double K = rollett_k_factor(&transistor);
    double mu = mu_stability_factor(&transistor);
    complex_double delta = s_determinant(&transistor);

    printf("  Rollett K-factor: %.3f %s\n", K,
           (K > 1.0 && cmplx_mag(delta) < 1.0) ? "(UNCONDITIONALLY STABLE)" : "(POTENTIALLY UNSTABLE)");
    printf("  μ-factor: %.3f %s\n", mu, (mu > 1.0) ? "✓" : "⚠");
    printf("  |Δ| = %.3f\n", cmplx_mag(delta));

    /* Step 3: LNA design for minimum noise */
    printf("\nStep 3: LNA Design (Minimum Noise)\n");
    complex_double gamma_s_opt, gamma_l_opt;
    double NF_db, GT_db;

    int design_ok = lna_design_min_noise(&transistor, &np, 50.0,
                                          &gamma_s_opt, &gamma_l_opt,
                                          &NF_db, &GT_db);

    if (design_ok) {
        printf("  Γ_S_opt = %.3f + j%.3f (|Γ| = %.3f, ang = %.1f°)\n",
               creal(gamma_s_opt), cimag(gamma_s_opt),
               cmplx_mag(gamma_s_opt),
               atan2(cimag(gamma_s_opt), creal(gamma_s_opt)) * 180.0 / M_PI);
        printf("  Γ_L_opt = %.3f + j%.3f (|Γ| = %.3f, ang = %.1f°)\n",
               creal(gamma_l_opt), cimag(gamma_l_opt),
               cmplx_mag(gamma_l_opt),
               atan2(cimag(gamma_l_opt), creal(gamma_l_opt)) * 180.0 / M_PI);
        printf("  Achieved NF: %.2f dB\n", NF_db);
        printf("  Transducer Gain: %.1f dB\n", GT_db);
    } else {
        printf("  ERROR: Could not find stable LNA design point\n");
        return 1;
    }

    /* Step 4: Input matching network design */
    printf("\nStep 4: Input Matching Network\n");
    complex_double Z_source = impedance_from_gamma(gamma_s_opt, 50.0);
    printf("  Required source impedance: %.1f + j%.1f Ω\n",
           creal(Z_source), cimag(Z_source));

    /* Step 5: Output matching network */
    printf("\nStep 5: Output Matching Network\n");
    complex_double Z_load = impedance_from_gamma(gamma_l_opt, 50.0);
    printf("  Required load impedance: %.1f + j%.1f Ω\n",
           creal(Z_load), cimag(Z_load));

    /* Step 6: Performance summary */
    printf("\n========================================\n");
    printf("  LNA Performance Summary\n");
    printf("========================================\n");
    printf("  Frequency:        2400-2484 MHz (WiFi)\n");
    printf("  Noise Figure:     %.1f dB (target < 1.0 dB)\n", NF_db);
    printf("  Gain:             %.1f dB\n", GT_db);
    printf("  Input VSWR:       %.2f:1\n",
           vswr_from_gamma_mag(cmplx_mag(gamma_s_opt)));
    printf("  Output VSWR:      %.2f:1\n",
           vswr_from_gamma_mag(cmplx_mag(gamma_l_opt)));
    printf("  Stability:        %s\n",
           (K > 1.0) ? "Unconditionally Stable" : "Conditionally Stable");

    /* Step 7: Comparison — maximum gain design */
    printf("\nStep 7: Comparison — Maximum Gain Design\n");
    complex_double gs_max, gl_max;
    double GT_max_db;
    int gain_ok = amplifier_design_max_gain(&transistor, 50.0, &gs_max, &gl_max, &GT_max_db);
    if (gain_ok) {
        printf("  Max Gain: %.1f dB (vs %.1f dB for LNA)\n", GT_max_db, GT_db);
        printf("  Gain/NF tradeoff: +%.1f dB gain costs %.2f dB NF\n",
               GT_max_db - GT_db,
               10.0 * log10(noise_figure_from_source(&np, gs_max, 50.0)) - NF_db);
    }

    printf("\n=== LNA Design Complete ===\n");
    return 0;
}
