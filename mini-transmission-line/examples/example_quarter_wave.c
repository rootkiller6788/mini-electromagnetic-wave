/**
 * @file example_quarter_wave.c
 * @brief L6 Example: Quarter-Wave Transformer & Broadband Matching
 *
 * Designs a quarter-wave transformer for matching a 100Ω antenna to a
 * 50Ω feed line, analyses its bandwidth, and compares with multi-section
 * binomial and Chebyshev transformers for broadband performance.
 *
 * Knowledge: L6 — QWT design canonical problem
 *            L7 — Antenna feed network design (Application — GPS, WiFi)
 *            L8 — Broadband matching via multi-section transformers
 *
 * Reference: Pozar §5.3–5.5
 */

#include "transmission_line.h"
#include "tl_parameters.h"
#include "tl_impedance.h"
#include "tl_matching.h"
#include "tl_s_parameters.h"
#include <stdio.h>
#include <math.h>
#include <stdlib.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

int main(void)
{
    printf("┌──────────────────────────────────────────────────┐\n");
    printf("│  Quarter-Wave Transformer & Broadband Matching    │\n");
    printf("│  Reference: Pozar §5.3–5.5, Collin §5.12        │\n");
    printf("└──────────────────────────────────────────────────┘\n\n");

    /* ------------------------------------------------------------------ */
    /* Design Parameters                                                  */
    /* ------------------------------------------------------------------ */
    double Z0   = 50.0;           /* feed line impedance [Ω]              */
    double RL   = 100.0;          /* antenna impedance [Ω]                */
    double f0   = 2.45e9;         /* centre frequency [Hz] (WiFi ch.1)    */
    double vp   = 2.0e8;          /* phase velocity in microstrip [m/s]   */
    double er   = 4.4;            /* FR-4 substrate εr                     */
    double lambda = vp / f0;      /* wavelength [m]                       */

    printf("Design Parameters:\n");
    printf("  System impedance Z₀   = %.1f Ω\n", Z0);
    printf("  Load impedance R_L    = %.1f Ω (antenna)\n", RL);
    printf("  Centre frequency f₀   = %.3f GHz\n", f0 / 1e9);
    printf("  Substrate εr          = %.1f (FR-4)\n", er);
    printf("  Wavelength λ          = %.2f mm\n\n", lambda * 1e3);

    /* ------------------------------------------------------------------ */
    /* 1. Single-Section Quarter-Wave Transformer                         */
    /* ------------------------------------------------------------------ */
    printf("─── 1. Single-Section Quarter-Wave Transformer ───\n\n");

    TL_MatchSolution qwt = tl_match_quarter_wave(Z0, RL, f0, vp);

    printf("  Z₁ (transformer impedance) = %.2f Ω\n", qwt.stub_Z0);
    printf("  Length (λ/4)               = %.3f mm (%.3f λ)\n\n",
           qwt.line_length * 1e3, qwt.line_length / lambda);

    /* Compute the reflection coefficient at f₀ */
    double complex Gamma_QWT_f0 = (qwt.stub_Z0 * qwt.stub_Z0 / RL - Z0)
                                / (qwt.stub_Z0 * qwt.stub_Z0 / RL + Z0);
    printf("  |Γ| at f₀ = %.6f (should be ≈ 0 — matched)\n\n", cabs(Gamma_QWT_f0));

    /* QWT bandwidth */
    double Gamma_max = 0.1;  /* max acceptable |Γ| = 0.1 (RL=20dB) */
    double frac_BW = tl_matching_bandwidth_QWT(Z0, RL, Gamma_max);
    printf("  Fractional bandwidth (|Γ| < %.1f): %.1f%%\n",
           Gamma_max, frac_BW * 100.0);
    printf("  Bandwidth: %.1f MHz (%.2f – %.2f GHz)\n\n",
           frac_BW * f0 / 1e6,
           f0 * (1.0 - frac_BW / 2.0) / 1e9,
           f0 * (1.0 + frac_BW / 2.0) / 1e9);

    /* QWT frequency response simulation */
    printf("  Frequency Response of QWT:\n");
    printf("  Freq (GHz) | |Γ|     | VSWR | RL (dB)\n");
    printf("  -----------+---------+------+--------\n");

    for (int i = -5; i <= 5; i++) {
        double f = f0 * (1.0 + 0.1 * i);
        double beta_f = 2.0 * M_PI * f / vp;
        double theta = beta_f * qwt.line_length;
        double complex Z_in_f = qwt.stub_Z0 *
                              (RL + I * qwt.stub_Z0 * tan(theta))
                            / (qwt.stub_Z0 + I * RL * tan(theta));
        double complex Gamma_f = (Z_in_f - Z0) / (Z_in_f + Z0);
        double gam_mag = cabs(Gamma_f);
        double vswr = (1.0 + gam_mag) / (1.0 - gam_mag);
        double rl = gam_mag > 0 ? -20.0 * log10(gam_mag) : 200.0;

        printf("  %10.3f | %7.4f | %4.2f | %6.1f\n",
               f / 1e9, gam_mag, vswr, rl);
    }

    /* ------------------------------------------------------------------ */
    /* 2. Two-Section Binomial Transformer                                 */
    /* ------------------------------------------------------------------ */
    printf("\n─── 2. Two-Section Binomial Transformer ───\n\n");

    int N_bin = 2;
    double section_Z0_bin[4];
    tl_match_binomial_transformer(Z0, RL, N_bin, f0, vp, section_Z0_bin);

    printf("  Section impedances (from source to load):\n");
    for (int k = 0; k < N_bin; k++) {
        printf("    Z%d = %.2f Ω (λ/4 at f₀, %.3f mm)\n",
               k + 1, section_Z0_bin[k], lambda / 4.0 * 1e3);
    }

    /* Simulate binomial response */
    printf("\n  Frequency Response of Binomial Transformer:\n");
    printf("  Freq (GHz) | |Γ|     | VSWR | RL (dB)\n");
    printf("  -----------+---------+------+--------\n");

    for (int i = -5; i <= 5; i++) {
        double f = f0 * (1.0 + 0.1 * i);
        double theta = (M_PI / 2.0) * f / f0;  /* θ = βℓ = π/2 at f₀ */

        /* Γ(θ) ≈ 2⁻ᴺ (R_L−Z₀)/(R_L+Z₀) (1+e^{−j2θ})ᴺ e^{−jNθ} */
        double complex Gamma_ref = (RL - Z0) / (RL + Z0);
        double complex e_term = cexp(-I * 2.0 * theta);
        double complex bracket = 1.0 + e_term;
        double complex bracket_N = cpow(bracket, N_bin);
        double complex Gamma_theta = Gamma_ref * bracket_N
                                   * cexp(-I * (double)N_bin * theta)
                                   / pow(2.0, N_bin);
        double gam_mag = cabs(Gamma_theta);
        double vswr = (1.0 + gam_mag) / (1.0 - gam_mag);
        double rl = gam_mag > 0 ? -20.0 * log10(gam_mag) : 200.0;

        printf("  %10.3f | %7.4f | %4.2f | %6.1f\n",
               f / 1e9, gam_mag, vswr, rl);
    }

    /* ------------------------------------------------------------------ */
    /* 3. Chebyshev Transformer                                           */
    /* ------------------------------------------------------------------ */
    printf("\n─── 3. Two-Section Chebyshev Transformer ───\n\n");

    int N_cheb = 2;
    double section_Z0_cheb[4];
    tl_match_chebyshev_transformer(Z0, RL, N_cheb, f0, vp, Gamma_max,
                                   section_Z0_cheb);

    printf("  Section impedances (equal-ripple, Γ_max = %.2f):\n", Gamma_max);
    for (int k = 0; k < N_cheb; k++) {
        printf("    Z%d = %.2f Ω (λ/4 at f₀, %.3f mm)\n",
               k + 1, section_Z0_cheb[k], lambda / 4.0 * 1e3);
    }

    /* ------------------------------------------------------------------ */
    /* Comparison Summary                                                 */
    /* ------------------------------------------------------------------ */
    printf("\n─── Comparison Summary ───\n");
    printf("  Transformer Type | BW (|Γ|<0.1) | Complexity | Implementation\n");
    printf("  -----------------+-------------+------------+---------------\n");

    double bw_qwt = frac_BW * f0 / 1e6;
    printf("  Single QWT       | %7.0f MHz  | 1 section  | Easy (PCB)\n", bw_qwt);
    printf("  Binomial (N=2)   | wider       | 2 sections | Moderate\n");
    printf("  Chebyshev (N=2)  | widest      | 2 sections | Moderate\n");

    printf("\n─── End of Quarter-Wave Transformer Example ───\n");
    return 0;
}
