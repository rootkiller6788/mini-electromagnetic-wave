/**
 * @file example_stub_matching.c
 * @brief L6 Example: Single-Stub Impedance Matching Design
 *
 * This example demonstrates the complete design flow for a single-stub
 * impedance matching network. Given a complex load impedance and a
 * system impedance, the program computes the required distance from
 * the load to the stub and the stub length.
 *
 * Knowledge: L6 — Single-stub matching canonical problem
 *            L7 — RF matching network design (Application)
 *
 * Reference: Pozar §5.2
 */

#include "transmission_line.h"
#include "tl_parameters.h"
#include "tl_impedance.h"
#include "tl_matching.h"
#include <stdio.h>
#include <math.h>
#include <complex.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

int main(void)
{
    printf("┌──────────────────────────────────────────────────┐\n");
    printf("│  Single-Stub Impedance Matching Network Design    │\n");
    printf("│  Reference: Pozar §5.2, Ulaby §2.10              │\n");
    printf("└──────────────────────────────────────────────────┘\n\n");

    /* ------------------------------------------------------------------ */
    /* Design parameters                                                  */
    /* ------------------------------------------------------------------ */
    double Z0 = 50.0;                    /* system impedance [Ω]          */
    double complex ZL = 60.0 + 80.0 * I; /* load impedance [Ω]            */
    double freq = 2.4e9;                 /* operating freq [Hz] (WiFi)    */
    double vp = 2.0e8;                   /* phase velocity [m/s] (FR-4)   */
    double wavelength = vp / freq;       /* wavelength [m]                */

    printf("Design Parameters:\n");
    printf("  System impedance Z₀ = %.1f Ω\n", Z0);
    printf("  Load impedance Z_L  = %.1f + j%.1f Ω\n", creal(ZL), cimag(ZL));
    printf("  Frequency f         = %.3f GHz\n", freq / 1e9);
    printf("  Phase velocity vp   = %.2e m/s\n", vp);
    printf("  Wavelength λ        = %.2f mm\n\n", wavelength * 1e3);

    /* ------------------------------------------------------------------ */
    /* Compute load reflection coefficient                                */
    /* ------------------------------------------------------------------ */
    TL_Reflection refl = tl_reflection_compute(ZL, Z0);
    printf("Load Reflection:\n");
    printf("  Γ_L = %.4f∠%.2f°\n", refl.Gamma_mag, refl.Gamma_phase_deg);
    printf("  VSWR = %.2f\n", refl.VSWR);
    printf("  Return Loss = %.1f dB\n\n", refl.return_loss_dB);

    /* ------------------------------------------------------------------ */
    /* Solve single-stub matching (shunt short-circuit stub)               */
    /* ------------------------------------------------------------------ */
    printf("Solving Single-Stub Matching (shunt, short-circuit stub)...\n\n");

    TL_MatchSolution solutions[4];
    int n_solutions = tl_match_single_stub(Z0, ZL, freq, vp,
                                           TL_STUB_SHORT_CIRCUIT,
                                           solutions, 4);

    for (int i = 0; i < n_solutions; i++) {
        printf("Solution %d:\n", i + 1);
        printf("  Distance from load to stub: d  = %.3f mm (%.4f λ)\n",
               solutions[i].line_length * 1e3,
               solutions[i].line_length / wavelength);
        printf("  Stub length:                ℓs = %.3f mm (%.4f λ)\n",
               solutions[i].stub_length1 * 1e3,
               solutions[i].stub_length1 / wavelength);
        printf("  Stub type: Short-circuit shunt\n\n");
    }

    if (n_solutions == 0) {
        printf("  No matching solution found (check load impedance).\n\n");
    }

    /* ------------------------------------------------------------------ */
    /* Verify the match by computing Z_in at the stub position            */
    /* ------------------------------------------------------------------ */
    printf("Verification (for solution 1):\n");
    if (n_solutions > 0) {
        double d = solutions[0].line_length;
        double ls = solutions[0].stub_length1;
        double beta = 2.0 * M_PI * freq / vp;

        /* Z at stub position (without stub) */
        double complex Z_at_stub = tl_Z_in_lossless(Z0, ZL, beta, d);
        double complex Y_at_stub = 1.0 / Z_at_stub;

        printf("  At distance d from load:\n");
        printf("    Z(d) = %.2f + j%.2f Ω\n", creal(Z_at_stub), cimag(Z_at_stub));
        printf("    Y(d) = %.4f + j%.4f S\n\n", creal(Y_at_stub), cimag(Y_at_stub));

        /* Stub admittance (short-circuit): Y_stub = −j Y₀ cot(βℓs) */
        double Y0 = 1.0 / Z0;
        double cot_bls = cos(beta * ls) / sin(beta * ls);
        double complex Y_stub = -I * Y0 * cot_bls;

        printf("  Stub admittance:\n");
        printf("    Y_stub = %.2e + j%.4f S\n\n", creal(Y_stub), cimag(Y_stub));

        /* Total admittance */
        double complex Y_total = Y_at_stub + Y_stub;
        printf("  Total admittance at matching point:\n");
        printf("    Y_total = %.4f + j%.4f S\n", creal(Y_total), cimag(Y_total));

        /* Reflection coefficient after matching */
        double complex Gamma_match = tl_Gamma_load(1.0 / Y_total, Z0);
        printf("  |Γ| after matching = %.6f\n", cabs(Gamma_match));
        printf("  Return loss after matching = %.1f dB\n",
               -20.0 * log10(cabs(Gamma_match) + 1e-12));

        if (cabs(Gamma_match) < 0.01) {
            printf("  ✓ Match successful!\n");
        } else {
            printf("  ⚠ Match may have numerical error.\n");
        }
    }

    printf("\n─── End of Single-Stub Matching Example ───\n");
    return 0;
}
