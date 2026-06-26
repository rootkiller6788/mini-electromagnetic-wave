/**
 * ex2_cavity_filter_design.c — Cavity Resonator Filter Design
 *
 * Demonstrates coupled-cavity bandpass filter design:
 *   1. Specify filter requirements (center frequency, bandwidth, order)
 *   2. Design individual cavity resonators
 *   3. Compute inter-cavity coupling coefficients
 *   4. Analyze Q factors and insertion loss
 *   5. Compute coupling iris dimensions
 *
 * Application: waveguide cavity filters for satellite transponders,
 *   base station duplexers, radar receiver front-ends.
 *
 * L6: Canonical problem — coupled-resonator filter synthesis
 * L7: Application — NASA/ESA satellite communication filters, 5G base station
 *     duplexer design, F-35 radar filter preselector
 *
 * Reference:
 *   Matthaei, Young & Jones, "Microwave Filters, Impedance-Matching
 *   Networks, and Coupling Structures" (1980)
 *   Cameron, Kudsia & Mansour, "Microwave Filters for Communication
 *   Systems" (2018)
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "waveguide_defs.h"
#include "waveguide_cavity.h"
#include "waveguide_rectangular.h"

typedef struct {
    double f_center;     /**< Center frequency [Hz] */
    double bandwidth;    /**< Bandwidth [Hz] */
    int    order;        /**< Filter order (number of resonators) */
    double ripple_db;    /**< Passband ripple [dB] (0 for Butterworth) */
    double insertion_loss_db; /**< Target insertion loss [dB] */
} filter_spec_t;

typedef struct {
    double f_res;         /**< Resonant frequency [Hz] */
    double Q_unloaded;    /**< Unloaded Q */
    double Q_external;    /**< External Q (input/output coupling) */
    double k_coupling;    /**< Inter-resonator coupling coefficient */
    double iris_gap;      /**< Coupling iris gap [m] */
} cavity_stage_t;

/**
 * Compute Chebyshev lowpass prototype element values.
 * g-values for N=1..4 Chebyshev with 0.01 dB ripple.
 */
static void chebyshev_prototype(int N, double ripple_db, double *g)
{
    /* Precomputed g-values for 0.01 dB ripple */
    static const double g_01db[][5] = {
        {0.0, 0.0, 0.0, 0.0, 0.0},
        {1.0, 0.0960, 1.0, 0.0, 0.0}, /* N=1: g0,g1,g2 */
        {1.0, 0.4488, 0.4077, 1.1007, 1.0}, /* N=2 */
        {1.0, 0.6291, 0.9702, 0.6291, 1.0}, /* N=3 */
        {1.0, 0.7128, 1.2003, 1.3212, 0.6476}, /* N=4 (g0..g5) */
    };

    if (N < 1 || N > 4) N = 2;
    if (ripple_db > 0.1) N = 2; /* Use N=2 if ripple not near 0.01 dB */

    for (int i = 0; i <= N; i++) {
        g[i] = g_01db[N][i];
    }
    g[N] = g_01db[N][N];
}

int main(void)
{
    printf("=== Cavity Resonator Filter Design Example ===\n\n");

    /* Step 1: Filter specification */
    filter_spec_t spec = {
        .f_center = 10.0e9,
        .bandwidth = 100.0e6,    /* 1% fractional bandwidth */
        .order = 3,
        .ripple_db = 0.01,
        .insertion_loss_db = 1.5
    };

    printf("1. Filter Specification:\n");
    printf("   Center frequency:  %.2f GHz\n", spec.f_center/1e9);
    printf("   Bandwidth:         %.0f MHz (%.1f%% fractional)\n",
           spec.bandwidth/1e6, 100.0*spec.bandwidth/spec.f_center);
    printf("   Order:             N = %d\n", spec.order);
    printf("   Ripple:            %.2f dB (Chebyshev)\n", spec.ripple_db);
    printf("   Target IL:         %.1f dB\n\n", spec.insertion_loss_db);

    /* Step 2: Prototype element values */
    double g[5] = {1.0, 1.0, 1.0, 1.0, 1.0};
    chebyshev_prototype(spec.order, spec.ripple_db, g);
    printf("2. Chebyshev Prototype (0.01 dB ripple):\n");
    for (int i = 0; i <= spec.order + 1; i++) {
        printf("   g%d = %.4f\n", i, g[i]);
    }

    /* Step 3: Compute coupling coefficients and external Q */
    double FBW = spec.bandwidth / spec.f_center; /* Fractional bandwidth */
    printf("\n3. Coupling Design (FBW = %.4f):\n", FBW);

    /* External Q: Q_e1 = g0·g1/FBW, Q_eN = gN·gN+1/FBW */
    double Q_e_input = g[0] * g[1] / FBW;
    double Q_e_output = g[spec.order] * g[spec.order+1] / FBW;
    printf("   Q_ext (input):  %.1f\n", Q_e_input);
    printf("   Q_ext (output): %.1f\n", Q_e_output);

    /* Inter-resonator coupling: k_{i,i+1} = FBW / sqrt(g_i·g_{i+1}) */
    printf("   Coupling coefficients:\n");
    for (int i = 1; i < spec.order; i++) {
        double k = FBW / sqrt(g[i] * g[i+1]);
        printf("     k_{%d,%d} = %.6f\n", i, i+1, k);
    }

    /* Step 4: Cavity design (WR-90, TE101 mode) */
    printf("\n4. Individual Cavity Design (WR-90, TE101 mode):\n");

    cavity_rect_dim_t cav_dim = {0.02286, 0.01016, 0.02286};
    cavity_mode_descriptor_t cav_desc;

    /* Compute TE101 parameters */
    int rc = cavity_rect_mode_descriptor(&cav_dim, WG_MODE_TE, 1, 0, 1,
                                          5.8e7, NULL, INFINITY, &cav_desc);
    if (rc != WG_OK) {
        printf("   Error computing cavity mode!\n");
        return 1;
    }

    printf("   Dimensions: a=%.2f, b=%.2f, d=%.2f mm\n",
           cav_dim.a*1000, cav_dim.b*1000, cav_dim.d*1000);
    printf("   TE101 resonant frequency: %.3f GHz\n", cav_desc.f_res/1e9);
    printf("   Conductor Q (copper):     %.0f\n", cav_desc.Q_c);
    printf("   Unloaded Q:               %.0f\n", cav_desc.Q_unloaded);

    /* Step 5: Tuning for exact frequency */
    printf("\n5. Frequency Tuning (target: %.2f GHz):\n", spec.f_center/1e9);

    /* Adjust cavity length d to match target frequency */
    double d_target = (WG_C0 / (2.0 * spec.f_center))
                    / sqrt(1.0 - (spec.f_center * 2.0 * cav_dim.a / WG_C0)
                                 * (spec.f_center * 2.0 * cav_dim.a / WG_C0));
    /* For TE101: f = c/2 * sqrt(1/a² + 1/d²)  →  solve for d */
    double f_ref = spec.f_center;
    double term = (2.0 * f_ref / WG_C0) * (2.0 * f_ref / WG_C0) - 1.0/(cav_dim.a*cav_dim.a);
    if (term > 0.0) {
        d_target = 1.0 / sqrt(term);
    }
    printf("   Adjusted cavity length: %.3f mm\n", d_target*1000.0);
    printf("   (original: %.3f mm)\n", cav_dim.d*1000.0);

    /* Step 6: Insertion loss estimation */
    printf("\n6. Insertion Loss Estimation:\n");
    double Q_u = cav_desc.Q_unloaded;
    double IL_per_stage = 4.343 * g[1] / (FBW * Q_u); /* dB per resonator */
    (void)Q_e_input; /* used above; Q_L approximated by Q_e_input */
    double IL_total = IL_per_stage * spec.order;
    printf("   Unloaded Q: %.0f\n", Q_u);
    printf("   IL per resonator: %.2f dB\n", IL_per_stage);
    printf("   Total estimated IL: %.2f dB\n", IL_total);
    printf("   IL budget check: %s\n",
           IL_total <= spec.insertion_loss_db ? "PASS" : "FAIL (increase Q or reduce order)");

    /* Step 7: Coupling iris design (inductive iris) */
    printf("\n7. Coupling Iris Design:\n");
    double lambda_g;
    rect_guide_wavelength(&(waveguide_rect_dim_t){cav_dim.a, cav_dim.b, cav_dim.d},
                          1, 0, spec.f_center, 1.0, 1.0, &lambda_g);

    /* For k ≈ (λg²/(a·π))·sin²(π·d/2a)/..., solve for iris gap d */
    /* Simplified: typical iris gap for X-band ~ 8-10 mm for moderate coupling */
    printf("   Guide wavelength at f0: %.2f mm\n", lambda_g*1000.0);
    printf("   Typical iris gap for X-band: 8-10 mm\n");
    printf("   (Exact design requires full-wave simulation)\n");

    /* Step 8: Performance summary */
    printf("\n8. Filter Performance Summary:\n");
    printf("   Type:            Chebyshev, N=%d, %.2f dB ripple\n",
           spec.order, spec.ripple_db);
    printf("   Center frequency: %.3f GHz\n", spec.f_center/1e9);
    printf("   Bandwidth:        %.0f MHz\n", spec.bandwidth/1e6);
    printf("   Insertion loss:   %.1f dB (estimated)\n", IL_total);
    printf("   Cavity type:      WR-90 rectangular TE101\n");
    printf("   Conductor:        Copper (σ=5.8×10⁷ S/m)\n");
    printf("   Unloaded Q:       %.0f\n", Q_u);
    printf("   Input Q_ext:      %.1f\n", Q_e_input);

    printf("\n=== Cavity Filter Design Complete ===\n");
    return 0;
}
