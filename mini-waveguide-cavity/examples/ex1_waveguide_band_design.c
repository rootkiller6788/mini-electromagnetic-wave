/**
 * ex1_waveguide_band_design.c — Waveguide Selection and Single-Mode Band Design
 *
 * Demonstrates complete waveguide design workflow:
 *   1. Select standard WR waveguide for desired frequency band
 *   2. Verify single-mode operation bandwidth
 *   3. Compute all propagating modes at operating frequency
 *   4. Calculate attenuation and power handling
 *   5. Compare rectangular vs circular waveguide options
 *
 * L6: Canonical problem — waveguide band selection and mode analysis
 * L7: Application — microwave system front-end design (radar, satellite comm)
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "waveguide_defs.h"
#include "waveguide_rectangular.h"
#include "waveguide_circular.h"

void print_wr_standard(const waveguide_wr_standard_t *wr)
{
    if (!wr) { printf("  Not found.\n"); return; }
    printf("  Designation: %s (%s)\n", wr->wr_name, wr->band_name);
    printf("  Dimensions: a=%.4f mm, b=%.4f mm\n", wr->a*1000.0, wr->b*1000.0);
    printf("  Frequency: %.1f - %.1f GHz\n", wr->f_low/1e9, wr->f_high/1e9);
    printf("  TE10 cutoff: %.3f GHz\n", wr->fc_te10/1e9);
}

void analyze_waveguide(const waveguide_rect_dim_t *dim, double f_center)
{
    /* Mode descriptor at center frequency */
    waveguide_mode_descriptor_t desc;
    int rc = rect_mode_descriptor(dim, WG_MODE_TE, 1, 0, f_center,
                                   5.8e7, NULL, &desc);
    if (rc != WG_OK) {
        printf("  Error computing mode descriptor: %s\n", waveguide_error_string(rc));
        return;
    }

    printf("\n  TE10 Mode at %.1f GHz:\n", f_center/1e9);
    printf("    Cutoff freq:     %.3f GHz\n", desc.fc/1e9);
    printf("    Guide wavelength: %.3f mm\n", desc.lambda_g*1000.0);
    printf("    Wave impedance:  %.1f Ω\n", desc.z_wave);
    printf("    Phase velocity:  %.3e m/s (%.3f c)\n", desc.vp, desc.vp/WG_C0);
    printf("    Group velocity:  %.3e m/s (%.3f c)\n", desc.vg, desc.vg/WG_C0);
    printf("    Conductor loss:  %.4f dB/m\n", desc.alpha_c * 8.6858896);
    printf("    Propagation:     %s\n",
           desc.prop_state == WG_PROP_PROPAGATING ? "PROPAGATING" :
           desc.prop_state == WG_PROP_EVANESCENT ? "EVANESCENT" : "CUTOFF");

    /* Single-mode bandwidth */
    double f_low, f_high, bw_ratio;
    rect_single_mode_bandwidth(dim, 1.0, 1.0, &f_low, &f_high, &bw_ratio);
    printf("\n  Single-mode band: %.2f - %.2f GHz (BW ratio: %.2f:1)\n",
           f_low/1e9, f_high/1e9, bw_ratio);

    /* Propagating modes */
    int n_modes = rect_propagating_modes(dim, f_high, 1.0, 1.0, NULL, NULL, 0);
    printf("  Modes at upper band edge: %d\n", n_modes);

    /* Power handling at center frequency */
    waveguide_power_rating_t rating;
    rect_te10_power_rating(dim, f_center, 3.0e6, 1.0, 1.0, &rating);
    printf("\n  Power handling (dry air, 3 MV/m breakdown):\n");
    printf("    P_max: %.1f kW\n", rating.P_max/1000.0);
}

int main(void)
{
    printf("=== Waveguide Band Design Example ===\n\n");

    /* Step 1: Select WR waveguide for X-band (8-12 GHz) */
    printf("1. Selecting waveguide for X-band (8.2-12.4 GHz):\n");
    const waveguide_wr_standard_t *wr = wr_standard_lookup("WR-90");
    print_wr_standard(wr);

    waveguide_rect_dim_t wr90_dim = {wr->a, wr->b, 0.1};

    /* Step 2: Analyze at band center (10.3 GHz) */
    printf("\n2. Detailed analysis at band center:\n");
    analyze_waveguide(&wr90_dim, 10.3e9);

    /* Step 3: Frequency sweep across band */
    printf("\n3. Frequency sweep across X-band:\n");
    printf("   %-8s  %-10s  %-10s  %-10s  %-10s\n",
           "f(GHz)", "λg(mm)", "Z_wave(Ω)", "α_c(dB/m)", "vg/c");
    for (int i = 0; i <= 10; i++) {
        double ff = 8.5e9 + i * 0.4e9;
        waveguide_mode_descriptor_t sweep_desc;
        rect_mode_descriptor(&wr90_dim, WG_MODE_TE, 1, 0, ff,
                              5.8e7, NULL, &sweep_desc);
        printf("   %5.1f    %8.2f    %8.1f    %8.4f    %8.4f\n",
               ff/1e9,
               sweep_desc.lambda_g*1000.0,
               sweep_desc.z_wave,
               sweep_desc.alpha_c*8.6859,
               sweep_desc.vg/WG_C0);
    }

    /* Step 4: Compare with circular waveguide of similar cutoff */
    printf("\n4. Equivalent circular waveguide comparison:\n");
    waveguide_circ_dim_t circ_dim = {0.015, 0.1};
    waveguide_rect_dim_t equiv_rect;
    circ_equivalent_rectangular(&circ_dim, &equiv_rect);
    printf("   Circular a=15mm → equiv rect a=%.2f mm, b=%.2f mm\n",
           equiv_rect.a*1000.0, equiv_rect.b*1000.0);

    /* TE11 dominant mode */
    double fc_circ;
    circ_dominant_mode(&circ_dim, 1.0, 1.0, (&(int){0}), (&(int){0}), &fc_circ);
    printf("   Circular TE11 cutoff: %.3f GHz\n", fc_circ/1e9);

    /* First higher-order mode (TM01) */
    double fc_tm01;
    circ_tm_cutoff(&circ_dim, 0, 1, 1.0, 1.0, &fc_tm01);
    printf("   Circular TM01 cutoff: %.3f GHz\n", fc_tm01/1e9);

    /* TE01 mode (low-loss mode) */
    double fc_te01;
    circ_te_cutoff(&circ_dim, 0, 1, 1.0, 1.0, &fc_te01);
    printf("   Circular TE01 cutoff: %.3f GHz (low-loss mode)\n", fc_te01/1e9);

    double f_op = 10.0e9;
    double alpha_te01;
    circ_te_attenuation(&circ_dim, 0, 1, f_op, 5.8e7, 1.0, 1.0, &alpha_te01);
    printf("   TE01 attenuation at 10 GHz: %.4f dB/m (cf. TE10 rect: ~%.4f)\n",
           alpha_te01*8.6859, 0.11);

    printf("\n=== Design Complete ===\n");
    return 0;
}
