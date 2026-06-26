/**
 * ex_patch_design.c — Microstrip Patch Antenna Design for GPS L1
 *
 * Demonstrates: rectangular patch design equations, impedance matching,
 * gain estimation, and link budget for GPS receiver.
 *
 * L6 canonical problem + L7 application solved end-to-end.
 */

#include "antenna_theory.h"
#include "antenna_types.h"
#include "antenna_radiation.h"
#include "antenna_impedance.h"
#include <stdio.h>
#include <stdlib.h>

int main(void)
{
    printf("=== GPS L1 Patch Antenna Design ===\n\n");

    /* GPS L1 specifications */
    double freq_gps = 1575.42e6;  /* L1 frequency */
    double lambda = antenna_wavelength(freq_gps);

    printf("GPS L1 frequency: %.2f MHz\n", freq_gps/1e6);
    printf("Free-space wavelength: %.1f mm\n\n", lambda*1e3);

    /* Substrate: Rogers RO4003C */
    double eps_r = 3.55;
    double h = 1.524e-3;        /* 60 mil substrate */
    double tan_delta = 0.0027;

    printf("Substrate: Rogers RO4003C-like\n");
    printf("  epsilon_r = %.2f\n", eps_r);
    printf("  height = %.3f mm\n", h*1e3);
    printf("  tan(delta) = %.4f\n\n", tan_delta);

    /* Design rectangular patch */
    patch_rect_config_t patch;
    int ret = patch_rectangular_design(freq_gps, eps_r, h, tan_delta, &patch);
    if (ret != 0) {
        printf("Patch design failed!\n");
        return 1;
    }

    printf("--- Patch Dimensions ---\n");
    printf("Width W:  %.2f mm\n", patch.patch_width_m * 1e3);
    printf("Length L: %.2f mm\n", patch.patch_length_m * 1e3);
    printf("W/L ratio: %.2f\n", patch.patch_width_m / patch.patch_length_m);
    printf("Substrate height: %.3f mm (h/lambda_0 = %.4f)\n",
           patch.substrate_height_m*1e3,
           patch.substrate_height_m/lambda);
    printf("Ground plane: %.1f x %.1f mm\n",
           patch.ground_plane_side_m*1e3,
           patch.ground_plane_side_m*1e3);
    printf("Inset feed distance: %.2f mm\n\n", patch.feed_inset_m * 1e3);

    /* Gain estimate */
    double gain_est = patch_gain_estimate(&patch, freq_gps);
    printf("--- Performance Estimates ---\n");
    printf("Estimated directivity: %.1f dBi\n", antenna_directivity_to_dbi(gain_est/0.85));
    printf("Estimated gain: %.1f dBi\n", 10.0*log10(gain_est));
    printf("Estimated efficiency: ~85%%\n\n");

    /* Bandwidth estimate (from cavity model) */
    double bw_fractional = 3.77 * (eps_r - 1.0) * patch.patch_width_m
                            * patch.substrate_height_m
                            / (eps_r * eps_r * patch.patch_length_m * lambda);
    printf("Estimated impedance bandwidth (VSWR<2): %.1f%% (%.1f MHz)\n",
           bw_fractional*100.0, bw_fractional * freq_gps / 1e6);

    /* Impedance matching */
    double complex z_patch = 200.0 + 0.0*I; /* Edge impedance */
    double complex z_target = 50.0 + 0.0*I;

    printf("\n--- Impedance Matching ---\n");
    printf("Patch edge impedance: %.0f + j%.0f ohm\n", creal(z_patch), cimag(z_patch));
    printf("Target impedance:     %.0f ohm (LNA input)\n\n", creal(z_target));

    /* Design quarter-wave transformer */
    matching_quarter_wave_t qw;
    ret = impedance_match_quarter_wave(z_patch, z_target, freq_gps, &qw);
    if (ret == 0) {
        printf("Quarter-wave transformer:\n");
        printf("  Z0 = %.1f ohm\n", qw.z0_quarter);
        printf("  Length = %.2f mm (lambda_g/4)\n", qw.length_m * 1e3);
        printf("  Bandwidth: %.2f%%\n\n", qw.bw_fractional * 100.0);
    }

    /* L-section matching */
    matching_l_section_t ls;
    ret = impedance_match_L_section(z_patch, z_target, freq_gps, &ls);
    if (ret == 0) {
        printf("L-section matching network:\n");
        if (ls.shunt_c_f > 0) printf("  Shunt C: %.2f pF\n", ls.shunt_c_f * 1e12);
        if (ls.series_l_h > 0) printf("  Series L: %.2f nH\n", ls.series_l_h * 1e9);
        if (ls.shunt_l_h > 0) printf("  Shunt L: %.2f nH\n", ls.shunt_l_h * 1e9);
        if (ls.series_c_f > 0) printf("  Series C: %.2f pF\n", ls.series_c_f * 1e12);
    }

    /* GPS link budget */
    printf("\n--- GPS Link Budget ---\n");
    double pt_gps = 27.0;        /* ~500 W effective (satellite) */
    double gt_gps = 13.0;        /* Satellite antenna gain (dBi) */
    double gr_gps = gain_est;    /* Our patch gain (linear) */
    double gr_dbi = 10.0 * log10(gr_gps);
    double dist = 20180e3;       /* GPS orbit ~20,180 km */

    double pr = friis_received_power(pt_gps, pow(10.0, gt_gps/10.0),
                                      gr_gps, lambda, dist);

    printf("GPS satellite EIRP: %.0f dBm\n", 10.0*log10(pt_gps*1000) + gt_gps);
    printf("Distance: %.0f km\n", dist/1e3);
    printf("FSPL: %.1f dB\n", friis_path_loss_db(dist, lambda));
    printf("Rx antenna gain: %.1f dBi\n", gr_dbi);
    printf("Received power: %.2e W (%.0f dBm)\n",
           pr, 10.0*log10(pr*1000));
    printf("Typical GPS receiver sensitivity: -160 dBW (-130 dBm)\n");

    /* Noise analysis */
    double t_sky = 100.0;        /* Sky noise temp ~100K at L-band */
    double t_phys = 290.0;
    double efficiency = 0.85;
    double t_ant = antenna_noise_temperature(efficiency, t_sky, t_phys);
    double bw_gps = 2.046e6;     /* GPS C/A code bandwidth */
    double p_noise = antenna_noise_power(t_ant, bw_gps);

    printf("\n--- Noise Budget ---\n");
    printf("Antenna noise temperature: %.0f K\n", t_ant);
    printf("Bandwidth: %.3f MHz\n", bw_gps/1e6);
    printf("Noise power: %.2e W (%.0f dBm)\n", p_noise, 10.0*log10(p_noise*1000));
    printf("Carrier-to-noise ratio C/N0: %.1f dB-Hz\n",
           10.0*log10(pr / (ANTENNA_KB * t_ant)));

    /* Polarization consideration */
    printf("\n--- Polarization ---\n");
    printf("GPS transmits: RHCP\n");
    printf("Our patch: RHCP (properly fed)\n");

    polarization_t pol_tx, pol_rx;
    pol_tx.type = POL_CIRCULAR_RHCP;
    pol_tx.axial_ratio = 1.5;   /* GPS satellite AR spec <= 2 dB */
    pol_rx.type = POL_CIRCULAR_RHCP;
    pol_rx.axial_ratio = 3.0;   /* Our patch (wider) */

    double plf = antenna_plf_compute(&pol_tx, &pol_rx, 0.0);
    printf("Polarization Loss Factor: %.3f (%.2f dB)\n",
           plf, 10.0*log10(plf));

    printf("\n=== GPS Patch Antenna Design Complete ===\n");
    return 0;
}
