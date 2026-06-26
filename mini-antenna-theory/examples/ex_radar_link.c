/**
 * ex_radar_link.c — Radar Range Equation Application Example
 *
 * Demonstrates: monostatic radar detection range for an F-35 target,
 * Friis transmission and radar range equations with real parameters.
 *
 * L7 application (radar, aerospace, defense).
 */

#include "antenna_theory.h"
#include "antenna_radiation.h"
#include <stdio.h>
#include <math.h>

int main(void)
{
    printf("=== Radar Range Equation: F-35 Detection ===\n\n");

    /* S-band surveillance radar parameters */
    double freq = 3.0e9;            /* 3 GHz, S-band */
    double lambda = antenna_wavelength(freq);

    printf("Radar parameters:\n");
    printf("  Frequency: %.1f GHz (S-band)\n", freq/1e9);
    printf("  Wavelength: %.2f cm\n\n", lambda*100);

    /* Transmitter */
    double pt_peak = 1.0e6;         /* 1 MW peak power */
    double gt_dbi = 33.0;           /* 33 dBi (large array antenna) */
    double gt_linear = pow(10.0, gt_dbi/10.0);
    printf("  Peak power: %.0f kW\n", pt_peak/1e3);
    printf("  Antenna gain: %.0f dBi (%.0f linear)\n", gt_dbi, gt_linear);

    /* Target: F-35 RCS from frontal aspect */
    double rcs_f35_frontal = 0.0015;    /* ~-28 dBsm, very low observable */
    double rcs_f35_side = 0.1;          /* ~-10 dBsm, non-stealthy aspect */
    double rcs_airliner = 100.0;        /* ~20 dBsm, Boeing 747 */

    printf("\nTarget RCS values:\n");
    printf("  F-35 (frontal):  %.4f m2 (%.0f dBsm)\n",
           rcs_f35_frontal, 10*log10(rcs_f35_frontal));
    printf("  F-35 (side):     %.1f m2 (%.0f dBsm)\n",
           rcs_f35_side, 10*log10(rcs_f35_side));
    printf("  Boeing 747:      %.0f m2 (%.0f dBsm)\n",
           rcs_airliner, 10*log10(rcs_airliner));

    /* Receiver */
    double p_min = 1e-13;           /* -100 dBm minimum detectable signal */
    double nf_db = 3.0;             /* Receiver noise figure */
    double bw_hz = 1e6;             /* 1 MHz bandwidth */

    printf("\nReceiver:\n");
    printf("  Minimum detectable: %.1e W (%.0f dBm)\n", p_min, 10*log10(p_min*1000));
    printf("  Noise figure: %.0f dB\n", nf_db);
    printf("  Bandwidth: %.1f MHz\n", bw_hz/1e6);

    /* Detection range for each target */
    printf("\n--- Detection Ranges ---\n");

    double r_f35_frontal = radar_max_range(pt_peak, gt_linear, gt_linear,
                                            lambda, rcs_f35_frontal, p_min);
    double r_f35_side = radar_max_range(pt_peak, gt_linear, gt_linear,
                                         lambda, rcs_f35_side, p_min);
    double r_airliner = radar_max_range(pt_peak, gt_linear, gt_linear,
                                         lambda, rcs_airliner, p_min);

    printf("  F-35 (frontal, stealth): %.1f km\n", r_f35_frontal/1e3);
    printf("  F-35 (side aspect):      %.1f km\n", r_f35_side/1e3);
    printf("  Boeing 747:              %.1f km\n", r_airliner/1e3);

    /* Received power at specific ranges */
    printf("\n--- Received Power at 100 km ---\n");
    double r_test = 100e3; /* 100 km */

    double pr_f35_front = radar_range_power(pt_peak, gt_linear, gt_linear,
                                             lambda, rcs_f35_frontal, r_test);
    double pr_f35_side = radar_range_power(pt_peak, gt_linear, gt_linear,
                                            lambda, rcs_f35_side, r_test);
    double pr_747 = radar_range_power(pt_peak, gt_linear, gt_linear,
                                       lambda, rcs_airliner, r_test);

    printf("  F-35 frontal: %.2e W (%.0f dBm)  [below noise floor]\n",
           pr_f35_front, 10*log10(pr_f35_front*1000));
    printf("  F-35 side:    %.2e W (%.0f dBm)\n",
           pr_f35_side, 10*log10(pr_f35_side*1000));
    printf("  Boeing 747:   %.2e W (%.0f dBm)  [easily detected]\n",
           pr_747, 10*log10(pr_747*1000));

    /* SNR comparison using noise power */
    double t_ant = antenna_noise_temperature(0.9, 290.0, 290.0);
    double p_noise = antenna_noise_power(t_ant, bw_hz);
    double nf_linear = pow(10.0, nf_db/10.0);
    double noise_floor = p_noise * nf_linear;

    printf("\n  Noise floor (with NF): %.2e W (%.0f dBm)\n",
           noise_floor, 10*log10(noise_floor*1000));

    double snr_747 = pr_747 / noise_floor;
    double snr_f35_side = pr_f35_side / noise_floor;
    printf("  SNR Boeing 747: %.1f dB\n", 10*log10(snr_747));
    printf("  SNR F-35 side:  %.1f dB\n", 10*log10(snr_f35_side));

    /* Link budget for communication between two aircraft */
    printf("\n--- F-35 to F-35 Datalink at 50 km ---\n");
    double freq_link = 2.4e9;
    double lambda_link = antenna_wavelength(freq_link);
    double pt_link = 10.0;  /* 10 W */
    /* ~0 dBi blade antenna → gt_linear = 1.0 */
    double gt_linear_link = 1.0;
    double dist_link = 50e3;

    double pr_link = friis_received_power(pt_link, gt_linear_link,
                                           gt_linear_link, lambda_link, dist_link);
    double fspl = friis_path_loss_db(dist_link, lambda_link);

    printf("  Frequency: %.1f GHz\n", freq_link/1e9);
    printf("  Tx power: %.0f W (%.0f dBm)\n", pt_link, 10*log10(pt_link*1000));
    printf("  Free-space path loss: %.1f dB\n", fspl);
    printf("  Rx power: %.2e W (%.0f dBm)\n", pr_link, 10*log10(pr_link*1000));

    printf("\n=== Radar Link Analysis Complete ===\n");
    return 0;
}
