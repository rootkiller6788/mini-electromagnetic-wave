/**
 * ex_dipole_analysis.c — Half-Wave Dipole Antenna Analysis Example
 *
 * Demonstrates: dipole far-field pattern, directivity, beamwidth,
 * radiation resistance computation using antenna theory.
 *
 * L6 canonical problem solved end-to-end.
 */

#include "antenna_theory.h"
#include "antenna_types.h"
#include "antenna_radiation.h"
#include "antenna_math.h"
#include <stdio.h>
#include <stdlib.h>

int main(void)
{
    printf("=== Half-Wave Dipole Antenna Analysis ===\n\n");

    /* Design parameters */
    double freq = 1.0e9;          /* 1 GHz */
    double wire_radius = 1e-3;    /* 1 mm radius wire */
    double lambda = antenna_wavelength(freq);

    printf("Frequency: %.2f MHz\n", freq/1e6);
    printf("Wavelength: %.4f m\n", lambda);

    /* Half-wave dipole physical parameters */
    double L = 0.48 * lambda;     /* Resonant length with shortening factor */
    printf("Dipole length: %.4f m (%.2f*lambda)\n", L, L/lambda);
    printf("Wire radius: %.3f mm (L/2a = %.0f)\n\n", wire_radius*1e3, L/(2.0*wire_radius));

    /* Radiation resistance */
    double r_rad = dipole_radiation_resistance(L, freq);
    printf("Radiation resistance: %.1f ohms (theoretical: ~73 ohms)\n\n", r_rad);

    /* Far-field pattern computation */
    size_t n_angles = 361;
    double *theta = (double *)malloc(n_angles * sizeof(double));
    double *pattern = (double *)malloc(n_angles * sizeof(double));
    if (!theta || !pattern) { printf("Memory error!\n"); return 1; }

    for (size_t i = 0; i < n_angles; i++)
        theta[i] = M_PI * (double)i / (double)(n_angles - 1);

    double k = antenna_wavenumber(freq);
    dipole_farfield_pattern(theta, n_angles, L, k, 100.0, 1.0, pattern);

    /* Find directivity from pattern */
    double *u_pattern = (double *)malloc(n_angles * sizeof(double));
    if (!u_pattern) { free(theta); free(pattern); return 1; }

    /* U(theta) ∝ |E(theta)|^2 (for z-directed dipole, pattern is E_theta only) */
    for (size_t i = 0; i < n_angles; i++) {
        double e_linear = pow(10.0, pattern[i] / 20.0);
        u_pattern[i] = e_linear * e_linear;
    }

    /* Compute directivity: integrate over phi (2*pi for omnidirectional in phi) */
    double u_max = u_pattern[0];
    for (size_t i = 1; i < n_angles; i++)
        if (u_pattern[i] > u_max) u_max = u_pattern[i];

    double d_theta = theta[1] - theta[0];
    double p_rad = 0.0;
    for (size_t i = 0; i < n_angles; i++) {
        double w = (i == 0 || i == n_angles-1) ? 0.5 : 1.0;
        p_rad += 2.0 * M_PI * u_pattern[i] * sin(theta[i]) * w * d_theta;
    }
    double D = 4.0 * M_PI * u_max / p_rad;

    printf("--- Radiation Pattern ---\n");
    printf("Directivity: %.2f (%.2f dBi) [theoretical: 2.15 dBi]\n", D, antenna_directivity_to_dbi(D));

    /* Half-power beamwidth */
    /* hpbw computed manually below (antenna_hpbw_compute needs degree angles) */
    (void)antenna_hpbw_compute(NULL, pattern, n_angles);
    double peak_val = pattern[0];
    size_t peak_idx = 0;
    for (size_t i = 1; i < n_angles; i++) {
        if (pattern[i] > peak_val) { peak_val = pattern[i]; peak_idx = i; }
    }
    double left_3db = -1, right_3db = -1;
    for (size_t i = peak_idx; i > 0; i--) {
        if (pattern[i] >= -3.0 && pattern[i-1] <= -3.0) {
            double t = (-3.0 - pattern[i-1]) / (pattern[i] - pattern[i-1]);
            left_3db = theta[i-1] * 180.0/M_PI + t * (theta[i]-theta[i-1]) * 180.0/M_PI;
            break;
        }
    }
    for (size_t i = peak_idx; i < n_angles-1; i++) {
        if (pattern[i] >= -3.0 && pattern[i+1] <= -3.0) {
            double t = (-3.0 - pattern[i]) / (pattern[i+1] - pattern[i]);
            right_3db = theta[i] * 180.0/M_PI + t * (theta[i+1]-theta[i]) * 180.0/M_PI;
            break;
        }
    }
    if (left_3db >= 0 && right_3db >= 0)
        printf("Half-power beamwidth: %.1f degrees (theoretical: ~78 deg)\n", right_3db - left_3db);

    /* Print pattern at key angles */
    printf("\nKey pattern values:\n");
    printf("  Theta= 0 deg (end-fire):  %.1f dB\n", pattern[0]);
    printf("  Theta=30 deg:             %.1f dB\n", pattern[n_angles/6]);
    printf("  Theta=60 deg:             %.1f dB\n", pattern[n_angles/3]);
    printf("  Theta=90 deg (broadside): %.1f dB (peak)\n", pattern[n_angles/2]);

    /* Effective aperture */
    double ae = antenna_effective_aperture(D, lambda);
    printf("\nEffective aperture: %.4f m^2\n", ae);
    printf("Physical length*diameter: %.6f m^2\n", L * 2.0 * wire_radius);
    printf("Aperture efficiency relative to physical: %.2f\n\n", ae / (L*2.0*wire_radius));

    /* Link budget example with Friis */
    double pt = 1.0;  /* 1 W (30 dBm) */
    double gt = D;    /* Tx dipole gain */
    double gr = D;    /* Rx dipole gain */
    double distance = 1000.0; /* 1 km */

    double pr = friis_received_power(pt, gt, gr, lambda, distance);
    printf("--- Link Budget (Friis) at 1 km ---\n");
    printf("Tx power:  %.1f W (%.0f dBm)\n", pt, 10.0*log10(pt*1000.0));
    printf("Tx gain:   %.2f dBi\n", antenna_directivity_to_dbi(gt));
    printf("Rx gain:   %.2f dBi\n", antenna_directivity_to_dbi(gr));
    printf("Distance:  %.0f m\n", distance);
    printf("FSPL:      %.1f dB\n", friis_path_loss_db(distance, lambda));
    printf("Rx power:  %.2e W (%.0f dBm)\n", pr, 10.0*log10(pr*1000.0));

    free(theta);
    free(pattern);
    free(u_pattern);
    printf("\n=== Dipole Analysis Complete ===\n");
    return 0;
}
