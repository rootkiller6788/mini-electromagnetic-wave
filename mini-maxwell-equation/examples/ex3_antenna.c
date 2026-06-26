/**
 * @file ex3_antenna.c
 * @brief Example 3: Hertzian Dipole Radiation and Link Budget (L6-L7)
 *
 * Demonstrates:
 * - Hertzian dipole near-field and far-field radiation
 * - Radiation resistance and radiated power
 * - Free-space path loss using Friis equation
 * - Link budget calculation for a simple communication system
 *
 * Reference: Balanis, Antenna Theory (2016) Ch.4
 * Build: make examples && ./build/ex3_antenna
 */

#include "maxwell_defs.h"
#include "maxwell_field.h"
#include "maxwell_wave.h"
#include "maxwell_solver.h"
#include "maxwell_sources.h"
#include <stdio.h>
#include <math.h>

int main(void)
{
    printf("=== Example 3: Antenna Radiation and Link Budget ===\n\n");

    /* --- Part A: Hertzian Dipole --- */
    printf("--- A: Hertzian Dipole at 1 GHz ---\n");

    maxwell_hertzian_dipole_t dipole;
    dipole.length = 0.03; /* 3 cm (lambda/10 at 1 GHz) */
    dipole.frequency = 1.0e9;
    dipole.current = maxwell_cvec3_make(1.0, 0, 0); /* 1 A along X */
    dipole.position = maxwell_vec3_zero();
    dipole.orientation = maxwell_vec3_make(1, 0, 0);

    double lambda = MAXWELL_C0 / dipole.frequency;
    printf("Dipole length: %.2f m (%.3f * lambda)\n", dipole.length, dipole.length/lambda);
    printf("Frequency: %.1f MHz\n", dipole.frequency/1e6);
    printf("Wavelength: %.3f m\n", lambda);

    /* Radiation characteristics */
    double R_rad = maxwell_hertzian_dipole_radiation_resistance(&dipole);
    double D0 = maxwell_hertzian_dipole_directivity();
    double P_rad = maxwell_hertzian_dipole_radiated_power(&dipole);

    printf("\nRadiation resistance: %.2f Ohm\n", R_rad);
    printf("Directivity: %.2f (%.1f dBi)\n", D0, 10.0*log10(D0));
    printf("Radiated power (I=1A): %.4f W\n\n", P_rad);

    /* Far-field at various distances */
    printf("Far-field E_theta magnitude at theta=90 deg (equatorial plane):\n");
    printf("%-12s %-12s %-12s\n", "R (m)", "R/lambda", "|E| (V/m)");
    printf("----------------------------------------\n");

    double distances[] = {1.0, 5.0, 10.0, 50.0, 100.0};
    maxwell_vec3_t r;
    for (int i = 0; i < 5; i++) {
        r = maxwell_vec3_make(0, distances[i], 0); /* in equatorial plane along Y */
        maxwell_cvec3_t E, H;
        maxwell_hertzian_dipole_far_field(&dipole, r, &E, &H);
        double E_mag = maxwell_cvec3_norm(E);
        printf("%-12.1f %-12.2f %-12.6f\n", distances[i], distances[i]/lambda, E_mag);
    }

    /* Near-field vs far-field comparison at one point */
    printf("\nNear-field vs Far-field at R = 1 m:\n");
    r = maxwell_vec3_make(0, 1.0, 0);
    maxwell_cvec3_t E_near, H_near, E_far, H_far;
    maxwell_hertzian_dipole_field(&dipole, r, &E_near, &H_near);
    maxwell_hertzian_dipole_far_field(&dipole, r, &E_far, &H_far);

    printf("  Full solution |E| = %.6f V/m\n", maxwell_cvec3_norm(E_near));
    printf("  Far-field     |E| = %.6f V/m (%.1f%% error)\n",
           maxwell_cvec3_norm(E_far),
           100.0 * fabs(maxwell_cvec3_norm(E_near) - maxwell_cvec3_norm(E_far))
                 / maxwell_cvec3_norm(E_near));

    /* Fraunhofer distance */
    double rff = maxwell_fraunhofer_distance(dipole.length, lambda);
    printf("\nFraunhofer far-field distance: %.3f m (%.1f*lambda)\n", rff, rff/lambda);

    /* --- Part B: Link Budget --- */
    printf("\n--- B: Simple Link Budget (2.4 GHz WiFi) ---\n");

    double f = 2.4e9;
    double dist_link = 100.0; /* 100 m */
    double pt = 0.1;  /* 100 mW = 20 dBm */
    double gt = 1.58; /* 2 dBi */
    double gr = 1.58; /* 2 dBi */

    double pr = maxwell_friis_received_power(pt, gt, gr, f, dist_link);
    double fspl_db = maxwell_free_space_path_loss_db(f, dist_link);

    printf("Frequency: %.1f GHz\n", f/1e9);
    printf("Distance: %.0f m\n", dist_link);
    printf("Tx power: %.0f mW (%+.0f dBm)\n", pt*1000, 10.0*log10(pt/0.001));
    printf("Tx gain: %.1f dBi, Rx gain: %.1f dBi\n", 10*log10(gt), 10*log10(gr));
    printf("FSPL: %.1f dB\n", fspl_db);
    printf("Rx power: %.2e W = %.2e mW = %+.1f dBm\n",
           pr, pr*1000, 10.0*log10(pr/0.001));

    /* --- Part C: Ionospheric Propagation --- */
    printf("\n--- C: Ionospheric HF Propagation ---\n");
    double Ne = 1e12; /* typical F2 layer daytime */
    double fc_iono = maxwell_ionospheric_critical_frequency(Ne);
    printf("Electron density: %.1e m^-3\n", Ne);
    printf("Critical frequency (foF2): %.2f MHz\n", fc_iono/1e6);
    printf("For skywave communication, use frequencies below MUF.\n");

    printf("\n=== Example 3 Complete ===\n");
    return 0;
}
