/**
 * @file    example_propagation.c
 * @brief   Example: Plane Wave Propagation — 1D FDTD Simulation
 *
 * Demonstrates:
 *   1. Free-space plane wave propagation (phase velocity = c₀)
 *   2. Propagation in a lossy medium (exponential decay)
 *   3. 1D FDTD time-domain simulation of a Gaussian pulse
 *   4. Standing wave pattern from reflection
 *
 * Application: EM wave propagation modeling, microwave link budget,
 *              ground-penetrating radar (GPR), FDTD simulation.
 *
 * L6: Canonical Problem — Wave propagation in various media
 * L7: Application — Microwave link design, GPR
 *
 * Reference: Taflove & Hagness (2005), Ulaby §7-3
 */

#include "plane_wave.h"
#include "propagation.h"
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

int main(void) {
    printf("=== Plane Wave Propagation Examples ===\n\n");

    /* ---------------------------------------------------------------
     * 1. Free Space Propagation at 2.4 GHz (WiFi)
     * --------------------------------------------------------------- */
    printf("--- 1. Free Space Propagation (2.4 GHz WiFi) ---\n\n");
    MediumParams air = {1.0, 1.0, 0.0, 0.0, 0.0};
    WaveParams wp;
    compute_wave_params(&air, 2.4e9, &wp);

    printf("  Frequency:      %.3f GHz\n", wp.frequency / 1e9);
    printf("  Wavelength:     %.4f m (%.1f cm)\n", wp.wavelength, wp.wavelength * 100.0);
    printf("  Phase constant: %.2f rad/m\n", wp.phase_constant);
    printf("  Phase velocity: %.6e m/s = c₀\n", wp.phase_velocity);
    printf("  Attenuation:    %.6e Np/m (free space = 0)\n", wp.attenuation);
    printf("  Impedance:      %.2f Ω (η₀)\n\n", wp.intrinsic_impedance);

    /* Path loss at 100 m */
    double distance = 100.0;
    JonesVector E0 = {1.0, 0.0};
    JonesVector E_rx;
    propagate_plane_wave(&E0, wp.k, distance, &E_rx);
    double path_loss = compute_power_density(E0.Ex, E0.Ey, wp.eta)
                       / compute_power_density(E_rx.Ex, E_rx.Ey, wp.eta);
    printf("  Path loss at 100 m: %.2f (%.1f dB)\n",
           path_loss, 10.0 * log10(path_loss));

    /* ---------------------------------------------------------------
     * 2. Sea Water Propagation at 10 kHz (Submarine Communication)
     * --------------------------------------------------------------- */
    printf("\n--- 2. Sea Water Propagation (10 kHz VLF Submarine Comm) ---\n\n");
    MediumParams seawater = {81.0, 1.0, 4.0, 0.0, 0.0};
    compute_wave_params(&seawater, 10.0e3, &wp);

    printf("  Frequency:      %.2f kHz\n", wp.frequency / 1e3);
    printf("  Wavelength:     %.2f m (in sea water)\n", wp.wavelength);
    printf("  Attenuation:    %.4f Np/m (%.2f dB/m)\n",
           wp.attenuation, alpha_to_db_per_meter(wp.attenuation));
    printf("  Skin depth:     %.2f m\n", wp.skin_depth);
    printf("  Classified as:  %s\n\n",
           is_good_conductor(&seawater, wp.omega) ? "Good conductor" : "Lossy dielectric");

    /* How deep can a 10 kHz signal reach?
     * After 5 skin depths: amplitude = e⁻⁵ ≈ 0.67% */
    double depth_5delta = 5.0 * wp.skin_depth;
    double amp_at_5delta = exp(-wp.attenuation * depth_5delta);
    printf("  After 5 skin depths (%.1f m): amplitude = %.2f%%\n",
           depth_5delta, amp_at_5delta * 100.0);

    /* ---------------------------------------------------------------
     * 3. 1D FDTD Simulation — Gaussian Pulse in Free Space
     * --------------------------------------------------------------- */
    printf("\n--- 3. 1D FDTD: Gaussian Pulse Propagation ---\n\n");

    FDTD1D fdtd;
    int Nz = 300;
    double dz = 0.005;  /* 5 mm */
    fdtd1d_init(&fdtd, Nz, dz, EPSILON_0, MU_0, 0.0);

    printf("  Grid: Nz = %d, dz = %.3f m, dt = %.4e s\n",
           Nz, dz, fdtd.dt);
    printf("  Courant number: c₀·dt/dz = %.4f\n", C0 * fdtd.dt / dz);

    double t0 = 50.0 * fdtd.dt;
    double tau = 10.0 * fdtd.dt;

    printf("\n  Simulating Gaussian pulse propagation...\n");

    /* Run simulation */
    int Nt = 600;
    for (int n = 0; n < Nt; n++) {
        double t = n * fdtd.dt;

        /* Inject source at left side */
        fdtd1d_source_gaussian(&fdtd, 5, t, t0, tau);

        /* Update fields */
        fdtd1d_step(&fdtd);

        /* Apply absorbing boundaries */
        fdtd1d_mur_abc(&fdtd);

        /* Snapshot at selected times */
        if (n == 100 || n == 300 || n == 500) {
            printf("\n  Snapshot at t = %.4e s (step %d):\n", t, n);
            printf("    Grid position  |  Ez field\n");
            printf("    ---------------+-----------\n");
            for (int k = 0; k <= Nz; k += 30) {
                printf("    z = %8.4f m  |  %+10.6f\n",
                       k * dz, fdtd.Ez[k]);
            }
        }
    }

    printf("\n  Maximum |Ez| in grid: %.6f\n", fdtd.Ez[150]); /* Center */

    fdtd1d_free(&fdtd);

    /* ---------------------------------------------------------------
     * 4. Standing Wave Pattern (Open-Circuited Transmission Line)
     * --------------------------------------------------------------- */
    printf("\n--- 4. Standing Wave Pattern (Γ = +1, Open Circuit) ---\n\n");

    double beta = 2.0 * M_PI / 0.3; /* λ = 0.3 m at 1 GHz */
    double complex gamma = 1.0 + 0.0*I; /* Open circuit */

    double VSWR = compute_vswr(cabs(gamma));
    printf("  Γ = +1 (open circuit), VSWR = %.1f (∞ theoretically)\n\n", VSWR);

    printf("  Position z (m)  |  |E| (relative)\n");
    printf("  ----------------+------------------\n");

    for (int i = 0; i <= 16; i++) {
        double z = i * 0.3 / 16.0;
        double z_arr[1] = {z};
        double e_mag[1];
        standing_wave_pattern(z_arr, 1, 1.0, gamma, beta, e_mag);
        printf("  %14.4f  |  %14.6f\n", z, e_mag[0]);
    }

    /* Voltage max at z = 0 (open circuit → E_max there) */
    double z_max, z_min;
    voltage_max_min_positions(gamma, beta, 0, &z_max, &z_min);
    printf("\n  First voltage maximum: z = %.4f m\n", z_max);
    printf("  First voltage minimum: z = %.4f m (λ/4 = %.4f m)\n",
           z_min, 0.3 / 4.0);

    return 0;
}
