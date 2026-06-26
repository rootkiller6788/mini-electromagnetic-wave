/**
 * @file ex1_plane_wave.c
 * @brief Example 1: Plane Wave Propagation and Polarization (L5-L6)
 *
 * Demonstrates:
 * - Creating a uniform plane wave at 2.4 GHz in free space
 * - Computing E and H fields at various distances
 * - Time-average power density
 * - Polarization analysis for linear, circular, and elliptical waves
 *
 * Reference: Ulaby & Ravaioli (2015) Ch.7
 * Build: make examples && ./build/ex1_plane_wave
 */

#include "maxwell_defs.h"
#include "maxwell_field.h"
#include "maxwell_wave.h"
#include "maxwell_sources.h"
#include <stdio.h>
#include <math.h>

int main(void)
{
    printf("=== Example 1: Uniform Plane Wave Propagation ===\n\n");

    /* Create free-space material */
    maxwell_material_t fs = maxwell_material_free_space();
    printf("Medium: Free space (eps_r=1, mu_r=1)\n");
    printf("eta_0 = %.2f Ohm, v_p = %.2e m/s\n\n",
           maxwell_intrinsic_impedance(fs), maxwell_phase_velocity(fs));

    /* --- Part A: Linear Polarization --- */
    printf("--- A: Linear Polarized Wave at 2.4 GHz ---\n");
    maxwell_cvec3_t E0_lin = maxwell_cvec3_make(1.0, 0.0, 0.0); /* E along X */
    maxwell_vec3_t k_dir = maxwell_vec3_make(0, 0, 1); /* propagation along +Z */

    maxwell_plane_wave_t wave;
    maxwell_plane_wave_create(2.4e9, E0_lin, k_dir, fs, &wave);

    printf("Frequency: %.3f GHz\n", wave.frequency / 1e9);
    printf("Wavelength: %.4f m\n", wave.wavelength);
    printf("Wave number: %.2f rad/m\n", wave.beta);
    printf("Phase velocity: %.2e m/s\n", wave.phase_velocity);
    printf("Power density: %.6f W/m^2\n\n", maxwell_plane_wave_power_density(&wave));

    /* Evaluate field at positions along Z */
    printf("Electric field at various positions:\n");
    for (int zi = 0; zi <= 4; zi++) {
        double z = zi * wave.wavelength / 4.0; /* every lambda/4 */
        maxwell_vec3_t r = maxwell_vec3_make(0, 0, z);
        maxwell_cvec3_t E = maxwell_plane_wave_E_at(&wave, r);
        maxwell_vec3_t E_inst = maxwell_plane_wave_E_instant(&wave, r, 0.0);
        printf("  z = %.4f m (%.1f*lambda): ", z, z/wave.wavelength);
        printf("E phasor = (%.3f%+.3fj, 0, 0), ", creal(E.x), cimag(E.x));
        printf("E(t=0) = (%.3f, 0, 0) V/m\n", E_inst.x);
    }

    /* --- Part B: Circular Polarization --- */
    printf("\n--- B: Circular Polarization ---\n");
    maxwell_cvec3_t E0_rhc = maxwell_circular_polarization(1.0, MAXWELL_POL_CIRCULAR_RH);
    maxwell_cvec3_t E0_lhc = maxwell_circular_polarization(1.0, MAXWELL_POL_CIRCULAR_LH);

    printf("RHC: E = (%.3f, %.3f%+.3fj, 0)\n",
           creal(E0_rhc.x), creal(E0_rhc.y), cimag(E0_rhc.y));
    printf("RHC axial ratio: %.3f\n", maxwell_axial_ratio(E0_rhc.x, E0_rhc.y));

    maxwell_polarization_t pol_rhc = maxwell_determine_polarization(E0_rhc.x, E0_rhc.y);
    printf("RHC detected as: %s\n",
           pol_rhc == MAXWELL_POL_CIRCULAR_RH ? "RH Circular" :
           pol_rhc == MAXWELL_POL_CIRCULAR_LH ? "LH Circular" : "Other");

    /* --- Part C: Polarization Loss --- */
    printf("\n--- C: Polarization Mismatch Loss ---\n");
    double plf_rhc_rhc = maxwell_polarization_loss_factor(E0_rhc, E0_rhc);
    double plf_rhc_lhc = maxwell_polarization_loss_factor(E0_rhc, E0_lhc);
    double plf_rhc_lin = maxwell_polarization_loss_factor(E0_rhc, E0_lin);

    printf("RHC -> RHC PLF: %.3f (%.1f dB)\n", plf_rhc_rhc,
           -10.0 * log10(plf_rhc_rhc + 1e-15));
    printf("RHC -> LHC PLF: %.3f (%.1f dB) ? complete mismatch\n", plf_rhc_lhc,
           -10.0 * log10(plf_rhc_lhc + 1e-15));
    printf("RHC -> Linear X PLF: %.3f (%.1f dB) ? 3 dB loss\n", plf_rhc_lin,
           -10.0 * log10(plf_rhc_lin + 1e-15));

    printf("\n=== Example 1 Complete ===\n");
    return 0;
}
