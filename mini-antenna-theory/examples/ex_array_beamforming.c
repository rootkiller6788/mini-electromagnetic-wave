/**
 * ex_array_beamforming.c — Linear Array Beamforming Example
 *
 * Demonstrates: array factor computation, weight synthesis (uniform,
 * binomial, Chebyshev), beam steering, and grating lobe analysis.
 *
 * L6 canonical problem solved end-to-end.
 */

#include "antenna_theory.h"
#include "antenna_array.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <assert.h>

int main(void)
{
    printf("=== Linear Antenna Array Beamforming ===\n\n");

    double freq = 3.5e9;         /* 3.5 GHz (5G n78 band) */
    double lambda = antenna_wavelength(freq);
    double d = lambda / 2.0;     /* Half-wavelength spacing */
    size_t N = 8;               /* 8-element array */

    printf("Frequency: %.1f GHz\n", freq/1e9);
    printf("Wavelength: %.2f mm\n", lambda*1e3);
    printf("Element spacing: %.2f mm (%.2f*lambda)\n", d*1e3, d/lambda);
    printf("Number of elements: %zu\n\n", N);

    /* --- Uniform array --- */
    double *amp_uniform = (double *)malloc(N * sizeof(double));
    double *phases = (double *)malloc(N * sizeof(double));
    assert(amp_uniform && phases);
    array_weights_uniform(N, amp_uniform);

    /* --- Chebyshev array (-30 dB SLL) --- */
    double *amp_cheb = (double *)malloc(N * sizeof(double));
    assert(amp_cheb);
    array_weights_chebyshev(N, -30.0, amp_cheb);

    /* --- Binomial array (no sidelobes) --- */
    double *amp_binom = (double *)malloc(N * sizeof(double));
    assert(amp_binom);
    array_weights_binomial(N, amp_binom);

    /* Print weight comparison */
    printf("--- Amplitude Weights (normalized) ---\n");
    printf("Element | Uniform | Chebyshev(-30dB) | Binomial\n");
    printf("--------+---------+-------------------+----------\n");
    for (size_t i = 0; i < N; i++) {
        printf("  %3zu   | %6.4f  |    %10.6f    | %8.6f\n",
               i+1, amp_uniform[i]*N, amp_cheb[i]*N, amp_binom[i]*N);
    }

    /* Compute array factors */
    size_t n_angles = 361;
    double *theta = (double *)malloc(n_angles * sizeof(double));
    double *af_uniform_db = (double *)malloc(n_angles * sizeof(double));
    double *af_uniform_lin = (double *)malloc(n_angles * sizeof(double));
    double *af_cheb_db = (double *)malloc(n_angles * sizeof(double));
    double *af_cheb_lin = (double *)malloc(n_angles * sizeof(double));
    double *af_binom_db = (double *)malloc(n_angles * sizeof(double));
    double *af_binom_lin = (double *)malloc(n_angles * sizeof(double));

    assert(theta && af_uniform_db && af_uniform_lin
           && af_cheb_db && af_cheb_lin && af_binom_db && af_binom_lin);

    for (size_t i = 0; i < n_angles; i++)
        theta[i] = M_PI * (double)i / (double)(n_angles - 1);

    double k = antenna_wavenumber(freq);

    /* Set up linear arrays */
    linear_array_t arr_uniform, arr_cheb, arr_binom;
    memset(&arr_uniform, 0, sizeof(arr_uniform));
    memset(&arr_cheb, 0, sizeof(arr_cheb));
    memset(&arr_binom, 0, sizeof(arr_binom));

    arr_uniform.num_elements = N;
    arr_uniform.spacing_m = d;
    arr_uniform.spacing_wl = 0.5;
    arr_uniform.beam_type = ARRAY_BROADSIDE;
    arr_uniform.amplitudes = amp_uniform;
    arr_uniform.phases_rad = phases;
    arr_uniform.af.wavenumber_k = k;

    arr_cheb = arr_uniform;
    arr_cheb.amplitudes = amp_cheb;

    arr_binom = arr_uniform;
    arr_binom.amplitudes = amp_binom;

    /* Phase for broadside: all zero */
    for (size_t i = 0; i < N; i++) phases[i] = 0.0;

    /* Compute patterns */
    linear_array_af_compute(&arr_uniform, theta, n_angles, af_uniform_db, af_uniform_lin);
    linear_array_af_compute(&arr_cheb, theta, n_angles, af_cheb_db, af_cheb_lin);
    linear_array_af_compute(&arr_binom, theta, n_angles, af_binom_db, af_binom_lin);

    /* Normalize to 0 dB peak */
    double peak_u = af_uniform_db[0];
    for (size_t i = 1; i < n_angles; i++)
        if (af_uniform_db[i] > peak_u) peak_u = af_uniform_db[i];
    for (size_t i = 0; i < n_angles; i++) af_uniform_db[i] -= peak_u;

    double peak_c = af_cheb_db[0];
    for (size_t i = 1; i < n_angles; i++)
        if (af_cheb_db[i] > peak_c) peak_c = af_cheb_db[i];
    for (size_t i = 0; i < n_angles; i++) af_cheb_db[i] -= peak_c;

    double peak_b = af_binom_db[0];
    for (size_t i = 1; i < n_angles; i++)
        if (af_binom_db[i] > peak_b) peak_b = af_binom_db[i];
    for (size_t i = 0; i < n_angles; i++) af_binom_db[i] -= peak_b;

    /* Print key pattern values */
    printf("\n--- Array Factor at Key Angles ---\n");
    printf("  Angle   | Uniform(dB) | Chebyshev(dB) | Binomial(dB)\n");
    printf("----------+--------------+---------------+-------------\n");
    int key_angles[] = {0, 15, 30, 45, 60, 75, 90, 105, 120, 135, 150, 165, 180};
    for (int ia = 0; ia < 13; ia++) {
        int deg = key_angles[ia];
        size_t idx = (size_t)((double)deg / 180.0 * (double)(n_angles-1) + 0.5);
        if (idx >= n_angles) idx = n_angles - 1;
        printf("  %3d deg  | %8.1f    |  %9.1f    |  %8.1f\n",
               deg, af_uniform_db[idx], af_cheb_db[idx], af_binom_db[idx]);
    }

    /* Sidelobe level computation */
    double sll_u = antenna_sll_compute(NULL, af_uniform_db, n_angles);
    double sll_c = antenna_sll_compute(NULL, af_cheb_db, n_angles);
    double sll_b = antenna_sll_compute(NULL, af_binom_db, n_angles);
    printf("\nSidelobe levels:\n");
    printf("  Uniform:   %.1f dB (theoretical: -13.3 dB)\n", sll_u);
    printf("  Chebyshev: %.1f dB (designed: -30.0 dB)\n", sll_c);
    printf("  Binomial:  %.1f dB (theoretical: -inf dB, no sidelobes)\n", sll_b);

    /* Beamwidths */
    double hpbw_u = array_hpbw_compute(N, 0.5, ARRAY_BROADSIDE, M_PI/2.0);
    printf("\nHPBW (broadside):\n");
    printf("  Uniform:   %.2f deg\n", hpbw_u * 180.0/M_PI);

    /* Beam steering example: scan to 45 degrees from broadside */
    printf("\n--- Beam Steering to 45° ---\n");
    double theta_scan = M_PI / 4.0; /* 45 degrees from broadside (theta=45°) */
    array_steering_phases(N, d, k, theta_scan, phases);

    /* Recompute with scan */
    linear_array_af_compute(&arr_uniform, theta, n_angles, af_uniform_db, af_uniform_lin);

    /* Find peak */
    double peak_s = af_uniform_db[0];
    size_t peak_s_idx = 0;
    for (size_t i = 1; i < n_angles; i++) {
        if (af_uniform_db[i] > peak_s) { peak_s = af_uniform_db[i]; peak_s_idx = i; }
    }
    for (size_t i = 0; i < n_angles; i++) af_uniform_db[i] -= peak_s;

    printf("Steering angle: %.0f deg\n", theta_scan * 180.0/M_PI);
    printf("Actual beam peak at: %.1f deg\n", theta[peak_s_idx] * 180.0/M_PI);

    /* Grating lobe check */
    double gl_angles[4];
    int n_gl = array_grating_lobes(0.5, M_PI/2.0, gl_angles); /* broadside */
    printf("\nGrating lobes (broadside, d=lambda/2): %d found (expected: 0)\n", n_gl);

    n_gl = array_grating_lobes(1.0, M_PI/4.0, gl_angles); /* d=lambda, scan 45° */
    printf("Grating lobes (d=lambda, scan 45deg): %d found\n", n_gl);
    for (int i = 0; i < n_gl; i++)
        printf("  GL %d at %.1f deg\n", i+1, gl_angles[i] * 180.0/M_PI);

    /* Beam squint example */
    double squint = array_beam_squint(3.5e9, 100e6, M_PI/4.0); /* 100 MHz offset */
    printf("\nBeam squint at +100 MHz offset: %.3f deg\n", squint * 180.0/M_PI);

    /* Free all memory */
    free(amp_uniform); free(amp_cheb); free(amp_binom); free(phases);
    free(theta);
    free(af_uniform_db); free(af_uniform_lin);
    free(af_cheb_db); free(af_cheb_lin);
    free(af_binom_db); free(af_binom_lin);

    printf("\n=== Array Beamforming Complete ===\n");
    return 0;
}
