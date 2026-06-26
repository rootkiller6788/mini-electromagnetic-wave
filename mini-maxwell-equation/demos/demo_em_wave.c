/**
 * @file demo_em_wave.c
 * @brief Interactive EM wave visualization demo (L6)
 *
 * Generates CSV data for visualization of plane wave propagation,
 * standing wave patterns, and polarization ellipse.
 * Output can be plotted with gnuplot, Python/matplotlib, or MATLAB.
 *
 * Build: make demo && ./build/demo_em_wave
 */

#include "maxwell_defs.h"
#include "maxwell_field.h"
#include "maxwell_wave.h"
#include "maxwell_sources.h"
#include <stdio.h>
#include <math.h>

int main(void)
{
    printf("# EM Wave Demo: Plane wave E-field vs z (t=0)\n");
    printf("# columns: z(m) Ex(V/m) Ey(V/m) Ez(V/m)\n");

    maxwell_material_t fs = maxwell_material_free_space();
    maxwell_cvec3_t E0 = maxwell_cvec3_make(1.0, 0.5*I, 0);
    maxwell_vec3_t k_dir = maxwell_vec3_make(0, 0, 1);
    maxwell_plane_wave_t wave;
    maxwell_plane_wave_create(1.0e9, E0, k_dir, fs, &wave);

    int n_points = 200;
    for (int i = 0; i < n_points; i++) {
        double z = i * wave.wavelength / (n_points/4.0);
        maxwell_vec3_t r = maxwell_vec3_make(0, 0, z);
        maxwell_vec3_t E = maxwell_plane_wave_E_instant(&wave, r, 0.0);
        printf("%.6f %.6f %.6f %.6f\n", z, E.x, E.y, E.z);
    }

    return 0;
}
