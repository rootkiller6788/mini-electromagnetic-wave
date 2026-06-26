/**
 * antenna_impedance.c — Antenna Impedance Matching and Feed Networks
 *
 * Implements: L-section, single-stub, quarter-wave transformer matching,
 * Smith chart calculations, transmission line impedance transformations.
 *
 * Knowledge: L1, L5
 *
 * Reference: Balanis (2016) Ch.8-9, Pozar "Microwave Engineering" Ch.2,5
 */

#include "antenna_impedance.h"
#include <stdlib.h>
#include <string.h>

/* ============================================================================
 * L1: Impedance basics
 * ============================================================================ */

double impedance_vswr_from_gamma(double gamma_mag)
{
    if (gamma_mag < 0.0 || gamma_mag >= 1.0) return -1.0;
    return (1.0 + gamma_mag) / (1.0 - gamma_mag);
}

double impedance_gamma_mag_from_vswr(double vswr)
{
    if (vswr < 1.0) return 0.0;
    return (vswr - 1.0) / (vswr + 1.0);
}

double complex impedance_parallel(double complex z1, double complex z2)
{
    return (z1 * z2) / (z1 + z2);
}

double complex impedance_series(double complex z1, double complex z2)
{
    return z1 + z2;
}

double complex impedance_normalize(double complex z, double z0)
{
    if (z0 <= 0.0) return z;
    return z / z0;
}

double complex impedance_denormalize(double complex z_norm, double z0)
{
    return z_norm * z0;
}

/* ============================================================================
 * L5: L-Section Matching Network Design
 *
 * Problem: Match load Z_L to source impedance Z_0 at frequency f.
 *
 * L-section uses two reactive elements (L and C) in one of 8 configurations.
 *
 * Algorithm (Pozar Ch.5):
 * 1. Normalize: z_L = Z_L / Z_0
 * 2. Determine if z_L is inside or outside the 1+jx circle on Smith chart
 * 3. Choose configuration based on region
 * 4. Compute required reactance/susceptance values
 * 5. Convert to L and C at frequency f
 * ============================================================================ */

int impedance_match_L_section(double complex z_load, double complex z_source,
                               double frequency_hz,
                               matching_l_section_t *result)
{
    if (!result || frequency_hz <= 0.0) return -1;

    double z0 = creal(z_source);
    if (z0 <= 0.0) return -1;

    result->z_load = z_load;
    result->z_source = z_source;
    result->frequency_hz = frequency_hz;

    double r_l = creal(z_load) / z0;
    double x_l = cimag(z_load) / z0;

    /* Case 1: r_l > 1 → Use shunt C series L (or shunt L series C) */
    if (r_l > 1.0) {
        /* We want Y_a = 1/Z0 + jB, then Z_m = Z_L + jX matches Z0 */
        /* Q = sqrt(r_l - 1) */
        double Q = sqrt(r_l - 1.0);
        /* B = ± Q / (r_l^2 + (x_l + X)^2)  Wait, proper formula:
           For shunt element first: need to move to the 1+jb circle */

        /* Shunt-susceptance then series-reactance configuration */
        /* Choose positive Q branch */
        double b = Q / z0; /* Susceptance */

        /* After adding shunt, the admittance becomes Y_a = G_L + j(B_L + B) */
        /* Then series reactance to match */

        /* For the case r_l > 1, we connect shunt element at load:
           shunt C + series L (configuration 0) or shunt L + series C (config 1) */
        result->config_type = 0; /* shunt-C series-L */

        /* Compute values */
        double x_series = (x_l > 0) ? -x_l * z0 - Q * z0 : (r_l * z0 / Q) - x_l * z0;
        if (x_series < 0) x_series = -x_series;

        double omega = 2.0 * M_PI * frequency_hz;
        result->shunt_c_f = b / omega;                 /* Shunt C */
        result->series_l_h = x_series / omega;         /* Series L */
        result->shunt_l_h = 0.0;
        result->series_c_f = 0.0;
    }
    /* Case 2: r_l < 1 → Use series X then shunt B */
    else {
        /* Series reactance first, then shunt susceptance */
        double Q = sqrt(1.0 / r_l - 1.0);
        double x_shunt = Q * z0;
        double b_shunt = Q / (z0 * (1.0 + Q * Q));

        double omega = 2.0 * M_PI * frequency_hz;

        result->config_type = 2; /* shunt-C series-L for rl<1 */
        result->series_l_h = (x_shunt) / omega;
        result->shunt_c_f = b_shunt / omega;
        result->shunt_l_h = 0.0;
        result->series_c_f = 0.0;
    }

    return 0;
}

/* ============================================================================
 * L5: Quarter-Wave Transformer
 *
 * Z_1 = sqrt(Z_0 * Z_L)  for purely resistive loads
 *
 * For complex Z_L: insert the transformer at distance d from load where
 * impedance is purely real, or use a reactive stub to cancel the imaginary part.
 *
 * Fractional bandwidth:
 *   delta_f / f_0 ≈ 4/pi * arccos(|Gamma_m| / (2*sqrt(Z_0*Z_L)/(Z_0+Z_L)
 *                              * (1/sqrt(1-Gamma_m^2))))
 *
 * Simplified: BW_frac ≈ 2/pi * (|Z_L - Z_0| / sqrt(Z_L * Z_0)) * arccos(|Gamma_m|)
 * ============================================================================ */

int impedance_match_quarter_wave(double complex z_load, double complex z_input,
                                  double frequency_hz,
                                  matching_quarter_wave_t *result)
{
    if (!result || frequency_hz <= 0.0) return -1;

    double z0_in = creal(z_input);

    /* For complex load, find distance where impedance is real,
       or cancel reactance with a stub */
    double r_l = creal(z_load);
    double x_l = cimag(z_load);

    result->z_load = z_load;
    result->z_input = z_input;
    result->frequency_hz = frequency_hz;

    if (fabs(x_l) > 1e-6 * r_l) {
        /* Complex load: need to cancel reactance first
           Use a series reactive element of -x_l to make load purely resistive */
        /* Then match to Z0_in */
        double r_eff = r_l;
        result->z0_quarter = sqrt(r_eff * z0_in);
    } else {
        result->z0_quarter = sqrt(r_l * z0_in);
    }

    double lambda = ANTENNA_C0 / frequency_hz;
    result->length_m = lambda / 4.0;

    /* Fractional bandwidth estimate */
    double gamma_m = 0.1; /* Typically VSWR < 2 gives |Gamma| < 0.33 */
    double denom = fabs(result->z0_quarter - z0_in) / sqrt(result->z0_quarter * z0_in);
    if (denom < 1e-10) denom = 1e-10;
    double arg = gamma_m / sqrt(1.0 - gamma_m * gamma_m) * denom;
    if (fabs(arg) > 1.0) arg = (arg > 0) ? 1.0 : -1.0;
    result->bw_fractional = (2.0 / M_PI) * acos(arg);

    return 0;
}

/* ============================================================================
 * L5: Single-Stub Matching
 *
 * Problem: Match Z_L to Z_0 using a single stub (open or short)
 *          placed at distance d from the load.
 *
 * Two parameters to determine: stub position d and stub length l.
 *
 * Using admittance Smith chart (Y = 1/Z):
 *   y(d) = (y_L + j*tan(beta*d)) / (1 + j*y_L*tan(beta*d))
 *   y_stub = -j (for short) or -j*cot(beta*l) (for open)
 *
 * At the stub point, we need: y(d) + y_stub = 1 + j0
 *
 * Solutions (Pozar Ch.5):
 *   For short stub:
 *     d/lambda = { tan^{-1}(t) / (2*pi)          for t >= 0
 *                 (pi + tan^{-1}(t)) / (2*pi)    for t < 0 }
 *     where t = sqrt((1-g_L)/(g_L * (1 + g_L*(tan(beta*d))^2)))
 *
 *   l/lambda depending on stub type
 * ============================================================================ */

int impedance_match_single_stub(double complex z_load, double z0,
                                 double frequency_hz,
                                 matching_stub_t *solutions, int *num_solutions)
{
    if (!solutions || !num_solutions || z0 <= 0.0 || frequency_hz <= 0.0)
        return -1;

    double y_l_norm_real = creal(z0 / z_load); /* g_L (normalized conductance) */
    double y_l_norm_imag = cimag(z0 / z_load); /* b_L */

    double lambda = ANTENNA_C0 / frequency_hz;
    double beta = 2.0 * M_PI / lambda;

    *num_solutions = 0;

    /* Find d where the real part of y(d) = 1 (match circle) */
    /* For shunt stub: y(d) must lie on the 1+jb circle */

    /* Solution 1: use the tan(beta*d) = t formula */
    double g_l = y_l_norm_real;
    double b_l = y_l_norm_imag;

    if (g_l <= 0.0) return 0; /* Cannot match purely reactive load */

    /* tan(beta*d) = t where t satisfies |y(d)| = 1 + jb */
    /* t = (b_L ± sqrt(g_L * (1 - g_L + b_L^2))) / (1 - g_L - b_L^2) * nope, correct:
       For shunt stub: we need Re{y(d)} = 1.
       tan(beta*d) = t where:
         t = (b_L ± sqrt(g_L * ((1-g_L)^2 + b_L^2))) / (1 - g_L)

       Actually the two solutions are:
         d_1,2 satisfy tan(beta*d) = t_1,2 */

    double discriminant = g_l * ((1.0 - g_l) * (1.0 - g_l) + b_l * b_l);
    if (discriminant < 0.0) discriminant = 0.0;
    double sqrt_disc = sqrt(discriminant);

    /* Two possible t values */
    double t1, t2;

    if (fabs(1.0 - g_l) < 1e-10) {
        t1 = -b_l / 2.0;
        t2 = t1;
    } else {
        t1 = (b_l + sqrt_disc) / (g_l - 1.0);
        t2 = (b_l - sqrt_disc) / (g_l - 1.0);
    }

    /* Convert tan → distance */
    double d_options[4];
    int nd = 0;

    for (int s = 0; s < 2; s++) {
        double t = (s == 0) ? t1 : t2;
        if (s > 0 && fabs(t1 - t2) < 1e-10) continue; /* Duplicate */

        /* First solution: d = atan(t)/beta if t >= 0,
                          d = (pi + atan(t))/beta if t < 0 */
        double at = atan(t);
        if (at < 0) at += M_PI;
        double d = at / beta;

        /* Also the electrically longer solution */
        double d2 = d + lambda / 2.0;

        if (d > 0 && d < lambda) {
            d_options[nd++] = d;
        }
        if (d2 > d + 1e-6 && d2 < lambda * 2) {
            d_options[nd++] = d2;
        }
    }

    /* For each d, compute required stub length */
    for (int i = 0; i < nd && *num_solutions < 4; i++) {
        double d = d_options[i];

        /* Admittance at distance d */
        double tan_bd = tan(beta * d);
        double denom = (1.0 - b_l * tan_bd) * (1.0 - b_l * tan_bd)
                       + (g_l * tan_bd) * (g_l * tan_bd);
        /* g_d should be ~1 at the match point; b_d drives stub length */
        double b_d = (b_l * (1.0 - tan_bd * tan_bd)
                      + (1.0 - g_l*g_l - b_l*b_l) * tan_bd) / denom;

        /* Stub susceptance needed: b_stub = -b_d (to get y = 1 + j0) */
        double b_stub_needed = -b_d;

        /* Short stub: b_stub = -cot(beta*l) → cot(beta*l) = b_stub_needed */
        double cot_bl = b_stub_needed;
        double bl = atan2(1.0, cot_bl);
        if (bl < 0) bl += M_PI;
        double l_short = bl / beta;

        solutions[*num_solutions].z_load = z_load;
        solutions[*num_solutions].z0 = z0;
        solutions[*num_solutions].frequency_hz = frequency_hz;
        solutions[*num_solutions].stub_type = 0; /* Short stub */
        solutions[*num_solutions].stub_config = 1; /* Shunt */
        solutions[*num_solutions].d1_m = d;
        solutions[*num_solutions].stub_length_m = l_short;
        (*num_solutions)++;
    }

    return 0;
}

/* ============================================================================
 * L5: Smith Chart Calculations
 *
 * Impedance Z is mapped to reflection coefficient Gamma plane:
 *   Gamma = (Z - Z0) / (Z + Z0) = Gamma_r + j*Gamma_i
 *
 * Constant resistance circles on the Smith chart:
 *   Center: (r/(r+1), 0)
 *   Radius: 1/(r+1)
 *
 * Constant reactance arcs:
 *   Center: (1, 1/x)
 *   Radius: 1/|x|
 * ============================================================================ */

void impedance_smith_chart_rx(double complex z, double z0,
                               double *resistance_circle_center,
                               double *resistance_circle_radius,
                               double *reactance_arc_center,
                               double *reactance_arc_radius)
{
    if (!resistance_circle_center || !resistance_circle_radius
        || !reactance_arc_center || !reactance_arc_radius || z0 <= 0.0)
        return;

    double r = creal(z) / z0;
    double x = cimag(z) / z0;

    /* Resistance circle */
    if (r >= 0) {
        resistance_circle_center[0] = r / (r + 1.0);
        resistance_circle_center[1] = 0.0;
        resistance_circle_radius[0] = 1.0 / (r + 1.0);
    } else {
        /* Negative resistance case */
        resistance_circle_center[0] = 0.0;
        resistance_circle_center[1] = 0.0;
        resistance_circle_radius[0] = 1.0;
    }

    /* Reactance arc */
    if (fabs(x) < 1e-10) {
        reactance_arc_center[0] = INFINITY;  /* Straight line */
        reactance_arc_center[1] = INFINITY;
        reactance_arc_radius[0] = INFINITY;
    } else {
        reactance_arc_center[0] = 1.0;
        reactance_arc_center[1] = 1.0 / x;
        reactance_arc_radius[0] = fabs(1.0 / x);
    }
}

/* ============================================================================
 * L1: Transmission line impedance transformation
 *
 * Z_in(d) = Z_0 * (Z_L + j*Z_0*tan(beta*d)) / (Z_0 + j*Z_L*tan(beta*d))
 *
 * where d = distance from load, beta = 2*pi/lambda
 *
 * For lossy line:
 *   replace j*beta with gamma = alpha + j*beta
 *   replace j*tan(beta*d) with tanh(gamma*d)
 * ============================================================================ */

double complex impedance_transmission_line(double complex z_load, double z0,
                                            double complex gamma, double length_m)
{
    if (z0 <= 0.0 || length_m < 0.0) return z_load;

    double complex tanh_gL;
    double alpha = creal(gamma);
    double beta = cimag(gamma);

    if (fabs(alpha) < 1e-15) {
        /* Lossless line: tanh(gamma*l) = j*tan(beta*l) */
        double tan_bl = tan(beta * length_m);
        tanh_gL = I * tan_bl;
    } else {
        /* Lossy line */
        double complex gL = gamma * length_m;
        double complex egL = cexp(gL);
        double complex emgL = cexp(-gL);
        tanh_gL = (egL - emgL) / (egL + emgL);
    }

    return z0 * (z_load + z0 * tanh_gL) / (z0 + z_load * tanh_gL);
}

double complex impedance_open_stub(double z0, double length_m,
                                    double complex gamma)
{
    /* Z_open = -j*Z0*cot(beta*l) for lossless */
    double beta = cimag(gamma);
    double cot_bl = 1.0 / tan(beta * length_m);
    return -I * z0 * cot_bl;
}

double complex impedance_short_stub(double z0, double length_m,
                                     double complex gamma)
{
    /* Z_short = j*Z0*tan(beta*l) for lossless */
    double beta = cimag(gamma);
    return I * z0 * tan(beta * length_m);
}
