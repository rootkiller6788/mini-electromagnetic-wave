/**
 * antenna_canonical.c — Canonical Antenna Analysis
 *
 * Implements analysis of classical antenna types: dipole, loop, patch,
 * horn, reflector, helical, Yagi-Uda.
 *
 * Knowledge: L6
 *
 * Reference: Balanis (2016) Ch.4, 5, 10, 13, 14, 15
 */

#include "antenna_theory.h"
#include "antenna_types.h"
#include "antenna_math.h"
#include <stdlib.h>

/* ============================================================================
 * L6: Half-Wave Dipole Analysis
 *
 * Parameters at resonance:
 *   Length L ≈ 0.48*lambda (slightly shorter than lambda/2 due to end effect)
 *   Radiation resistance ≈ 73 ohms
 *   Directivity ≈ 2.15 dBi (1.64 linear)
 *   HPBW ≈ 78° (E-plane)
 *   Input impedance at resonance ≈ 73 + j0 ohms
 *
 * Far-field pattern (normalized):
 *   E(theta) = cos(pi/2 * cos(theta)) / sin(theta)
 *
 * The shortening factor depends on length-to-diameter ratio (L/2a):
 *   thicker dipoles need more shortening (lower resonance_factor)
 * ============================================================================ */

int dipole_halfwave_analyze(double frequency_hz, double wire_radius_m,
                             dipole_config_t *config,
                             radiation_pattern_t *pattern_estimate)
{
    if (frequency_hz <= 0.0 || !config) return -1;

    double lambda = ANTENNA_C0 / frequency_hz;

    /* Resonance: L ≈ 0.48*lambda for typical wire (L/2a ≈ 1000) */
    /* For thicker wires, use shorter length */
    double L_over_2a = (lambda / 2.0) / (2.0 * wire_radius_m);
    double k_factor;
    if (L_over_2a > 10000.0) k_factor = 0.49;      /* Very thin */
    else if (L_over_2a > 1000.0) k_factor = 0.48;   /* Typical */
    else if (L_over_2a > 100.0) k_factor = 0.47;    /* Thick */
    else k_factor = 0.45;                            /* Very thick */

    config->length_m = k_factor * lambda;
    config->radius_m = wire_radius_m;
    config->resonance_factor = k_factor;
    config->feed_gap_m = wire_radius_m; /* Typical gap */

    /* Directivity: 2.15 dBi for infinitely thin half-wave dipole */
    /* Slightly less for finite thickness */
    if (pattern_estimate) {
        pattern_estimate->directivity_dbi = 2.15;
        pattern_estimate->efficiency = 0.95; /* Typical copper dipole */
        pattern_estimate->gain_dbi = pattern_estimate->directivity_dbi
                                     + 10.0 * log10(pattern_estimate->efficiency);
        pattern_estimate->hpdb_e_plane_deg = 78.0;
        pattern_estimate->hpdb_h_plane_deg = 360.0; /* Omnidirectional in H-plane */
        pattern_estimate->sidelobe_level_db = -INFINITY; /* No sidelobes */
        pattern_estimate->front_to_back_db = 0.0; /* Symmetric */
        pattern_estimate->polarization.type = POL_LINEAR_X;
        pattern_estimate->polarization.axial_ratio = INFINITY;
    }

    return 0;
}

/**
 * L6: Dipole far-field pattern computation
 *
 * For a center-fed dipole of arbitrary length L:
 *   E_theta = j*60*I_0 * e^{-jkr}/r *
 *             [cos(kL/2*cos(theta)) - cos(kL/2)] / sin(theta)
 *
 * @param theta_rad     Array of theta angles (radians)
 * @param n             Number of angles
 * @param length_m      Total dipole length (m)
 * @param k             Wave number
 * @param r             Observation distance (m)
 * @param i0            Feed current (A)
 * @param pattern_out   Normalized far-field pattern in dB
 */
void dipole_farfield_pattern(const double *theta_rad, size_t n,
                              double length_m, double k, double r,
                              double i0, double *pattern_out)
{
    if (!theta_rad || !pattern_out || n == 0) return;
    (void)r;
    (void)i0;

    double kL_over_2 = k * length_m / 2.0;

    for (size_t i = 0; i < n; i++) {
        double sin_theta = sin(theta_rad[i]);
        if (fabs(sin_theta) < 1e-15) {
            pattern_out[i] = -300.0;
            continue;
        }

        double cos_kL_half_cos = cos(kL_over_2 * cos(theta_rad[i]));
        double cos_kL_half = cos(kL_over_2);
        double E_theta = (cos_kL_half_cos - cos_kL_half) / sin_theta;

        pattern_out[i] = 20.0 * log10(fabs(E_theta) + 1e-30);
    }

    /* Normalize to 0 dB peak */
    double peak = pattern_out[0];
    for (size_t i = 1; i < n; i++)
        if (pattern_out[i] > peak) peak = pattern_out[i];

    for (size_t i = 0; i < n; i++)
        pattern_out[i] -= peak;
}

/**
 * L6: Dipole radiation resistance (approximate formulas)
 *
 * For short dipole (L < lambda/4):
 *   R_rad ≈ 20*pi^2 * (L/lambda)^2
 *
 * For half-wave dipole (L ≈ lambda/2):
 *   R_rad ≈ 73 ohms
 *
 * For full-wave dipole (L ≈ lambda):
 *   R_rad ≈ 200 ohms (very high, due to current distribution)
 *
 * General (approximate from Balanis Fig.4.7):
 *   R_rad ≈ 24.7 * (kL)^2.18   for 0 < kL < pi (empirical fit)
 */
double dipole_radiation_resistance(double length_m, double frequency_hz)
{
    if (length_m <= 0.0 || frequency_hz <= 0.0) return -1.0;

    double lambda = ANTENNA_C0 / frequency_hz;
    double L_over_lambda = length_m / lambda;
    double kL = 2.0 * M_PI * L_over_lambda;

    if (L_over_lambda < 0.1) {
        /* Electrically short dipole */
        return 20.0 * M_PI * M_PI * L_over_lambda * L_over_lambda;
    } else if (L_over_lambda < 0.6) {
        /* Half-wave region */
        /* Sine integral based formula (Balanis 4-70):
           R_rad = 60 * [C + ln(kL) - Ci(kL) + 0.5*sin(kL)*(Si(2kL)-2Si(kL))
                  + 0.5*cos(kL)*(C + ln(kL/2) + Ci(2kL) - 2Ci(kL))]
           where C = 0.5772 (Euler's constant)

           Simplified approximation: */
        double Cin_kL = 0.0;
        /* Cin(x) = integral_0^x (1-cos(t))/t dt */
        /* Small angle approximation */
        for (int j = 1; j <= 20; j++) {
            double term = pow(kL, 2*j) / (2.0 * (double)j * tgamma(2*j + 1));
            if (j % 2 == 0) Cin_kL += term;
            else Cin_kL -= term;
        }
        double Si_2kL = 0.0;
        double arg2 = 2.0 * kL;
        for (int j = 0; j < 20; j++) {
            double sign = (j % 2 == 0) ? 1.0 : -1.0;
            Si_2kL += sign * pow(arg2, 2*j+1) / ((2.0*j+1) * tgamma(2*j+2));
        }
        double Si_kL = 0.0;
        for (int j = 0; j < 20; j++) {
            double sign = (j % 2 == 0) ? 1.0 : -1.0;
            Si_kL += sign * pow(kL, 2*j+1) / ((2.0*j+1) * tgamma(2*j+2));
        }

        double gamma = 0.5772156649; /* Euler constant */
        double r_rad = 60.0 * (gamma + log(kL) - Cin_kL
                        + 0.5*sin(kL)*(Si_2kL - 2.0*Si_kL)
                        + 0.5*cos(kL)*(gamma + log(kL/2.0) + Cin_kL - 2.0*Cin_kL));
        return r_rad;
    } else {
        /* Electrically long: approximate by 24.7 * kL^2.18 */
        return 24.7 * pow(kL, 2.18);
    }
}

/* ============================================================================
 * L6: Loop Antenna Analysis
 *
 * Electrically small loop (C < lambda/3):
 *   Radiation resistance: R_rad = 20*pi^2 * (C/lambda)^4 * N^2
 *   Directivity: 1.5 (1.76 dBi)
 *   Radiation pattern: same as infinitesimal magnetic dipole
 *     (toroidal pattern, null along loop axis)
 *
 * Resonant loop (C ≈ lambda):
 *   Radiation resistance: ~100-200 ohms
 *   Directivity: ~3.6 dBi
 *   Maximum radiation in plane of loop
 * ============================================================================ */

int loop_antenna_analyze(const loop_config_t *config, double frequency_hz,
                          radiation_pattern_t *result)
{
    if (!config || frequency_hz <= 0.0 || !result) return -1;

    double lambda = ANTENNA_C0 / frequency_hz;
    double C_over_lambda = config->circumference_m / lambda;
    int N = config->num_turns;
    if (N < 1) N = 1;

    if (C_over_lambda < 1.0/3.0) {
        /* Electrically small loop */
        double r_rad = 20.0 * M_PI * M_PI * pow(C_over_lambda, 4.0) * N * N;
        result->directivity_dbi = 1.76;
        result->efficiency = 0.85; /* Typical estimate */
        result->gain_dbi = result->directivity_dbi
                           + 10.0 * log10(result->efficiency);
        result->hpdb_e_plane_deg = 90.0;
        result->hpdb_h_plane_deg = 90.0;
        (void)r_rad; /* Stored for reference */
    } else {
        /* Resonant/electrically large loop */
        result->directivity_dbi = 3.6;
        result->efficiency = 0.90;
        result->gain_dbi = result->directivity_dbi
                           + 10.0 * log10(result->efficiency);
        result->hpdb_e_plane_deg = 60.0;
        result->hpdb_h_plane_deg = 60.0;
    }

    result->polarization.type = POL_LINEAR_X;
    result->polarization.axial_ratio = INFINITY;
    result->sidelobe_level_db = -15.0; /* Approximate */

    return 0;
}

/**
 * L6: Loop antenna far-field pattern
 *
 * Electrically small loop (magnetic dipole):
 *   E_phi = (eta * k^2 * I_0 * A * N / (4*pi*r)) * sin(theta) * e^{-jkr}
 * where A = loop area = C^2 / (4*pi)
 *
 * Normalized: pattern ∝ sin(theta), omnidirectional in phi
 */
void loop_farfield_pattern(const double *theta_rad, size_t n,
                            double circumference_m, double k, double r,
                            double i0, int num_turns, double *pattern_out)
{
    if (!theta_rad || !pattern_out || n == 0) return;

    double area = circumference_m * circumference_m / (4.0 * M_PI);
    double coeff = ANTENNA_ETA0 * k * k * i0 * area * num_turns / (4.0 * M_PI * r);

    for (size_t i = 0; i < n; i++) {
        double E_mag = coeff * sin(theta_rad[i]);
        pattern_out[i] = 20.0 * log10(E_mag + 1e-30);
    }

    /* Normalize */
    double peak = pattern_out[0];
    for (size_t i = 1; i < n; i++)
        if (pattern_out[i] > peak) peak = pattern_out[i];
    for (size_t i = 0; i < n; i++)
        pattern_out[i] -= peak;
}

/* ============================================================================
 * L6: Microstrip Patch Antenna Design (Rectangular)
 *
 * Design equations (Balanis Ch.14):
 *
 * 1. Patch width for efficient radiation:
 *    W = c0/(2*f_r) * sqrt(2/(eps_r+1))
 *
 * 2. Effective permittivity:
 *    eps_reff = (eps_r+1)/2 + (eps_r-1)/2 * (1 + 12*h/W)^(-1/2)
 *
 * 3. Fringing extension:
 *    delta_L = 0.412*h * (eps_reff+0.3)*(W/h+0.264)
 *              / ((eps_reff-0.258)*(W/h+0.8))
 *
 * 4. Actual patch length:
 *    L = c0/(2*f_r*sqrt(eps_reff)) - 2*delta_L
 *
 * 5. Ground plane: at least patch + 6h on each side
 *
 * 6. Directivity: ≈ 6.6 for W/lambda_0 < 1 (single patch)
 *
 * 7. Input impedance at radiating edge: ~150-300 ohms
 *    Inset feed distance for 50 ohm match:
 *    R_in(y0) = R_edge * cos^2(pi*y0/L)
 * ============================================================================ */

int patch_rectangular_design(double freq_hz, double eps_r,
                              double height_m, double tan_delta,
                              patch_rect_config_t *config)
{
    if (freq_hz <= 0.0 || eps_r < 1.0 || height_m <= 0.0 || !config)
        return -1;

    double c0 = ANTENNA_C0;
    /* lambda0 = c0/freq_hz (used for reference) */
    (void)(c0 / freq_hz);

    /* Step 1: Patch width */
    config->patch_width_m = (c0 / (2.0 * freq_hz)) * sqrt(2.0 / (eps_r + 1.0));

    /* Step 2: Effective permittivity */
    double W_over_h = config->patch_width_m / height_m;
    double term = 1.0 / sqrt(1.0 + 12.0 / W_over_h);
    double eps_reff = (eps_r + 1.0) / 2.0 + (eps_r - 1.0) / 2.0 * term;

    /* Step 3: Fringing extension */
    double delta_L = 0.412 * height_m
                     * (eps_reff + 0.3) * (W_over_h + 0.264)
                     / ((eps_reff - 0.258) * (W_over_h + 0.8));

    /* Step 4: Patch length */
    double lambda_eff = c0 / (freq_hz * sqrt(eps_reff));
    config->patch_length_m = lambda_eff / 2.0 - 2.0 * delta_L;

    /* Step 5: Ground plane */
    config->substrate_height_m = height_m;
    config->substrate_eps_r = eps_r;
    config->substrate_tan_delta = tan_delta;
    config->ground_plane_side_m = config->patch_length_m + 6.0 * height_m;

    /* Step 6: Inset feed for 50 ohm match */
    double R_edge = 200.0; /* Approximate edge impedance for typical patch */
    double y0_over_L = acos(sqrt(50.0 / R_edge)) / M_PI;
    config->feed_inset_m = y0_over_L * config->patch_length_m / 2.0;

    return 0;
}

/**
 * L6: Patch antenna gain estimate
 *
 * G ≈ 4*pi*A_eff / lambda^2
 * A_eff ≈ A_physical for well-designed patch
 */
double patch_gain_estimate(const patch_rect_config_t *config, double freq_hz)
{
    if (!config || freq_hz <= 0.0) return -1.0;

    double lambda = ANTENNA_C0 / freq_hz;
    double area = config->patch_width_m * config->patch_length_m;
    double G = 4.0 * M_PI * area / (lambda * lambda);

    /* Typical aperture efficiency for patch: 0.7-0.9 */
    double eps_ap = 0.8;
    return G * eps_ap;
}

/* ============================================================================
 * L6: Horn Antenna Analysis — Pyramidal Horn
 *
 * Gain (optimum):
 *   G = 4*pi*A*eps_ap / lambda^2
 * where A = a*b (aperture area), eps_ap ≈ 0.5 (optimum horn)
 *
 * HPBW:
 *   E-plane: HPBW_e ≈ 56*lambda / b  degrees
 *   H-plane: HPBW_h ≈ 67*lambda / a  degrees
 *
 * Optimum design conditions:
 *   Phase error t_e = b^2/(8*lambda*rho_e) ≈ 0.25
 *   Phase error t_h = a^2/(8*lambda*rho_h) ≈ 0.375
 * ============================================================================ */

int horn_pyramidal_analyze(const horn_pyramidal_config_t *config,
                            double freq_hz, radiation_pattern_t *result)
{
    if (!config || freq_hz <= 0.0 || !result) return -1;

    double lambda = ANTENNA_C0 / freq_hz;
    double a = config->aperture_a_m;
    double b = config->aperture_b_m;
    double area = a * b;

    /* Aperture efficiency: ~50% for optimum horn */
    double eps_ap = 0.5;
    double G = 4.0 * M_PI * area * eps_ap / (lambda * lambda);

    result->directivity_dbi = 10.0 * log10(G / eps_ap);
    result->gain_dbi = 10.0 * log10(G);
    result->efficiency = eps_ap;
    result->hpdb_e_plane_deg = 56.0 * lambda / b;
    result->hpdb_h_plane_deg = 67.0 * lambda / a;
    result->sidelobe_level_db = -23.0; /* Typical for optimum horn */
    result->front_to_back_db = 30.0;

    return 0;
}

/* ============================================================================
 * L6: Parabolic Reflector Analysis
 *
 * Gain: G = (pi*D/lambda)^2 * eps_ap
 * eps_ap = eta_illumination * eta_spillover * eta_surface * eta_blockage * ...
 *
 * HPBW ≈ 70*lambda / D  degrees
 * FNBW ≈ 140*lambda / D  degrees
 *
 * Sidelobe level:
 *   Uniform illumination: SLL ≈ -17.6 dB
 *   Tapered (e.g., -10 dB edge taper): SLL ≈ -25 dB
 *
 * Ruze equation (surface error efficiency):
 *   eta_surface = exp(-(4*pi*epsilon/lambda)^2)
 * where epsilon = RMS surface error
 * ============================================================================ */

int reflector_parabolic_analyze(const reflector_parabolic_config_t *config,
                                 double freq_hz, radiation_pattern_t *result)
{
    if (!config || freq_hz <= 0.0 || !result) return -1;

    double lambda = ANTENNA_C0 / freq_hz;
    double D = config->diameter_m;

    /* Total aperture efficiency */
    double eta_illum = pow(10.0, config->illumination_taper_db / 10.0
                           - fabs(config->illumination_taper_db) / 50.0);
    if (eta_illum > 1.0) eta_illum = 1.0;
    if (eta_illum < 0.3) eta_illum = 0.3;

    double eta_surface = exp(-pow(4.0 * M_PI * config->surface_rms_error_m / lambda, 2.0));
    double eps_ap = eta_illum * config->spillover_efficiency * eta_surface;

    /* Gain */
    double G = pow(M_PI * D / lambda, 2.0) * eps_ap;

    result->directivity_dbi = 10.0 * log10(pow(M_PI * D / lambda, 2.0));
    result->gain_dbi = 10.0 * log10(G);
    result->efficiency = eps_ap;

    /* Beamwidth */
    double lambda_over_D = lambda / D;
    double taper_factor = 1.0 + 0.2 * fabs(config->illumination_taper_db) / 10.0;
    result->hpdb_e_plane_deg = 70.0 * lambda_over_D * taper_factor;
    result->hpdb_h_plane_deg = 70.0 * lambda_over_D * taper_factor;
    result->fNBW_e_plane_deg = 140.0 * lambda_over_D * taper_factor;
    result->fNBW_h_plane_deg = 140.0 * lambda_over_D * taper_factor;

    /* Sidelobe level depends on illumination taper */
    double edge_taper = fabs(config->illumination_taper_db);
    if (edge_taper < 5.0) result->sidelobe_level_db = -17.6;
    else if (edge_taper < 10.0) result->sidelobe_level_db = -22.0;
    else result->sidelobe_level_db = -28.0;

    result->front_to_back_db = 40.0;

    return 0;
}

/* ============================================================================
 * L6: Helical Antenna Analysis (Axial Mode)
 * ============================================================================ */

int helical_axial_analyze(const helical_axial_config_t *config,
                           double freq_hz, radiation_pattern_t *result)
{
    if (!config || freq_hz <= 0.0 || !result) return -1;

    double lambda = ANTENNA_C0 / freq_hz;
    double C = config->helix_diameter_m * M_PI;
    double C_wl = C / lambda;
    double S = config->turn_spacing_m;
    int N = config->num_turns;

    /* Check axial mode condition: 3/4 < C/lambda < 4/3 */
    if (C_wl < 0.75 || C_wl > 1.33) return -1;

    /* Gain (Kraus formula): G ≈ 15 * C_wl^2 * N * S/lambda */
    double S_wl = S / lambda;
    double G = 15.0 * C_wl * C_wl * (double)N * S_wl;

    result->directivity_dbi = 10.0 * log10(G / 0.8); /* ~80% efficiency */
    result->gain_dbi = 10.0 * log10(G);
    result->efficiency = 0.8;

    /* HPBW */
    double denom = C_wl * sqrt((double)N * S_wl);
    result->hpdb_e_plane_deg = 52.0 / denom;
    result->hpdb_h_plane_deg = 52.0 / denom;
    result->fNBW_e_plane_deg = 115.0 / denom;
    result->fNBW_h_plane_deg = 115.0 / denom;

    /* Axial ratio: AR = (2N+1)/(2N), approaches 1 for large N */
    double AR = (2.0 * config->num_turns + 1.0) / (2.0 * config->num_turns);
    result->polarization.type = POL_CIRCULAR_RHCP;
    result->polarization.axial_ratio = AR;

    result->sidelobe_level_db = -15.0;
    result->front_to_back_db = 20.0;

    return 0;
}

/* ============================================================================
 * L6: Yagi-Uda Analysis
 *
 * Simplified gain estimate based on boom length:
 *   G ≈ 10 * log10(N) + 5  dBi (approximate, N = total elements)
 *
 * Better estimate (Balanis Table 10.6):
 *   2 el (driven+reflector): ~5 dBi
 *   3 el: ~7 dBi
 *   4 el: ~8.5 dBi
 *   5 el: ~10 dBi
 *   6 el: ~11 dBi
 *   10 el: ~13 dBi
 *
 * Bandwidth: typically 2-5% for VSWR < 2
 * ============================================================================ */

int yagi_uda_analyze(const yagi_uda_config_t *config,
                      double freq_hz, radiation_pattern_t *result)
{
    if (!config || freq_hz <= 0.0 || !result) return -1;

    int N = 1 + 1 + config->num_directors; /* driven + reflector + directors */

    /* Approximate gain */
    double gain_est;
    if (N <= 2) gain_est = 5.0;
    else if (N <= 3) gain_est = 7.0;
    else if (N <= 4) gain_est = 8.5;
    else if (N <= 5) gain_est = 10.0;
    else if (N <= 6) gain_est = 11.0;
    else if (N <= 10) gain_est = 11.0 + 2.0 * log2((double)(N - 6));
    else gain_est = 13.0 + 1.5 * log2((double)(N - 10));

    result->directivity_dbi = gain_est / 0.95;
    result->gain_dbi = gain_est;
    result->efficiency = 0.95;

    /* HPBW decreases with boom length */
    double boom_length = config->reflector_spacing_m;
    for (int i = 0; i < config->num_directors; i++) {
        boom_length += config->director_spacings_m[i];
    }
    double lambda = ANTENNA_C0 / freq_hz;
    result->hpdb_e_plane_deg = 65.0 * lambda / boom_length;
    result->hpdb_h_plane_deg = 75.0 * lambda / boom_length;

    result->sidelobe_level_db = -12.0;
    result->front_to_back_db = 15.0 + 3.0 * config->num_directors;
    if (result->front_to_back_db > 30.0) result->front_to_back_db = 30.0;

    return 0;
}
