/**
 * antenna_basics.c — Antenna Fundamental Parameter Computation
 *
 * Implementation of L1 definitions: gain, directivity, efficiency, impedance,
 * VSWR, polarization, radiation resistance, effective aperture, beamwidth, etc.
 *
 * Reference: Balanis (2016) Ch.2, IEEE Std 145-2013
 */

#include "antenna_theory.h"
#include <stdlib.h>
#include <string.h>
#include <float.h>

/* --------------------------------------------------------------------------
 * L1: Basic EM quantities
 * -------------------------------------------------------------------------- */

double antenna_wavelength(double frequency_hz)
{
    if (frequency_hz <= 0.0) return -1.0;
    return ANTENNA_C0 / frequency_hz;
}

double antenna_wavenumber(double frequency_hz)
{
    if (frequency_hz <= 0.0) return -1.0;
    return 2.0 * M_PI * frequency_hz / ANTENNA_C0;
}

/* --------------------------------------------------------------------------
 * L1: Directivity computation via numerical integration
 *
 * D = 4*pi * U_max / P_rad
 * P_rad = ∫_0^{2pi} ∫_0^{pi} U(theta,phi) * sin(theta) dtheta dphi
 *
 * Uses 2D trapezoidal integration.
 * -------------------------------------------------------------------------- */

double antenna_directivity_compute(const double *theta, const double *phi,
                                    const double *u_pattern,
                                    size_t n_theta, size_t n_phi)
{
    if (!theta || !phi || !u_pattern || n_theta < 2 || n_phi < 2)
        return -1.0;

    /* Find U_max */
    double u_max = u_pattern[0];
    for (size_t i = 0; i < n_theta * n_phi; i++) {
        if (u_pattern[i] > u_max) u_max = u_pattern[i];
    }
    if (u_max <= 0.0) return -1.0;

    /* Integrate P_rad = ∫∫ U * sin(theta) dtheta dphi */
    double p_rad = 0.0;
    double d_theta = (theta[n_theta-1] - theta[0]) / (double)(n_theta - 1);
    double d_phi = (phi[n_phi-1] - phi[0]) / (double)(n_phi - 1);

    for (size_t i = 0; i < n_theta; i++) {
        double sin_theta = sin(theta[i]);
        double w_theta = (i == 0 || i == n_theta-1) ? 0.5 : 1.0;
        for (size_t j = 0; j < n_phi; j++) {
            double w_phi = (j == 0 || j == n_phi-1) ? 0.5 : 1.0;
            p_rad += u_pattern[i * n_phi + j] * sin_theta * w_theta * w_phi;
        }
    }
    p_rad *= d_theta * d_phi;

    if (p_rad <= 0.0) return -1.0;

    return 4.0 * M_PI * u_max / p_rad;
}

double antenna_directivity_to_dbi(double directivity_linear)
{
    if (directivity_linear <= 0.0) return -INFINITY;
    return 10.0 * log10(directivity_linear);
}

double antenna_dbi_to_linear(double directivity_dbi)
{
    return pow(10.0, directivity_dbi / 10.0);
}

double antenna_gain_compute(double directivity_linear, double efficiency)
{
    if (directivity_linear <= 0.0 || efficiency < 0.0 || efficiency > 1.0)
        return -1.0;
    return directivity_linear * efficiency;
}

/* --------------------------------------------------------------------------
 * L1: Beamwidth computation — HPBW
 *
 * Find angles where pattern drops to -3 dB from peak on each side of main beam.
 * Assumes pattern_db is normalized (peak = 0 dB) and angles are monotonically
 * increasing. Searches for the -3 dB crossing points.
 * -------------------------------------------------------------------------- */

double antenna_hpbw_compute(const double *angles_deg, const double *pattern_db, size_t n)
{
    if (!angles_deg || !pattern_db || n < 3) return -1.0;

    /* Find peak index */
    size_t peak_idx = 0;
    double peak_val = pattern_db[0];
    for (size_t i = 1; i < n; i++) {
        if (pattern_db[i] > peak_val) {
            peak_val = pattern_db[i];
            peak_idx = i;
        }
    }

    /* Search left of peak for -3 dB crossing */
    double left_angle = -1.0;
    for (size_t i = peak_idx; i > 0; i--) {
        if (pattern_db[i] >= -3.0 && pattern_db[i-1] <= -3.0) {
            /* Linear interpolation */
            double t = (-3.0 - pattern_db[i-1]) / (pattern_db[i] - pattern_db[i-1]);
            left_angle = angles_deg[i-1] + t * (angles_deg[i] - angles_deg[i-1]);
            break;
        }
    }

    /* Search right of peak for -3 dB crossing */
    double right_angle = -1.0;
    for (size_t i = peak_idx; i < n - 1; i++) {
        if (pattern_db[i] >= -3.0 && pattern_db[i+1] <= -3.0) {
            double t = (-3.0 - pattern_db[i]) / (pattern_db[i+1] - pattern_db[i]);
            right_angle = angles_deg[i] + t * (angles_deg[i+1] - angles_deg[i]);
            break;
        }
    }

    if (left_angle < 0.0 || right_angle < 0.0) return -1.0;
    return right_angle - left_angle;
}

/* --------------------------------------------------------------------------
 * L1: First Null Beamwidth (FNBW) — find first nulls on each side
 *
 * A null is where pattern value is a local minimum significantly below
 * adjacent values. In practice, search for deep dips (< -20 dB).
 * -------------------------------------------------------------------------- */

double antenna_fnbw_compute(const double *angles_deg, const double *pattern_db, size_t n)
{
    if (!angles_deg || !pattern_db || n < 5) return -1.0;

    /* Find peak */
    size_t peak_idx = 0;
    double peak_val = pattern_db[0];
    for (size_t i = 1; i < n; i++) {
        if (pattern_db[i] > peak_val) { peak_val = pattern_db[i]; peak_idx = i; }
    }

    /* Find first deep null left of peak */
    double left_null = -1.0;
    for (size_t i = peak_idx; i > 1; i--) {
        /* A null: value is lower than both neighbors and < -15 dB from peak */
        if (pattern_db[i] < pattern_db[i-1] && pattern_db[i] < pattern_db[i+1]
            && (peak_val - pattern_db[i]) > 15.0) {
            left_null = angles_deg[i];
            break;
        }
    }

    /* Find first deep null right of peak */
    double right_null = -1.0;
    for (size_t i = peak_idx; i < n - 2; i++) {
        if (pattern_db[i] < pattern_db[i-1] && pattern_db[i] < pattern_db[i+1]
            && (peak_val - pattern_db[i]) > 15.0) {
            right_null = angles_deg[i];
            break;
        }
    }

    if (left_null < 0.0 || right_null < 0.0) return -1.0;
    return right_null - left_null;
}

/* --------------------------------------------------------------------------
 * L1: Sidelobe Level — max sidelobe relative to main beam
 *
 * Find all local maxima outside the main beam region and report
 * the strongest one relative to the main beam peak.
 * -------------------------------------------------------------------------- */

double antenna_sll_compute(const double *angles_deg, const double *pattern_db, size_t n)
{
    if (!angles_deg || !pattern_db || n < 5) return 0.0;

    /* Find peak */
    size_t peak_idx = 0;
    double peak_val = pattern_db[0];
    for (size_t i = 1; i < n; i++) {
        if (pattern_db[i] > peak_val) { peak_val = pattern_db[i]; peak_idx = i; }
    }

    /* Estimate main beam extent: ±20° around peak as starting guess */
    double max_sidelobe = -INFINITY;
    int found = 0;

    for (size_t i = 1; i < n - 1; i++) {
        double angle_diff = fabs(angles_deg[i] - angles_deg[peak_idx]);
        if (angle_diff < 10.0) continue; /* Skip main beam */

        /* Local maximum? */
        if (pattern_db[i] > pattern_db[i-1] && pattern_db[i] > pattern_db[i+1]) {
            if (pattern_db[i] - peak_val > max_sidelobe) {
                max_sidelobe = pattern_db[i] - peak_val;
                found = 1;
            }
        }
    }

    return found ? max_sidelobe : 0.0;
}

/* --------------------------------------------------------------------------
 * L1: Radiation resistance R_rad = 2 * P_rad / |I_0|^2
 * -------------------------------------------------------------------------- */

double antenna_radiation_resistance(double p_radiated, double i_feed)
{
    if (i_feed == 0.0) return INFINITY;
    if (p_radiated < 0.0) return -1.0;
    return 2.0 * p_radiated / (i_feed * i_feed);
}

/* --------------------------------------------------------------------------
 * L1: Effective aperture A_e = (lambda^2 / 4*pi) * G
 * -------------------------------------------------------------------------- */

double antenna_effective_aperture(double gain_linear, double wavelength_m)
{
    if (gain_linear <= 0.0 || wavelength_m <= 0.0) return -1.0;
    return (wavelength_m * wavelength_m / (4.0 * M_PI)) * gain_linear;
}

double antenna_aperture_efficiency(double ae, double ap)
{
    if (ap <= 0.0 || ae < 0.0) return -1.0;
    return ae / ap;
}

/* --------------------------------------------------------------------------
 * L1: Impedance parameters — Gamma, VSWR, Return Loss
 * -------------------------------------------------------------------------- */

double complex antenna_gamma_compute(double complex zin, double z0)
{
    if (z0 == 0.0) return 1.0 + 0.0*I;
    return (zin - z0) / (zin + z0);
}

double antenna_vswr_compute(double gamma_mag)
{
    if (gamma_mag < 0.0) return -1.0;
    if (gamma_mag >= 1.0) return INFINITY;
    return (1.0 + gamma_mag) / (1.0 - gamma_mag);
}

double antenna_return_loss_db(double gamma_mag)
{
    if (gamma_mag >= 1.0 || gamma_mag < 0.0) return -INFINITY;
    if (gamma_mag == 0.0) return INFINITY;
    return -20.0 * log10(gamma_mag);
}

/* --------------------------------------------------------------------------
 * L1: Bandwidth computation
 *
 * Fractional bandwidth: BW_frac = (f_upper - f_lower) / f_center
 * Absolute bandwidth:   BW_abs = f_upper - f_lower
 * -------------------------------------------------------------------------- */

void antenna_bandwidth_compute(double f_lower, double f_upper, double f_center,
                                double *bw_frac, double *bw_abs)
{
    if (!bw_frac || !bw_abs || f_center <= 0.0) return;
    double abs_bw = f_upper - f_lower;
    *bw_abs = (abs_bw > 0.0) ? abs_bw : 0.0;
    *bw_frac = abs_bw / f_center;
}

/* --------------------------------------------------------------------------
 * L2: Field region boundaries
 * -------------------------------------------------------------------------- */

field_regions_t antenna_field_regions(double freq_hz, double dimension)
{
    field_regions_t regions = {0};
    regions.frequency_hz = freq_hz;
    regions.max_dimension_m = dimension;

    if (freq_hz <= 0.0 || dimension <= 0.0) return regions;

    double lambda = ANTENNA_C0 / freq_hz;

    /* For electrically small antennas (D < lambda/2):
       Fraunhofer distance = lambda / (2*pi) */
    if (dimension < lambda / 2.0) {
        regions.r_far_field = lambda / (2.0 * M_PI);
        regions.r_near_field_reactive = regions.r_far_field;
        regions.r_near_field_radiating = regions.r_far_field;
        return regions;
    }

    /* Reactive near-field boundary */
    double D_cubed_over_lambda = dimension * dimension * dimension / lambda;
    regions.r_near_field_reactive = 0.62 * sqrt(D_cubed_over_lambda);

    /* Fraunhofer far-field distance = 2 * D^2 / lambda */
    double two_D_sq_over_lambda = 2.0 * dimension * dimension / lambda;
    regions.r_far_field = two_D_sq_over_lambda;

    /* Radiating near-field (Fresnel) upper bound = far-field start */
    regions.r_near_field_radiating = two_D_sq_over_lambda;

    return regions;
}

/* --------------------------------------------------------------------------
 * L1: Polarization analysis
 *
 * Axial Ratio from complex E_x and E_y components.
 *
 * Method: Form the polarization ellipse parameters from the two
 * orthogonal complex amplitudes.
 *
 * Let E_x = |E_x| * e^(j*phi_x), E_y = |E_y| * e^(j*phi_y)
 *   delta = phi_y - phi_x (phase difference)
 *
 * Auxiliary angle: tau_0 = 0.5 * arctan(2*|E_x|*|E_y|*cos(delta) / (|E_x|^2 - |E_y|^2))
 *
 * Major/minor axes computed from:
 *   epsilon = 0.5 * arctan(2*|E_x|*|E_y|*sin(delta) / (|E_x|^2 + |E_y|^2))
 *
 * Axial Ratio = |cot(epsilon)| or |tan(epsilon)| whichever >= 1
 *
 * The sense (RH/LH) is determined by the sign of delta:
 *   For wave traveling in +z: RHCP when delta ∈ (0, pi), LHCP when delta ∈ (-pi, 0)
 *   IEEE definition: Clockwise rotation looking in direction of propagation = RHCP
 * -------------------------------------------------------------------------- */

double antenna_axial_ratio(double complex ex, double complex ey)
{
    double mag_x = cabs(ex);
    double mag_y = cabs(ey);

    if (mag_x < 1e-30 && mag_y < 1e-30) return INFINITY; /* No signal */

    /* Linear polarization if either component is zero */
    if (mag_x < 1e-30 || mag_y < 1e-30) return INFINITY;

    double arg_x = carg(ex);
    double arg_y = carg(ey);
    double delta = arg_y - arg_x; /* delta = phi_y - phi_x */

    /* Normalize delta to [-pi, pi] */
    while (delta > M_PI) delta -= 2.0 * M_PI;
    while (delta < -M_PI) delta += 2.0 * M_PI;

    /* Compute ellipticity angle epsilon */
    double numerator = 2.0 * mag_x * mag_y * sin(delta);
    double denominator = mag_x * mag_x + mag_y * mag_y;
    double epsilon = 0.5 * atan2(numerator, denominator);

    /* Axial ratio = |cot(epsilon)| if |epsilon| <= pi/4, else |tan(epsilon)| */
    double ar;
    if (fabs(epsilon) <= M_PI / 4.0) {
        ar = 1.0 / tan(fabs(epsilon));
    } else {
        ar = tan(fabs(epsilon));
    }

    /* Clamp: AR = 1.0 for perfect circular, large for near-linear */
    if (ar < 1.0) ar = 1.0;
    if (ar > 1e6) ar = INFINITY;

    return ar;
}

void antenna_polarization_determine(double complex ex, double complex ey,
                                     polarization_t *pol)
{
    if (!pol) return;

    double mag_x = cabs(ex);
    double mag_y = cabs(ey);
    double arg_x = carg(ex);
    double arg_y = carg(ey);
    double delta = arg_y - arg_x;
    while (delta > M_PI) delta -= 2.0 * M_PI;
    while (delta < -M_PI) delta += 2.0 * M_PI;

    pol->phase_diff_rad = delta;
    pol->axial_ratio = antenna_axial_ratio(ex, ey);

    /* Compute tilt angle tau */
    double tan_2tau_denom = mag_x * mag_x - mag_y * mag_y;
    double tan_2tau_num = 2.0 * mag_x * mag_y * cos(delta);
    pol->tilt_angle_rad = 0.5 * atan2(tan_2tau_num, tan_2tau_denom);

    /* Determine type */
    if (mag_x < 1e-15 && mag_y < 1e-15) {
        pol->type = POL_LINEAR_X; /* degenerate */
        return;
    }

    /* Nearly linear: |delta| ~ 0 or pi, or one component dominates */
    double delta_norm = fabs(fmod(delta + M_PI, M_PI));
    if (delta_norm < 0.05 || delta_norm > M_PI - 0.05
        || pol->axial_ratio > 100.0) {
        /* Linear */
        if (mag_y < 1e-10 * mag_x) {
            pol->type = POL_LINEAR_X;
        } else if (mag_x < 1e-10 * mag_y) {
            pol->type = POL_LINEAR_Y;
        } else {
            pol->type = POL_LINEAR_SLANT;
        }
        pol->axial_ratio = INFINITY;
        return;
    }

    /* Nearly circular: mag_x ≈ mag_y, |delta| ≈ pi/2 */
    double mag_ratio = (mag_x > mag_y) ? mag_x / mag_y : mag_y / mag_x;
    double delta_deviation = fabs(fabs(delta) - M_PI / 2.0);

    if (mag_ratio < 1.1 && delta_deviation < 0.1) {
        /* Circular */
        if (delta > 0) {
            pol->type = POL_CIRCULAR_RHCP;
        } else {
            pol->type = POL_CIRCULAR_LHCP;
        }
        pol->axial_ratio = 1.0;
    } else {
        /* Elliptical */
        if (delta > 0) {
            pol->type = POL_ELLIPTICAL_RHEP;
        } else {
            pol->type = POL_ELLIPTICAL_LHEP;
        }
    }
}

/* --------------------------------------------------------------------------
 * L2: Reciprocity check
 * -------------------------------------------------------------------------- */

int antenna_check_reciprocity(double complex z12, double complex z21, double tol)
{
    return cabs(z12 - z21) < tol ? 1 : 0;
}

/* --------------------------------------------------------------------------
 * L1: Pattern normalization to dB with peak at 0 dB
 * -------------------------------------------------------------------------- */

void antenna_pattern_normalize(const double *pattern_linear, size_t n,
                                double *pattern_db_out)
{
    if (!pattern_linear || !pattern_db_out || n == 0) return;

    double peak = pattern_linear[0];
    for (size_t i = 1; i < n; i++) {
        if (pattern_linear[i] > peak) peak = pattern_linear[i];
    }

    if (peak <= 0.0) {
        for (size_t i = 0; i < n; i++) pattern_db_out[i] = -INFINITY;
        return;
    }

    for (size_t i = 0; i < n; i++) {
        double val = pattern_linear[i] / peak;
        pattern_db_out[i] = (val > 1e-30) ? 10.0 * log10(val) : -300.0;
    }
}

/* --------------------------------------------------------------------------
 * L1: Polarization Loss Factor (PLF)
 *
 * PLF = |rho_tx · rho_rx|^2
 *
 * For two linearly polarized antennas with angle psi between them:
 *   PLF = cos^2(psi)
 *
 * For circular: RHCP·LHCP = 0, RHCP·RHCP = 1
 * -------------------------------------------------------------------------- */

double antenna_plf_compute(const polarization_t *pol_tx, const polarization_t *pol_rx,
                            double angle_between_linear_rad)
{
    if (!pol_tx || !pol_rx) return -1.0;

    /* Same circular sense -> full match, opposite -> zero */
    if (pol_tx->type == POL_CIRCULAR_RHCP && pol_rx->type == POL_CIRCULAR_RHCP)
        return 1.0;
    if (pol_tx->type == POL_CIRCULAR_LHCP && pol_rx->type == POL_CIRCULAR_LHCP)
        return 1.0;
    if ((pol_tx->type == POL_CIRCULAR_RHCP && pol_rx->type == POL_CIRCULAR_LHCP)
        || (pol_tx->type == POL_CIRCULAR_LHCP && pol_rx->type == POL_CIRCULAR_RHCP))
        return 0.0;

    /* Linearly polarized: PLF = cos^2(psi) */
    if ((pol_tx->type == POL_LINEAR_X || pol_tx->type == POL_LINEAR_Y
         || pol_tx->type == POL_LINEAR_SLANT)
        && (pol_rx->type == POL_LINEAR_X || pol_rx->type == POL_LINEAR_Y
            || pol_rx->type == POL_LINEAR_SLANT)) {
        double psi_eff = angle_between_linear_rad;
        /* Adjust for slant polarization */
        if (pol_tx->type == POL_LINEAR_X && pol_rx->type == POL_LINEAR_Y)
            psi_eff = M_PI / 2.0;
        else if (pol_tx->type == POL_LINEAR_Y && pol_rx->type == POL_LINEAR_X)
            psi_eff = M_PI / 2.0;
        double cos_psi = cos(psi_eff);
        return cos_psi * cos_psi;
    }

    /* For elliptical: compute using axial ratio and tilt */
    /* Simplified: use axial ratio to estimate match */
    double ar_tx = pol_tx->axial_ratio;
    double ar_rx = pol_rx->axial_ratio;

    if (ar_tx > 1e6 || ar_rx > 1e6) {
        /* One is essentially linear */
        double cos_psi = cos(angle_between_linear_rad);
        return cos_psi * cos_psi;
    }

    /* Same sense match for general elliptical */
    int tx_rh = (pol_tx->type == POL_CIRCULAR_RHCP
                 || pol_tx->type == POL_ELLIPTICAL_RHEP);
    int rx_rh = (pol_rx->type == POL_CIRCULAR_RHCP
                 || pol_rx->type == POL_ELLIPTICAL_RHEP);

    if (tx_rh != rx_rh) return 0.0;

    /* Approximate PLF for elliptical */
    double ar1 = (ar_tx > 1e6) ? 1e6 : ar_tx;
    double ar2 = (ar_rx > 1e6) ? 1e6 : ar_rx;
    double tau_diff = pol_tx->tilt_angle_rad - pol_rx->tilt_angle_rad;
    double cos_tau = cos(tau_diff);

    double plf = (4.0 * ar1 * ar2 + (ar1*ar1 - 1.0) * (ar2*ar2 - 1.0) * cos_tau * cos_tau)
                 / ((ar1*ar1 + 1.0) * (ar2*ar2 + 1.0));

    if (plf > 1.0) plf = 1.0;
    if (plf < 0.0) plf = 0.0;
    return plf;
}

/* --------------------------------------------------------------------------
 * L2: Antenna noise temperature — simplified model
 *
 * T_A = eta_rad * T_sky + (1 - eta_rad) * T_0
 *
 * T_0 = 290 K (standard reference temperature)
 * T_sky = brightness temperature of the scene (e.g., 5 K for quiet sky,
 *          100 K for galactic center, 290 K for earth)
 * -------------------------------------------------------------------------- */

double antenna_noise_temperature(double radiation_efficiency,
                                  double sky_temp_k, double physical_temp_k)
{
    if (radiation_efficiency < 0.0 || radiation_efficiency > 1.0) return -1.0;
    double t0 = (physical_temp_k > 0.0) ? physical_temp_k : 290.0;
    return radiation_efficiency * sky_temp_k + (1.0 - radiation_efficiency) * t0;
}

double antenna_noise_power(double temp_k, double bandwidth_hz)
{
    if (temp_k < 0.0 || bandwidth_hz <= 0.0) return -1.0;
    return ANTENNA_KB * temp_k * bandwidth_hz;
}
