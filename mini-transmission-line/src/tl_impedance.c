/**
 * @file tl_impedance.c
 * @brief Impedance Transformation, Reflection, VSWR, and Power Transfer
 *
 * Implements the full suite of impedance-related computations on
 * transmission lines: input impedance (general/lossless/special cases),
 * reflection coefficient, VSWR, return loss, standing wave patterns,
 * and power transfer calculations.
 *
 * Reference: Ulaby & Ravaioli §2.8-2.10, Pozar §2.3-2.4
 */

#include "tl_impedance.h"
#include <math.h>
#include <complex.h>
#include <stdlib.h>
#include <string.h>

#define PI      3.14159265358979323846
#define DBL_EPS 1e-15

/* ---- Input Impedance: General Formulation ------------------------------ */

double complex tl_Z_in_general(const TransmissionLine *tl, double d_from_load)
{
    if (!tl) return 0.0;

    double complex gamma_d = tl->prop.gamma * d_from_load;

    if (cabs(gamma_d) < DBL_EPS) {
        return tl->Z_load;  /* d = 0 */
    }

    double complex Z0   = tl->Z0.Z0;
    double complex ZL   = tl->Z_load;
    double complex th   = ctanh(gamma_d);

    double complex num  = Z0 * (ZL + Z0 * th);
    double complex den  = Z0 + ZL * th;

    if (cabs(den) < DBL_EPS) return 1.0e12 + 0.0 * I;
    return num / den;
}

double complex tl_Z_in_lossless(double complex Z0, double complex ZL,
                                double beta, double d)
{
    double theta = beta * d;

    /* tan(theta) */
    double tan_th = tan(theta);

    double complex jZ0_tan = I * Z0 * tan_th;
    double complex jZL_tan = I * ZL * tan_th;

    double complex num = Z0 * (ZL + jZ0_tan);
    double complex den = Z0 + jZL_tan;

    if (cabs(den) < DBL_EPS) return 1.0e12 + 0.0 * I;

    return num / den;
}

double complex tl_Z_in_quarter_wave(double complex Z0, double complex ZL)
{
    if (cabs(ZL) < DBL_EPS) return 1.0e12 + 0.0 * I;  /* ZL=0 → open */
    return (Z0 * Z0) / ZL;
}

double complex tl_Z_in_half_wave(double complex ZL)
{
    return ZL;  /* identity: repeats every λ/2 */
}

/* ---- Reflection Coefficient -------------------------------------------- */

double complex tl_Gamma_load(double complex ZL, double complex Z0)
{
    double complex den = ZL + Z0;

    if (cabs(den) < DBL_EPS) {
        /* Active load, negative impedance equal to -Z0 */
        return 1.0e6 + 0.0 * I;
    }
    return (ZL - Z0) / den;
}

double complex tl_Gamma_at_d(double complex Gamma_load, double complex gamma,
                             double d)
{
    /* Γ(d) = Γ_L * exp(−2γd) */
    return Gamma_load * cexp(-2.0 * gamma * d);
}

double complex tl_Z_from_Gamma(double complex Gamma, double complex Z0)
{
    /* Z = Z₀ * (1+Γ)/(1−Γ) */
    double complex den = 1.0 - Gamma;

    if (cabs(den) < DBL_EPS) return 1.0e12 + 0.0 * I;
    return Z0 * (1.0 + Gamma) / den;
}

double complex tl_Gamma_from_Z_normalised(double complex z_norm)
{
    /* Γ = (z−1)/(z+1) */
    double complex den = z_norm + 1.0;

    if (cabs(den) < DBL_EPS) return 1.0e6 + 0.0 * I;
    return (z_norm - 1.0) / den;
}

/* ---- Standing Wave Metrics --------------------------------------------- */

double tl_VSWR(double Gamma_mag)
{
    if (Gamma_mag >= 1.0) return INFINITY;  /* total reflection */
    if (Gamma_mag < DBL_EPS) return 1.0;    /* perfect match */
    return (1.0 + Gamma_mag) / (1.0 - Gamma_mag);
}

double tl_Gamma_mag_from_VSWR(double VSWR)
{
    if (VSWR < 1.0) return 0.0;
    return (VSWR - 1.0) / (VSWR + 1.0);
}

double tl_return_loss_dB(double Gamma_mag)
{
    if (Gamma_mag < DBL_EPS) return 200.0;
    return -20.0 * log10(Gamma_mag);
}

double tl_mismatch_loss_dB(double Gamma_mag)
{
    double p_refl = Gamma_mag * Gamma_mag;
    if (p_refl >= 1.0) return 200.0;
    /* For Gamma_mag close to 1, 1-p_refl can underflow */
    double transmitted = 1.0 - p_refl;
    if (transmitted < DBL_EPS) return 200.0;
    return -10.0 * log10(transmitted);
}

double complex tl_transmission_coefficient(double complex Gamma)
{
    /* T = 1 + Γ */
    return 1.0 + Gamma;
}

double tl_power_transmitted_fraction(double Gamma_mag)
{
    return 1.0 - Gamma_mag * Gamma_mag;
}

/* ---- Power Transfer ---------------------------------------------------- */

double tl_power_delivered(double V0_plus_mag, double Z0_real,
                          double Gamma_mag, double alpha, double length)
{
    if (Z0_real <= 0.0) return 0.0;
    double P_incident = V0_plus_mag * V0_plus_mag / (2.0 * Z0_real);
    double P_reflected_ratio = Gamma_mag * Gamma_mag;
    double loss_factor = exp(-2.0 * alpha * length);
    return P_incident * (1.0 - P_reflected_ratio) * loss_factor;
}

double tl_power_available(double Vg_mag, double Zg_real)
{
    if (Zg_real <= 0.0) return 0.0;
    return (Vg_mag * Vg_mag) / (8.0 * Zg_real);
}

double tl_transducer_gain_direct(double complex Zg, double complex ZL)
{
    /* G_T = 4 Re{Zg} Re{ZL} / |Zg + ZL|² */
    double Rg = creal(Zg);
    double RL = creal(ZL);
    double complex sum = Zg + ZL;
    double mag_sq = creal(sum) * creal(sum) + cimag(sum) * cimag(sum);

    if (Rg < DBL_EPS || RL < DBL_EPS || mag_sq < DBL_EPS) return 0.0;
    return 4.0 * Rg * RL / mag_sq;
}

/* ---- Standing Wave Pattern --------------------------------------------- */

double tl_voltage_magnitude_at(double V0_plus_mag, double Gamma_mag,
                               double Gamma_phase, double beta, double d)
{
    double cos_arg = cos(2.0 * beta * d - Gamma_phase);
    double inside  = 1.0 + Gamma_mag * Gamma_mag + 2.0 * Gamma_mag * cos_arg;

    if (inside < 0.0) inside = 0.0;
    return V0_plus_mag * sqrt(inside);
}

double tl_first_Vmin_position_wavelength(double Gamma_phase_rad)
{
    /* d_min/λ = θ_Γ / (4π) + 0.25 */
    double d = Gamma_phase_rad / (4.0 * PI) + 0.25;
    /* Ensure positive: if d < 0, add integer multiples of 0.5 */
    while (d < 0.0) d += 0.5;
    /* Keep in [0, 0.5) */
    d = fmod(d, 0.5);
    if (d < 0.0) d += 0.5;
    return d;
}

double tl_first_Vmax_position_wavelength(double Gamma_phase_rad)
{
    /* d_max/λ = θ_Γ / (4π) */
    double d = Gamma_phase_rad / (4.0 * PI);
    while (d < 0.0) d += 0.5;
    d = fmod(d, 0.5);
    if (d < 0.0) d += 0.5;
    return d;
}

/* ---- Impedance & Voltage Along Line ------------------------------------ */

void tl_Z_in_along_line(const TransmissionLine *tl, size_t N,
                        double complex *Z_in_out)
{
    if (!tl || !Z_in_out || N == 0) return;

    double step = tl->length / (double)(N - 1);

    for (size_t i = 0; i < N; i++) {
        double d = (double)i * step;
        Z_in_out[i] = tl_Z_in_general(tl, d);
    }
}

void tl_V_along_line(const TransmissionLine *tl, double V0_plus_mag,
                     size_t N, double *V_mag_out)
{
    if (!tl || !V_mag_out || N == 0) return;

    double step = tl->length / (double)(N - 1);
    double Gamma_phase = carg(tl->refl.Gamma_load);

    for (size_t i = 0; i < N; i++) {
        double d = (double)i * step;
        V_mag_out[i] = tl_voltage_magnitude_at(V0_plus_mag,
                                               tl->refl.Gamma_mag,
                                               Gamma_phase,
                                               tl->prop.beta,
                                               d);
    }
}

/* ---- Shunt / Series Addition ------------------------------------------- */

double complex tl_shunt_admittance(double complex Z_line, double complex Y_shunt)
{
    /* Y_total = 1/Z_line + Y_shunt */
    if (cabs(Z_line) < DBL_EPS) return 1.0e12 + 0.0 * I;
    double complex Y_line = 1.0 / Z_line;
    double complex Y_total = Y_line + Y_shunt;
    if (cabs(Y_total) < DBL_EPS) return 1.0e12 + 0.0 * I;
    return 1.0 / Y_total;
}

double complex tl_series_impedance(double complex Z_line, double complex Z_series)
{
    return Z_line + Z_series;
}
