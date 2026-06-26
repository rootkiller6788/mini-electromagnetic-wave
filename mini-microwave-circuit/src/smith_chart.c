/**
 * @file smith_chart.c
 * @brief Smith Chart computations: bilinear transforms, circles, TL transformations
 *
 * The Smith chart is a conformal mapping of the normalized impedance plane
 * to the reflection coefficient plane via the Möbius transformation:
 *   Γ = (z - 1) / (z + 1)
 *
 * This creates a compact, bounded representation (|Γ| ≤ 1 for passive loads)
 * where transmission line length changes become simple rotations.
 *
 * References:
 *   - P. H. Smith, "Electronic Applications of the Smith Chart," 1969.
 *   - D. M. Pozar, "Microwave Engineering," 4th Ed., Ch. 2, Wiley, 2012.
 *   - T. H. Lee, "Planar Microwave Engineering," Cambridge, 2004.
 */

#include <math.h>
#include <stdlib.h>
#include <stdio.h>
#include "../include/smith_chart.h"

/* ============================================================================
 * Fundamental Mappings (L2: Core Concepts)
 * ============================================================================ */

complex_double smith_z_to_gamma(complex_double z_norm) {
    /* Γ = (z - 1) / (z + 1) */
    complex_double one = cmplx(1.0, 0.0);
    complex_double num = cmplx_sub(z_norm, one);
    complex_double den = cmplx_add(z_norm, one);

    /* Special cases */
    double den_mag = cmplx_mag(den);
    if (den_mag < 1e-30) {
        /* z = -1: impedance is negative real — open circuit map */
        return cmplx(1.0, 0.0);
    }
    return cmplx_div(num, den);
}

complex_double smith_y_to_gamma(complex_double y_norm) {
    /* Γ = (1 - y) / (1 + y) — admittance chart = rotated impedance chart */
    complex_double one = cmplx(1.0, 0.0);
    complex_double num = cmplx_sub(one, y_norm);
    complex_double den = cmplx_add(one, y_norm);
    double den_mag = cmplx_mag(den);
    if (den_mag < 1e-30) return cmplx(-1.0, 0.0);
    return cmplx_div(num, den);
}

complex_double smith_gamma_to_z(complex_double gamma) {
    /* z = (1 + Γ) / (1 - Γ) */
    complex_double one = cmplx(1.0, 0.0);
    complex_double num = cmplx_add(one, gamma);
    complex_double den = cmplx_sub(one, gamma);
    double den_mag = cmplx_mag(den);
    if (den_mag < 1e-30) {
        /* Γ = 1: open circuit → infinite impedance */
        return cmplx(INFINITY, 0.0);
    }
    return cmplx_div(num, den);
}

complex_double smith_gamma_to_y(complex_double gamma) {
    /* y = (1 - Γ) / (1 + Γ) */
    complex_double one = cmplx(1.0, 0.0);
    complex_double num = cmplx_sub(one, gamma);
    complex_double den = cmplx_add(one, gamma);
    double den_mag = cmplx_mag(den);
    if (den_mag < 1e-30) {
        /* Γ = -1: short circuit → infinite admittance */
        return cmplx(INFINITY, 0.0);
    }
    return cmplx_div(num, den);
}

/* ============================================================================
 * Smith Chart Geometry — Constant Circles (L2)
 * ============================================================================ */

void smith_constant_r_circle(double r, double *center_real, double *radius) {
    if (r < 0.0) r = 0.0;
    /* Center: (r/(r+1), 0), Radius: 1/(r+1) */
    *center_real = r / (r + 1.0);
    *radius = 1.0 / (r + 1.0);

    /* Special case: r = 0 → circle is the entire boundary (center at 0, radius 1) */
    /* r → ∞ → center at (1, 0), radius 0 (open circuit point) */
}

void smith_constant_x_circle(double x, double *center_real,
                              double *center_imag, double *radius) {
    if (fabs(x) < 1e-30) {
        /* x = 0: the real axis — degenerates to a line (infinite radius) */
        *center_real = 0.0;
        *center_imag = 0.0;
        *radius = INFINITY;
        return;
    }
    /* Center: (1, 1/x), Radius: 1/|x| */
    *center_real = 1.0;
    *center_imag = 1.0 / x;
    *radius = 1.0 / fabs(x);
}

void smith_constant_vswr_circle(double vswr, double *radius) {
    if (vswr < 1.0) vswr = 1.0;
    /* r = (VSWR - 1)/(VSWR + 1) */
    *radius = (vswr - 1.0) / (vswr + 1.0);
}

void smith_constant_gamma_circle(double mag_gamma, double *radius) {
    if (mag_gamma < 0.0) mag_gamma = 0.0;
    if (mag_gamma > 1.0) mag_gamma = 1.0;
    *radius = mag_gamma;
}

/* ============================================================================
 * Transmission Line Transformations (L2)
 * ============================================================================ */

complex_double smith_rotate_toward_generator(complex_double gamma_load,
                                              double electrical_length_deg) {
    /* Rotate clockwise: Γ(d) = Γ(0) · e^(-j2βd) */
    /* 2βd in radians = electrical_length_deg * π/180 */
    double angle_rad = -electrical_length_deg * M_PI / 90.0;
    complex_double rotation = cmplx_expj(angle_rad);
    return cmplx_mul(gamma_load, rotation);
}

complex_double smith_rotate_toward_load(complex_double gamma_load,
                                         double electrical_length_deg) {
    /* Rotate counter-clockwise: positive angle */
    double angle_rad = electrical_length_deg * M_PI / 90.0;
    complex_double rotation = cmplx_expj(angle_rad);
    return cmplx_mul(gamma_load, rotation);
}

complex_double tl_impedance_at_distance(complex_double ZL, double Z0,
                                         double beta_d) {
    /* Z(d) = Z₀ · (ZL + j·Z₀·tan(βd)) / (Z₀ + j·ZL·tan(βd)) */
    double tan_bd = tan(beta_d);

    /* Handle singularities at βd = π/2 (λ/4) */
    if (fabs(cos(beta_d)) < 1e-15) {
        /* tan → ∞, Z(λ/4) = Z₀²/ZL */
        complex_double Z0_Z0 = cmplx(Z0 * Z0, 0.0);
        complex_double ZL_conj_adj = cmplx_div(Z0_Z0, ZL);
        return ZL_conj_adj;
    }

    complex_double Z0c = cmplx(Z0, 0.0);
    complex_double jZ0_tan = cmplx(0.0, Z0 * tan_bd);
    complex_double jZL_tan = cmplx(-cimag(ZL) * tan_bd,
                                     creal(ZL) * tan_bd);

    complex_double num = cmplx_add(ZL, jZ0_tan);
    complex_double den = cmplx_add(Z0c, jZL_tan);

    return cmplx_mul(Z0c, cmplx_div(num, den));
}

double smith_wavelengths_toward_generator(double d, double wavelength) {
    /* One full rotation = λ/2, so fraction = d / (λ/2) = 2d/λ */
    if (wavelength < 1e-30) return 0.0;
    double frac = d / wavelength;
    /* Wrap to [0, 0.5) since chart repeats every λ/2 */
    frac = frac - floor(frac * 2.0) * 0.5;
    return frac;
}

double smith_impedance_at_v_extremum(double vswr, double Z0, int is_voltage_max) {
    /* At V_max: Z = Z₀ · VSWR (purely real, maximum impedance) */
    /* At V_min: Z = Z₀ / VSWR (purely real, minimum impedance) */
    if (vswr < 1.0) vswr = 1.0;
    if (is_voltage_max) {
        return Z0 * vswr;
    } else {
        return Z0 / vswr;
    }
}

/* ============================================================================
 * Smith Chart Utilities (L5)
 * ============================================================================ */

double smith_impedance_quality_factor(complex_double z_normalized) {
    /* Q = |X|/R for series representation */
    double R = creal(z_normalized);
    double X = cimag(z_normalized);

    if (R < 1e-30) {
        return (fabs(X) < 1e-30) ? 0.0 : INFINITY;
    }
    return fabs(X) / R;
}

void smith_stability_circle_view(double center_real, double center_imag,
                                  double radius,
                                  double *chart_center_x,
                                  double *chart_center_y,
                                  double *chart_radius) {
    /* The stability circle is already defined in the Γ plane, which
     * is identical to the Smith chart.  Simply pass through. */
    *chart_center_x = center_real;
    *chart_center_y = center_imag;
    *chart_radius = radius;
}

/* ============================================================================
 * Additional Smith Chart Utilities
 * ============================================================================ */

/**
 * @brief Determine the intersection of a constant-VSWR circle with the
 * real axis, giving the two real impedance points.
 *
 * These correspond to the points where the impedance is purely real
 * (voltage max and min along the line).
 *
 * @param gamma Reflection coefficient
 * @param Z0 Reference impedance
 * @param z_max [out] Impedance at V_max (Ω)
 * @param z_min [out] Impedance at V_min (Ω)
 */
void smith_vswr_extrema_from_gamma(complex_double gamma, double Z0,
                                    double *z_max, double *z_min) {
    double gamma_mag = cmplx_mag(gamma);
    if (gamma_mag >= 1.0) {
        *z_max = INFINITY;
        *z_min = 0.0;
        return;
    }
    double vswr = (1.0 + gamma_mag) / (1.0 - gamma_mag);
    *z_max = Z0 * vswr;
    *z_min = Z0 / vswr;
}

/**
 * @brief Compute the angle of the reflection coefficient on the Smith chart.
 *
 * The angle is measured from the positive real axis (open circuit direction).
 * This angle corresponds to the phase of Γ.
 *
 * @param gamma Reflection coefficient
 * @return Angle in degrees (0 to 360)
 */
double smith_gamma_angle_deg(complex_double gamma) {
    double angle = atan2(cimag(gamma), creal(gamma)) * 180.0 / M_PI;
    if (angle < 0.0) angle += 360.0;
    return angle;
}

/**
 * @brief Compute the distance from the load to the first voltage minimum.
 *
 * d_min = (θ_Γ + π) · λ / (4π)  where θ_Γ is the angle of Γ_L
 *
 * L2: Location of V_min from load
 *
 * @param gamma_load Load reflection coefficient
 * @param wavelength Wavelength on the line (m)
 * @return Distance to first V_min (m)
 */
double smith_distance_to_vmin(complex_double gamma_load, double wavelength) {
    double theta = atan2(cimag(gamma_load), creal(gamma_load));
    /* Normalize to [0, 2π) */
    if (theta < 0.0) theta += 2.0 * M_PI;
    double d_min = (theta + M_PI) * wavelength / (4.0 * M_PI);
    /* Wrap to [0, λ/2) */
    if (d_min >= wavelength / 2.0) d_min -= wavelength / 2.0;
    return d_min;
}

/**
 * @brief Determine if two impedances can be matched with a single
 * reactive element in series.
 *
 * Two impedances Z₁ and Z₂ can be matched with a series reactance
 * if their real parts are equal: Re(Z₁) = Re(Z₂).
 *
 * L2: Series reactance matching condition
 *
 * @param Z1 First impedance
 * @param Z2 Second impedance
 * @param tolerance Tolerance for real part comparison
 * @return 1 if series-matchable, 0 otherwise
 */
int smith_series_matchable(complex_double Z1, complex_double Z2, double tolerance) {
    return fabs(creal(Z1) - creal(Z2)) < tolerance;
}

/**
 * @brief Determine if two impedances can be matched with a single
 * reactive element in shunt.
 *
 * Two admittances Y₁ and Y₂ can be matched with a shunt susceptance
 * if their real parts are equal: Re(Y₁) = Re(Y₂).
 *
 * L2: Shunt susceptance matching condition
 */
int smith_shunt_matchable(complex_double Z1, complex_double Z2,
                           double Z0, double tolerance) {
    complex_double Y1 = cmplx_div(cmplx(1.0, 0.0), Z1);
    complex_double Y2 = cmplx_div(cmplx(1.0, 0.0), Z2);
    return fabs(creal(Y1) - creal(Y2)) < tolerance;
}
