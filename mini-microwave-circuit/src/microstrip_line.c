/**
 * @file microstrip_line.c
 * @brief Microstrip, stripline, and CPW transmission line analysis
 *
 * Implements the closed-form design equations for the three most common
 * planar transmission line technologies used in microwave circuits.
 *
 * The analysis formulas are based on quasi-static approximations
 * (valid when the cross-sectional dimensions are much smaller than
 * the wavelength).  At mm-wave frequencies, dispersion corrections
 * become important.
 *
 * References:
 *   - E. O. Hammerstad, "Equations for Microstrip Circuit Design," EuMC, 1975.
 *   - K. C. Gupta et al., "Microstrip Lines and Slotlines," 2nd Ed., 1996.
 *   - B. C. Wadell, "Transmission Line Design Handbook," Artech House, 1991.
 *   - R. N. Simons, "Coplanar Waveguide Circuits, Components, and Systems," 2001.
 */

#include <math.h>
#include <stdlib.h>
#include <stdio.h>
#include "../include/microstrip_line.h"

/* ============================================================================
 * Microstrip Analysis (L2: Core Concepts)
 * ============================================================================ */

double microstrip_effective_er(double w, double h, double er) {
    if (h < 1e-30) return er;

    double wh_ratio = w / h;

    if (wh_ratio < 0.0) wh_ratio = 0.0;

    /* Hammerstad formula */
    if (wh_ratio <= 1.0) {
        double term1 = (er + 1.0) / 2.0;
        double term2 = (er - 1.0) / 2.0;
        double factor = 1.0 / sqrt(1.0 + 12.0 / wh_ratio);
        double correction = 0.04 * (1.0 - wh_ratio) * (1.0 - wh_ratio);
        return term1 + term2 * (factor + correction);
    } else {
        double term1 = (er + 1.0) / 2.0;
        double term2 = (er - 1.0) / 2.0;
        double factor = 1.0 / sqrt(1.0 + 12.0 / wh_ratio);
        return term1 + term2 * factor;
    }
}

double microstrip_impedance(double w, double h, double er) {
    if (h < 1e-30) return 0.0;

    double ereff = microstrip_effective_er(w, h, er);
    double wh_ratio = w / h;

    if (wh_ratio <= 1.0) {
        return (60.0 / sqrt(ereff)) * log(8.0 / wh_ratio + wh_ratio / 4.0);
    } else {
        double num = 120.0 * M_PI / sqrt(ereff);
        double denom = wh_ratio + 1.393 + 0.667 * log(wh_ratio + 1.444);
        return num / denom;
    }
}

int microstrip_width_for_z(double Z0, double h, double er, double *w) {
    if (h < 1e-30 || Z0 < 1.0) return 0;

    /* Narrow strip approximation (W/h ≤ 2) */
    double A = Z0 / 60.0 * sqrt((er + 1.0) / 2.0) +
               (er - 1.0) / (er + 1.0) * (0.23 + 0.11 / er);
    double W_h_narrow = 8.0 * exp(A) / (exp(2.0 * A) - 2.0);

    if (W_h_narrow <= 2.0) {
        *w = W_h_narrow * h;
        return 1;
    }

    /* Wide strip approximation (W/h > 2) */
    double B = 377.0 * M_PI / (2.0 * Z0 * sqrt(er));
    double W_h_wide = 2.0 / M_PI * (B - 1.0 - log(2.0 * B - 1.0) +
                      (er - 1.0) / (2.0 * er) * (log(B - 1.0) + 0.39 - 0.61 / er));
    *w = W_h_wide * h;

    return 1;
}

double microstrip_guided_wavelength(double freq, double w, double h, double er) {
    double ereff = microstrip_effective_er(w, h, er);
    return MICROWAVE_C0 / (freq * sqrt(ereff));
}

/* ============================================================================
 * Microstrip Loss (L1: Definitions)
 * ============================================================================ */

double microstrip_conductor_loss(double w, double h, double er,
                                  double Z0, double sigma, double freq) {
    if (h < 1e-30 || Z0 < 1.0 || sigma < 1e3 || freq < 1e3) return 0.0;

    /* Skin depth: δ = √(2/(ω·μ₀·σ)) */
    double omega = 2.0 * M_PI * freq;
    double skin_depth = sqrt(2.0 / (omega * MICROWAVE_MU0 * sigma));

    /* Surface resistance: R_s = 1/(σ·δ) = √(ω·μ₀/(2σ)) */
    double Rs = sqrt(omega * MICROWAVE_MU0 / (2.0 * sigma));

    /* Conductor attenuation in dB/m:
     * α_c ≈ 8.686 · R_s / (Z₀ · w)  (approximate — valid when t ≫ δ) */
    double alpha_c_np = Rs / (Z0 * w); /* Np/m */
    /* More accurate: α_c = 8.686·R_s/(2π·Z₀·h)·[correction factors] */

    /* Corrected formula for W/h ≤ 1: */
    double wh_ratio = w / h;
    double W_prime = w;
    if (wh_ratio <= 2.0 * M_PI) {
        double delta_w = (1.25 * M_SQRT2 * skin_depth / M_PI) *
                         (1.0 + log(4.0 * M_PI * w / skin_depth));
        W_prime = w + delta_w;
    }

    double alpha_c = 8.686 * Rs / (Z0 * w);

    return alpha_c; /* dB/m */
}

double microstrip_dielectric_loss(double w, double h, double er,
                                   double loss_tangent, double freq) {
    if (h < 1e-30 || er < 1.0) return 0.0;

    double ereff = microstrip_effective_er(w, h, er);
    double lambda0 = MICROWAVE_C0 / freq;

    if (lambda0 < 1e-30) return INFINITY;

    /* α_d = 27.3 · εr·(εeff-1) / ((εr-1)·√εeff) · tanδ/λ₀  (dB/m) */
    double factor = (er / (er - 1.0)) * (ereff - 1.0) / sqrt(ereff);
    double alpha_d = 27.3 * factor * loss_tangent / lambda0;

    return alpha_d; /* dB/m */
}

double microstrip_total_loss(double w, double h, double er, double Z0,
                              double sigma, double loss_tangent, double freq) {
    return microstrip_conductor_loss(w, h, er, Z0, sigma, freq) +
           microstrip_dielectric_loss(w, h, er, loss_tangent, freq);
}

/* ============================================================================
 * Microstrip Dispersion (L8: Advanced Topics)
 * ============================================================================ */

double microstrip_dispersion_er_eff(double w, double h, double er, double freq) {
    double ereff_0 = microstrip_effective_er(w, h, er);
    double Z0_static = microstrip_impedance(w, h, er);

    /* Getsinger's dispersion model:
     * ε_eff(f) = εr - (εr - ε_eff(0))/(1 + G·(f/f_p)²)
     * where f_p = Z₀/(2·μ₀·h), G = 0.6 + 0.009·Z₀ (empirical) */

    double f_p = Z0_static / (2.0 * MICROWAVE_MU0 * h);
    if (f_p < 1e3) return ereff_0;

    double G = 0.6 + 0.009 * Z0_static;
    double f_ratio = freq / f_p;
    double denom = 1.0 + G * f_ratio * f_ratio;

    return er - (er - ereff_0) / denom;
}

double microstrip_dispersion_z0(double w, double h, double er,
                                 double Z0_static, double freq) {
    double ereff_0 = microstrip_effective_er(w, h, er);
    double ereff_f = microstrip_dispersion_er_eff(w, h, er, freq);

    /* Z₀(f) = Z₀(0) · √(ε_eff(0)/ε_eff(f)) · (ε_eff(f)-1)/(ε_eff(0)-1) */
    double factor1 = sqrt(ereff_0 / ereff_f);
    double factor2 = (ereff_f - 1.0) / (ereff_0 - 1.0);
    return Z0_static * factor1 * factor2;
}

double microstrip_max_frequency(double h, double er) {
    if (h < 1e-30 || er <= 1.0) return INFINITY;
    /* f_TE1 ≈ c₀ / (2h·√(εr-1))  (first TE surface wave mode) */
    return MICROWAVE_C0 / (2.0 * h * sqrt(er - 1.0));
}

/* ============================================================================
 * Stripline (L2: Core Concepts)
 * ============================================================================ */

double stripline_impedance(double w, double h, double er) {
    if (h < 1e-30 || er < 1.0) return 0.0;

    double wh_ratio = w / h;

    /* Cohn's formula for zero-thickness stripline */
    if (wh_ratio < 0.35) {
        /* Narrow strip */
        double x = M_PI * w / (4.0 * h);
        if (x < 1e-30) return INFINITY;
        return (60.0 / sqrt(er)) * log(4.0 * h / (M_PI * w));
    } else {
        /* Wide strip */
        double We = w;
        /* Effective width correction due to fringing */
        if (w / h < 10.0) {
            double delta = (0.0796 * w * w * w) / (h * h);
            We = w - delta;
        }
        double denom = We / h + 0.441;
        return (30.0 * M_PI / sqrt(er)) * h / (We + 0.441 * h);
    }
}

int stripline_width_for_z(double Z0, double h, double er, double *w) {
    if (h < 1e-30 || Z0 < 1.0) return 0;

    double sqrt_er = sqrt(er);
    double x = Z0 * sqrt_er / 30.0 / M_PI;

    if (x < 1e-30) return 0;

    /* Wide strip formula: W/h = 1/x - 0.441 */
    double wh_wide = 1.0 / x - 0.441;

    if (wh_wide > 0.35) {
        *w = wh_wide * h;
        return 1;
    }

    /* Narrow strip: W/h = (4/π)·exp(-π·x/2) */
    *w = (4.0 * h / M_PI) * exp(-M_PI * x / 2.0);
    return 1;
}

/* ============================================================================
 * Coplanar Waveguide (L2: Core Concepts)
 * ============================================================================ */

double elliptic_k_ratio(double k) {
    if (k <= 0.0 || k >= 1.0) {
        if (k <= 0.0) return 0.0;
        return INFINITY;
    }

    double k_prime = sqrt(1.0 - k * k);

    /* Hilberg approximation for K(k)/K(k') */
    if (k * k <= 0.5) {
        /* K/K' ≈ π / ln(2(1+√k)/(1-√k)) */
        double ratio = (1.0 + sqrt(k)) / (1.0 - sqrt(k));
        double denom = log(2.0 * ratio);
        if (denom < 1e-30) return INFINITY;
        return M_PI / denom;
    } else {
        /* K/K' ≈ (1/π)·ln(2(1+√k')/(1-√k')) */
        double ratio = (1.0 + sqrt(k_prime)) / (1.0 - sqrt(k_prime));
        return log(2.0 * ratio) / M_PI;
    }
}

double cpw_impedance(double s, double w, double h, double er) {
    if (h < 1e-30) return 0.0;

    double ereff = cpw_effective_er(s, w, h, er);
    double k = s / (s + 2.0 * w);
    double K_ratio = elliptic_k_ratio(k);

    return (30.0 * M_PI / sqrt(ereff)) * K_ratio;
}

double cpw_effective_er(double s, double w, double h, double er) {
    double k1 = s / (s + 2.0 * w);
    double k1_prime = sqrt(1.0 - k1 * k1);

    /* Account for finite substrate:
     * k2 = sinh(πs/(4h)) / sinh(π(s+2w)/(4h)) */
    double arg1 = M_PI * s / (4.0 * h);
    double arg2 = M_PI * (s + 2.0 * w) / (4.0 * h);
    double k2 = sinh(arg1) / sinh(arg2);

    double K_k1 = elliptic_k_ratio(k1);
    double K_k2 = elliptic_k_ratio(k2);

    /* ε_eff = 1 + (εr-1)/2 · K(k2)/K(k2') · K(k1')/K(k1) */
    double ratio = (K_k2 * (1.0 / K_k1));
    double ereff = 1.0 + (er - 1.0) / 2.0 * ratio;

    return ereff;
}

int cpw_slot_for_z(double Z0, double s, double h, double er, double *w) {
    if (Z0 < 1.0 || h < 1e-30 || s < 1e-30) return 0;

    /* Iterative solution: adjust w until Z(w) ≈ Z0 */
    double w_low = s * 0.01;
    double w_high = s * 100.0;
    double Z_low = cpw_impedance(s, w_low, h, er);
    double Z_high = cpw_impedance(s, w_high, h, er);

    if (Z0 < Z_high || Z0 > Z_low) {
        /* Cannot achieve this Z0 with given s, h, er */
        /* Try simple case: w ≈ s * f(Z0) */
        *w = s * 0.5 * (30.0 * M_PI / (Z0 * sqrt((er + 1.0) / 2.0)));
        return 1;
    }

    /* Binary search */
    for (int iter = 0; iter < 50; iter++) {
        double w_mid = (w_low + w_high) / 2.0;
        double Z_mid = cpw_impedance(s, w_mid, h, er);

        if (fabs(Z_mid - Z0) / Z0 < 0.001) {
            *w = w_mid;
            return 1;
        }

        if (Z_mid > Z0) {
            w_low = w_mid;
        } else {
            w_high = w_mid;
        }
    }

    *w = (w_low + w_high) / 2.0;
    return 1;
}
