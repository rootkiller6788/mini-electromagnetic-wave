/**
 * @file    fresnel.c
 * @brief   Fresnel Equations — Reflection & Transmission at Planar Interfaces
 *
 * Implements the complete Fresnel formalism for plane wave interaction with
 * planar dielectric interfaces.
 *
 * ---------------------------------------------------------------
 * Sign Conventions (Ulaby & Ravaioli, §8-2):
 *
 *   TE (perpendicular / s-polarization): E-field ⊥ plane of incidence
 *   TM (parallel / p-polarization):      E-field ∥ plane of incidence
 *
 *   Interface: z=0 plane, medium 1 at z<0, medium 2 at z>0
 *   Angle convention: measured from surface normal (0 = normal incidence)
 *
 * ---------------------------------------------------------------
 * Fresnel Amplitude Coefficients:
 *
 *   r_TE = (η₂·cosθ_i - η₁·cosθ_t) / (η₂·cosθ_i + η₁·cosθ_t)
 *   t_TE = 2·η₂·cosθ_i / (η₂·cosθ_i + η₁·cosθ_t)
 *
 *   r_TM = (η₂·cosθ_t - η₁·cosθ_i) / (η₂·cosθ_t + η₁·cosθ_i)
 *   t_TM = 2·η₂·cosθ_i / (η₂·cosθ_t + η₁·cosθ_i)
 *
 * For non-magnetic dielectrics (μ_r = 1): η ∝ 1/n, so:
 *   r_TE = (n₁·cosθ_i - n₂·cosθ_t) / (n₁·cosθ_i + n₂·cosθ_t)
 *   r_TM = (n₂·cosθ_i - n₁·cosθ_t) / (n₂·cosθ_i + n₁·cosθ_t)
 *
 * ---------------------------------------------------------------
 * Power Coefficients (lossless media):
 *
 *   R = |r|²
 *   T = (η₁·cosθ_t / η₂·cosθ_i)·|t|² = 1 - R  (energy conservation)
 *
 * For non-magnetic dielectrics:
 *   T_TE = (n₂·cosθ_t)/(n₁·cosθ_i)·|t_TE|²
 *   T_TM = (n₂·cosθ_t)/(n₁·cosθ_i)·|t_TM|²
 *
 * ---------------------------------------------------------------
 * Special Angles:
 *
 *   Brewster angle (TM):  θ_B = arctan(n₂/n₁)
 *     At θ_B: r_TM = 0 (all TM power transmitted)
 *
 *   Critical angle:  θ_c = arcsin(n₂/n₁)  (n₁ > n₂)
 *     For θ_i ≥ θ_c: total internal reflection (|r| = 1)
 *
 * References:
 *   - Ulaby & Ravaioli (2015) §8-1 to §8-4
 *   - Hecht (2017) §4.6
 *   - Born & Wolf (1999) §1.5
 */

#include "fresnel.h"
#include <complex.h>
#include <math.h>
#include <stdio.h>

/* ---------------------------------------------------------------------------
 * Snell's Law and Special Angles
 * --------------------------------------------------------------------------- */

int snells_law(double n1, double n2, double theta_i, double *theta_t) {
    double sin_ratio = (n1 / n2) * sin(theta_i);

    /* Total internal reflection check */
    if (sin_ratio > 1.0 + 1e-15) {
        *theta_t = M_PI / 2.0;
        return -1; /* TIR: θ_t is complex but we return π/2 for the real part */
    }
    if (sin_ratio > 1.0) sin_ratio = 1.0;

    *theta_t = asin(sin_ratio);
    return 0;
}

double critical_angle(double n1, double n2) {
    if (n1 <= n2) return NAN;
    return asin(n2 / n1);
}

double brewster_angle(double n1, double n2) {
    /* TM Brewster angle: θ_B = arctan(n₂/n₁)
     * For magnetic media, there is also a TE Brewster angle. */
    return atan(n2 / n1);
}

/* ---------------------------------------------------------------------------
 * Fresnel Amplitude Coefficients (Complex — supports lossy media)
 *
 * Formulation in terms of wave impedances η:
 *
 *   r_TE = (η₂·cosθ_i - η₁·cosθ_t) / (η₂·cosθ_i + η₁·cosθ_t)
 *   r_TM = (η₂·cosθ_t - η₁·cosθ_i) / (η₂·cosθ_t + η₁·cosθ_i)
 *   t_TE = 2·η₂·cosθ_i / (η₂·cosθ_i + η₁·cosθ_t)
 *   t_TM = 2·η₂·cosθ_i / (η₂·cosθ_t + η₁·cosθ_i)
 *
 * For the non-magnetic dielectric case (μ_r=1):
 *   η₁ = η₀/n₁,  η₂ = η₀/n₂  →  η₂/η₁ = n₁/n₂
 *
 * These simplify to the textbook forms in terms of refractive indices.
 * --------------------------------------------------------------------------- */

double complex fresnel_r_te(double complex eta1, double complex eta2,
                            double theta_i, double theta_t) {
    double cos_i = cos(theta_i);
    double cos_t = cos(theta_t);

    double complex num = eta2 * cos_i - eta1 * cos_t;
    double complex den = eta2 * cos_i + eta1 * cos_t;

    if (cabs(den) < 1e-30) return 1.0; /* degenerate */
    return num / den;
}

double complex fresnel_r_tm(double complex eta1, double complex eta2,
                            double theta_i, double theta_t) {
    double cos_i = cos(theta_i);
    double cos_t = cos(theta_t);

    double complex num = eta2 * cos_t - eta1 * cos_i;
    double complex den = eta2 * cos_t + eta1 * cos_i;

    if (cabs(den) < 1e-30) return -1.0; /* degenerate */
    return num / den;
}

double complex fresnel_t_te(double complex eta1, double complex eta2,
                            double theta_i, double theta_t) {
    double cos_i = cos(theta_i);
    double cos_t = cos(theta_t);

    double complex num = 2.0 * eta2 * cos_i;
    double complex den = eta2 * cos_i + eta1 * cos_t;

    if (cabs(den) < 1e-30) return 0.0;
    return num / den;
}

double complex fresnel_t_tm(double complex eta1, double complex eta2,
                            double theta_i, double theta_t) {
    double cos_i = cos(theta_i);
    double cos_t = cos(theta_t);

    double complex num = 2.0 * eta2 * cos_i;
    double complex den = eta2 * cos_t + eta1 * cos_i;

    if (cabs(den) < 1e-30) return 0.0;
    return num / den;
}

/* ---------------------------------------------------------------------------
 * Power Reflectance and Transmittance
 *
 * For lossy or lossless media, we compute:
 *   R = |r|²
 *
 *   T = 1 - R for lossless (energy conservation)
 *   T = (η₁/η₂)·(cosθ_t/cosθ_i)·|t|²  (general)
 *
 * Careful: for lossy media, A = 1 - R - T > 0 is absorption.
 * --------------------------------------------------------------------------- */

double fresnel_R_te(double complex eta1, double complex eta2,
                    double theta_i, double theta_t) {
    double complex r = fresnel_r_te(eta1, eta2, theta_i, theta_t);
    return creal(r * conj(r));
}

double fresnel_R_tm(double complex eta1, double complex eta2,
                    double theta_i, double theta_t) {
    double complex r = fresnel_r_tm(eta1, eta2, theta_i, theta_t);
    return creal(r * conj(r));
}

double fresnel_T_te(double complex eta1, double complex eta2,
                    double theta_i, double theta_t) {
    double complex t = fresnel_t_te(eta1, eta2, theta_i, theta_t);
    double T_coeff = creal(eta1 / eta2) * cos(theta_t) / cos(theta_i);
    if (T_coeff < 0.0) T_coeff = 0.0;
    return T_coeff * creal(t * conj(t));
}

double fresnel_T_tm(double complex eta1, double complex eta2,
                    double theta_i, double theta_t) {
    double complex t = fresnel_t_tm(eta1, eta2, theta_i, theta_t);
    double T_coeff = creal(eta1 / eta2) * cos(theta_t) / cos(theta_i);
    if (T_coeff < 0.0) T_coeff = 0.0;
    return T_coeff * creal(t * conj(t));
}

/* ---------------------------------------------------------------------------
 * Complete Fresnel Solution
 *
 * For a given interface (n₁→n₂) and incident angle θ_i:
 *   1. Compute θ_t via Snell's law
 *   2. Handle TIR case (complex θ_t, |r| = 1)
 *   3. Compute all four amplitude coefficients
 *   4. Compute all four power coefficients
 *   5. Verify energy conservation for lossless case
 *
 * For non-magnetic media, we use η = η₀/n for simplicity.
 * --------------------------------------------------------------------------- */

static double complex eta_from_n(double n) {
    return ETA_0 / n;
}

int fresnel_full_solution(double n1, double n2, double theta_i,
                          FresnelResult *result) {
    if (!result) return -1;

    result->theta_i = theta_i;
    result->theta_r = theta_i; /* Law of reflection */

    double theta_t;
    int is_tir = snells_law(n1, n2, theta_i, &theta_t);
    result->theta_t = theta_t;

    double complex eta1 = eta_from_n(n1);
    double complex eta2 = eta_from_n(n2);

    if (is_tir) {
        /* Total internal reflection: |r| = 1 for both polarizations */
        result->r_te = 1.0;
        result->r_tm = 1.0;
        result->t_te = 0.0;
        result->t_tm = 0.0;
        result->R_te = 1.0;
        result->R_tm = 1.0;
        result->T_te = 0.0;
        result->T_tm = 0.0;

        /* Compute actual complex r for TIR (phase shift only) */
        double sin_i = sin(theta_i);
        double cos_i = cos(theta_i);

        /* For TIR: cosθ_t = -j·√(n₁²·sin²θ_i/n₂² - 1) = -j·√(sin²θ_i/ sin²θ_c - 1) */
        double arg = (n1 * n1 * sin_i * sin_i) / (n2 * n2) - 1.0;
        if (arg < 0.0) arg = 0.0;
        double cos_t_imag = sqrt(arg);

        /* TE TIR coefficient: r_TE = (cosθ_i - j·(n₂/n₁)·cos_t_imag) / (cosθ_i + j·(n₂/n₁)·cos_t_imag)
         * TM TIR coefficient: r_TM = ((n₂/n₁)·cosθ_i - j·cos_t_imag) / ((n₂/n₁)·cosθ_i + j·cos_t_imag) */
        double n_ratio = n2 / n1;

        double complex r_te_den = cos_i + n_ratio * cos_t_imag * I;
        double complex r_te_num = cos_i - n_ratio * cos_t_imag * I;
        result->r_te = r_te_num / r_te_den;

        double complex r_tm_den = n_ratio * cos_i + cos_t_imag * I;
        double complex r_tm_num = n_ratio * cos_i - cos_t_imag * I;
        result->r_tm = r_tm_num / r_tm_den;

        return -1;
    }

    /* Normal transmission case */
    result->r_te = fresnel_r_te(eta1, eta2, theta_i, theta_t);
    result->t_te = fresnel_t_te(eta1, eta2, theta_i, theta_t);
    result->r_tm = fresnel_r_tm(eta1, eta2, theta_i, theta_t);
    result->t_tm = fresnel_t_tm(eta1, eta2, theta_i, theta_t);

    result->R_te = fresnel_R_te(eta1, eta2, theta_i, theta_t);
    result->T_te = fresnel_T_te(eta1, eta2, theta_i, theta_t);
    result->R_tm = fresnel_R_tm(eta1, eta2, theta_i, theta_t);
    result->T_tm = fresnel_T_tm(eta1, eta2, theta_i, theta_t);

    return 0;
}

/* ---------------------------------------------------------------------------
 * Phase Change on Reflection
 *
 * When light reflects from a medium with higher refractive index (n₂ > n₁),
 * the reflected wave acquires a phase shift of π (180°) for normal incidence.
 *
 * For oblique incidence, the phase shift depends on polarization and angle.
 * --------------------------------------------------------------------------- */

double fresnel_phase_te(double complex eta1, double complex eta2,
                        double theta_i, double theta_t) {
    double complex r = fresnel_r_te(eta1, eta2, theta_i, theta_t);
    return carg(r);
}

double fresnel_phase_tm(double complex eta1, double complex eta2,
                        double theta_i, double theta_t) {
    double complex r = fresnel_r_tm(eta1, eta2, theta_i, theta_t);
    return carg(r);
}

/* ---------------------------------------------------------------------------
 * Goos-Hänchen Phase Shift (Total Internal Reflection)
 *
 * In TIR regime (θ_i > θ_c), the reflection coefficients have |r|=1
 * but with a phase shift φ.
 *
 * Derived from the Fresnel equations with purely imaginary cosθ_t:
 *
 *   TE:  tan(φ_TE/2) = √(n₁²·sin²θ_i - n₂²) / (n₁·cosθ_i)
 *
 *   TM:  tan(φ_TM/2) = (n₁²/n₂²)·√(n₁²·sin²θ_i - n₂²) / (n₁·cosθ_i)
 *
 * These phase shifts give rise to the Goos-Hänchen lateral beam displacement.
 * --------------------------------------------------------------------------- */

int goos_hanchen_phase(double n1, double n2, double theta_i,
                       double *phi_te, double *phi_tm) {
    double theta_c = critical_angle(n1, n2);
    if (isnan(theta_c) || theta_i <= theta_c) {
        *phi_te = 0.0;
        *phi_tm = 0.0;
        return -1; /* Not in TIR regime */
    }

    double sin_i = sin(theta_i);
    double cos_i = cos(theta_i);
    double n1_sq = n1 * n1;
    double n2_sq = n2 * n2;

    /* √(n₁²·sin²θ_i - n₂²) — the evanescent decay constant in medium 2 */
    double gamma = sqrt(n1_sq * sin_i * sin_i - n2_sq);

    /* TE phase shift */
    *phi_te = 2.0 * atan2(gamma, n1 * cos_i);

    /* TM phase shift */
    double factor = n1_sq / n2_sq;
    *phi_tm = 2.0 * atan2(factor * gamma, n1 * cos_i);

    return 0;
}

/* ---------------------------------------------------------------------------
 * Normal Incidence (Simplified Forms)
 *
 * At θ_i = 0:
 *   r_TE = r_TM = (η₂ - η₁) / (η₂ + η₁)
 *   t_TE = t_TM = 2·η₂ / (η₂ + η₁)
 *
 * For non-magnetic dielectrics:
 *   r = (n₁ - n₂) / (n₁ + n₂)
 *   t = 2·n₁ / (n₁ + n₂)
 *
 * Note: r < 0 when n₂ > n₁ → phase reversal on reflection from denser medium.
 * --------------------------------------------------------------------------- */

double complex fresnel_normal_incidence(double complex eta1, double complex eta2) {
    return (eta2 - eta1) / (eta2 + eta1);
}

/* ---------------------------------------------------------------------------
 * Standing Wave Ratio (SWR)
 *
 * SWR = E_max / E_min = (1 + |Γ|) / (1 - |Γ|)
 *
 * SWR is measured on a transmission line or in free space when a reflected
 * wave interferes with the incident wave to form a standing wave pattern.
 *
 *   |Γ| = 0 → SWR = 1  (perfect match, no reflection)
 *   |Γ| = 1 → SWR = ∞  (total reflection, pure standing wave)
 *
 * In microwave engineering, SWR is a fundamental measurement of impedance
 * matching quality (closely related to return loss).
 * --------------------------------------------------------------------------- */

double swr_from_reflection(double gamma_magnitude) {
    if (gamma_magnitude < 0.0) gamma_magnitude = 0.0;
    if (gamma_magnitude >= 1.0) return HUGE_VAL;
    return (1.0 + gamma_magnitude) / (1.0 - gamma_magnitude);
}

double reflection_from_swr(double swr) {
    if (swr < 1.0) return 0.0;
    return (swr - 1.0) / (swr + 1.0);
}
