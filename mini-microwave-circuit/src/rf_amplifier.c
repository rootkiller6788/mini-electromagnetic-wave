/**
 * @file rf_amplifier.c
 * @brief RF/Microwave amplifier design: stability, gain, noise, circles
 *
 * Complete implementation of the microwave transistor amplifier design
 * methodology introduced by G. Gonzalez.  The design process integrates:
 *
 *   1. Stability analysis — ensure the device is stable with chosen terminations
 *   2. Gain design — achieve the required gain with stability margin
 *   3. Noise optimization — minimize noise figure (critical for LNAs)
 *   4. VSWR considerations — ensure acceptable input/output match
 *
 * The key visualization tool is the Smith chart, where stability circles,
 * gain circles, and noise figure circles are overlaid to find the
 * optimal source and load reflection coefficients.
 *
 * References:
 *   - G. Gonzalez, "Microwave Transistor Amplifiers," 2nd Ed., 1997.
 *   - D. M. Pozar, "Microwave Engineering," Ch. 12, Wiley, 2012.
 *   - H. T. Friis, "Noise Figure of Radio Receivers," Proc. IRE, 1944.
 */

#include <math.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include "../include/rf_amplifier.h"
#include "../include/s_parameters.h"

/* ============================================================================
 * Stability Circles (L5: Algorithm)
 * ============================================================================ */

void stability_circle_input(const s_params_2port_t *s,
                             complex_double *center, double *radius) {
    complex_double delta = s_determinant(s);
    double s11_m2 = cmplx_mag(s->s11); s11_m2 *= s11_m2;
    double delta_m2 = cmplx_mag(delta); delta_m2 *= delta_m2;

    double denom = s11_m2 - delta_m2;

    if (fabs(denom) < 1e-15) {
        /* Stability circle degenerates to a line (|C_S| → ∞) */
        *center = cmplx(INFINITY, 0.0);
        *radius = INFINITY;
        return;
    }

    /* C_S = (S₁₁ - Δ·S₂₂*) / (|S₁₁|² - |Δ|²) */
    complex_double num = cmplx_sub(s->s11, cmplx_mul(delta, cmplx_conj(s->s22)));
    *center = cmplx_div(num, cmplx(denom, 0.0));

    /* r_S = |S₁₂·S₂₁| / | |S₁₁|² - |Δ|² | */
    double s12s21_mag = cmplx_mag(s->s12) * cmplx_mag(s->s21);
    *radius = s12s21_mag / fabs(denom);
}

void stability_circle_output(const s_params_2port_t *s,
                              complex_double *center, double *radius) {
    complex_double delta = s_determinant(s);
    double s22_m2 = cmplx_mag(s->s22); s22_m2 *= s22_m2;
    double delta_m2 = cmplx_mag(delta); delta_m2 *= delta_m2;

    double denom = s22_m2 - delta_m2;

    if (fabs(denom) < 1e-15) {
        *center = cmplx(INFINITY, 0.0);
        *radius = INFINITY;
        return;
    }

    /* C_L = (S₂₂ - Δ·S₁₁*) / (|S₂₂|² - |Δ|²) */
    complex_double num = cmplx_sub(s->s22, cmplx_mul(delta, cmplx_conj(s->s11)));
    *center = cmplx_div(num, cmplx(denom, 0.0));

    /* r_L = |S₁₂·S₂₁| / | |S₂₂|² - |Δ|² | */
    double s12s21_mag = cmplx_mag(s->s12) * cmplx_mag(s->s21);
    *radius = s12s21_mag / fabs(denom);
}

int is_source_stable(const s_params_2port_t *s, complex_double gamma_s) {
    /* |Γ_out| < 1 when Γ_S is stable */
    complex_double gout = gamma_out(s, gamma_s);
    return cmplx_mag(gout) < 1.0;
}

int is_load_stable(const s_params_2port_t *s, complex_double gamma_l) {
    /* |Γ_in| < 1 when Γ_L is stable */
    complex_double gin = gamma_in(s, gamma_l);
    return cmplx_mag(gin) < 1.0;
}

/* ============================================================================
 * Gain Circles (L5: Algorithm)
 * ============================================================================ */

int gain_circle_operating(const s_params_2port_t *s, double Gp_db,
                           complex_double *center, double *radius) {
    double Gp_linear = pow(10.0, Gp_db / 10.0);
    double s21_m2 = cmplx_mag(s->s21); s21_m2 *= s21_m2;

    if (s21_m2 < 1e-30) return 0;

    /* Normalized gain: g_P = G_P / |S₂₁|² */
    double g_P = Gp_linear / s21_m2;

    if (g_P < 1e-15) return 0;

    /* d_P = (1 - |S₂₂|²) + g_P·|S₂₂|²  ... hmm
     *
     * The operating gain circle parameters (Gonzalez, eq. 3.2.25-3.2.27):
     *
     * Center: C_P = g_P·C₂* / (1 + g_P·(|S₂₂|² - |Δ|²))
     * Radius: r_P = √(1 - 2K·g_P·|S₁₂S₂₁| + g_P²·|S₁₂S₂₁|²) /
     *                |1 + g_P·(|S₂₂|² - |Δ|²)|
     *
     * where C₂ = S₂₂ - Δ·S₁₁* */

    complex_double delta = s_determinant(s);
    double s22_m2 = cmplx_mag(s->s22); s22_m2 *= s22_m2;
    double delta_m2 = cmplx_mag(delta); delta_m2 *= delta_m2;
    double s12s21_m2 = cmplx_mag(s->s12); s12s21_m2 *= cmplx_mag(s->s21);
    s12s21_m2 *= s12s21_m2;

    complex_double C2 = cmplx_sub(s->s22, cmplx_mul(delta, cmplx_conj(s->s11)));

    double denom = 1.0 + g_P * (s22_m2 - delta_m2);
    if (fabs(denom) < 1e-15) return 0;

    *center = cmplx_div(cmplx_mul(cmplx(g_P, 0.0), cmplx_conj(C2)),
                        cmplx(denom, 0.0));

    double K = rollett_k_factor(s);
    double numerator = 1.0 - 2.0 * K * g_P * cmplx_mag(s->s12) *
                       cmplx_mag(s->s21) + g_P * g_P * s12s21_m2;
    if (numerator < 0.0) return 0;

    *radius = sqrt(numerator) / fabs(denom);

    /* Check if circle lies partially within the Smith chart (|Γ| ≤ 1) */
    double center_mag = cmplx_mag(*center);
    if (center_mag - *radius > 1.0) return 0; /* Circle entirely outside Smith chart */

    return 1;
}

int gain_circle_available(const s_params_2port_t *s, double Ga_db,
                           complex_double *center, double *radius) {
    double Ga_linear = pow(10.0, Ga_db / 10.0);
    double s21_m2 = cmplx_mag(s->s21); s21_m2 *= s21_m2;

    if (s21_m2 < 1e-30) return 0;

    double g_A = Ga_linear / s21_m2;
    if (g_A < 1e-15) return 0;

    complex_double delta = s_determinant(s);
    double s11_m2 = cmplx_mag(s->s11); s11_m2 *= s11_m2;
    double delta_m2 = cmplx_mag(delta); delta_m2 *= delta_m2;
    double s12s21_m2 = cmplx_mag(s->s12); s12s21_m2 *= cmplx_mag(s->s21);
    s12s21_m2 *= s12s21_m2;

    complex_double C1 = cmplx_sub(s->s11, cmplx_mul(delta, cmplx_conj(s->s22)));

    double denom = 1.0 + g_A * (s11_m2 - delta_m2);
    if (fabs(denom) < 1e-15) return 0;

    *center = cmplx_div(cmplx_mul(cmplx(g_A, 0.0), cmplx_conj(C1)),
                        cmplx(denom, 0.0));

    double K = rollett_k_factor(s);
    double numerator = 1.0 - 2.0 * K * g_A * cmplx_mag(s->s12) *
                       cmplx_mag(s->s21) + g_A * g_A * s12s21_m2;
    if (numerator < 0.0) return 0;

    *radius = sqrt(numerator) / fabs(denom);

    double center_mag = cmplx_mag(*center);
    if (center_mag - *radius > 1.0) return 0;

    return 1;
}

int gain_circle_transducer(const s_params_2port_t *s, double Gt_db,
                            complex_double gamma_l,
                            complex_double *center, double *radius) {
    /* Transducer gain circle on Γ_S plane for fixed Γ_L.
     *
     * GT depends on both Γ_S and Γ_L.  For fixed Γ_L, GT is a bilinear
     * function of Γ_S, producing a circle. */

    double Gt_linear = pow(10.0, Gt_db / 10.0);
    double s21_m2 = cmplx_mag(s->s21); s21_m2 *= s21_m2;

    if (s21_m2 < 1e-30) return 0;

    /* Compute the effective S'_11 including Γ_L loading:
     * S'₁₁ = S₁₁ + S₁₂·S₂₁·Γ_L/(1 - S₂₂·Γ_L) = Γ_in(Γ_L) */
    complex_double S11_eff = gamma_in(s, gamma_l);

    /* The gain expression relative to Γ_S:
     * GT = |S₂₁|²(1-|Γ_S|²)(1-|Γ_L|²) / |(1-S₁₁Γ_S)(1-S₂₂Γ_L)-S₁₂S₂₁Γ_SΓ_L|²
     *
     * Rewrite as GT = const · (1-|Γ_S|²) / |1 - S'₁₁ Γ_S|²
     *
     * where const absorbs the Γ_L-dependent terms that are fixed. */

    complex_double one = cmplx(1.0, 0.0);
    double gl_m2 = cmplx_mag(gamma_l); gl_m2 *= gl_m2;
    complex_double denom_gl = cmplx_sub(one, cmplx_mul(s->s22, gamma_l));
    double denom_gl_m2 = cmplx_mag(denom_gl); denom_gl_m2 *= denom_gl_m2;

    double const_factor = s21_m2 * (1.0 - gl_m2) / denom_gl_m2;
    if (const_factor < 1e-30) return 0;

    double g_T = Gt_linear / const_factor;

    if (g_T < 1e-15) return 0;

    double S11_eff_m2 = cmplx_mag(S11_eff); S11_eff_m2 *= S11_eff_m2;

    /* Circle center and radius (Gonzalez eq. 3.2.46-3.2.48):
     * C_T = g_T · S'₁₁* / (1 - (1 - g_T)·|S'₁₁|²)
     * R_T = √(1 - g_T)·(1 - |S'₁₁|²) / (1 - (1 - g_T)·|S'₁₁|²) */

    double denom = 1.0 - (1.0 - g_T) * S11_eff_m2;
    if (fabs(denom) < 1e-15) return 0;

    *center = cmplx_div(cmplx_mul(cmplx(g_T, 0.0), cmplx_conj(S11_eff)),
                        cmplx(denom, 0.0));

    double numerator = (1.0 - g_T) * (1.0 - S11_eff_m2);
    if (numerator < 0.0) return 0;

    *radius = sqrt(numerator) / fabs(denom);

    return 1;
}

/* ============================================================================
 * Noise Figure (L4: Fundamental Laws → L5: Algorithms)
 * ============================================================================ */

double noise_figure_from_source(const noise_params_t *np,
                                 complex_double gamma_s, double Z0) {
    if (Z0 < 1.0) return INFINITY;

    double Fmin_linear = pow(10.0, np->Fmin_db / 10.0);
    double gs_m2 = cmplx_mag(gamma_s); gs_m2 *= gs_m2;

    /* |Γ_S - Γ_opt|² */
    complex_double diff = cmplx_sub(gamma_s, np->gamma_opt);
    double diff_m2 = cmplx_mag(diff); diff_m2 *= diff_m2;

    /* |1 + Γ_opt|² */
    complex_double one = cmplx(1.0, 0.0);
    complex_double one_plus_gopt = cmplx_add(one, np->gamma_opt);
    double denom_factor = cmplx_mag(one_plus_gopt);
    denom_factor *= denom_factor;

    if (gs_m2 >= 1.0) return INFINITY;

    double delta_F = 4.0 * np->Rn * diff_m2 / (Z0 * (1.0 - gs_m2) * denom_factor);

    return Fmin_linear + delta_F;
}

int noise_figure_circle(const noise_params_t *np, double Fi_db, double Z0,
                         complex_double *center, double *radius) {
    double Fi_linear = pow(10.0, Fi_db / 10.0);
    double Fmin_linear = pow(10.0, np->Fmin_db / 10.0);

    if (Fi_linear < Fmin_linear) return 0; /* Requested NF below minimum possible */

    /* N = (F_i - F_min) · |1 + Γ_opt|² / (4·Rn/Z₀) */
    complex_double one = cmplx(1.0, 0.0);
    complex_double one_plus_gopt = cmplx_add(one, np->gamma_opt);
    double denom_m2 = cmplx_mag(one_plus_gopt);
    denom_m2 *= denom_m2;

    double N = (Fi_linear - Fmin_linear) * denom_m2 / (4.0 * np->Rn / Z0);

    if (N < 0.0) return 0;

    /* C_F = Γ_opt / (1 + N) */
    *center = cmplx_div(np->gamma_opt, cmplx(1.0 + N, 0.0));

    /* r_F = √(N² + N·(1 - |Γ_opt|²)) / (1 + N) */
    double gopt_m2 = cmplx_mag(np->gamma_opt);
    gopt_m2 *= gopt_m2;

    double radicand = N * N + N * (1.0 - gopt_m2);
    if (radicand < 0.0) return 0;

    *radius = sqrt(radicand) / (1.0 + N);

    return 1;
}

double noise_measure(double F_linear, double G_linear) {
    if (G_linear <= 1.0) return INFINITY;
    return (F_linear - 1.0) / (1.0 - 1.0 / G_linear);
}

/* ============================================================================
 * Friis Noise Cascade (L4: Fundamental Law)
 * ============================================================================ */

double friis_noise_cascade(const double *F, const double *G, int n_stages) {
    if (n_stages < 1) return 0.0;

    double F_total = F[0];
    double G_prod = 1.0;

    for (int i = 1; i < n_stages; i++) {
        G_prod *= G[i - 1];
        if (G_prod < 1e-15) return INFINITY; /* Gain approaches 0, noise blows up */
        F_total += (F[i] - 1.0) / G_prod;
    }

    return F_total;
}

double friis_noise_cascade_db(const double *F_linear, const double *G_linear,
                               int n_stages) {
    double F_total = friis_noise_cascade(F_linear, G_linear, n_stages);
    if (F_total <= 0.0) return -INFINITY;
    return 10.0 * log10(F_total);
}

double noise_temperature_from_nf(double F_linear) {
    return MICROWAVE_T0 * (F_linear - 1.0);
}

double nf_from_noise_temperature(double Te) {
    return 1.0 + Te / MICROWAVE_T0;
}

/* ============================================================================
 * LNA Design (L6: Canonical Problem)
 * ============================================================================ */

int lna_design_min_noise(const s_params_2port_t *s,
                          const noise_params_t *np, double Z0,
                          complex_double *gamma_s_opt,
                          complex_double *gamma_l_opt,
                          double *NF_db, double *GT_db) {
    /* LNA design: minimize NF while maintaining stability.
     *
     * Step 1: Start with Γ_S = Γ_opt (gives minimum NF)
     * Step 2: Check stability with this Γ_S
     * Step 3: If stable, choose Γ_L = Γ_out* (conjugate match for max gain)
     * Step 4: If unstable, move Γ_S toward Γ_MS (gain match) until stable */

    /* Unconstrained optimum */
    *gamma_s_opt = np->gamma_opt;

    /* Check if this Γ_S is stable */
    if (!is_source_stable(s, *gamma_s_opt)) {
        /* Try moving partially toward the stability region by reducing |Γ_S| */
        double gs_mag = cmplx_mag(*gamma_s_opt);
        double scale = 0.9;
        int max_iter = 20;

        for (int iter = 0; iter < max_iter; iter++) {
            complex_double gamma_s_try = cmplx_mul(cmplx(scale, 0.0), *gamma_s_opt);
            if (is_source_stable(s, gamma_s_try)) {
                *gamma_s_opt = gamma_s_try;
                break;
            }
            scale *= 0.9;
            if (scale < 0.01) return 0; /* Cannot find stable point */
        }
    }

    /* Compute output for conjugate match: Γ_L = Γ_out* */
    complex_double gout = gamma_out(s, *gamma_s_opt);
    *gamma_l_opt = cmplx_conj(gout);

    /* Check load stability */
    if (cmplx_mag(*gamma_l_opt) >= 1.0) {
        /* Scale back Γ_L */
        double gl_mag = cmplx_mag(*gamma_l_opt);
        *gamma_l_opt = cmplx_mul(cmplx(0.9 / gl_mag, 0.0), *gamma_l_opt);
    }

    /* Compute achieved NF */
    double NF_linear = noise_figure_from_source(np, *gamma_s_opt, Z0);
    *NF_db = 10.0 * log10(NF_linear);

    /* Compute transducer gain */
    double GT_linear = transducer_power_gain(s, *gamma_s_opt, *gamma_l_opt);
    *GT_db = (GT_linear > 1e-15) ? 10.0 * log10(GT_linear) : -INFINITY;

    return 1;
}

int amplifier_design_max_gain(const s_params_2port_t *s, double Z0,
                               complex_double *gamma_s_opt,
                               complex_double *gamma_l_opt,
                               double *GT_db) {
    /* For unconditionally stable: simultaneous conjugate match */
    if (s_stability_classify(s) == STABILITY_UNCONDITIONAL) {
        if (!simultaneous_conjugate_match(s, gamma_s_opt, gamma_l_opt)) {
            return 0;
        }
    } else {
        /* For conditionally stable: operate at K=1 boundary.
         * Choose Γ_S = S₁₁* (gives reasonable match) and compute Γ_L accordingly. */
        *gamma_s_opt = cmplx_conj(s->s11);

        /* Ensure stability */
        complex_double gout = gamma_out(s, *gamma_s_opt);
        if (cmplx_mag(gout) >= 1.0) {
            /* Reduce |Γ_S| to stabilize */
            *gamma_s_opt = cmplx_mul(cmplx(0.5, 0.0), *gamma_s_opt);
            gout = gamma_out(s, *gamma_s_opt);
        }

        *gamma_l_opt = cmplx_conj(gout);
    }

    /* Verify passivity */
    if (cmplx_mag(*gamma_s_opt) >= 1.0) {
        *gamma_s_opt = cmplx_mul(cmplx(0.99 / cmplx_mag(*gamma_s_opt), 0.0),
                                  *gamma_s_opt);
    }
    if (cmplx_mag(*gamma_l_opt) >= 1.0) {
        *gamma_l_opt = cmplx_mul(cmplx(0.99 / cmplx_mag(*gamma_l_opt), 0.0),
                                  *gamma_l_opt);
    }

    double GT_linear = transducer_power_gain(s, *gamma_s_opt, *gamma_l_opt);
    *GT_db = (GT_linear > 1e-15) ? 10.0 * log10(GT_linear) : -INFINITY;

    return 1;
}

/* ============================================================================
 * Load-Pull (L8: Advanced Topics)
 * ============================================================================ */

double load_pull_pout_dbm(double Imax, double Vmax, double Gopt,
                           complex_double gamma_l, double Z0) {
    /* Simplified load-pull model: Cripps' method
     *
     * Pout = ½ · V_dc · I_dc (for Class A)
     * With optimum load R_opt = Vmax/Imax
     *
     * The degradation with non-optimal Γ_L follows:
     * Pout(Γ_L) = Pout_max · (1 - |Γ_L - Γ_opt|²/(|1-Γ_opt|²))
     *
     * where Γ_opt = (Gopt·Z₀ - 1)/(Gopt·Z₀ + 1) */

    double Ropt = Vmax / Imax;
    if (Ropt < 1e-30) return -INFINITY;

    double Pout_max_W = (Vmax * Imax) / 8.0; /* Class A maximum output power */
    double Pout_max_dbm = 10.0 * log10(Pout_max_W * 1000.0);

    /* Optimum reflection coefficient for Ropt */
    complex_double gamma_opt = cmplx((Ropt - Z0) / (Ropt + Z0), 0.0);

    /* Mismatch loss due to Γ_L ≠ Γ_opt */
    complex_double diff = cmplx_sub(gamma_l, gamma_opt);
    double diff_m2 = cmplx_mag(diff); diff_m2 *= diff_m2;

    complex_double one = cmplx(1.0, 0.0);
    complex_double denom = cmplx_sub(one, gamma_opt);
    double denom_m2 = cmplx_mag(denom); denom_m2 *= denom_m2;

    double mismatch_factor;
    if (denom_m2 < 1e-30) {
        mismatch_factor = 1.0;
    } else {
        mismatch_factor = 1.0 - diff_m2 / denom_m2;
        if (mismatch_factor < 0.0) mismatch_factor = 0.0;
    }

    double Pout_W = Pout_max_W * mismatch_factor;
    if (Pout_W < 1e-20) return -INFINITY;

    return 10.0 * log10(Pout_W * 1000.0);
}
