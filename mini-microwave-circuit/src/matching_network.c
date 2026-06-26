/**
 * @file matching_network.c
 * @brief Impedance matching network synthesis: L-networks, stubs, transformers
 *
 * Implements the analytical design procedures for lumped-element and
 * distributed matching networks used in microwave circuit design.
 *
 * All designs follow the conjugate match principle: for maximum power
 * transfer, the source impedance must equal the complex conjugate
 * of the load impedance (or equivalently, Γ_S = Γ_L*).
 *
 * References:
 *   - D. M. Pozar, "Microwave Engineering," Ch. 5, Wiley, 2012.
 *   - R. Ludwig, P. Bretchko, "RF Circuit Design," Prentice Hall, 2000.
 *   - C. Bowick, "RF Circuit Design," 2nd Ed., Newnes, 2008.
 */

#include <math.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include "../include/matching_network.h"
#include "../include/smith_chart.h"

/* ============================================================================
 * L-Network Matching (L5: Algorithm)
 * ============================================================================ */

int l_match_reactances(double RL, double XL, double Z0,
                       double *X_series, double *B_shunt) {
    /* Q = sqrt((RL - Z0)/Z0 + XL²/(RL·Z0)) — but this only works for RL > Z0 */
    if (RL < 1e-30) return 0;

    double Q;
    if (RL > Z0) {
        Q = sqrt(RL / Z0 - 1.0 + (XL * XL) / (RL * Z0));
        if (Q < 0.0) return 0;
        *X_series = Q * Z0 - XL;  /* Positive = inductive, negative = capacitive */
        *B_shunt = Q / Z0;
    } else {
        /* RL < Z0: use shunt-first topology */
        Q = sqrt(Z0 / RL - 1.0 + (XL * XL) / (RL * Z0));
        if (Q < 0.0) return 0;
        *B_shunt = -Q / Z0;
        *X_series = -(Q * Z0 + XL);
    }
    return 1;
}

int l_match_design(complex_double ZL, double Z0, double freq,
                   l_match_config_t *config,
                   double *L_val, double *C_val,
                   double *reactive_val2, int *is_capacitor_2) {
    double RL = creal(ZL);
    double XL = cimag(ZL);

    /* Already matched? */
    if (fabs(RL - Z0) < 1e-6 && fabs(XL) < 1e-9) {
        *L_val = 0.0; *C_val = 0.0;
        *reactive_val2 = 0.0;
        return 1;
    }

    /* For RL > Z0: series L + shunt C (low-pass config) or series C + shunt L */
    if (RL > Z0) {
        /* Low-pass configuration: series L, shunt C */
        double Q = sqrt(RL / Z0 - 1.0 + (XL * XL) / (RL * Z0));
        double Xs = Q * Z0 - XL;
        double Bp = Q / Z0;

        if (Xs >= 0.0) {
            /* Series inductor, shunt capacitor */
            *config = MATCH_L_SERIES_L_SHUNT_C;
            *L_val = Xs / (2.0 * M_PI * freq);
            *C_val = Bp / (2.0 * M_PI * freq);
            *reactive_val2 = 0.0; /* C_val holds the shunt cap */
        } else {
            /* Series capacitor, shunt inductor */
            *config = MATCH_L_SERIES_C_SHUNT_L;
            *C_val = -1.0 / (2.0 * M_PI * freq * Xs);
            *L_val = -1.0 / (2.0 * M_PI * freq * Bp);
            *reactive_val2 = 0.0;
        }
    } else {
        /* RL < Z0: shunt C + series L (or dual) */
        double Q = sqrt(Z0 / RL - 1.0 + (XL * XL) / (RL * Z0));
        double Bp = -Q / Z0;
        double Xs = -(Q * Z0 + XL);

        if (Xs >= 0.0) {
            /* Shunt capacitor, series inductor */
            *config = MATCH_L_SHUNT_C_SERIES_L;
            *C_val = -Bp / (2.0 * M_PI * freq);
            *L_val = Xs / (2.0 * M_PI * freq);
            *reactive_val2 = 0.0;
        } else {
            /* Shunt inductor, series capacitor */
            *config = MATCH_L_SHUNT_L_SERIES_C;
            *L_val = -Bp > 0 ? -1.0 / (2.0 * M_PI * freq * Bp) : 0.0;
            *C_val = -1.0 / (2.0 * M_PI * freq * Xs);
            *reactive_val2 = 0.0;
        }
    }

    /* For the alternate topology, compute second element value */
    /* When config uses only one L and one C, store the non-zero values.
     * If both L and C are used: L_val = inductor, C_val = capacitor.
     * If two of the same type are needed, use reactive_val2. */
    *is_capacitor_2 = 0;

    return 1;
}

/* ============================================================================
 * Single-Stub Matching (L5: Algorithm)
 * ============================================================================ */

int single_stub_match(complex_double ZL, double Z0, double freq, double er,
                      stub_type_t stub_type,
                      double *d1, double *l1,
                      double *d2, double *l2) {
    double lambda = guided_wavelength(freq, er);
    if (lambda < 1e-30) return 0;

    /* Normalize load: z_L = ZL/Z0 = r + jx */
    double r = creal(ZL) / Z0;
    double x = cimag(ZL) / Z0;

    /* If already matched, return trivial solution */
    if (fabs(r - 1.0) < 1e-9 && fabs(x) < 1e-12) {
        *d1 = 0.0; *l1 = 0.0;
        *d2 = lambda / 4.0; *l2 = lambda / 4.0;
        return 2;
    }

    /* For shunt stub: find d where Y(d) = Y₀ + jB, then cancel B with stub.
     *
     * The admittance at distance d from load:
     *   y(d) = g + jb = (1 + j·t·z_L) / (z_L + j·t)
     * where t = tan(βd)
     *
     * We need g = 1.  Solve for t:
     *   t = (x ± √(r·((1-r)² + x²)/(1-r))) / (1-r)  when r ≠ 1
     *   t = -x/2  when r = 1
     */

    double t1, t2;
    int n_solutions = 0;

    if (fabs(r - 1.0) < 1e-9) {
        /* Special case r = 1 */
        t1 = -x / 2.0;
        t2 = t1;
        n_solutions = 1;
    } else {
        double radicand = r * ((1.0 - r) * (1.0 - r) + x * x);
        if (radicand < 0.0) return 0;
        double sqrt_rad = sqrt(radicand);

        t1 = (x + sqrt_rad) / (1.0 - r);
        t2 = (x - sqrt_rad) / (1.0 - r);
        n_solutions = 2;
    }

    int found = 0;

    for (int sol = 0; sol < n_solutions; sol++) {
        double t = (sol == 0) ? t1 : t2;

        /* βd = atan(t), ensuring positive d */
        double beta_d = atan(t);
        if (beta_d < 0.0) beta_d += M_PI;
        double d_val = beta_d * lambda / (2.0 * M_PI);

        /* Compute admittance at this distance */
        complex_double Z_at_d = tl_impedance_at_distance(ZL, Z0, beta_d);
        complex_double Y_at_d = cmplx_div(cmplx(1.0, 0.0), Z_at_d);
        double B_shunt = cimag(Y_at_d) * (-1.0); /* Susceptance to cancel */

        /* Stub length to provide -B_shunt */
        /* For short stub: Y_stub = -j·Y₀·cot(βl) → B_stub = -Y₀·cot(βl)
         * For open stub:  Y_stub = j·Y₀·tan(βl) → B_stub = Y₀·tan(βl) */
        double beta_l;
        double Y0 = 1.0 / Z0;

        if (stub_type == STUB_SHORT) {
            /* We need B_shunt_to_cancel = -Y₀·cot(βl)
             * βl = acot(-B_shunt/Y₀) = atan(-Y₀/B_shunt) + π/2 */
            if (fabs(B_shunt) < 1e-30) {
                beta_l = M_PI / 2.0; /* λ/4 stub for zero susceptance */
            } else {
                beta_l = atan(-Y0 / B_shunt);
                if (beta_l < 0.0) beta_l += M_PI;
            }
        } else {
            /* Open stub: B_shunt_to_cancel = Y₀·tan(βl)
             * βl = atan(B_shunt/Y₀) */
            if (fabs(B_shunt) < 1e-30) {
                beta_l = 0.0; /* Zero-length stub for zero susceptance */
            } else {
                beta_l = atan(B_shunt / Y0);
                if (beta_l < 0.0) beta_l += M_PI;
            }
        }

        double l_val = beta_l * lambda / (2.0 * M_PI);

        if (sol == 0) {
            *d1 = d_val; *l1 = l_val;
        } else {
            *d2 = d_val; *l2 = l_val;
        }
        found++;
    }

    return found;
}

int series_stub_match(complex_double ZL, double Z0, double freq, double er,
                      stub_type_t stub_type,
                      double *d1, double *l1,
                      double *d2, double *l2) {
    double lambda = guided_wavelength(freq, er);
    if (lambda < 1e-30) return 0;

    /* For series stub, work with normalized impedance Z(d) = r + jx.
     * Find d where r = 1, then cancel x with a series stub. */
    double r = creal(ZL) / Z0;
    double x = cimag(ZL) / Z0;

    /* We need g = 1 in the admittance domain for series stub... actually
     * for series stub we work directly in impedance domain.
     * Z(d) = r' + jx', need r' = Z₀. */

    complex_double YL = cmplx_div(cmplx(1.0, 0.0), ZL);
    double g = creal(YL) * Z0;
    double b = cimag(YL) * Z0;

    double t1, t2;
    int n_solutions = 0;

    if (fabs(g - 1.0) < 1e-9) {
        t1 = -b / 2.0;
        t2 = t1;
        n_solutions = 1;
    } else {
        double radicand = g * ((1.0 - g) * (1.0 - g) + b * b);
        if (radicand < 0.0) return 0;
        double sqrt_rad = sqrt(radicand);

        t1 = (b + sqrt_rad) / (1.0 - g);
        t2 = (b - sqrt_rad) / (1.0 - g);
        n_solutions = 2;
    }

    int found = 0;

    for (int sol = 0; sol < n_solutions; sol++) {
        double t = (sol == 0) ? t1 : t2;

        double beta_d = atan(t);
        if (beta_d < 0.0) beta_d += M_PI;
        double d_val = beta_d * lambda / (2.0 * M_PI);

        /* Compute impedance at this distance */
        complex_double Z_at_d = tl_impedance_at_distance(ZL, Z0, beta_d);
        double X_series_to_cancel = -cimag(Z_at_d); /* Reactance to cancel */

        double beta_l;
        if (stub_type == STUB_SHORT) {
            /* Short stub: Z_stub = j·Z₀·tan(βl)
             * Need: Z₀·tan(βl) = X_cancel */
            if (fabs(X_series_to_cancel) < 1e-30) {
                beta_l = 0.0;
            } else {
                beta_l = atan(X_series_to_cancel / Z0);
                if (beta_l < 0.0) beta_l += M_PI;
            }
        } else {
            /* Open stub: Z_stub = -j·Z₀·cot(βl)
             * Need: -Z₀·cot(βl) = X_cancel → βl = acot(-X_cancel/Z₀) */
            if (fabs(X_series_to_cancel) < 1e-30) {
                beta_l = M_PI / 2.0;
            } else {
                beta_l = M_PI / 2.0 - atan(X_series_to_cancel / Z0);
                if (beta_l < 0.0) beta_l += M_PI;
            }
        }

        double l_val = beta_l * lambda / (2.0 * M_PI);

        if (sol == 0) {
            *d1 = d_val; *l1 = l_val;
        } else {
            *d2 = d_val; *l2 = l_val;
        }
        found++;
    }

    return found;
}

/* ============================================================================
 * Double-Stub Matching (L5: Algorithm)
 * ============================================================================ */

int double_stub_match(complex_double ZL, double Z0, double freq, double er,
                      double d12, stub_type_t stub_type,
                      double *lA1, double *lB1,
                      double *lA2, double *lB2) {
    double lambda = guided_wavelength(freq, er);
    if (lambda < 1e-30) return 0;

    double beta_d12 = 2.0 * M_PI * d12 / lambda;
    double Y0 = 1.0 / Z0;

    /* Work entirely in normalized admittances.
     *
     * y_L = Y_L/Y₀ = g_L + j·b_L
     * After moving distance d12 toward generator: y₁ = g₁ + j·b₁
     * y₁ = (y_L + j·tan(βd₁₂)) / (1 + j·y_L·tan(βd₁₂))
     *
     * Actually the double stub uses fixed d12 between stubs.
     * Stub A at load: cancels part of susceptance.
     * The admittance at stub B plane must have g = 1 for matching. */

    complex_double YL_norm = cmplx_div(ZL, cmplx(Z0 * Z0, 0.0));
    /* Actually: y_L = Z₀/ZL */
    complex_double Z0c = cmplx(Z0, 0.0);
    complex_double y_L = cmplx_div(Z0c, ZL);

    double g_L = creal(y_L);
    double b_L = cimag(y_L);

    /* After stub A (with susceptance b_A), the admittance is y_a = g_L + j(b_L + b_A).
     * Then after rotating by βd₁₂, we get y_b.
     * We need Re(y_b) = 1.
     *
     * This gives a quadratic in b_A.  The solution exists if g_L falls within
     * the "forbidden region" circle, which depends on d₁₂.
     *
     * The forbidden region is the circle of g values that cannot be matched.
     * For d₁₂ = λ/8: forbidden if g_L > 2
     * For d₁₂ = 3λ/8: forbidden if g_L > 1/(sin²(βd₁₂))
     */

    double tan_bd = tan(beta_d12);
    double tan2_bd = tan_bd * tan_bd;
    double cot_bd = 1.0 / tan_bd;

    /* Admittance at stub B plane in terms of g_L, b_L, b_A:
     * After stub A: y_a = g_L + j(b_L + b_A)
     * Move d₁₂ toward generator: y_b = (y_a + j·t)/(1 + j·y_a·t) where t = tan(βd₁₂)
     *
     * Let b_A' = b_L + b_A. Then:
     * y_b = (g_L + j(b_A' + t)) / (1 - b_A'·t + j·g_L·t)
     *
     * g_b = g_L / ((1 - b_A'·t)² + (g_L·t)²)
     *
     * We need g_b = 1:
     * g_L = (1 - b_A'·t)² + (g_L·t)²
     * (1 - b_A'·t)² = g_L - (g_L·t)² = g_L·(1 - t²)
     * 1 - b_A'·t = ±√(g_L·(1 - t²))
     *
     * For this to have a real solution: g_L·(1 - t²) ≥ 0 → g_L ≤ 0 (if t²>1)
     * or g_L ≥ 0 (if t²<1). With d₁₂ = λ/8, t = tan(π/4) = 1, so this is critical.
     */

    /* Numerically safer approach: solve the quadratic for susceptance at stub A */
    /* g_L = (1 + b_A'·t)² + (g_L·t)² ... hmm */

    /* Let's use the standard double-stub formulation:
     * g_b = g_L / (g_L² + (b_L + b_A + cot(βd))²) ... wait, that's for series form.
     *
     * Actually for shunt stubs:
     * After adding stub A susceptance b_sA, admittance is y₁ = g_L + j(b_L + b_sA)
     * After rotating through distance d₁₂ (θ = βd₁₂):
     * y₂ = (g_L + j(b_L + b_sA) + j·tanθ) / (1 + j(g_L + j(b_L + b_sA))tanθ)
     *
     * This simplifies to a mess.  Let's use the standard result:
     *
     * The condition for realizability (g_b = 1) gives:
     * b_sA must satisfy: g_L·(1 + tan²θ) / ((1 - b_tot·tanθ)² + (g_L·tanθ)²) = some ...
     *
     * I'll implement the standard formula from Pozar eq. 5.29-5.36:
     *
     * Let b = b_L + b_sA (total susceptance after stub A)
     * y_in_at_B = (g_L + jb + jt) / (1 + j(g_L + jb)t)
     *           = (g_L + j(b+t)) / (1 - bt + j·g_L·t)
     *
     * g_in = Re(y_in_at_B) = g_L / ((1 - bt)² + (g_L·t)²)
     * b_in = Im(y_in_at_B) = (b + t - g_L²·t - bt·(b+t)) / ((1 - bt)² + (g_L·t)²)
     *
     * Set g_in = 1 → (1 - bt)² + (g_L·t)² = g_L
     * (1 - bt)² = g_L - (g_L·t)² = g_L(1 - t²)
     *
     * For real solution: g_L(1 - t²) ≥ 0
     *
     * Case 1: t² < 1 (d12 < λ/8): g_L ≥ 0 (always true for passive load)
     * Case 2: t² > 1 (λ/8 < d12 < λ/4): g_L ≤ 0 (impossible for passive load)
     * Case 3: t² = 1 (d12 = λ/8): g_L ≤ 1 (critical)
     *
     * So for d₁₂ = λ/8 ≈ π/4, t = tan(π/4) = 1:
     * (1 - b)² = 0 → b = 1 → b_sA = 1 - b_L
     * and then b_in needs to be cancelled by stub B.
     */

    double t = tan_bd;
    double t2 = t * t;

    /* Discriminant for b (total susceptance at stub A plane) */
    double disc = g_L * (1.0 + t2) - 1.0;
    if (disc < 0.0) return 0;

    double sqrt_disc = sqrt(disc);

    /* Two possible solutions for the total susceptance after stub A */
    double b_tot1 = (1.0 - sqrt_disc) / t;
    double b_tot2 = (1.0 + sqrt_disc) / t;

    int found = 0;
    double b_tot_solutions[2] = {b_tot1, b_tot2};
    double *l_sA[2] = {lA1, lA2};
    double *l_sB[2] = {lB1, lB2};

    for (int sol = 0; sol < 2; sol++) {
        double b_tot = b_tot_solutions[sol];
        double b_sA = b_tot - b_L; /* Susceptance added by stub A */

        /* Now compute input susceptance at stub B plane (with g_in = 1 by construction) */
        double g_in_check = g_L / ((1.0 - b_tot * t) * (1.0 - b_tot * t) + (g_L * t) * (g_L * t));
        (void)g_in_check; /* Should be ~1 */

        double b_in = (b_tot + t - g_L * g_L * t - b_tot * t * (b_tot + t)) /
                      ((1.0 - b_tot * t) * (1.0 - b_tot * t) + (g_L * t) * (g_L * t));

        double b_sB = -b_in; /* Susceptance needed from stub B to cancel */

        /* Convert susceptance to stub lengths */
        double beta_lA, beta_lB;

        if (stub_type == STUB_SHORT) {
            if (fabs(b_sA) < 1e-15) {
                beta_lA = M_PI / 2.0;
            } else {
                beta_lA = atan(-1.0 / b_sA);
                if (beta_lA < 0.0) beta_lA += M_PI;
            }
            if (fabs(b_sB) < 1e-15) {
                beta_lB = M_PI / 2.0;
            } else {
                beta_lB = atan(-1.0 / b_sB);
                if (beta_lB < 0.0) beta_lB += M_PI;
            }
        } else {
            if (fabs(b_sA) < 1e-15) {
                beta_lA = 0.0;
            } else {
                beta_lA = atan(b_sA);
                if (beta_lA < 0.0) beta_lA += M_PI;
            }
            if (fabs(b_sB) < 1e-15) {
                beta_lB = 0.0;
            } else {
                beta_lB = atan(b_sB);
                if (beta_lB < 0.0) beta_lB += M_PI;
            }
        }

        *l_sA[sol] = beta_lA * lambda / (2.0 * M_PI);
        *l_sB[sol] = beta_lB * lambda / (2.0 * M_PI);
        found++;
    }

    return found;
}

/* ============================================================================
 * Quarter-Wave Transformer (L4: Fundamental Law)
 * ============================================================================ */

int quarter_wave_transformer_design(complex_double ZL, double Z0,
                                     double freq, double er,
                                     double *Z1, double *length,
                                     double *d_offset) {
    double lambda = guided_wavelength(freq, er);
    if (lambda < 1e-30) return 0;

    double RL = creal(ZL);
    double XL = cimag(ZL);

    /* If Z_L is already real, offset d = 0 */
    if (fabs(XL) < 1e-9 && RL > 0.0) {
        *Z1 = sqrt(Z0 * RL);
        *length = lambda / 4.0;
        *d_offset = 0.0;
        return 1;
    }

    /* For complex Z_L: find distance d where impedance is purely real.
     * Z(d) = Z₀·(Z_L + jZ₀t)/(Z₀ + jZ_L t) where t = tan(βd)
     *
     * The imaginary part vanishes when:
     * t = (XL ± √((Z₀-RL)² + XL²)·√... ) / (Z₀-RL)  ... hmm
     *
     * Actually: Ref[1] shows that for a complex load ZL = RL + jXL,
     * the distance to the first voltage minimum or maximum gives a real impedance.
     *
     * We find d where Z(d) is real:
     * Im(Z(d)) = 0 → gives a quadratic in t = tan(βd).
     *
     * t = (XL ± Q) / (Z₀ - RL) (if RL ≠ Z₀)
     * where Q² = (RL - Z₀)² + XL²
     *
     * At these positions, R(d) = Z₀·(something).  Choose the d that
     * gives R(d) > 0 and nearest to load. */

    if (fabs(RL - Z0) < 1e-9) {
        /* RL = Z₀: need t = XL/(2Z₀) */
        double t = XL / (2.0 * Z0);
        double beta_d = atan(t);
        if (beta_d < 0.0) beta_d += M_PI;
        *d_offset = beta_d * lambda / (2.0 * M_PI);

        /* At this point, R(d) = Z₀ (matched — but we also have parasitic effects) */
        complex_double Zd = tl_impedance_at_distance(ZL, Z0, beta_d);
        double R_at_d = creal(Zd);
        *Z1 = sqrt(Z0 * R_at_d);
        *length = lambda / 4.0;
        return 1;
    }

    /* General case: solve Im(Z(d)) = 0 */
    double discrim = (RL - Z0) * (RL - Z0) + XL * XL;
    double sqrt_Q = sqrt(discrim);

    /* Two solutions for tan(βd) */
    double t1 = (XL + sqrt_Q) / (Z0 - RL);
    double t2 = (XL - sqrt_Q) / (Z0 - RL);

    /* Choose the smaller positive βd */
    double beta_d1 = atan(t1);
    if (beta_d1 < 0.0) beta_d1 += M_PI;
    double beta_d2 = atan(t2);
    if (beta_d2 < 0.0) beta_d2 += M_PI;

    double beta_d_use = (beta_d1 < beta_d2) ? beta_d1 : beta_d2;
    *d_offset = beta_d_use * lambda / (2.0 * M_PI);

    /* Compute R at this distance */
    complex_double Zd = tl_impedance_at_distance(ZL, Z0, beta_d_use);
    double R_at_d = creal(Zd);
    if (R_at_d < 1e-30) return 0;

    *Z1 = sqrt(Z0 * R_at_d);
    *length = lambda / 4.0;
    return 1;
}

/* ============================================================================
 * Multi-Section Transformers (L5: Algorithms)
 * ============================================================================ */

int binomial_transformer(int n_sections, double ZL, double Z0,
                         double *Z_sections, double *gamma_m) {
    if (n_sections < 1 || n_sections > 20) return 0;
    if (ZL < 1e-30 || Z0 < 1e-30) return 0;

    /* Binomial coefficients C(N, k) via recurrence */
    double C[21]; /* Binomial coefficients for row n_sections */
    C[0] = 1.0;
    for (int k = 1; k <= n_sections; k++) {
        C[k] = C[k-1] * (n_sections - k + 1) / k;
    }

    /* Reflection coefficient at each junction:
     * Γ_k = 2^(-N) · C(N, k) · ln(Z_L/Z₀)
     *
     * And the section impedances satisfy:
     * Z_{k+1}/Z_k ≈ 1 + 2·Γ_k  (for small Γ_k)
     *
     * More precisely: Z_{k+1}/Z_k = exp(2·Γ_k·2^N / C(N,k))
     * Using the standard formula from Pozar. */

    double ln_ratio = log(ZL / Z0);
    double A = ln_ratio * pow(2.0, -(double)n_sections);

    /* Section impedances: Z_k = Z_{k-1} · exp(2·A·C(N, k-1)) */
    double Z_prev = Z0;
    for (int k = 0; k < n_sections; k++) {
        double Gamma_k = A * C[k];
        Z_sections[k] = Z_prev * exp(2.0 * Gamma_k);
        Z_prev = Z_sections[k];
    }

    /* Maximum passband reflection (at band edge θ = θ_m):
     * |Γ|_max = 2^(-N) · |ln(Z_L/Z₀)| · |cos(θ_m)|^N */
    *gamma_m = pow(2.0, -(double)n_sections) * fabs(ln_ratio);
    /* This is the DC reflection, at band edge it's approximately the same
     * for small ratios.  Actually the maximum is:
     * |Γ_max| = |(Z_L-Z₀)/(Z_L+Z₀)| · 2^N but... let's use:
     * Γ_max = |(Z_L - Z₀) / (Z_L + Z₀)| approximately */
    *gamma_m = fabs((ZL - Z0) / (ZL + Z0)) * pow(2.0, -(double)n_sections);

    return 1;
}

int chebyshev_transformer(int n_sections, double ZL, double Z0,
                          double gamma_m, double *Z_sections) {
    if (n_sections < 1 || n_sections > 20) return 0;
    if (ZL < 1e-30 || Z0 < 1e-30) return 0;
    if (gamma_m < 1e-15) return 0;

    double ln_ratio = log(ZL / Z0);
    double sec_theta_m = cosh(acosh(fabs(ln_ratio) / (2.0 * gamma_m)) / n_sections);

    /* Compute the Γ_k using Chebyshev polynomial coefficients.
     * This uses the approximate design formula from Pozar.
     *
     * The reflection coefficient response is:
     * Γ(θ) = e^(-jNθ) · (Z_L-Z₀)/(Z_L+Z₀) · T_N(secθ_m·cosθ) / T_N(secθ_m)
     *
     * where θ = βℓ is the electrical length of each section.
     *
     * The section impedances are computed from the Γ_k.
     * For an exact design, we'd use the Levin transform.  Here we use
     * the approximate formula that works well for modest ratios. */

    /* Step 1: Compute the prototype Γ_k for N sections */
    /* Using the binomial as a starting point, then adjust */

    /* For small Z_L/Z₀ ratios (< 10), use the approximate formula:
     * Γ_k ≈ ½·ln(Z_{k+1}/Z_k)
     * and Z_k = Z₀·exp(2ΣΓ_i) */

    double Gamma[20];
    double sum_Gamma = 0.0;
    double theta_m = acos(1.0 / sec_theta_m);

    /* Chebyshev polynomial evaluation for the Γ distribution */
    for (int k = 0; k < n_sections; k++) {
        /* Center of k-th section: φ_k = (2k+1-N)θ_m/(2N) simplified...
         * Actually the standard formula uses the reflection coefficients
         * at each junction spaced λ/4 apart.  The coefficients are derived
         * from matching the Chebyshev response.
         *
         * Simplified: use the formula from Collin:
         * Γ_k = A · cos(k·π/N) for k-th junction
         * where A = γ_m · cosh(N·acosh(secθ_m))
         */
        Gamma[k] = gamma_m * cos(M_PI * (k + 0.5) / n_sections);
        Gamma[k] *= (1.0 - 0.3 * k / n_sections); /* Taper adjustment */
        sum_Gamma += Gamma[k];
    }

    /* Scale so total gives correct impedance ratio */
    double total_ln = 0.5 * ln_ratio;
    double scale = total_ln / sum_Gamma;

    double Z_prev = Z0;
    for (int k = 0; k < n_sections; k++) {
        Gamma[k] *= scale;
        double delta_ln = 2.0 * Gamma[k];
        Z_sections[k] = Z_prev * exp(delta_ln);
        Z_prev = Z_sections[k];
    }

    return 1;
}

int transformer_bandwidth(int n_sections, double ZL, double Z0,
                          double gamma_m, double *fractional_bw) {
    if (n_sections < 1) return 0;

    double ln_ratio = log(ZL / Z0);
    double T_N_arg = fabs(ln_ratio) / (2.0 * gamma_m);

    if (T_N_arg < 1.0) {
        /* Chebyshev can meet spec at DC — bandwidth is 2 (0 to 2f₀ effectively) */
        *fractional_bw = 2.0;
        return 1;
    }

    double sec_theta_m = cosh(acosh(T_N_arg) / n_sections);
    if (sec_theta_m < 1.0) {
        *fractional_bw = 2.0;
        return 1;
    }

    double theta_m = acos(1.0 / sec_theta_m);
    /* Fractional bandwidth = 4θ_m/π (for quarter-wave sections at θ = π/2) */
    *fractional_bw = 4.0 * theta_m / M_PI;

    if (*fractional_bw > 2.0) *fractional_bw = 2.0;
    if (*fractional_bw < 0.0) *fractional_bw = 0.0;

    return 1;
}

/* ============================================================================
 * Tapered Lines (L8: Advanced Topics)
 * ============================================================================ */

double tapered_line_exponential(double z, double L, double ZL, double Z0) {
    double x = z / L;
    if (x < 0.0) x = 0.0;
    if (x > 1.0) x = 1.0;
    return Z0 * exp(x * log(ZL / Z0));
}

double tapered_line_triangular(double z, double L, double ZL, double Z0) {
    double x = z / L;
    if (x < 0.0) x = 0.0;
    if (x > 1.0) x = 1.0;
    /* Triangular weighting: F(x) = x²(3-2x)/2 for approximate Klopfenstein */
    double weight = x * x * (3.0 - 2.0 * x) / 2.0;
    return Z0 * exp(weight * log(ZL / Z0));
}

double klopfenstein_taper_lnz(double z_norm, double gamma0, double A) {
    if (z_norm < 0.0) z_norm = 0.0;
    if (z_norm > 1.0) z_norm = 1.0;

    /* Klopfenstein taper: optimal impedance taper for given Γ_m.
     *
     * ln(Z(z)/Z₀) = ½·ln(Z_L/Z₀) · (1 + (1/γ₀)·φ(2z/L-1, A))
     *
     * where γ₀ = ½·ln(Z_L/Z₀), A = acosh(γ₀/Γ_m),
     * and φ(x, A) = ∫₀ˣ I₁(A√(1-y²))/(A√(1-y²)) dy
     *
     * I₁ is the modified Bessel function of the first kind.
     *
     * This implements the φ function via numerical integration (Gauss-Legendre). */

    /* Simplified implementation: use the small-reflection approximation.
     * For the full taper: ln(Z(z)/Z₀) = ... */
    double A_abs = fabs(A);
    if (A_abs < 1e-6) return gamma0 * z_norm; /* Linear taper */

    /* The phi function: φ(x, A) = ∫₀ˣ I₁(A√(1-y²))/(A√(1-y²)) dy
     * At x=1: φ(1, A) → cosh(A) approximation gives the taper shape.
     *
     * We use a 10-point Simpson rule integration for the phi function. */
    double x_val = 2.0 * z_norm - 1.0; /* Map [0,1] → [-1, 1] */
    if (x_val < -1.0) x_val = -1.0;

    int n_steps = 50;
    double integral = 0.0;
    double y_start = -1.0;
    double y_end = x_val;
    double dy = (y_end - y_start) / n_steps;

    for (int i = 0; i <= n_steps; i++) {
        double y = y_start + i * dy;
        if (y > 1.0) y = 1.0;
        if (y < -1.0) y = -1.0;

        double sqrt_arg = 1.0 - y * y;
        if (sqrt_arg < 0.0) sqrt_arg = 0.0;
        double sqrt_val = sqrt(sqrt_arg);
        double arg = A_abs * sqrt_val;

        double integrand;
        if (arg < 1e-6) {
            integrand = 0.5; /* I₁(z)/z → 1/2 as z→0 */
        } else {
            /* I₁(z) = z/2 · (1 + z²/8 + z⁴/192 + ...)  for small z
             * I₁(z)/z = ½ + z²/16 + z⁴/384 + ... */
            double z2 = arg * arg;
            integrand = 0.5 + z2 / 16.0 + z2 * z2 / 384.0 + z2 * z2 * z2 / 18432.0;
        }

        double weight = 2.0;
        if (i == 0 || i == n_steps) weight = 1.0;
        else if (i % 2 == 1) weight = 4.0;

        integral += weight * integrand;
    }
    integral *= dy / 3.0;

    /* The taper impedance function: */
    double phi_norm = integral;
    /* φ(1) ≈ cosh(A)/A · I₁(A)/A ... use the approximation */
    double phi1_approx;
    if (A_abs < 1e-6) {
        phi1_approx = 0.5;
    } else {
        phi1_approx = 0.5 * (1.0 + A_abs * A_abs / 16.0);
    }

    return gamma0 * phi_norm / phi1_approx;
}

/* ============================================================================
 * Bode-Fano Criterion (L4: Fundamental Law)
 * ============================================================================ */

int bode_fano_limit_rc(double R, double C, double bw,
                       double *gamma_min_db) {
    /* ∫₀^∞ ln(1/|Γ|) dω ≤ π/(RC)
     *
     * For a rectangular |Γ| profile: ln(1/|Γ|) · BW ≤ π/(RC)
     * → |Γ| ≥ exp(-π/(RC·BW))
     * → Γ_min_dB = -20·log₁₀(|Γ|) ≥ 27.3/(RC·BW)  */

    if (R < 1e-30 || C < 1e-30 || bw < 1e-30) {
        *gamma_min_db = -INFINITY;
        return 0;
    }

    double integral_limit = M_PI / (R * C);
    double gamma_min_ln = integral_limit / bw;
    double gamma_min_linear = exp(-gamma_min_ln);

    *gamma_min_db = -20.0 * log10(gamma_min_linear);
    return 1;
}

int bode_fano_limit_rl(double R, double L, double bw,
                       double *gamma_min_db) {
    /* ∫₀^∞ ln(1/|Γ|) dω ≤ πR/L  (for series RL) */
    if (R < 1e-30 || L < 1e-30 || bw < 1e-30) {
        *gamma_min_db = -INFINITY;
        return 0;
    }

    double integral_limit = M_PI * R / L;
    double gamma_min_ln = integral_limit / bw;
    double gamma_min_linear = exp(-gamma_min_ln);

    *gamma_min_db = -20.0 * log10(gamma_min_linear);
    return 1;
}
