/**
 * @file power_divider.c
 * @brief Power divider, directional coupler, and hybrid implementations
 *
 * Implements the design procedures for the most common microwave power
 * distribution/combining components.  These are essential building blocks
 * in RF front-ends, antenna arrays, and measurement systems.
 *
 * Wilkinson divider: in-phase power split with isolation
 * Branch-line coupler: quadrature (90°) hybrid
 * Rat-race coupler: 180° hybrid
 *
 * All designs are based on even-odd mode decomposition, the single most
 * powerful technique for analyzing symmetric microwave structures.
 *
 * References:
 *   - E. J. Wilkinson, "An N-Way Hybrid Power Divider," IRE T-MTT, 1960.
 *   - D. M. Pozar, "Microwave Engineering," Ch. 7, Wiley, 2012.
 */

#include <math.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include "../include/power_divider.h"

/* ============================================================================
 * Wilkinson Power Divider (L5: Algorithm)
 * ============================================================================ */

int wilkinson_divider_design(double fc, double Z0, double er,
                              double *Z_branch, double *R_iso,
                              double *length) {
    if (fc < 1e3 || Z0 < 1.0 || er < 1.0) return 0;

    /* Quarter-wave branch impedance: √2·Z₀ */
    *Z_branch = sqrt(2.0) * Z0;

    /* Isolation resistor: 2Z₀ */
    *R_iso = 2.0 * Z0;

    /* λ/4 physical length */
    double lambda_g = MICROWAVE_C0 / (fc * sqrt(er));
    *length = lambda_g / 4.0;

    return 1;
}

s_matrix_t *wilkinson_ideal_s_matrix(double Z0) {
    s_matrix_t *s = s_matrix_alloc(3, Z0);
    if (!s) return NULL;

    /* At f₀, the ideal Wilkinson S-matrix is:
     * S = [  0         -j/√2    -j/√2 ]
     *     [ -j/√2       0         0   ]
     *     [ -j/√2       0         0   ]
     *
     * This means: input matched, outputs isolated from each other,
     * equal -3 dB power split with -90° phase shift. */

    complex_double zero = cmplx(0.0, 0.0);
    complex_double j_over_sqrt2 = cmplx(0.0, -1.0 / sqrt(2.0));

    /* All diagonal elements = 0 (matched) */
    s_matrix_set(s, 1, 1, zero);
    s_matrix_set(s, 2, 2, zero);
    s_matrix_set(s, 3, 3, zero);

    /* S₂₁ = S₁₂ = -j/√2 */
    s_matrix_set(s, 2, 1, j_over_sqrt2);
    s_matrix_set(s, 1, 2, j_over_sqrt2);

    /* S₃₁ = S₁₃ = -j/√2 */
    s_matrix_set(s, 3, 1, j_over_sqrt2);
    s_matrix_set(s, 1, 3, j_over_sqrt2);

    /* S₂₃ = S₃₂ = 0 (isolated) */
    s_matrix_set(s, 2, 3, zero);
    s_matrix_set(s, 3, 2, zero);

    return s;
}

void wilkinson_frequency_response(double fc, double f, double Z0,
                                   s_params_2port_t *result) {
    double theta = (M_PI / 2.0) * (f / fc); /* Electrical length at freq f */
    double Z_branch = sqrt(2.0) * Z0;
    double R = 2.0 * Z0;

    /* Even-mode analysis at frequency f:
     * Γ_e = (Z_branch/Z₀·...)/(...)
     * Full S-parameters from even-odd superposition. */

    complex_double j_tan = cmplx(0.0, tan(theta));

    /* Even-mode half-circuit impedance at port 1 */
    complex_double Z_even = cmplx_div(
        cmplx_mul(cmplx(Z_branch, 0.0),
                  cmplx_add(cmplx(R * 2.0, 0.0),
                           cmplx_mul(cmplx(0.0, Z_branch), j_tan))),
        cmplx_add(cmplx(Z_branch, 0.0),
                  cmplx_mul(cmplx(0.0, R * 2.0), j_tan)));

    /* Simplified: the reflection and transmission degrade as f moves from f₀.
     *
     * S₁₁ ≈ 0 (matched at center, slightly mismatched off-center)
     * S₂₁ ≈ -j/√2 · cos(θ) magnitude decrease
     * S₂₃ ≈ 0 (isolation depends on resistor)
     *
     * Full formula from Collin: */

    double cos_t = cos(theta);
    double sin_t = sin(theta);

    /* Input match: S₁₁ = (√2·cosθ - 1 + j(√2·sinθ - sinθ/cosθ)) / denominator */
    double den_mag_sq = 2.0 * cos_t * cos_t + sin_t * sin_t;
    double s11_re = (sqrt(2.0) * cos_t - 1.0);
    double s11_im = (sqrt(2.0) * sin_t - sin_t / cos_t);

    result->s11 = cmplx(s11_re / sqrt(den_mag_sq + 1.0), s11_im / sqrt(den_mag_sq + 1.0));
    result->s22 = result->s11; /* Symmetric at both output ports */

    /* Transmission: S₂₁ */
    double s21_mag = sqrt(2.0) / sqrt(2.0 + tan(theta) * tan(theta));
    result->s21 = cmplx(0.0, -s21_mag);
    result->s12 = result->s21;

    /* Note: S33 and S23 are 3-port parameters not in this 2-port struct.
     * The full 3-port S-matrix is available via wilkinson_ideal_s_matrix(). */

    result->Z0 = Z0;
    result->freq = f;
}

/* ============================================================================
 * Branch-Line Coupler (L5: Algorithm)
 * ============================================================================ */

int branch_line_coupler_design(double fc, double Z0, double er,
                                double *Z_series, double *Z_shunt,
                                double *length) {
    if (fc < 1e3 || Z0 < 1.0 || er < 1.0) return 0;

    /* All arms are λ/4 at f₀
     * Series arms: Z₀/√2
     * Shunt arms: Z₀/√2  (for 3 dB coupling) */
    *Z_series = Z0 / sqrt(2.0);
    *Z_shunt = Z0 / sqrt(2.0);

    double lambda_g = MICROWAVE_C0 / (fc * sqrt(er));
    *length = lambda_g / 4.0;

    return 1;
}

s_matrix_t *branch_line_ideal_s_matrix(double Z0) {
    s_matrix_t *s = s_matrix_alloc(4, Z0);
    if (!s) return NULL;

    complex_double zero = cmplx(0.0, 0.0);
    complex_double j_sqrt2 = cmplx(0.0, -1.0 / sqrt(2.0));
    complex_double m_sqrt2 = cmplx(-1.0 / sqrt(2.0), 0.0);

    /* Ideal branch-line S-matrix at f₀:
     * S = -1/√2 [ 0   j   1   0 ]
     *            [ j   0   0   1 ]
     *            [ 1   0   0   j ]
     *            [ 0   1   j   0 ]
     *
     * Port assignments: 1=input, 2=through (0°), 3=coupled (-90°), 4=isolated
     */

    /* Diagonal = 0 */
    for (int i = 1; i <= 4; i++) s_matrix_set(s, i, i, zero);

    /* S₂₁ = -j/√2 (through, -90°) */
    s_matrix_set(s, 2, 1, j_sqrt2);
    s_matrix_set(s, 1, 2, j_sqrt2);

    /* S₃₁ = -1/√2 (coupled, -180°) */
    s_matrix_set(s, 3, 1, m_sqrt2);
    s_matrix_set(s, 1, 3, m_sqrt2);

    /* S₄₁ = 0 (isolated) */
    s_matrix_set(s, 4, 1, zero);
    s_matrix_set(s, 1, 4, zero);

    /* S₃₂ = 0 (isolated when input at port 2) */
    s_matrix_set(s, 3, 2, zero);
    s_matrix_set(s, 2, 3, zero);

    /* S₄₂ = -1/√2 */
    s_matrix_set(s, 4, 2, m_sqrt2);
    s_matrix_set(s, 2, 4, m_sqrt2);

    /* S₄₃ = -j/√2 */
    s_matrix_set(s, 4, 3, j_sqrt2);
    s_matrix_set(s, 3, 4, j_sqrt2);

    return s;
}

/* ============================================================================
 * Rat-Race Coupler (L5: Algorithm)
 * ============================================================================ */

int rat_race_coupler_design(double fc, double Z0, double er,
                             double *Z_ring, double *radius,
                             double *arm_length) {
    if (fc < 1e3 || Z0 < 1.0 || er < 1.0) return 0;

    /* Ring impedance: √2·Z₀ */
    *Z_ring = sqrt(2.0) * Z0;

    /* Ring circumference = 1.5λ */
    double lambda_g = MICROWAVE_C0 / (fc * sqrt(er));
    double circumference = 1.5 * lambda_g;
    *radius = circumference / (2.0 * M_PI);

    /* Port spacing = λ/4 */
    *arm_length = lambda_g / 4.0;

    return 1;
}

/* ============================================================================
 * Directional Coupler Analysis (L1: Definitions → L5: Methods)
 * ============================================================================ */

int coupler_analyze(const s_matrix_t *s, coupler_params_t *params) {
    if (!s || s->n_ports != 4) return 0;

    /* Port assignments: 1=input, 2=through, 3=coupled, 4=isolated */

    /* Coupling: C = -20·log₁₀(|S₃₁|) */
    double s31_mag = cmplx_mag(s_matrix_get(s, 3, 1));
    params->coupling_db = (s31_mag > 1e-15) ? -20.0 * log10(s31_mag) : INFINITY;

    /* Directivity: D = 20·log₁₀(|S₃₁|/|S₄₁|) */
    double s41_mag = cmplx_mag(s_matrix_get(s, 4, 1));
    if (s41_mag > 1e-15 && s31_mag > 1e-15) {
        params->directivity_db = 20.0 * log10(s31_mag / s41_mag);
    } else {
        params->directivity_db = INFINITY;
    }

    /* Isolation: I = -20·log₁₀(|S₄₁|) */
    params->isolation_db = (s41_mag > 1e-15) ? -20.0 * log10(s41_mag) : INFINITY;

    /* Insertion loss: IL = -20·log₁₀(|S₂₁|) */
    double s21_mag = cmplx_mag(s_matrix_get(s, 2, 1));
    params->insertion_loss_db = (s21_mag > 1e-15) ? -20.0 * log10(s21_mag) : INFINITY;

    /* Return loss */
    double s11_mag = cmplx_mag(s_matrix_get(s, 1, 1));
    params->return_loss_db = return_loss_db(s11_mag);

    return 1;
}

/* ============================================================================
 * Coupled Line Coupler (L2: Core Concepts)
 * ============================================================================ */

double coupled_line_coupling_db(double Z0e, double Z0o) {
    if (Z0e < Z0o) {
        double tmp = Z0e; Z0e = Z0o; Z0o = tmp;
    }
    double C_linear = (Z0e - Z0o) / (Z0e + Z0o);
    if (C_linear < 1e-15) return -INFINITY;
    return 20.0 * log10(C_linear);
}

int coupled_line_z_from_coupling(double coupling_db, double Z0,
                                  double *Z0e, double *Z0o) {
    if (coupling_db > -0.1) return 0; /* Cannot have gain in passive coupler */

    double C_linear = pow(10.0, coupling_db / 20.0);
    /* C = (Z₀e - Z₀o)/(Z₀e + Z₀o)
     * Also: Z₀e·Z₀o = Z₀²  (for matched condition)
     *
     * Solving: Z₀e = Z₀·√((1+C)/(1-C))
     *         Z₀o = Z₀·√((1-C)/(1+C)) */

    double ratio = (1.0 + C_linear) / (1.0 - C_linear);
    if (ratio < 0.0) return 0;

    *Z0e = Z0 * sqrt(ratio);
    *Z0o = Z0 * sqrt(1.0 / ratio);

    if (*Z0e > 500.0 || *Z0o < 5.0) return 0; /* Not physically realizable */

    return 1;
}

/* ============================================================================
 * Even-Odd Mode Analysis (L2: Core Concepts)
 * ============================================================================ */

void even_odd_superposition(const complex_double s_even[4],
                             const complex_double s_odd[4],
                             complex_double s_full[16]) {
    /* For a symmetric 4-port, the S-parameters are:
     *
     * S₁₁ = S₂₂ = S₃₃ = S₄₄ = (Γ_e + Γ_o)/2
     * S₂₁ = S₁₂ = S₄₃ = S₃₄ = (Γ_e - Γ_o)/2
     * S₃₁ = S₁₃ = S₄₂ = S₂₄ = (T_e - T_o)/2
     * S₄₁ = S₁₄ = S₃₂ = S₂₃ = (T_e + T_o)/2
     *
     * where s_even = [Γ_e, T_e, T_e, Γ_e] (diagonal, transmission)
     *       s_odd  = [Γ_o, T_o, T_o, Γ_o]
     */

    /* Even-mode parameters */
    complex_double Ge = s_even[0]; /* Γ_e = S₁₁(even) = S₂₂(even) */
    complex_double Te = s_even[1]; /* T_e = S₂₁(even) = S₁₂(even) */

    /* Odd-mode parameters */
    complex_double Go = s_odd[0];
    complex_double To = s_odd[1];

    complex_double half = cmplx(0.5, 0.0);

    /* Fill 16 elements (row-major, flattened 4×4) */
    /* Row 1 */
    s_full[0]  = cmplx_mul(half, cmplx_add(Ge, Go));  /* S₁₁ */
    s_full[1]  = cmplx_mul(half, cmplx_sub(Ge, Go));  /* S₁₂ */
    s_full[2]  = cmplx_mul(half, cmplx_sub(Te, To));  /* S₁₃ */
    s_full[3]  = cmplx_mul(half, cmplx_add(Te, To));  /* S₁₄ */

    /* Row 2 */
    s_full[4]  = s_full[1];                            /* S₂₁ */
    s_full[5]  = s_full[0];                            /* S₂₂ */
    s_full[6]  = s_full[3];                            /* S₂₃ */
    s_full[7]  = s_full[2];                            /* S₂₄ */

    /* Row 3 */
    s_full[8]  = s_full[2];                            /* S₃₁ */
    s_full[9]  = s_full[3];                            /* S₃₂ */
    s_full[10] = s_full[0];                            /* S₃₃ */
    s_full[11] = s_full[1];                            /* S₃₄ */

    /* Row 4 */
    s_full[12] = s_full[3];                            /* S₄₁ */
    s_full[13] = s_full[2];                            /* S₄₂ */
    s_full[14] = s_full[1];                            /* S₄₃ */
    s_full[15] = s_full[0];                            /* S₄₄ */
}

complex_double even_mode_reflection(double Z0e, double Z0, double theta) {
    /* Even-mode reflection coefficient for coupled lines
     * Γ_e = (Z_in^e - Z₀) / (Z_in^e + Z₀)
     * where Z_in^e = Z₀e · (Z₀ + j·Z₀e·tanθ) / (Z₀e + j·Z₀·tanθ) */

    double tan_t = tan(theta);
    double Z0e2 = Z0e * Z0e;
    double Z02 = Z0 * Z0;

    double num_re = Z0e * Z0 * (1.0 + tan_t * tan_t);
    double num_im = Z0e2 * tan_t - Z0 * Z0 * tan_t;
    double den = Z0e2 + Z02 * tan_t * tan_t;

    complex_double Zin = cmplx(num_re / den, num_im / den);
    /* Actually Zin is Z_in^e in Ohms already, let me redo:
     * Z_in^e = Z₀e · (Z₀ + j·Z₀e·tanθ) / (Z₀e + j·Z₀·tanθ) */

    complex_double Zin_e = cmplx_div(
        cmplx_mul(cmplx(Z0e, 0.0),
                  cmplx_add(cmplx(Z0, 0.0), cmplx(0.0, Z0e * tan_t))),
        cmplx_add(cmplx(Z0e, 0.0), cmplx(0.0, Z0 * tan_t)));

    return cmplx_div(cmplx_sub(Zin_e, cmplx(Z0, 0.0)),
                     cmplx_add(Zin_e, cmplx(Z0, 0.0)));
}

complex_double odd_mode_reflection(double Z0o, double Z0, double theta) {
    /* Same form as even mode with Z₀o replacing Z₀e */
    double tan_t = tan(theta);
    complex_double Zin_o = cmplx_div(
        cmplx_mul(cmplx(Z0o, 0.0),
                  cmplx_add(cmplx(Z0, 0.0), cmplx(0.0, Z0o * tan_t))),
        cmplx_add(cmplx(Z0o, 0.0), cmplx(0.0, Z0 * tan_t)));

    return cmplx_div(cmplx_sub(Zin_o, cmplx(Z0, 0.0)),
                     cmplx_add(Zin_o, cmplx(Z0, 0.0)));
}
