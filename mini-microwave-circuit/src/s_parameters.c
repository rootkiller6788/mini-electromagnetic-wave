/**
 * @file s_parameters.c
 * @brief S-Parameter matrix implementation: creation, conversion, analysis
 *
 * Implements the scattering matrix formalism for N-port and 2-port
 * microwave networks.  The S-matrix is the most natural description
 * at microwave frequencies because it uses matched (traveling wave)
 * terminations instead of idealized open/short circuits.
 *
 * All matrix conversions follow the standard formulas from:
 *   - D. M. Pozar, "Microwave Engineering," 4th Ed., Ch. 4, Wiley, 2012.
 *   - K. Kurokawa, "Power Waves and the Scattering Matrix," IEEE T-MTT, 1965.
 */

#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include "../include/s_parameters.h"

/* ============================================================================
 * S-Matrix Memory Management
 * ============================================================================ */

s_matrix_t *s_matrix_alloc(int n_ports, double Z0) {
    if (n_ports < 1) return NULL;
    s_matrix_t *s = (s_matrix_t *)malloc(sizeof(s_matrix_t));
    if (!s) return NULL;
    s->n_ports = n_ports;
    s->Z0 = Z0;
    s->data = (complex_double *)calloc((size_t)(n_ports * n_ports),
                                        sizeof(complex_double));
    if (!s->data) {
        free(s);
        return NULL;
    }
    return s;
}

void s_matrix_free(s_matrix_t *s) {
    if (s) {
        free(s->data);
        free(s);
    }
}

void s_matrix_set(s_matrix_t *s, int i, int j, complex_double value) {
    if (!s || i < 1 || i > s->n_ports || j < 1 || j > s->n_ports) return;
    s->data[(i - 1) * s->n_ports + (j - 1)] = value;
}

complex_double s_matrix_get(const s_matrix_t *s, int i, int j) {
    if (!s || i < 1 || i > s->n_ports || j < 1 || j > s->n_ports)
        return cmplx(0.0, 0.0);
    return s->data[(i - 1) * s->n_ports + (j - 1)];
}

s_matrix_t *s_matrix_copy(const s_matrix_t *src) {
    if (!src) return NULL;
    s_matrix_t *dst = s_matrix_alloc(src->n_ports, src->Z0);
    if (!dst) return NULL;
    memcpy(dst->data, src->data,
           (size_t)(src->n_ports * src->n_ports) * sizeof(complex_double));
    return dst;
}

/* ============================================================================
 * S ↔ Z Conversion (L3: Mathematical Structures)
 * ============================================================================ */

z_matrix_2port_t s_to_z_2port(const s_params_2port_t *s) {
    z_matrix_2port_t z;
    double Z0 = s->Z0;

    /* Denominator: D = (1-S₁₁)(1-S₂₂) - S₁₂·S₂₁ */
    complex_double one = cmplx(1.0, 0.0);
    complex_double d1 = cmplx_sub(one, s->s11);
    complex_double d2 = cmplx_sub(one, s->s22);
    complex_double prod = cmplx_mul(s->s12, s->s21);
    complex_double D = cmplx_sub(cmplx_mul(d1, d2), prod);

    double D_mag = cmplx_mag(D);
    if (D_mag < 1e-30) {
        /* Degenerate case: return infinite impedance */
        z.z11 = cmplx(INFINITY, 0.0);
        z.z12 = cmplx(INFINITY, 0.0);
        z.z21 = cmplx(INFINITY, 0.0);
        z.z22 = cmplx(INFINITY, 0.0);
        return z;
    }

    complex_double two = cmplx(2.0, 0.0);
    complex_double Z0c = cmplx(Z0, 0.0);

    /* Z₁₁ = Z₀[(1+S₁₁)(1-S₂₂) + S₁₂·S₂₁] / D */
    complex_double num11 = cmplx_add(cmplx_mul(cmplx_add(one, s->s11), d2), prod);
    z.z11 = cmplx_mul(Z0c, cmplx_div(num11, D));

    /* Z₁₂ = Z₀[2S₁₂] / D */
    complex_double num12 = cmplx_mul(two, s->s12);
    z.z12 = cmplx_mul(Z0c, cmplx_div(num12, D));

    /* Z₂₁ = Z₀[2S₂₁] / D */
    complex_double num21 = cmplx_mul(two, s->s21);
    z.z21 = cmplx_mul(Z0c, cmplx_div(num21, D));

    /* Z₂₂ = Z₀[(1-S₁₁)(1+S₂₂) + S₁₂·S₂₁] / D */
    complex_double num22 = cmplx_add(cmplx_mul(d1, cmplx_add(one, s->s22)), prod);
    z.z22 = cmplx_mul(Z0c, cmplx_div(num22, D));

    return z;
}

s_params_2port_t z_to_s_2port(const z_matrix_2port_t *z, double Z0) {
    s_params_2port_t s;
    complex_double Z0c = cmplx(Z0, 0.0);

    /* Normalized z: z_n = Z/Z₀ */
    complex_double z11n = cmplx_div(z->z11, Z0c);
    complex_double z12n = cmplx_div(z->z12, Z0c);
    complex_double z21n = cmplx_div(z->z21, Z0c);
    complex_double z22n = cmplx_div(z->z22, Z0c);

    complex_double one = cmplx(1.0, 0.0);
    complex_double D = cmplx_sub(
        cmplx_mul(cmplx_add(z11n, one), cmplx_add(z22n, one)),
        cmplx_mul(z12n, z21n));

    double D_mag = cmplx_mag(D);
    if (D_mag < 1e-30) {
        s.s11 = cmplx(1.0, 0.0);
        s.s12 = cmplx(0.0, 0.0);
        s.s21 = cmplx(0.0, 0.0);
        s.s22 = cmplx(1.0, 0.0);
        s.Z0 = Z0; s.freq = 0.0;
        return s;
    }

    /* S₁₁ = ((z₁₁-1)(z₂₂+1) - z₁₂·z₂₁) / D */
    s.s11 = cmplx_div(
        cmplx_sub(cmplx_mul(cmplx_sub(z11n, one), cmplx_add(z22n, one)),
                 cmplx_mul(z12n, z21n)), D);

    /* S₁₂ = 2z₁₂ / D */
    s.s12 = cmplx_div(cmplx_mul(cmplx(2.0, 0.0), z12n), D);

    /* S₂₁ = 2z₂₁ / D */
    s.s21 = cmplx_div(cmplx_mul(cmplx(2.0, 0.0), z21n), D);

    /* S₂₂ = ((z₁₁+1)(z₂₂-1) - z₁₂·z₂₁) / D */
    s.s22 = cmplx_div(
        cmplx_sub(cmplx_mul(cmplx_add(z11n, one), cmplx_sub(z22n, one)),
                 cmplx_mul(z12n, z21n)), D);

    s.Z0 = Z0;
    s.freq = 0.0;
    return s;
}

/* ============================================================================
 * S ↔ Y Conversion (L3: Mathematical Structures)
 * ============================================================================ */

y_matrix_2port_t s_to_y_2port(const s_params_2port_t *s, double Z0) {
    y_matrix_2port_t y;
    double Y0 = 1.0 / Z0;
    complex_double one = cmplx(1.0, 0.0);

    /* D = (1+S₁₁)(1+S₂₂) - S₁₂·S₂₁ */
    complex_double D = cmplx_sub(
        cmplx_mul(cmplx_add(one, s->s11), cmplx_add(one, s->s22)),
        cmplx_mul(s->s12, s->s21));

    double D_mag = cmplx_mag(D);
    complex_double Y0c = cmplx(Y0, 0.0);

    if (D_mag < 1e-30) {
        y.y11 = cmplx(INFINITY, 0.0); y.y12 = cmplx(INFINITY, 0.0);
        y.y21 = cmplx(INFINITY, 0.0); y.y22 = cmplx(INFINITY, 0.0);
        return y;
    }

    /* Y₁₁ = Y₀[(1-S₁₁)(1+S₂₂) + S₁₂·S₂₁] / D */
    complex_double num11 = cmplx_add(
        cmplx_mul(cmplx_sub(one, s->s11), cmplx_add(one, s->s22)),
        cmplx_mul(s->s12, s->s21));
    y.y11 = cmplx_mul(Y0c, cmplx_div(num11, D));

    /* Y₁₂ = Y₀[-2S₁₂] / D */
    y.y12 = cmplx_mul(Y0c, cmplx_div(cmplx_mul(cmplx(-2.0, 0.0), s->s12), D));

    /* Y₂₁ = Y₀[-2S₂₁] / D */
    y.y21 = cmplx_mul(Y0c, cmplx_div(cmplx_mul(cmplx(-2.0, 0.0), s->s21), D));

    /* Y₂₂ = Y₀[(1+S₁₁)(1-S₂₂) + S₁₂·S₂₁] / D */
    complex_double num22 = cmplx_add(
        cmplx_mul(cmplx_add(one, s->s11), cmplx_sub(one, s->s22)),
        cmplx_mul(s->s12, s->s21));
    y.y22 = cmplx_mul(Y0c, cmplx_div(num22, D));

    return y;
}

s_params_2port_t y_to_s_2port(const y_matrix_2port_t *y, double Z0) {
    s_params_2port_t s;
    double Z0_inv = 1.0 / Z0; (void)Z0_inv;
    complex_double one = cmplx(1.0, 0.0);

    /* Normalize: y_n = Z₀·Y */
    complex_double y11n = cmplx(Z0 * creal(y->y11), Z0 * cimag(y->y11));
    complex_double y12n = cmplx(Z0 * creal(y->y12), Z0 * cimag(y->y12));
    complex_double y21n = cmplx(Z0 * creal(y->y21), Z0 * cimag(y->y21));
    complex_double y22n = cmplx(Z0 * creal(y->y22), Z0 * cimag(y->y22));

    /* D = (1+y₁₁)(1+y₂₂) - y₁₂·y₂₁ */
    complex_double D = cmplx_sub(
        cmplx_mul(cmplx_add(one, y11n), cmplx_add(one, y22n)),
        cmplx_mul(y12n, y21n));

    double D_mag = cmplx_mag(D);
    if (D_mag < 1e-30) {
        s.s11 = cmplx(-1.0, 0.0); s.s12 = cmplx(0.0, 0.0);
        s.s21 = cmplx(0.0, 0.0);  s.s22 = cmplx(-1.0, 0.0);
        s.Z0 = Z0; s.freq = 0.0;
        return s;
    }

    /* S₁₁ = ((1-y₁₁)(1+y₂₂) + y₁₂·y₂₁) / D */
    s.s11 = cmplx_div(
        cmplx_add(cmplx_mul(cmplx_sub(one, y11n), cmplx_add(one, y22n)),
                 cmplx_mul(y12n, y21n)), D);

    /* S₁₂ = -2y₁₂ / D */
    s.s12 = cmplx_div(cmplx_mul(cmplx(-2.0, 0.0), y12n), D);

    /* S₂₁ = -2y₂₁ / D */
    s.s21 = cmplx_div(cmplx_mul(cmplx(-2.0, 0.0), y21n), D);

    /* S₂₂ = ((1+y₁₁)(1-y₂₂) + y₁₂·y₂₁) / D */
    s.s22 = cmplx_div(
        cmplx_add(cmplx_mul(cmplx_add(one, y11n), cmplx_sub(one, y22n)),
                 cmplx_mul(y12n, y21n)), D);

    s.Z0 = Z0;
    s.freq = 0.0;
    return s;
}

/* ============================================================================
 * S ↔ T (Wave Cascading Matrix) Conversion (L3)
 * ============================================================================ */

abcd_matrix_t s_to_t_matrix(const s_params_2port_t *s) {
    abcd_matrix_t T;
    double s21_mag = cmplx_mag(s->s21);

    if (s21_mag < 1e-30) {
        /* Unilateral or zero transmission: T is singular */
        T.A = cmplx(INFINITY, 0.0);
        T.B = cmplx(0.0, 0.0);
        T.C = cmplx(0.0, 0.0);
        T.D = cmplx(INFINITY, 0.0);
        return T;
    }

    complex_double inv_s21 = cmplx_div(cmplx(1.0, 0.0), s->s21);

    /* T₁₁ = 1/S₂₁ */
    T.A = inv_s21;

    /* T₁₂ = -S₂₂/S₂₁ */
    T.B = cmplx_mul(cmplx(-1.0, 0.0), cmplx_div(s->s22, s->s21));

    /* T₂₁ = S₁₁/S₂₁ */
    T.C = cmplx_div(s->s11, s->s21);

    /* T₂₂ = (S₁₂·S₂₁ - S₁₁·S₂₂)/S₂₁ = -Δ/S₂₁ */
    complex_double delta = cmplx_sub(cmplx_mul(s->s12, s->s21),
                                      cmplx_mul(s->s11, s->s22));
    T.D = cmplx_mul(cmplx(-1.0, 0.0), cmplx_div(delta, s->s21));

    return T;
}

s_params_2port_t t_to_s_matrix(const abcd_matrix_t *t, double Z0) {
    s_params_2port_t s;
    double A_mag = cmplx_mag(t->A);

    if (A_mag < 1e-30) {
        s.s11 = cmplx(0.0, 0.0); s.s12 = cmplx(0.0, 0.0);
        s.s21 = cmplx(0.0, 0.0); s.s22 = cmplx(0.0, 0.0);
        s.Z0 = Z0; s.freq = 0.0;
        return s;
    }

    /* S₁₁ = T₂₁/T₁₁,  S₂₁ = 1/T₁₁ */
    s.s11 = cmplx_div(t->C, t->A);
    s.s21 = cmplx_div(cmplx(1.0, 0.0), t->A);

    /* S₂₂ = -T₁₂/T₁₁ */
    s.s22 = cmplx_mul(cmplx(-1.0, 0.0), cmplx_div(t->B, t->A));

    /* S₁₂ = (T₁₁·T₂₂ - T₁₂·T₂₁)/T₁₁ = Δ_T/T₁₁ */
    complex_double delta_T = cmplx_sub(cmplx_mul(t->A, t->D),
                                        cmplx_mul(t->B, t->C));
    s.s12 = cmplx_div(delta_T, t->A);

    s.Z0 = Z0;
    s.freq = 0.0;
    return s;
}

/* ============================================================================
 * Network Cascade (L5: Algorithm — T-matrix multiplication)
 * ============================================================================ */

s_params_2port_t s_cascade_2port(const s_params_2port_t *s1,
                                  const s_params_2port_t *s2) {
    /* Convert both to T-matrices */
    abcd_matrix_t T1 = s_to_t_matrix(s1);
    abcd_matrix_t T2 = s_to_t_matrix(s2);

    /* Multiply: T = T1 · T2 */
    abcd_matrix_t T;
    T.A = cmplx_add(cmplx_mul(T1.A, T2.A), cmplx_mul(T1.B, T2.C));
    T.B = cmplx_add(cmplx_mul(T1.A, T2.B), cmplx_mul(T1.B, T2.D));
    T.C = cmplx_add(cmplx_mul(T1.C, T2.A), cmplx_mul(T1.D, T2.C));
    T.D = cmplx_add(cmplx_mul(T1.C, T2.B), cmplx_mul(T1.D, T2.D));

    /* Convert back to S-parameters */
    /* Use Z0 from the first stage */
    return t_to_s_matrix(&T, s1->Z0);
}

/* ============================================================================
 * S ↔ ABCD (Voltage-Current Cascade Matrix) Conversion (L3)
 * ============================================================================ */

abcd_matrix_t s_to_abcd(const s_params_2port_t *s) {
    abcd_matrix_t abcd;
    double Z0 = s->Z0;
    complex_double two = cmplx(2.0, 0.0);
    complex_double one = cmplx(1.0, 0.0);
    complex_double Z0c = cmplx(Z0, 0.0);

    double s21_mag = cmplx_mag(s->s21);
    if (s21_mag < 1e-30) {
        abcd.A = cmplx(INFINITY, 0.0); abcd.B = cmplx(INFINITY, 0.0);
        abcd.C = cmplx(INFINITY, 0.0); abcd.D = cmplx(INFINITY, 0.0);
        return abcd;
    }

    complex_double two_s21 = cmplx_mul(two, s->s21);
    complex_double inv_2s21 = cmplx_div(one, two_s21);

    /* A = ((1+S₁₁)(1-S₂₂) + S₁₂S₂₁) / (2S₂₁) */
    abcd.A = cmplx_mul(
        cmplx_add(cmplx_mul(cmplx_add(one, s->s11), cmplx_sub(one, s->s22)),
                 cmplx_mul(s->s12, s->s21)), inv_2s21);

    /* B = Z₀((1+S₁₁)(1+S₂₂) - S₁₂S₂₁) / (2S₂₁) */
    abcd.B = cmplx_mul(Z0c, cmplx_mul(
        cmplx_sub(cmplx_mul(cmplx_add(one, s->s11), cmplx_add(one, s->s22)),
                 cmplx_mul(s->s12, s->s21)), inv_2s21));

    /* C = 1/Z₀((1-S₁₁)(1-S₂₂) - S₁₂S₂₁) / (2S₂₁) */
    complex_double invZ0 = cmplx(1.0 / Z0, 0.0);
    abcd.C = cmplx_mul(invZ0, cmplx_mul(
        cmplx_sub(cmplx_mul(cmplx_sub(one, s->s11), cmplx_sub(one, s->s22)),
                 cmplx_mul(s->s12, s->s21)), inv_2s21));

    /* D = ((1-S₁₁)(1+S₂₂) + S₁₂S₂₁) / (2S₂₁) */
    abcd.D = cmplx_mul(
        cmplx_add(cmplx_mul(cmplx_sub(one, s->s11), cmplx_add(one, s->s22)),
                 cmplx_mul(s->s12, s->s21)), inv_2s21);

    return abcd;
}

s_params_2port_t abcd_to_s(const abcd_matrix_t *abcd, double Z0) {
    s_params_2port_t s;
    complex_double Z0c = cmplx(Z0, 0.0);
    complex_double Y0c = cmplx(1.0 / Z0, 0.0); (void)Y0c;

    /* Denominator: A + B/Z₀ + C·Z₀ + D */
    complex_double denom = cmplx_add(
        cmplx_add(abcd->A, cmplx_div(abcd->B, Z0c)),
        cmplx_add(cmplx_mul(abcd->C, Z0c), abcd->D));

    double denom_mag = cmplx_mag(denom);
    if (denom_mag < 1e-30) {
        s.s11 = cmplx(0.0, 0.0); s.s12 = cmplx(0.0, 0.0);
        s.s21 = cmplx(0.0, 0.0); s.s22 = cmplx(0.0, 0.0);
        s.Z0 = Z0; s.freq = 0.0;
        return s;
    }

    complex_double inv_denom = cmplx_div(cmplx(1.0, 0.0), denom);
    complex_double two = cmplx(2.0, 0.0);

    /* S₁₁ = (A + B/Z₀ - C·Z₀ - D) / denom */
    s.s11 = cmplx_mul(
        cmplx_sub(cmplx_add(abcd->A, cmplx_div(abcd->B, Z0c)),
                 cmplx_add(cmplx_mul(abcd->C, Z0c), abcd->D)), inv_denom);

    /* S₁₂ = 2(AD - BC) / denom */
    complex_double det_abcd = cmplx_sub(cmplx_mul(abcd->A, abcd->D),
                                         cmplx_mul(abcd->B, abcd->C));
    s.s12 = cmplx_mul(cmplx_mul(two, det_abcd), inv_denom);

    /* S₂₁ = 2 / denom */
    s.s21 = cmplx_mul(two, inv_denom);

    /* S₂₂ = (-A + B/Z₀ - C·Z₀ + D) / denom */
    s.s22 = cmplx_mul(
        cmplx_add(cmplx_sub(cmplx(0.0, 0.0), abcd->A),
                 cmplx_add(cmplx_div(abcd->B, Z0c),
                          cmplx_sub(abcd->D, cmplx_mul(abcd->C, Z0c)))),
        inv_denom);

    s.Z0 = Z0;
    s.freq = 0.0;
    return s;
}

/* ============================================================================
 * Network Property Tests (L4: Fundamental Laws)
 * ============================================================================ */

int s_is_lossless(const s_params_2port_t *s, double tol) {
    /* Check |S₁₁|² + |S₂₁|² = 1 */
    double s11_mag2 = cmplx_mag(s->s11); s11_mag2 *= s11_mag2;
    double s21_mag2 = cmplx_mag(s->s21); s21_mag2 *= s21_mag2;
    if (fabs(s11_mag2 + s21_mag2 - 1.0) > tol) return 0;

    /* Check |S₁₂|² + |S₂₂|² = 1 */
    double s12_mag2 = cmplx_mag(s->s12); s12_mag2 *= s12_mag2;
    double s22_mag2 = cmplx_mag(s->s22); s22_mag2 *= s22_mag2;
    if (fabs(s12_mag2 + s22_mag2 - 1.0) > tol) return 0;

    /* Check S₁₁·S₁₂* + S₂₁·S₂₂* = 0 (orthogonality) */
    complex_double prod = cmplx_add(cmplx_mul(s->s11, cmplx_conj(s->s12)),
                                     cmplx_mul(s->s21, cmplx_conj(s->s22)));
    if (cmplx_mag(prod) > tol) return 0;

    return 1;
}

int s_is_reciprocal(const s_params_2port_t *s, double tol) {
    complex_double diff = cmplx_sub(s->s12, s->s21);
    return cmplx_mag(diff) < tol;
}

int s_is_symmetric(const s_params_2port_t *s, double tol) {
    int recip = s_is_reciprocal(s, tol);
    if (!recip) return 0;
    double s11_s22_diff = cmplx_mag(cmplx_sub(s->s11, s->s22));
    return s11_s22_diff < tol;
}

/* ============================================================================
 * Stability Analysis (L1: Definitions → L5: Algorithms)
 * ============================================================================ */

complex_double s_determinant(const s_params_2port_t *s) {
    return cmplx_sub(cmplx_mul(s->s11, s->s22), cmplx_mul(s->s12, s->s21));
}

double rollett_k_factor(const s_params_2port_t *s) {
    double s11_m2 = cmplx_mag(s->s11); s11_m2 *= s11_m2;
    double s22_m2 = cmplx_mag(s->s22); s22_m2 *= s22_m2;
    double s12_s21_m = cmplx_mag(s->s12) * cmplx_mag(s->s21);
    complex_double delta = s_determinant(s);
    double delta_m2 = cmplx_mag(delta); delta_m2 *= delta_m2;

    double numerator = 1.0 - s11_m2 - s22_m2 + delta_m2;
    double denominator = 2.0 * s12_s21_m;

    if (denominator < 1e-30) return INFINITY;

    return numerator / denominator;
}

double mu_stability_factor(const s_params_2port_t *s) {
    double s11_m2 = cmplx_mag(s->s11); s11_m2 *= s11_m2;
    complex_double delta = s_determinant(s);
    complex_double s11_conj = cmplx_conj(s->s11);

    /* |S₂₂ - Δ·S₁₁*| */
    double num1 = cmplx_mag(cmplx_sub(s->s22, cmplx_mul(delta, s11_conj)));
    /* |S₁₂·S₂₁| */
    double num2 = cmplx_mag(s->s12) * cmplx_mag(s->s21);

    double denominator = num1 + num2;
    if (denominator < 1e-30) return 0.0;

    return (1.0 - s11_m2) / denominator;
}

double mu_prime_stability_factor(const s_params_2port_t *s) {
    double s22_m2 = cmplx_mag(s->s22); s22_m2 *= s22_m2;
    complex_double delta = s_determinant(s);
    complex_double s22_conj = cmplx_conj(s->s22);

    double num1 = cmplx_mag(cmplx_sub(s->s11, cmplx_mul(delta, s22_conj)));
    double num2 = cmplx_mag(s->s12) * cmplx_mag(s->s21);

    double denominator = num1 + num2;
    if (denominator < 1e-30) return 0.0;

    return (1.0 - s22_m2) / denominator;
}

stability_class_t s_stability_classify(const s_params_2port_t *s) {
    double K = rollett_k_factor(s);
    double delta_mag = cmplx_mag(s_determinant(s));

    if (K > 1.0 && delta_mag < 1.0) {
        return STABILITY_UNCONDITIONAL;
    } else if (K < -1.0 || delta_mag > 2.0) {
        return STABILITY_UNSTABLE;
    } else {
        return STABILITY_CONDITIONAL;
    }
}

/* ============================================================================
 * Power Gain (L1: Definitions)
 * ============================================================================ */

double transducer_power_gain(const s_params_2port_t *s,
                              complex_double gamma_s,
                              complex_double gamma_l) {
    double s21_m2 = cmplx_mag(s->s21); s21_m2 *= s21_m2;
    double gs_m2 = cmplx_mag(gamma_s); gs_m2 *= gs_m2;
    double gl_m2 = cmplx_mag(gamma_l); gl_m2 *= gl_m2;

    /* Numerator: |S₂₁|² (1-|Γ_S|²)(1-|Γ_L|²) */
    double numerator = s21_m2 * (1.0 - gs_m2) * (1.0 - gl_m2);

    /* Denominator: |(1-S₁₁Γ_S)(1-S₂₂Γ_L) - S₁₂S₂₁Γ_SΓ_L|² */
    complex_double one = cmplx(1.0, 0.0);
    complex_double term1 = cmplx_sub(one, cmplx_mul(s->s11, gamma_s));
    complex_double term2 = cmplx_sub(one, cmplx_mul(s->s22, gamma_l));
    complex_double s12s21_gs_gl = cmplx_mul(
        cmplx_mul(s->s12, s->s21), cmplx_mul(gamma_s, gamma_l));
    complex_double denom_c = cmplx_sub(cmplx_mul(term1, term2), s12s21_gs_gl);
    double denom_m2 = cmplx_mag(denom_c); denom_m2 *= denom_m2;

    if (denom_m2 < 1e-30) return INFINITY;
    return numerator / denom_m2;
}

complex_double gamma_in(const s_params_2port_t *s, complex_double gamma_l) {
    complex_double one = cmplx(1.0, 0.0);
    complex_double denom = cmplx_sub(one, cmplx_mul(s->s22, gamma_l));
    double denom_m = cmplx_mag(denom);
    if (denom_m < 1e-15) return cmplx(1.0, 0.0); /* Oscillation */
    return cmplx_add(s->s11,
        cmplx_div(cmplx_mul(cmplx_mul(s->s12, s->s21), gamma_l), denom));
}

complex_double gamma_out(const s_params_2port_t *s, complex_double gamma_s) {
    complex_double one = cmplx(1.0, 0.0);
    complex_double denom = cmplx_sub(one, cmplx_mul(s->s11, gamma_s));
    double denom_m = cmplx_mag(denom);
    if (denom_m < 1e-15) return cmplx(1.0, 0.0); /* Oscillation */
    return cmplx_add(s->s22,
        cmplx_div(cmplx_mul(cmplx_mul(s->s12, s->s21), gamma_s), denom));
}

double available_power_gain(const s_params_2port_t *s, complex_double gamma_s) {
    complex_double gout = gamma_out(s, gamma_s);
    double gout_m2 = cmplx_mag(gout); gout_m2 *= gout_m2;
    double gs_m2 = cmplx_mag(gamma_s); gs_m2 *= gs_m2;
    double s21_m2 = cmplx_mag(s->s21); s21_m2 *= s21_m2;

    complex_double one = cmplx(1.0, 0.0);
    double denom1 = cmplx_mag(cmplx_sub(one, cmplx_mul(s->s11, gamma_s)));
    denom1 *= denom1;

    if (denom1 < 1e-30 || gout_m2 >= 1.0) return 0.0;
    return s21_m2 * (1.0 - gs_m2) / (denom1 * (1.0 - gout_m2));
}

double operating_power_gain(const s_params_2port_t *s, complex_double gamma_l) {
    complex_double gin = gamma_in(s, gamma_l);
    double gin_m2 = cmplx_mag(gin); gin_m2 *= gin_m2;
    double gl_m2 = cmplx_mag(gamma_l); gl_m2 *= gl_m2;
    double s21_m2 = cmplx_mag(s->s21); s21_m2 *= s21_m2;

    complex_double one = cmplx(1.0, 0.0);
    double denom = cmplx_mag(cmplx_sub(one, cmplx_mul(s->s22, gamma_l)));
    denom *= denom;

    if (denom < 1e-30 || gin_m2 >= 1.0) return 0.0;
    return s21_m2 * (1.0 - gl_m2) / (denom * (1.0 - gin_m2));
}

double maximum_available_gain(const s_params_2port_t *s) {
    double K = rollett_k_factor(s);
    if (K < 1.0) {
        /* Not unconditionally stable, return MSG instead */
        return maximum_stable_gain(s);
    }
    double s21_s12_ratio = cmplx_mag(s->s21);
    if (cmplx_mag(s->s12) > 1e-30) {
        s21_s12_ratio /= cmplx_mag(s->s12);
    }
    double mag_factor = K - sqrt(K * K - 1.0);
    return s21_s12_ratio * mag_factor;
}

double maximum_stable_gain(const s_params_2port_t *s) {
    double s12_mag = cmplx_mag(s->s12);
    if (s12_mag < 1e-30) return INFINITY;
    return cmplx_mag(s->s21) / s12_mag;
}

/* ============================================================================
 * Simultaneous Conjugate Match (L5: Algorithm)
 * ============================================================================ */

int simultaneous_conjugate_match(const s_params_2port_t *s,
                                  complex_double *gamma_ms,
                                  complex_double *gamma_ml) {
    double K = rollett_k_factor(s);
    if (K < 1.0) return 0; /* Must be unconditionally stable */

    complex_double delta = s_determinant(s);
    complex_double s11_conj = cmplx_conj(s->s11);
    complex_double s22_conj = cmplx_conj(s->s22);

    double s11_m2 = cmplx_mag(s->s11); s11_m2 *= s11_m2;
    double s22_m2 = cmplx_mag(s->s22); s22_m2 *= s22_m2;
    double delta_m2 = cmplx_mag(delta); delta_m2 *= delta_m2;

    /* B₁ = 1 + |S₁₁|² - |S₂₂|² - |Δ|² */
    double B1 = 1.0 + s11_m2 - s22_m2 - delta_m2;
    /* B₂ = 1 + |S₂₂|² - |S₁₁|² - |Δ|² */
    double B2 = 1.0 + s22_m2 - s11_m2 - delta_m2;

    /* C₁ = S₁₁ - Δ·S₂₂* */
    complex_double C1 = cmplx_sub(s->s11, cmplx_mul(delta, s22_conj));
    /* C₂ = S₂₂ - Δ·S₁₁* */
    complex_double C2 = cmplx_sub(s->s22, cmplx_mul(delta, s11_conj));

    double C1_m2 = cmplx_mag(C1); C1_m2 *= C1_m2;
    double C2_m2 = cmplx_mag(C2); C2_m2 *= C2_m2;

    /* Discriminant for input: B₁² - 4|C₁|² */
    double disc1 = B1 * B1 - 4.0 * C1_m2;
    double disc2 = B2 * B2 - 4.0 * C2_m2;

    if (disc1 < 0.0 || disc2 < 0.0) return 0;

    double sqrt_disc1 = sqrt(disc1);
    double sqrt_disc2 = sqrt(disc2);

    /* Γ_MS = (B₁ ± √(B₁²-4|C₁|²)) / (2C₁) — choose the solution with |Γ| < 1 */
    complex_double gamma_ms1 = cmplx_div(cmplx(B1 - sqrt_disc1, 0.0),
                                          cmplx_mul(cmplx(2.0, 0.0), C1));
    complex_double gamma_ms2 = cmplx_div(cmplx(B1 + sqrt_disc1, 0.0),
                                          cmplx_mul(cmplx(2.0, 0.0), C1));

    *gamma_ms = (cmplx_mag(gamma_ms1) < 1.0) ? gamma_ms1 : gamma_ms2;

    complex_double gamma_ml1 = cmplx_div(cmplx(B2 - sqrt_disc2, 0.0),
                                          cmplx_mul(cmplx(2.0, 0.0), C2));
    complex_double gamma_ml2 = cmplx_div(cmplx(B2 + sqrt_disc2, 0.0),
                                          cmplx_mul(cmplx(2.0, 0.0), C2));

    *gamma_ml = (cmplx_mag(gamma_ml1) < 1.0) ? gamma_ml1 : gamma_ml2;

    return 1;
}
