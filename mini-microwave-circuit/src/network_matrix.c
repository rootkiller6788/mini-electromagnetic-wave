/**
 * @file network_matrix.c
 * @brief Multi-port network parameter conversions: Z, Y, ABCD, H matrices
 *
 * Provides complete conversion between all common two-port network
 * parameter representations.  Each parameter set has advantages for
 * specific circuit topologies:
 *
 *   Z-parameters: series-connected networks (Z = Z_a + Z_b)
 *   Y-parameters: parallel-connected networks (Y = Y_a + Y_b)
 *   ABCD-parameters: cascaded networks (ABCD = A_a · A_b)
 *   H-parameters: hybrid, useful for transistor modeling
 *
 * References:
 *   - D. M. Pozar, "Microwave Engineering," Ch. 4, Wiley, 2012.
 *   - G. Gonzalez, "Microwave Transistor Amplifiers," 1997.
 *   - L. O. Chua, C. A. Desoer, E. S. Kuh, "Linear and Nonlinear Circuits," 1987.
 *
 * L3: Mathematical structures — all two-port parameter conversions
 */

#include <math.h>
#include <stdlib.h>
#include <stdio.h>
#include "../include/s_parameters.h"

/* ============================================================================
 * Z ↔ Y Conversion (L3: Mathematical Structures)
 * ============================================================================ */

y_matrix_2port_t z_to_y(const z_matrix_2port_t *z) {
    y_matrix_2port_t y;
    /* Y = Z⁻¹
     * For a 2×2 matrix:
     * [y₁₁ y₁₂] = 1/det(Z) [ z₂₂ -z₁₂]
     * [y₂₁ y₂₂]            [-z₂₁  z₁₁]
     */
    complex_double det = cmplx_sub(cmplx_mul(z->z11, z->z22),
                                    cmplx_mul(z->z12, z->z21));
    double det_mag = cmplx_mag(det);

    if (det_mag < 1e-30) {
        y.y11 = cmplx(INFINITY, 0.0); y.y12 = cmplx(INFINITY, 0.0);
        y.y21 = cmplx(INFINITY, 0.0); y.y22 = cmplx(INFINITY, 0.0);
        return y;
    }

    complex_double inv_det = cmplx_div(cmplx(1.0, 0.0), det);

    y.y11 = cmplx_mul(z->z22, inv_det);
    y.y12 = cmplx_mul(cmplx(-1.0, 0.0), cmplx_mul(z->z12, inv_det));
    y.y21 = cmplx_mul(cmplx(-1.0, 0.0), cmplx_mul(z->z21, inv_det));
    y.y22 = cmplx_mul(z->z11, inv_det);

    return y;
}

z_matrix_2port_t y_to_z(const y_matrix_2port_t *y) {
    z_matrix_2port_t z;
    /* Z = Y⁻¹ */

    complex_double det = cmplx_sub(cmplx_mul(y->y11, y->y22),
                                    cmplx_mul(y->y12, y->y21));
    double det_mag = cmplx_mag(det);

    if (det_mag < 1e-30) {
        z.z11 = cmplx(INFINITY, 0.0); z.z12 = cmplx(INFINITY, 0.0);
        z.z21 = cmplx(INFINITY, 0.0); z.z22 = cmplx(INFINITY, 0.0);
        return z;
    }

    complex_double inv_det = cmplx_div(cmplx(1.0, 0.0), det);

    z.z11 = cmplx_mul(y->y22, inv_det);
    z.z12 = cmplx_mul(cmplx(-1.0, 0.0), cmplx_mul(y->y12, inv_det));
    z.z21 = cmplx_mul(cmplx(-1.0, 0.0), cmplx_mul(y->y21, inv_det));
    z.z22 = cmplx_mul(y->y11, inv_det);

    return z;
}

/* ============================================================================
 * Z ↔ ABCD Conversion (L3)
 * ============================================================================ */

abcd_matrix_t z_to_abcd(const z_matrix_2port_t *z) {
    abcd_matrix_t abcd;
    /* Z → ABCD:
     * A = Z₁₁/Z₂₁,  B = (Z₁₁·Z₂₂ - Z₁₂·Z₂₁)/Z₂₁ = Δ_Z/Z₂₁
     * C = 1/Z₂₁,    D = Z₂₂/Z₂₁
     */
    double z21_mag = cmplx_mag(z->z21);

    if (z21_mag < 1e-30) {
        abcd.A = cmplx(INFINITY, 0.0); abcd.B = cmplx(INFINITY, 0.0);
        abcd.C = cmplx(INFINITY, 0.0); abcd.D = cmplx(INFINITY, 0.0);
        return abcd;
    }

    complex_double inv_z21 = cmplx_div(cmplx(1.0, 0.0), z->z21);

    abcd.A = cmplx_mul(z->z11, inv_z21);
    complex_double delta_z = cmplx_sub(cmplx_mul(z->z11, z->z22),
                                        cmplx_mul(z->z12, z->z21));
    abcd.B = cmplx_mul(delta_z, inv_z21);
    abcd.C = inv_z21;
    abcd.D = cmplx_mul(z->z22, inv_z21);

    return abcd;
}

z_matrix_2port_t abcd_to_z(const abcd_matrix_t *abcd) {
    z_matrix_2port_t z;
    /* ABCD → Z:
     * Z₁₁ = A/C,  Z₁₂ = (AD - BC)/C
     * Z₂₁ = 1/C,  Z₂₂ = D/C
     */
    double C_mag = cmplx_mag(abcd->C);

    if (C_mag < 1e-30) {
        z.z11 = cmplx(INFINITY, 0.0); z.z12 = cmplx(INFINITY, 0.0);
        z.z21 = cmplx(INFINITY, 0.0); z.z22 = cmplx(INFINITY, 0.0);
        return z;
    }

    complex_double inv_C = cmplx_div(cmplx(1.0, 0.0), abcd->C);

    z.z11 = cmplx_mul(abcd->A, inv_C);
    complex_double delta = cmplx_sub(cmplx_mul(abcd->A, abcd->D),
                                      cmplx_mul(abcd->B, abcd->C));
    z.z12 = cmplx_mul(delta, inv_C);
    z.z21 = inv_C;
    z.z22 = cmplx_mul(abcd->D, inv_C);

    return z;
}

/* ============================================================================
 * Y ↔ ABCD Conversion (L3)
 * ============================================================================ */

abcd_matrix_t y_to_abcd(const y_matrix_2port_t *y) {
    abcd_matrix_t abcd;
    /* Y → ABCD:
     * A = -Y₂₂/Y₂₁,  B = -1/Y₂₁
     * C = -Δ_Y/Y₂₁,  D = -Y₁₁/Y₂₁
     * where Δ_Y = Y₁₁·Y₂₂ - Y₁₂·Y₂₁
     */
    double y21_mag = cmplx_mag(y->y21);

    if (y21_mag < 1e-30) {
        abcd.A = cmplx(INFINITY, 0.0); abcd.B = cmplx(INFINITY, 0.0);
        abcd.C = cmplx(INFINITY, 0.0); abcd.D = cmplx(INFINITY, 0.0);
        return abcd;
    }

    complex_double neg_inv_y21 = cmplx_mul(cmplx(-1.0, 0.0),
        cmplx_div(cmplx(1.0, 0.0), y->y21));

    abcd.A = cmplx_mul(y->y22, neg_inv_y21);
    abcd.B = neg_inv_y21;
    complex_double delta_y = cmplx_sub(cmplx_mul(y->y11, y->y22),
                                        cmplx_mul(y->y12, y->y21));
    abcd.C = cmplx_mul(delta_y, neg_inv_y21);
    abcd.D = cmplx_mul(y->y11, neg_inv_y21);

    return abcd;
}

y_matrix_2port_t abcd_to_y(const abcd_matrix_t *abcd) {
    y_matrix_2port_t y;
    /* ABCD → Y:
     * Y₁₁ = D/B,  Y₁₂ = -(AD-BC)/B
     * Y₂₁ = -1/B,  Y₂₂ = A/B
     */
    double B_mag = cmplx_mag(abcd->B);

    if (B_mag < 1e-30) {
        y.y11 = cmplx(INFINITY, 0.0); y.y12 = cmplx(INFINITY, 0.0);
        y.y21 = cmplx(INFINITY, 0.0); y.y22 = cmplx(INFINITY, 0.0);
        return y;
    }

    complex_double inv_B = cmplx_div(cmplx(1.0, 0.0), abcd->B);

    y.y11 = cmplx_mul(abcd->D, inv_B);
    complex_double delta = cmplx_sub(cmplx_mul(abcd->A, abcd->D),
                                      cmplx_mul(abcd->B, abcd->C));
    y.y12 = cmplx_mul(cmplx(-1.0, 0.0), cmplx_mul(delta, inv_B));
    y.y21 = cmplx_mul(cmplx(-1.0, 0.0), inv_B);
    y.y22 = cmplx_mul(abcd->A, inv_B);

    return y;
}

/* ============================================================================
 * ABCD Cascade (L3: Mathematical Structures)
 * ============================================================================ */

abcd_matrix_t abcd_cascade(const abcd_matrix_t *abcd1,
                            const abcd_matrix_t *abcd2) {
    /* [A_c B_c] = [A₁ B₁] [A₂ B₂]
     * [C_c D_c]   [C₁ D₁] [C₂ D₂]
     */
    abcd_matrix_t result;
    result.A = cmplx_add(cmplx_mul(abcd1->A, abcd2->A),
                         cmplx_mul(abcd1->B, abcd2->C));
    result.B = cmplx_add(cmplx_mul(abcd1->A, abcd2->B),
                         cmplx_mul(abcd1->B, abcd2->D));
    result.C = cmplx_add(cmplx_mul(abcd1->C, abcd2->A),
                         cmplx_mul(abcd1->D, abcd2->C));
    result.D = cmplx_add(cmplx_mul(abcd1->C, abcd2->B),
                         cmplx_mul(abcd1->D, abcd2->D));
    return result;
}

/* ============================================================================
 * H ↔ Z Conversion (L3)
 * ============================================================================ */

/**
 * @brief Hybrid (H) parameters for two-port.
 *
 * [V₁] = [h₁₁ h₁₂] [I₁]
 * [I₂]   [h₂₁ h₂₂] [V₂]
 *
 * h₁₁ = input impedance (Ω), h₁₂ = reverse voltage gain
 * h₂₁ = forward current gain, h₂₂ = output admittance (S)
 */
typedef struct {
    complex_double h11, h12, h21, h22;
} h_matrix_2port_t;

h_matrix_2port_t z_to_h(const z_matrix_2port_t *z) {
    h_matrix_2port_t h;
    /* Z → H:
     * h₁₁ = (Z₁₁Z₂₂ - Z₁₂Z₂₁)/Z₂₂ = Δ_Z/Z₂₂
     * h₁₂ = Z₁₂/Z₂₂
     * h₂₁ = -Z₂₁/Z₂₂
     * h₂₂ = 1/Z₂₂
     */
    double z22_mag = cmplx_mag(z->z22);

    if (z22_mag < 1e-30) {
        h.h11 = cmplx(INFINITY, 0.0); h.h12 = cmplx(INFINITY, 0.0);
        h.h21 = cmplx(INFINITY, 0.0); h.h22 = cmplx(INFINITY, 0.0);
        return h;
    }

    complex_double inv_z22 = cmplx_div(cmplx(1.0, 0.0), z->z22);

    complex_double delta_z = cmplx_sub(cmplx_mul(z->z11, z->z22),
                                        cmplx_mul(z->z12, z->z21));
    h.h11 = cmplx_mul(delta_z, inv_z22);
    h.h12 = cmplx_mul(z->z12, inv_z22);
    h.h21 = cmplx_mul(cmplx(-1.0, 0.0), cmplx_mul(z->z21, inv_z22));
    h.h22 = inv_z22;

    return h;
}

z_matrix_2port_t h_to_z(const h_matrix_2port_t *h) {
    z_matrix_2port_t z;
    /* H → Z:
     * Z₁₁ = Δ_H/h₂₂,  Z₁₂ = h₁₂/h₂₂
     * Z₂₁ = -h₂₁/h₂₂,  Z₂₂ = 1/h₂₂
     */
    double h22_mag = cmplx_mag(h->h22);

    if (h22_mag < 1e-30) {
        z.z11 = cmplx(INFINITY, 0.0); z.z12 = cmplx(INFINITY, 0.0);
        z.z21 = cmplx(INFINITY, 0.0); z.z22 = cmplx(INFINITY, 0.0);
        return z;
    }

    complex_double inv_h22 = cmplx_div(cmplx(1.0, 0.0), h->h22);

    complex_double delta_h = cmplx_sub(cmplx_mul(h->h11, h->h22),
                                        cmplx_mul(h->h12, h->h21));
    z.z11 = cmplx_mul(delta_h, inv_h22);
    z.z12 = cmplx_mul(h->h12, inv_h22);
    z.z21 = cmplx_mul(cmplx(-1.0, 0.0), cmplx_mul(h->h21, inv_h22));
    z.z22 = inv_h22;

    return z;
}

/* ============================================================================
 * Impedance Matrix Utilities (L2: Core Concepts)
 * ============================================================================ */

/**
 * @brief Compute the input impedance of a two-port terminated with Z_L.
 *
 * Z_in = Z₁₁ - Z₁₂·Z₂₁ / (Z₂₂ + Z_L)
 *
 * L2: Loaded input impedance from Z-parameters
 */
complex_double z_input_impedance(const z_matrix_2port_t *z, complex_double ZL) {
    complex_double denom = cmplx_add(z->z22, ZL);
    double denom_mag = cmplx_mag(denom);

    if (denom_mag < 1e-30) {
        return cmplx(INFINITY, 0.0);
    }

    complex_double term = cmplx_div(cmplx_mul(z->z12, z->z21), denom);
    return cmplx_sub(z->z11, term);
}

/**
 * @brief Compute the output impedance of a two-port with source impedance Z_S.
 *
 * Z_out = Z₂₂ - Z₁₂·Z₂₁ / (Z₁₁ + Z_S)
 *
 * L2: Output impedance from Z-parameters
 */
complex_double z_output_impedance(const z_matrix_2port_t *z, complex_double ZS) {
    complex_double denom = cmplx_add(z->z11, ZS);
    double denom_mag = cmplx_mag(denom);

    if (denom_mag < 1e-30) {
        return cmplx(INFINITY, 0.0);
    }

    complex_double term = cmplx_div(cmplx_mul(z->z12, z->z21), denom);
    return cmplx_sub(z->z22, term);
}

/**
 * @brief Compute the voltage gain (V₂/V₁) of a two-port terminated with Z_L.
 *
 * A_V = Z₂₁·Z_L / (Z₁₁·(Z₂₂+Z_L) - Z₁₂·Z₂₁)
 *
 * L2: Voltage gain from Z-parameters
 */
complex_double z_voltage_gain(const z_matrix_2port_t *z, complex_double ZL) {
    complex_double denom = cmplx_sub(
        cmplx_mul(z->z11, cmplx_add(z->z22, ZL)),
        cmplx_mul(z->z12, z->z21));
    double denom_mag = cmplx_mag(denom);

    if (denom_mag < 1e-30) return cmplx(INFINITY, 0.0);

    return cmplx_div(cmplx_mul(z->z21, ZL), denom);
}

/**
 * @brief Determine if a Z-matrix is passive (Re(Z) positive semidefinite).
 *
 * For a 2-port: Re(Z₁₁) ≥ 0, Re(Z₂₂) ≥ 0, and
 * Re(Z₁₁)·Re(Z₂₂) - |Z₁₂+Z₂₁*|²/4 ≥ 0
 *
 * L4: Passivity test — ensures network cannot generate power
 */
int z_is_passive(const z_matrix_2port_t *z, double tol) {
    double r11 = creal(z->z11);
    double r22 = creal(z->z22);

    if (r11 < -tol || r22 < -tol) return 0;

    complex_double sum = cmplx_add(z->z12, cmplx_conj(z->z21));
    double sum_m2 = cmplx_mag(sum); sum_m2 *= sum_m2;

    double condition = r11 * r22 - sum_m2 / 4.0;
    return condition >= -tol;
}
