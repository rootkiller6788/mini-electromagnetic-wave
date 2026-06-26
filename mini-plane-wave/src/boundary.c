/**
 * @file    boundary.c
 * @brief   Boundary Condition Implementation for Planar EM Interfaces
 *
 * Implements the electromagnetic boundary conditions at planar interfaces
 * between different media.
 *
 * ---------------------------------------------------------------
 * Maxwell Boundary Conditions (General):
 *
 * At an interface between medium 1 and medium 2 with surface normal n̂
 * pointing from medium 1 to medium 2:
 *
 *   n̂ × (E₁ - E₂) = -J_ms          (tangential E discontinuity from magnetic current)
 *   n̂ × (H₁ - H₂) =  J_s           (tangential H discontinuity from electric current)
 *   n̂ · (D₁ - D₂) =  ρ_s           (normal D discontinuity from surface charge)
 *   n̂ · (B₁ - B₂) =  ρ_ms          (normal B discontinuity from magnetic charge)
 *
 * For PEC:
 *   E_tan = 0  (tangential E vanishes)
 *   H_tan = J_s × n̂  (surface current supports H-field discontinuity)
 *
 * For PMC (dual of PEC):
 *   H_tan = 0  (tangential H vanishes)
 *   E_tan = -J_ms × n̂  (surface magnetic current supports E-field discontinuity)
 *
 * For dielectric interface (no surface sources):
 *   E₁_tan = E₂_tan  (tangential E continuous)
 *   H₁_tan = H₂_tan  (tangential H continuous)
 *   D₁_norm = D₂_norm  (normal D continuous, no surface charge)
 *   B₁_norm = B₂_norm  (normal B continuous)
 *
 * ---------------------------------------------------------------
 * References:
 *   - Jackson (1998) §I.5
 *   - Ulaby & Ravaioli (2015) §5-5
 *   - Balanis (2012) §2.4
 */

#include "boundary.h"
#include <complex.h>
#include <math.h>
#include <stdio.h>

/* ---------------------------------------------------------------------------
 * L2: PEC Boundary Condition
 *
 * Perfect Electric Conductor: E_tan = 0 at the surface.
 *
 * For a plane wave incident on a PEC at z=0:
 *   E_inc(z) = E₀·exp(-jkz)
 *   E_ref(z) = -E₀·exp(+jkz)  (phase reversal to satisfy E_tan(0) = 0)
 *
 * The total tangential E-field at the surface is zero:
 *   E_tan_total(0) = E_inc_tan + E_ref_tan = 0 → E_ref_tan = -E_inc_tan
 *
 * The magnetic field doubles at the surface:
 *   H_tan_total(0) = H_inc_tan + H_ref_tan = 2·H_inc_tan
 *
 * And this induces a surface current: J_s = n̂ × H_total
 * --------------------------------------------------------------------------- */

void bc_pec_apply(const double complex *incident_E,
                  double complex *reflected_E) {
    /* For PEC: reflected E is opposite in sign to incident E
     * E_ref = -E_inc at the surface */
    reflected_E[0] = -incident_E[0]; /* E_x */
    reflected_E[1] = -incident_E[1]; /* E_y */
}

/* ---------------------------------------------------------------------------
 * PMC Boundary Condition
 *
 * Perfect Magnetic Conductor (dual of PEC): H_tan = 0 at the surface.
 *
 * For a plane wave incident on a PMC at z=0:
 *   H_inc(z) = H₀·exp(-jkz)
 *   H_ref(z) = -H₀·exp(+jkz)  (phase reversal for H-field)
 *
 * The total tangential H-field at the surface is zero.
 * The electric field doubles at the surface (dual of PEC).
 * --------------------------------------------------------------------------- */

void bc_pmc_apply(const double complex *incident_H,
                  double complex *reflected_H) {
    reflected_H[0] = -incident_H[0]; /* H_x */
    reflected_H[1] = -incident_H[1]; /* H_y */
}

/* ---------------------------------------------------------------------------
 * Dielectric Interface Boundary Conditions
 *
 * At a planar dielectric interface (z=0), the tangential components of
 * E and H are continuous (in the absence of surface sources):
 *
 *   E₁_tan(0⁻) = E₂_tan(0⁺)
 *   H₁_tan(0⁻) = H₂_tan(0⁺)
 *
 * For a plane wave incident from medium 1:
 *   E₁_tan = E_inc_tan + E_refl_tan
 *   E₂_tan = E_trans_tan
 *
 *   H₁_tan = H_inc_tan + H_refl_tan
 *   H₂_tan = H_trans_tan
 *
 * These continuity equations plus the wave impedance relationships
 * yield the Fresnel coefficients.
 *
 * For normal incidence on non-magnetic dielectrics:
 *   E_trans = t·E_inc = (2n₁/(n₁+n₂))·E_inc
 *   E_refl  = r·E_inc = ((n₁-n₂)/(n₁+n₂))·E_inc
 * --------------------------------------------------------------------------- */

void bc_dielectric_interface(double complex E_inc_x, double complex E_inc_y,
                             double complex H_inc_x, double complex H_inc_y,
                             double complex eta1, double complex eta2,
                             double complex *E_trans_x,
                             double complex *E_trans_y,
                             double complex *H_trans_x,
                             double complex *H_trans_y,
                             double complex *E_refl_x,
                             double complex *E_refl_y,
                             double complex *H_refl_x,
                             double complex *H_refl_y) {
    /* Fresnel normal-incidence reflection coefficient */
    double complex gamma = (eta2 - eta1) / (eta2 + eta1);

    /* Transmission coefficient for E-field: t = 2·η₂/(η₂ + η₁) */
    double complex T_E = 2.0 * eta2 / (eta2 + eta1);

    /* Transmission coefficient for H-field: t_H = 2·η₁/(η₂ + η₁) */
    double complex T_H = 2.0 * eta1 / (eta2 + eta1);

    /* Reflected fields */
    *E_refl_x = gamma * E_inc_x;
    *E_refl_y = gamma * E_inc_y;
    *H_refl_x = -gamma * H_inc_x; /* H reflects with sign change for normal inc. */
    *H_refl_y = -gamma * H_inc_y;

    /* Transmitted fields */
    *E_trans_x = T_E * E_inc_x;
    *E_trans_y = T_E * E_inc_y;
    *H_trans_x = T_H * H_inc_x;
    *H_trans_y = T_H * H_inc_y;
}

/* ---------------------------------------------------------------------------
 * Impedance Boundary Condition (Leontovich IBC)
 *
 * Used to approximate a lossy conductor without meshing its interior.
 *
 *   E_tan - (n̂·E_tan)·n̂ = Z_s · (n̂ × H_tan)
 *
 * For a planar surface with normal ẑ (from lossy medium to free space):
 *   E_x = ∓ Z_s · H_y
 *   E_y = ± Z_s · H_x
 *
 * where sign depends on the direction of the surface normal.
 *
 * The surface impedance for a good conductor is:
 *   Z_s = (1 + j) · √(π·f·μ/σ) = R_s·(1 + j)
 *
 * where R_s = √(π·f·μ/σ) is the surface resistance.
 * --------------------------------------------------------------------------- */

void bc_impedance_apply(double complex *E_tan_x, double complex *E_tan_y,
                        const double complex *H_tan_x,
                        const double complex *H_tan_y,
                        double complex Z_s, int normal_sign) {
    /* E_tan = Z_s · (n̂ × H_tan)
     *
     * For normal along +z: n̂ = ẑ
     *   n̂ × H = ẑ × (Hx·x̂ + Hy·ŷ) = Hx·(ẑ × x̂) + Hy·(ẑ × ŷ)
     *          = Hx·ŷ - Hy·x̂
     *
     * So: E_x = -Z_s·H_y,  E_y = +Z_s·H_x  (normal_sign = +1)
     *     E_x = +Z_s·H_y,  E_y = -Z_s·H_x  (normal_sign = -1)
     */
    double sign = (double)normal_sign;
    *E_tan_x = -sign * Z_s * (*H_tan_y);
    *E_tan_y =  sign * Z_s * (*H_tan_x);
}

/* ---------------------------------------------------------------------------
 * Surface Current on PEC
 *
 * At a PEC interface:
 *   J_s = n̂ × (H₁ - H₂)
 *
 * Since H₂ = 0 inside the perfect conductor:
 *   J_s = n̂ × H₁
 *
 * For a planar PEC at z=0 with normal ẑ pointing into free space:
 *   J_sx = ẑ × (Hx·x̂ + Hy·ŷ) = ... → J_sx = -Hy,  J_sy = Hx
 * --------------------------------------------------------------------------- */

void surface_current_pec(const double complex *H_above,
                         const double complex *H_below,
                         int normal_sign,
                         double complex *Js_x, double complex *Js_y) {
    /* J_s = n̂ × (H_above - H_below) */
    double complex dHx = H_above[0] - H_below[0];
    double complex dHy = H_above[1] - H_below[1];

    /* n̂ × ΔH for normal along +z:
     *   ẑ × (ΔHx·x̂ + ΔHy·ŷ) = ΔHx·ŷ - ΔHy·x̂ */
    double sign = (double)normal_sign;
    *Js_x = -sign * dHy;
    *Js_y =  sign * dHx;
}

/* ---------------------------------------------------------------------------
 * Surface Charge Density
 *
 * At a dielectric interface (no free surface charge unless specified):
 *   ρ_s = n̂ · (D₁ - D₂) = ε₁·E₁_n - ε₂·E₂_n
 *
 * For a perfect conductor, E_n inside = 0, so:
 *   ρ_s = ε·E_n (free space side)
 *
 * Surface charge is related to normal D-field discontinuity.
 * --------------------------------------------------------------------------- */

double complex surface_charge_density(double complex E1_normal,
                                      double complex E2_normal,
                                      double eps1, double eps2) {
    double complex D1_n = eps1 * E1_normal;
    double complex D2_n = eps2 * E2_normal;
    return D1_n - D2_n;
}

/* ---------------------------------------------------------------------------
 * Boundary Condition Verification (Self-Consistency Check)
 *
 * Verifies that the Maxwell boundary conditions are satisfied at an interface
 * to within a numerical tolerance.
 *
 * Returns a bitmask:
 *   Bit 0 (0x1): Tangential E continuity satisfied
 *   Bit 1 (0x2): Tangential H continuity satisfied
 *   Bit 2 (0x4): Normal D continuity satisfied
 *   Bit 3 (0x8): Normal B continuity satisfied
 *
 * All bits set (0xF) → all BC satisfied.
 * --------------------------------------------------------------------------- */

int bc_verify_continuity(const TangentialFields *fields,
                         double complex D1_n, double complex D2_n,
                         double complex B1_n, double complex B2_n,
                         double tol) {
    int result = 0;

    /* Tangential E continuity: |E1_t - E2_t| < tol */
    double dE_x = cabs(fields->E1x - fields->E2x);
    double dE_y = cabs(fields->E1y - fields->E2y);
    if (dE_x < tol && dE_y < tol) result |= 0x1;

    /* Tangential H continuity: |H1_t - H2_t| < tol */
    double dH_x = cabs(fields->H1x - fields->H2x);
    double dH_y = cabs(fields->H1y - fields->H2y);
    if (dH_x < tol && dH_y < tol) result |= 0x2;

    /* Normal D continuity: |D1_n - D2_n| < tol */
    double dD_n = cabs(D1_n - D2_n);
    if (dD_n < tol) result |= 0x4;

    /* Normal B continuity: |B1_n - B2_n| < tol */
    double dB_n = cabs(B1_n - B2_n);
    if (dB_n < tol) result |= 0x8;

    return result;
}
