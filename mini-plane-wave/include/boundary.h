/**
 * @file    boundary.h
 * @brief   Electromagnetic Boundary Conditions at Planar Interfaces
 *
 * References:
 *   - Jackson, "Classical Electrodynamics" (1998), Ch.1, Ch.7
 *   - Ulaby & Ravaioli, "Fundamentals of Applied Electromagnetics" (2015), Ch.5
 *   - Balanis, "Advanced Engineering Electromagnetics" (2012), Ch.2
 *
 * Courses: MIT 6.630, Berkeley EE117, Georgia Tech ECE 6350
 *
 * Knowledge Coverage:
 *   L1 — Boundary condition types (PEC, PMC, dielectric, impedance)
 *   L2 — Tangential/normal field continuity
 *   L3 — Surface current, surface charge at boundaries
 *   L4 — Maxwell boundary conditions, uniqueness theorem
 */

#ifndef BOUNDARY_H
#define BOUNDARY_H

#include <complex.h>

/* ---------------------------------------------------------------------------
 * L1: Boundary Condition Types
 * --------------------------------------------------------------------------- */

/** Types of electromagnetic boundary conditions */
typedef enum {
    BC_PEC,             /**< Perfect Electric Conductor: E_tan = 0          */
    BC_PMC,             /**< Perfect Magnetic Conductor: H_tan = 0          */
    BC_DIELECTRIC,      /**< Dielectric interface: E_tan, H_tan continuous  */
    BC_IMPEDANCE,       /**< Surface impedance: E_tan = Z_s·(n̂ × H_tan)    */
    BC_RADIATION,       /**< Radiation/absorbing: outward traveling waves   */
    BC_PERIODIC         /**< Periodic (Floquet-Bloch): E(r+a) = E(r)·e^{jka}*/
} BoundaryConditionType;

/** Tangential field components at a planar interface */
typedef struct {
    double complex E1x, E1y; /**< Electric field tangential in medium 1     */
    double complex H1x, H1y; /**< Magnetic field tangential in medium 1     */
    double complex E2x, E2y; /**< Electric field tangential in medium 2     */
    double complex H2x, H2y; /**< Magnetic field tangential in medium 2     */
} TangentialFields;

/** Surface quantities at a boundary */
typedef struct {
    double complex Js_x, Js_y;  /**< Surface electric current density (A/m) */
    double complex Jms_x, Jms_y;/**< Surface magnetic current density (V/m) */
    double complex rho_s;       /**< Surface charge density (C/m²)          */
    double complex rho_ms;      /**< Surface magnetic charge density (Wb/m²)*/
} SurfaceQuantities;

/* ---------------------------------------------------------------------------
 * L2: Boundary Condition Application
 * --------------------------------------------------------------------------- */

/**
 * Apply PEC boundary condition.
 * Sets tangential E-field to zero in region 2.
 *
 * Physics: n̂ × (E₁ - E₂) = 0 → E_tan = 0 at PEC surface
 *
 * @param incident  Tangential E-field incident on PEC
 * @param reflected [out] Tangential reflected E-field
 */
void bc_pec_apply(const double complex *incident_E,
                  double complex *reflected_E);

/**
 * Apply PMC boundary condition (dual of PEC).
 * Sets tangential H-field to zero.
 *
 * @param incident  Tangential H-field incident on PMC
 * @param reflected [out] Tangential reflected H-field
 */
void bc_pmc_apply(const double complex *incident_H,
                  double complex *reflected_H);

/**
 * Apply general dielectric interface boundary conditions.
 *
 * Continuity of tangential E:  E₁_t = E₂_t
 * Continuity of tangential H:  H₁_t = H₂_t (in absence of surface currents)
 *
 * Given incident field in medium 1, compute transmitted field in medium 2
 * and reflected field in medium 1.
 *
 * @param E_inc        Incident E-field components (tangential) in medium 1
 * @param H_inc        Incident H-field components (tangential) in medium 1
 * @param eta1         Intrinsic impedance of medium 1 (complex)
 * @param eta2         Intrinsic impedance of medium 2 (complex)
 * @param E_trans      [out] Transmitted E-field in medium 2
 * @param H_trans      [out] Transmitted H-field in medium 2
 * @param E_refl       [out] Reflected E-field in medium 1
 * @param H_refl       [out] Reflected H-field in medium 1
 */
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
                             double complex *H_refl_y);

/**
 * Apply impedance boundary condition (IBC).
 *
 *   E_tan = Z_s · (n̂ × H_tan)
 *
 * This is used for lossy conductors (Leontovich boundary condition)
 * where Z_s = (1+j)·√(π·f·μ/σ) is the surface impedance.
 *
 * @param E_tan     Tangential E-field (in/out)
 * @param H_tan     Tangential H-field
 * @param Z_s       Surface impedance (complex, Ω/sq)
 * @param normal    Surface normal direction: +1 → E_tan = +Z_s·H_tan × n̂
 *                                         -1 → E_tan = -Z_s·H_tan × n̂
 */
void bc_impedance_apply(double complex *E_tan_x, double complex *E_tan_y,
                        const double complex *H_tan_x,
                        const double complex *H_tan_y,
                        double complex Z_s, int normal_sign);

/* ---------------------------------------------------------------------------
 * L3: Surface Current and Charge Computation
 * --------------------------------------------------------------------------- */

/**
 * Compute surface electric current density at a PEC interface.
 *   J_s = n̂ × (H₁ - H₂)
 *
 * At PEC: H inside conductor = 0, so J_s = n̂ × H_incident_total
 *
 * @param H_above   Tangential H-field just above the surface (medium 1)
 * @param H_below   Tangential H-field just below the surface (medium 2)
 * @param normal_sign +1 for n̂ pointing from medium 1 to medium 2
 * @param Js        [out] Surface current density (A/m)
 */
void surface_current_pec(const double complex *H_above,
                         const double complex *H_below,
                         int normal_sign,
                         double complex *Js_x, double complex *Js_y);

/**
 * Compute surface charge density at a dielectric interface.
 *   ρ_s = n̂ · (D₁ - D₂) = ε₁·E₁_n - ε₂·E₂_n
 *
 * @param E1_normal Normal E-field in medium 1 (scalar, normal component)
 * @param E2_normal Normal E-field in medium 2
 * @param eps1      Permittivity of medium 1
 * @param eps2      Permittivity of medium 2
 * @return          Surface charge density (C/m²)
 */
double complex surface_charge_density(double complex E1_normal,
                                      double complex E2_normal,
                                      double eps1, double eps2);

/**
 * Verify that boundary conditions are satisfied (sanity check).
 *
 * Checks:
 *   1. Tangential E continuity: |E1_t - E2_t| < tol
 *   2. Tangential H continuity: |H1_t - H2_t| < tol
 *   3. Normal D continuity:     |D1_n - D2_n| < tol (no surface charge)
 *   4. Normal B continuity:     |B1_n - B2_n| < tol
 *
 * @param fields    Tangential field components
 * @param D1_n, D2_n Normal D-field components
 * @param B1_n, B2_n Normal B-field components
 * @param tol       Numerical tolerance
 * @return          Bitmask: bit0=E continuity, bit1=H continuity,
 *                  bit2=D continuity, bit3=B continuity
 *                  0xF = all satisfied
 */
int bc_verify_continuity(const TangentialFields *fields,
                         double complex D1_n, double complex D2_n,
                         double complex B1_n, double complex B2_n,
                         double tol);

#endif /* BOUNDARY_H */
