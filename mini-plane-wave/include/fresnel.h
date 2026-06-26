/**
 * @file    fresnel.h
 * @brief   Fresnel Equations — Plane Wave Reflection & Transmission at Interfaces
 *
 * References:
 *   - Ulaby & Ravaioli, "Fundamentals of Applied Electromagnetics" (2015), Ch.8
 *   - Hecht, "Optics" (2017), Ch.4
 *   - Born & Wolf, "Principles of Optics" (1999), Ch.1
 *
 * Courses: MIT 6.630, Stanford EE247, Berkeley EE117, Illinois ECE 451
 *
 * Knowledge Coverage:
 *   L1 — Reflection/transmission coefficients, Brewster angle, critical angle
 *   L2 — TE/TM polarization, total internal reflection
 *   L3 — Complex Fresnel equations, phase on reflection
 *   L4 — Snell's law, Brewster's law, Fresnel equations
 *   L5 — Reflectance/transmittance computation
 *   L6 — Brewster window, anti-reflection design, TIR phase shift
 */

#ifndef FRESNEL_H
#define FRESNEL_H

#include "plane_wave.h"
#include <complex.h>

/* ---------------------------------------------------------------------------
 * L1: Reflection and Transmission Coefficient Types
 * --------------------------------------------------------------------------- */

/** Fresnel reflection/transmission coefficients for a planar interface */
typedef struct {
    double complex r_te;    /**< TE reflection coefficient Γ⊥                */
    double complex t_te;    /**< TE transmission coefficient T⊥              */
    double complex r_tm;    /**< TM reflection coefficient Γ∥                */
    double complex t_tm;    /**< TM transmission coefficient T∥              */
    double R_te;            /**< TE power reflectance |r_te|²                */
    double T_te;            /**< TE power transmittance                      */
    double R_tm;            /**< TM power reflectance |r_tm|²                */
    double T_tm;            /**< TM power transmittance                      */
    double theta_i;         /**< Incident angle (rad)                        */
    double theta_t;         /**< Transmitted angle (rad) — from Snell's law  */
    double theta_r;         /**< Reflected angle (rad) = theta_i             */
} FresnelResult;

/* ---------------------------------------------------------------------------
 * L2: Snell's Law
 * --------------------------------------------------------------------------- */

/**
 * Apply Snell's law of refraction.
 *   n₁·sin(θ_i) = n₂·sin(θ_t)
 *
 * @param n1       Refractive index of medium 1 (incident side)
 * @param n2       Refractive index of medium 2 (transmitted side)
 * @param theta_i  Incident angle (rad)
 * @param theta_t  [out] Transmitted angle (rad)
 * @return         0 on success, -1 if total internal reflection
 */
int snells_law(double n1, double n2, double theta_i, double *theta_t);

/**
 * Compute the critical angle for total internal reflection.
 *   θ_c = arcsin(n₂/n₁)  (requires n₁ > n₂)
 *
 * @param n1       Refractive index of denser medium
 * @param n2       Refractive index of rarer medium
 * @return         Critical angle (rad), or NAN if n₁ ≤ n₂
 */
double critical_angle(double n1, double n2);

/**
 * Compute the Brewster angle.
 *   TE (perpendicular): no Brewster angle for non-magnetic media
 *   TM (parallel):      θ_B = arctan(n₂/n₁)
 *
 * For magnetic media: θ_B_TE = arctan(n₂/n₁) also exists
 *
 * @param n1       Refractive index of medium 1
 * @param n2       Refractive index of medium 2
 * @return         Brewster angle (rad) for TM polarization
 */
double brewster_angle(double n1, double n2);

/* ---------------------------------------------------------------------------
 * L3: Fresnel Amplitude Coefficients
 * --------------------------------------------------------------------------- */

/**
 * Compute TE (perpendicular / s-polarized) Fresnel reflection coefficient.
 *
 *   r_TE = (η₂·cos(θ_i) - η₁·cos(θ_t)) / (η₂·cos(θ_i) + η₁·cos(θ_t))
 *
 * @param eta1     Intrinsic impedance of medium 1
 * @param eta2     Intrinsic impedance of medium 2
 * @param theta_i  Incident angle (rad)
 * @param theta_t  Transmitted angle (rad)
 * @return         Complex reflection coefficient r_TE
 */
double complex fresnel_r_te(double complex eta1, double complex eta2,
                            double theta_i, double theta_t);

/**
 * Compute TM (parallel / p-polarized) Fresnel reflection coefficient.
 *
 *   r_TM = (η₂·cos(θ_t) - η₁·cos(θ_i)) / (η₂·cos(θ_t) + η₁·cos(θ_i))
 *
 * @param eta1     Intrinsic impedance of medium 1
 * @param eta2     Intrinsic impedance of medium 2
 * @param theta_i  Incident angle (rad)
 * @param theta_t  Transmitted angle (rad)
 * @return         Complex reflection coefficient r_TM
 */
double complex fresnel_r_tm(double complex eta1, double complex eta2,
                            double theta_i, double theta_t);

/**
 * Compute TE (perpendicular) Fresnel transmission coefficient.
 *
 *   t_TE = 2·η₂·cos(θ_i) / (η₂·cos(θ_i) + η₁·cos(θ_t))
 *
 * @param eta1     Intrinsic impedance of medium 1
 * @param eta2     Intrinsic impedance of medium 2
 * @param theta_i  Incident angle (rad)
 * @param theta_t  Transmitted angle (rad)
 * @return         Complex transmission coefficient t_TE
 */
double complex fresnel_t_te(double complex eta1, double complex eta2,
                            double theta_i, double theta_t);

/**
 * Compute TM (parallel) Fresnel transmission coefficient.
 *
 *   t_TM = 2·η₂·cos(θ_i) / (η₂·cos(θ_t) + η₁·cos(θ_i))
 *
 * @param eta1     Intrinsic impedance of medium 1
 * @param eta2     Intrinsic impedance of medium 2
 * @param theta_i  Incident angle (rad)
 * @param theta_t  Transmitted angle (rad)
 * @return         Complex transmission coefficient t_TM
 */
double complex fresnel_t_tm(double complex eta1, double complex eta2,
                            double theta_i, double theta_t);

/* ---------------------------------------------------------------------------
 * L4: Power Reflectance and Transmittance
 * --------------------------------------------------------------------------- */

/**
 * Compute power reflectance for TE polarization.
 *   R_TE = |r_TE|²
 *
 * @param eta1     Impedance of medium 1
 * @param eta2     Impedance of medium 2
 * @param theta_i  Incident angle (rad)
 * @param theta_t  Transmitted angle (rad)
 * @return         Power reflectance (0 to 1)
 */
double fresnel_R_te(double complex eta1, double complex eta2,
                    double theta_i, double theta_t);

/**
 * Compute power reflectance for TM polarization.
 *   R_TM = |r_TM|²
 */
double fresnel_R_tm(double complex eta1, double complex eta2,
                    double theta_i, double theta_t);

/**
 * Compute power transmittance for TE polarization.
 *   T_TE = (η₁·cos(θ_t) / (η₂·cos(θ_i))) · |t_TE|²
 *
 * Energy conservation: R_TE + T_TE = 1 for lossless media
 */
double fresnel_T_te(double complex eta1, double complex eta2,
                    double theta_i, double theta_t);

/**
 * Compute power transmittance for TM polarization.
 *   T_TM = (η₁·cos(θ_t) / (η₂·cos(θ_i))) · |t_TM|²
 */
double fresnel_T_tm(double complex eta1, double complex eta2,
                    double theta_i, double theta_t);

/* ---------------------------------------------------------------------------
 * L5: Complete Fresnel Solution
 * --------------------------------------------------------------------------- */

/**
 * Compute all Fresnel coefficients for a given interface and incident angle.
 *
 * Automatically handles:
 *   - Total internal reflection (evanescent transmission)
 *   - Brewster angle (TM reflection = 0 for non-magnetic)
 *   - Normal incidence limit
 *
 * @param n1       Refractive index of incident medium
 * @param n2       Refractive index of transmitted medium
 * @param theta_i  Incident angle (rad)
 * @param result   [out] Complete Fresnel results
 * @return         0 on success, -1 on TIR (result still populated)
 */
int fresnel_full_solution(double n1, double n2, double theta_i,
                          FresnelResult *result);

/**
 * Compute the phase change on reflection for TE polarization.
 *   φ_r_TE = arg(r_TE)
 *
 * @param eta1, eta2   Media impedances
 * @param theta_i      Incident angle (rad)
 * @param theta_t      Transmitted angle (rad)
 * @return             Phase change (rad)
 */
double fresnel_phase_te(double complex eta1, double complex eta2,
                        double theta_i, double theta_t);

/**
 * Compute the phase change on reflection for TM polarization.
 */
double fresnel_phase_tm(double complex eta1, double complex eta2,
                        double theta_i, double theta_t);

/**
 * Compute the Goos-Hänchen phase shift for total internal reflection.
 *
 * For TIR, the reflected wave acquires a phase shift:
 *   TE: tan(φ/2) = √(n₁²·sin²θ_i - n₂²) / (n₁·cosθ_i)
 *   TM: tan(φ/2) = n₁²/n₂² · √(n₁²·sin²θ_i - n₂²) / (n₁·cosθ_i)
 *
 * @param n1       Refractive index of denser medium
 * @param n2       Refractive index of rarer medium
 * @param theta_i  Incident angle (must be > θ_c)
 * @param phi_te   [out] TE phase shift (rad)
 * @param phi_tm   [out] TM phase shift (rad)
 * @return         0 on success, -1 if not in TIR regime
 */
int goos_hanchen_phase(double n1, double n2, double theta_i,
                       double *phi_te, double *phi_tm);

/* ---------------------------------------------------------------------------
 * Normal Incidence (Special Case)
 * --------------------------------------------------------------------------- */

/**
 * Compute normal-incidence reflection coefficient.
 *   Γ = (η₂ - η₁) / (η₂ + η₁)
 *
 * For non-magnetic dielectrics: Γ = (n₁ - n₂)/(n₁ + n₂)
 *
 * @param eta1     Impedance of medium 1
 * @param eta2     Impedance of medium 2
 * @return         Complex reflection coefficient
 */
double complex fresnel_normal_incidence(double complex eta1,
                                        double complex eta2);

/**
 * Compute the standing wave ratio (SWR) from reflection coefficient.
 *   SWR = (1 + |Γ|) / (1 - |Γ|)
 *
 * @param gamma    Reflection coefficient magnitude
 * @return         Standing wave ratio (≥ 1)
 */
double swr_from_reflection(double gamma_magnitude);

/**
 * Compute reflection coefficient magnitude from SWR.
 *   |Γ| = (SWR - 1) / (SWR + 1)
 *
 * @param swr      Standing wave ratio (≥ 1)
 * @return         |Γ| (0 to 1)
 */
double reflection_from_swr(double swr);

#endif /* FRESNEL_H */
