/**
 * @file    polarization.h
 * @brief   Electromagnetic Wave Polarization — Jones & Stokes Formalism
 *
 * References:
 *   - Born & Wolf, "Principles of Optics" (1999), Ch.1, Ch.10
 *   - Hecht, "Optics" (2017), Ch.8
 *   - Collett, "Polarized Light" (1993)
 *   - Balanis, "Advanced Engineering Electromagnetics" (2012), Ch.4
 *
 * Courses: MIT 6.630, Stanford EE247 (Optical), Berkeley EE117
 *
 * Knowledge Coverage:
 *   L1 — Polarization types (linear, circular, elliptical), Jones vector, Stokes params
 *   L2 — Polarization ellipse, handedness, degree of polarization
 *   L3 — Jones calculus, Mueller matrices, Poincaré sphere
 *   L5 — Polarization synthesis and analysis algorithms
 */

#ifndef POLARIZATION_H
#define POLARIZATION_H

#include "plane_wave.h"
#include <complex.h>
#include <math.h>

/* ---------------------------------------------------------------------------
 * L1: Polarization State Characterization
 * --------------------------------------------------------------------------- */

/**
 * Determine the polarization type from a Jones vector.
 *
 * Analysis:
 *   - Linear: Ex/Ey is purely real (phase difference Δφ = 0 or π)
 *   - Circular: |Ex| = |Ey| and Δφ = ±π/2
 *   - Elliptical: all other cases
 *
 * @param jv       Jones vector
 * @return         Polarization type enumeration
 */
PolarizationType classify_polarization(const JonesVector *jv);

/**
 * Compute the polarization ellipse parameters from a Jones vector.
 *
 *   Orientation angle ψ:  tan(2ψ) = 2|Ex||Ey|cos(Δφ) / (|Ex|² - |Ey|²)
 *   Ellipticity angle χ:   sin(2χ) = 2|Ex||Ey|sin(Δφ) / (|Ex|² + |Ey|²)
 *   Axial ratio AR:        AR = |tan(χ)| = b/a where a ≥ b
 *
 * @param jv          Jones vector
 * @param psi         [out] Orientation angle (radians, -π/2 to π/2)
 * @param chi         [out] Ellipticity angle (radians, -π/4 to π/4)
 * @param axial_ratio [out] Axial ratio (≥ 1)
 */
void compute_polarization_ellipse(const JonesVector *jv,
                                  double *psi, double *chi,
                                  double *axial_ratio);

/**
 * Determine the handedness of the polarization.
 *
 * @param jv       Jones vector
 * @return         1 for right-handed, -1 for left-handed, 0 for linear
 */
int polarization_handedness(const JonesVector *jv);

/**
 * Compute the phase difference between y and x components.
 *   Δφ = arg(Ey) - arg(Ex)
 *
 * @param jv       Jones vector
 * @return         Phase difference (rad)
 */
double polarization_phase_difference(const JonesVector *jv);

/* ---------------------------------------------------------------------------
 * L2: Jones Vector Construction
 * --------------------------------------------------------------------------- */

/**
 * Construct a Jones vector for linear polarization at angle φ.
 *   J = [cos(φ), sin(φ)]ᵀ
 *
 * @param angle    Orientation angle (rad)
 * @return         Jones vector
 */
JonesVector jones_linear(double angle);

/**
 * Construct a Jones vector for circular polarization.
 *   RCP:  J = (1/√2)·[1, -j]ᵀ
 *   LCP:  J = (1/√2)·[1, +j]ᵀ
 *
 * @param handedness  1 for RCP, -1 for LCP
 * @return            Normalized Jones vector
 */
JonesVector jones_circular(int handedness);

/**
 * Construct a general elliptical Jones vector.
 *   J = [a·cos(φ), b·sin(φ)·exp(j·δ)]ᵀ (normalized)
 *
 * @param a        Major axis amplitude
 * @param b        Minor axis amplitude (≥ 0, ≤ a)
 * @param phi      Orientation angle (rad)
 * @param delta    Phase difference Ey - Ex (rad)
 * @return         Normalized Jones vector
 */
JonesVector jones_elliptical(double a, double b, double phi, double delta);

/* ---------------------------------------------------------------------------
 * L3: Stokes Parameters
 * --------------------------------------------------------------------------- */

/**
 * Convert a Jones vector to Stokes parameters.
 *
 *   S₀ = |Ex|² + |Ey|²
 *   S₁ = |Ex|² - |Ey|²
 *   S₂ = 2·Re{Ex·Ey*}
 *   S₃ = 2·Im{Ex·Ey*}
 *
 * @param jv       Jones vector
 * @return         Stokes parameters
 */
StokesParams jones_to_stokes(const JonesVector *jv);

/**
 * Properties derivable from Stokes parameters:
 *
 *   Degree of polarization:  DOP = √(S₁² + S₂² + S₃²) / S₀
 *   Orientation:             ψ = (1/2)·atan2(S₂, S₁)
 *   Ellipticity:             χ = (1/2)·atan2(S₃, √(S₁² + S₂²))
 *
 * @param sp       Stokes parameters
 * @return         Degree of polarization (0 = unpolarized, 1 = fully polarized)
 */
double stokes_degree_of_polarization(const StokesParams *sp);

/**
 * Extract orientation angle from Stokes parameters.
 *
 * @param sp       Stokes parameters
 * @return         Orientation angle ψ (rad)
 */
double stokes_orientation_angle(const StokesParams *sp);

/**
 * Extract ellipticity angle from Stokes parameters.
 *
 * @param sp       Stokes parameters
 * @return         Ellipticity angle χ (rad)
 */
double stokes_ellipticity_angle(const StokesParams *sp);

/**
 * Convert Stokes parameters back to a Jones vector.
 * Note: Stokes parameters lose absolute phase; only relative phase is recovered.
 *
 * @param sp       Stokes parameters
 * @return         Jones vector (normalized, with arbitrary absolute phase)
 */
JonesVector stokes_to_jones(const StokesParams *sp);

/* ---------------------------------------------------------------------------
 * L5: Polarization Optics — Jones Matrix Operators
 * --------------------------------------------------------------------------- */

/**
 * Apply a linear polarizer with transmission axis at angle θ.
 *   J' = P(θ)·J  where P(θ) = [cos²θ,      sinθ·cosθ ]
 *                               [sinθ·cosθ, sin²θ     ]
 *
 * @param jv       Input Jones vector
 * @param theta    Polarizer axis angle (rad)
 * @return         Output Jones vector
 */
JonesVector apply_linear_polarizer(const JonesVector *jv, double theta);

/**
 * Apply a quarter-wave plate (retarder) with fast axis at angle θ.
 *   J' = W(θ, Γ=π/2)·J
 *   W(θ, Γ) = R(-θ)·[exp(-jΓ/2), 0; 0, exp(+jΓ/2)]·R(θ)
 *
 * @param jv       Input Jones vector
 * @param fast_axis_angle   Fast axis orientation (rad)
 * @return         Output Jones vector
 */
JonesVector apply_quarter_wave_plate(const JonesVector *jv,
                                     double fast_axis_angle);

/**
 * Apply a half-wave plate with fast axis at angle θ.
 *
 * @param jv       Input Jones vector
 * @param fast_axis_angle   Fast axis orientation (rad)
 * @return         Output Jones vector
 */
JonesVector apply_half_wave_plate(const JonesVector *jv,
                                  double fast_axis_angle);

/**
 * Apply a general linear retarder.
 *   J' = W(θ, Γ)·J where Γ is the retardance in radians.
 *
 * @param jv       Input Jones vector
 * @param fast_axis_angle   Fast axis orientation (rad)
 * @param retardance        Retardance Γ (rad)
 * @return         Output Jones vector
 */
JonesVector apply_retarder(const JonesVector *jv, double fast_axis_angle,
                           double retardance);

/**
 * Apply a polarization rotator (e.g., Faraday rotation).
 *   J' = R(θ)·J  where R(θ) = [cosθ, -sinθ; sinθ, cosθ]
 *
 * @param jv       Input Jones vector
 * @param theta    Rotation angle (rad)
 * @return         Rotated Jones vector
 */
JonesVector apply_rotator(const JonesVector *jv, double theta);

/* ---------------------------------------------------------------------------
 * Poincaré Sphere Coordinates
 * --------------------------------------------------------------------------- */

/**
 * Compute Poincaré sphere coordinates from Stokes parameters.
 *   (s₁, s₂, s₃) = (S₁/S₀, S₂/S₀, S₃/S₀) on sphere of radius DOP
 *
 * @param sp       Stokes parameters
 * @param s1       [out] Normalized S₁ coordinate
 * @param s2       [out] Normalized S₂ coordinate
 * @param s3       [out] Normalized S₃ coordinate
 */
void poincare_sphere_coords(const StokesParams *sp,
                            double *s1, double *s2, double *s3);

/**
 * Compute angular separation on the Poincaré sphere.
 *   The great-circle angle between two polarization states.
 *
 * @param sp1, sp2   Two Stokes parameter sets
 * @return           Angular separation (rad)
 */
double poincare_sphere_separation(const StokesParams *sp1,
                                  const StokesParams *sp2);

#endif /* POLARIZATION_H */
