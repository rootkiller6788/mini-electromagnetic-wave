/**
 * @file    polarization.c
 * @brief   Jones Calculus and Stokes Parameter Implementation
 *
 * Implements the full polarization formalism:
 *   - Jones vector synthesis and classification
 *   - Polarization ellipse geometry (orientation ψ, ellipticity χ, axial ratio AR)
 *   - Stokes parameters and Poincaré sphere
 *   - Jones matrix operators (polarizers, retarders, rotators)
 *
 * Mathematical foundation:
 *
 *   Jones vector:  J = [E_x, E_y]ᵀ  where E_x = a_x·exp(jφ_x), E_y = a_y·exp(jφ_y)
 *
 *   Polarization ellipse (time evolution of Re{J·exp(jωt)}):
 *     E_x(t) = a_x·cos(ωt + φ_x)
 *     E_y(t) = a_y·cos(ωt + φ_y)
 *
 *   The tip of the E-field vector traces an ellipse.
 *
 *   Orientation angle ψ:  tan(2ψ) = (2·a_x·a_y·cos(Δφ)) / (a_x² - a_y²)
 *   Ellipticity angle χ:   sin(2χ) = (2·a_x·a_y·sin(Δφ)) / (a_x² + a_y²)
 *   where Δφ = φ_y - φ_x
 *
 *   Axial ratio: AR = |tan(χ)| = b/a  (minor/major, AR ≥ 1 by convention)
 *
 *   Stokes parameters (coherence matrix):
 *     S₀ = |E_x|² + |E_y|²                     (total intensity)
 *     S₁ = |E_x|² - |E_y|²                     (horizontal vs vertical)
 *     S₂ = E_x·E_y* + E_x*·E_y = 2·Re{E_x·E_y*}  (+45° vs -45°)
 *     S₃ = j·(E_x·E_y* - E_x*·E_y) = -2·Im{E_x·E_y*} (RCP vs LCP)
 *     Note: S₃ = -2·Im{E_x·E_y*} by our convention (RCP: S₃ > 0).
 *
 * References:
 *   - Born & Wolf (1999) §1.4, §10.8
 *   - Collett (1993) "Polarized Light" Ch.3-5
 *   - Hecht (2017) §8.2
 */

#include "plane_wave.h"
#include "polarization.h"
#include <complex.h>
#include <math.h>
#include <stdio.h>

/* ---------------------------------------------------------------------------
 * L1: Polarization Classification
 *
 * A fully polarized monochromatic wave can be:
 *   Linear:     Δφ = 0 or π  →  E_y/E_x is real
 *   Circular:   a_x = a_y and Δφ = ±π/2  →  equal amplitudes, quadrature phase
 *   Elliptical: otherwise
 *
 * Numerical tolerance for phase comparison: 1e-6 rad
 * --------------------------------------------------------------------------- */

PolarizationType classify_polarization(const JonesVector *jv) {
    double ax = cabs(jv->Ex);
    double ay = cabs(jv->Ey);
    double delta = carg(jv->Ey) - carg(jv->Ex);

    /* Normalize delta to [-π, π] */
    while (delta >  M_PI) delta -= 2.0 * M_PI;
    while (delta < -M_PI) delta += 2.0 * M_PI;

    /* Check for zero amplitude cases */
    if (ax < 1e-15 && ay < 1e-15) return POL_LINEAR_X;  /* degenerate */
    if (ax < 1e-15) return POL_LINEAR_Y;  /* pure y-polarized */
    if (ay < 1e-15) return POL_LINEAR_X;  /* pure x-polarized */

    /* Check phase difference */
    double sin_delta = sin(delta);

    int is_linear_phase = (fabs(sin_delta) < 1e-10);
    int is_equal_amp    = (fabs(ax - ay) < 1e-12 * (ax + ay + 1e-30));
    int is_quarter_wave = (fabs(fabs(delta) - M_PI_2) < 1e-10);

    if (is_linear_phase) {
        /* Determine orientation */
        double ratio = creal(jv->Ey / jv->Ex);
        if (fabs(ratio) < 1e-10) return POL_LINEAR_X;
        if (fabs(ratio) > 1e10)  return POL_LINEAR_Y;
        /* Determine angle */
        double angle = atan(ratio);
        if (fabs(angle - M_PI_4) < 1e-6)  return POL_LINEAR_45;
        if (fabs(angle + M_PI_4) < 1e-6)  return POL_LINEAR_135;
        return POL_LINEAR_X;  /* general linear → classify by x-proximity */
    }

    if (is_equal_amp && is_quarter_wave) {
        if (delta > 0.0) return POL_CIRCULAR_LEFT;  /* LCP: Ey leads Ex */
        else             return POL_CIRCULAR_RIGHT;  /* RCP: Ex leads Ey */
    }

    return POL_ELLIPTICAL;
}

/* ---------------------------------------------------------------------------
 * L2: Polarization Ellipse Parameters
 *
 * Derivation from parametric equations:
 *   x(t) = a_x·cos(ωt + φ_x)
 *   y(t) = a_y·cos(ωt + φ_y)
 *
 * Eliminating t gives the ellipse equation in (x,y) coordinates.
 *
 * Orientation angle ψ of the major axis:
 *   tan(2ψ) = (2·a_x·a_y·cos(Δφ)) / (a_x² - a_y²)
 *
 * When a_x = a_y, tan(2ψ) → ∞ → ψ = ±π/4
 *   sign determined by cos(Δφ): + → ψ = +π/4, - → ψ = -π/4
 *
 * Ellipticity angle χ (auxiliary angle of the inscribed ellipse):
 *   sin(2χ) = (2·a_x·a_y·sin(Δφ)) / (a_x² + a_y²)
 *
 * Axial ratio AR = |cot(χ)| or |tan(χ)| depending on convention.
 * We use AR = a_major / a_minor ≥ 1.
 *
 * When |χ| = π/4 → circular polarization (AR = 1)
 * When χ = 0 → linear polarization (AR = ∞)
 * --------------------------------------------------------------------------- */

void compute_polarization_ellipse(const JonesVector *jv,
                                  double *psi, double *chi,
                                  double *axial_ratio) {
    double ax = cabs(jv->Ex);
    double ay = cabs(jv->Ey);
    double delta = carg(jv->Ey) - carg(jv->Ex);

    /* Normalize delta to [-π, π] */
    while (delta >  M_PI) delta -= 2.0 * M_PI;
    while (delta < -M_PI) delta += 2.0 * M_PI;

    double cos_delta = cos(delta);
    double sin_delta = sin(delta);

    double sum_sq  = ax * ax + ay * ay;
    double diff_sq = ax * ax - ay * ay;
    double two_ab  = 2.0 * ax * ay;

    /* Orientation angle ψ: tan(2ψ) = (2·a_x·a_y·cosΔ) / (a_x² - a_y²) */
    if (fabs(diff_sq) < 1e-30) {
        /* Equal amplitudes: ψ = ±π/4 depending on sign of cosΔ */
        if (cos_delta >= 0.0) *psi =  M_PI_4;
        else                   *psi = -M_PI_4;
    } else {
        *psi = 0.5 * atan2(two_ab * cos_delta, diff_sq);
    }

    /* Ellipticity angle χ: sin(2χ) = (2·a_x·a_y·sinΔ) / (a_x² + a_y²) */
    if (sum_sq < 1e-30) {
        *chi = 0.0;
        *axial_ratio = HUGE_VAL;
        return;
    }

    double sin_2chi = (two_ab * sin_delta) / sum_sq;
    /* Clamp to [-1, 1] for numerical safety */
    if (sin_2chi >  1.0) sin_2chi =  1.0;
    if (sin_2chi < -1.0) sin_2chi = -1.0;

    *chi = 0.5 * asin(sin_2chi);

    /* Axial ratio: AR = |tan(χ)| if χ ≠ 0, else ∞ */
    if (fabs(*chi) < 1e-15) {
        *axial_ratio = HUGE_VAL;
    } else {
        double tan_chi = tan(fabs(*chi));
        *axial_ratio = 1.0 / tan_chi; /* AR = a_major/a_minor = 1/|tan χ| */
        if (*axial_ratio < 1.0) *axial_ratio = 1.0 / *axial_ratio; /* ensure ≥ 1 */
    }
}

int polarization_handedness(const JonesVector *jv) {
    double delta = carg(jv->Ey) - carg(jv->Ex);
    while (delta >  M_PI) delta -= 2.0 * M_PI;
    while (delta < -M_PI) delta += 2.0 * M_PI;

    if (fabs(delta) < 1e-10 || fabs(fabs(delta) - M_PI) < 1e-10) {
        return 0; /* linear — no handedness */
    }
    /* RCP: Ex leads Ey by π/2 → delta = -π/2
     * LCP: Ey leads Ex by π/2 → delta = +π/2  */
    return (delta > 0.0) ? 1 : -1;
    /* 1 = left-handed (counter-clockwise looking into source), -1 = right */
}

double polarization_phase_difference(const JonesVector *jv) {
    double delta = carg(jv->Ey) - carg(jv->Ex);
    while (delta >  M_PI) delta -= 2.0 * M_PI;
    while (delta < -M_PI) delta += 2.0 * M_PI;
    return delta;
}

/* ---------------------------------------------------------------------------
 * L2: Jones Vector Construction
 *
 * All returned Jones vectors are fully polarized (DOP = 1).
 * --------------------------------------------------------------------------- */

JonesVector jones_linear(double angle) {
    JonesVector jv;
    jv.Ex = cos(angle);
    jv.Ey = sin(angle);
    return jv;
}

JonesVector jones_circular(int handedness) {
    JonesVector jv;
    /* RCP (handedness = -1): J = (1/√2)·[1, -j]ᵀ
     * LCP (handedness = +1): J = (1/√2)·[1, +j]ᵀ */
    double inv_sqrt2 = 1.0 / sqrt(2.0);
    jv.Ex = inv_sqrt2;
    if (handedness > 0) {
        jv.Ey =  inv_sqrt2 * I;  /* +90° phase on y → LCP */
    } else {
        jv.Ey = -inv_sqrt2 * I;  /* -90° phase on y → RCP */
    }
    return jv;
}

JonesVector jones_elliptical(double a, double b, double phi, double delta) {
    /* E_x = a·cos(φ),  E_y = b·sin(φ)·exp(j·δ)
     * Normalized so that |J|² = 1 */
    JonesVector jv;
    jv.Ex = a * cos(phi);
    jv.Ey = b * sin(phi) * cexp(delta * I);

    /* Normalize */
    double norm = sqrt(cabs(jv.Ex) * cabs(jv.Ex) + cabs(jv.Ey) * cabs(jv.Ey));
    if (norm > 1e-30) {
        jv.Ex /= norm;
        jv.Ey /= norm;
    }
    return jv;
}

/* ---------------------------------------------------------------------------
 * L3: Stokes Parameters
 *
 * For a fully polarized wave (single Jones vector):
 *   S₀² = S₁² + S₂² + S₃²  (DOP = 1)
 *
 * The Stokes vector lives on the Poincaré sphere of radius S₀.
 *
 * Coordinates on Poincaré sphere:
 *   Latitude:  2χ  (ellipticity)
 *   Longitude: 2ψ  (orientation)
 *
 * Where the north pole (S₃ = S₀) is right-circular,
 * south pole (S₃ = -S₀) is left-circular,
 * and the equator (S₃ = 0) is all linear polarization states.
 * --------------------------------------------------------------------------- */

StokesParams jones_to_stokes(const JonesVector *jv) {
    StokesParams sp;
    double ax_sq = creal(jv->Ex * conj(jv->Ex));
    double ay_sq = creal(jv->Ey * conj(jv->Ey));
    double complex ExEy_star = jv->Ex * conj(jv->Ey);

    sp.S0 = ax_sq + ay_sq;
    sp.S1 = ax_sq - ay_sq;
    sp.S2 = 2.0 * creal(ExEy_star);
    sp.S3 = -2.0 * cimag(ExEy_star);

    return sp;
}

double stokes_degree_of_polarization(const StokesParams *sp) {
    if (sp->S0 <= 0.0) return 0.0;
    double sum_sq = sp->S1 * sp->S1 + sp->S2 * sp->S2 + sp->S3 * sp->S3;
    double dop = sqrt(sum_sq) / sp->S0;
    return (dop > 1.0) ? 1.0 : dop;
}

double stokes_orientation_angle(const StokesParams *sp) {
    /* ψ = (1/2)·atan2(S₂, S₁) */
    if (fabs(sp->S1) < 1e-30 && fabs(sp->S2) < 1e-30) {
        return 0.0; /* circular — orientation undefined, return 0 */
    }
    return 0.5 * atan2(sp->S2, sp->S1);
}

double stokes_ellipticity_angle(const StokesParams *sp) {
    /* χ = (1/2)·atan2(S₃, √(S₁² + S₂²)) */
    double radius = sqrt(sp->S1 * sp->S1 + sp->S2 * sp->S2);
    if (radius < 1e-30) {
        /* Pure circular: χ = ±π/4 */
        return (sp->S3 >= 0.0) ? M_PI_4 : -M_PI_4;
    }
    return 0.5 * atan2(sp->S3, radius);
}

JonesVector stokes_to_jones(const StokesParams *sp) {
    /* Reconstruct Jones vector up to absolute phase.
     * The absolute phase of Ex is set to 0 (real, non-negative). */
    JonesVector jv;

    if (sp->S0 <= 0.0) {
        jv.Ex = 0.0; jv.Ey = 0.0;
        return jv;
    }

    /* From S₀ and S₁:
     *   a_x² = (S₀ + S₁)/2,  a_y² = (S₀ - S₁)/2 */
    double ax_sq = 0.5 * (sp->S0 + sp->S1);
    double ay_sq = 0.5 * (sp->S0 - sp->S1);
    if (ax_sq < 0.0) ax_sq = 0.0;
    if (ay_sq < 0.0) ay_sq = 0.0;

    double ax = sqrt(ax_sq);
    double ay = sqrt(ay_sq);

    /* Relative phase Δφ from S₂ and S₃:
     *   S₂ = 2·a_x·a_y·cos(Δφ)
     *   S₃ = -2·a_x·a_y·sin(Δφ)
     * → Δφ = atan2(-S₃, S₂)  */

    jv.Ex = ax;  /* Real, non-negative (phase reference) */

    if (ax * ay < 1e-30) {
        /* One component zero: linear polarization */
        jv.Ey = ay;
    } else {
        double delta = atan2(-sp->S3, sp->S2);
        jv.Ey = ay * cexp(delta * I);
    }

    return jv;
}

/* ---------------------------------------------------------------------------
 * L5: Jones Matrix Operators
 *
 * Optical elements are represented as 2×2 complex Jones matrices J
 * that transform the input Jones vector:  J_out = J_operator · J_in
 *
 * Key matrices:
 *
 * Linear polarizer at angle θ:
 *   P(θ) = [ cos²θ,    sinθ·cosθ ]
 *          [ sinθ·cosθ, sin²θ     ]
 *
 * Rotator by angle α:
 *   R(α) = [ cosα, -sinα ]
 *          [ sinα,  cosα ]
 *
 * Retarder with retardance Γ and fast axis at angle θ:
 *   W(θ, Γ) = R(-θ) · [ exp(-jΓ/2), 0          ] · R(θ)
 *                     [ 0,           exp(+jΓ/2) ]
 *
 * The quarter-wave plate (Γ = π/2) and half-wave plate (Γ = π)
 * are special cases of the retarder.
 * --------------------------------------------------------------------------- */

JonesVector apply_linear_polarizer(const JonesVector *jv, double theta) {
    double c = cos(theta);
    double s = sin(theta);
    /* P(θ)·J = [c²·Ex + sc·Ey,  sc·Ex + s²·Ey] */
    JonesVector out;
    out.Ex = c * c * jv->Ex + s * c * jv->Ey;
    out.Ey = s * c * jv->Ex + s * s * jv->Ey;
    return out;
}

JonesVector apply_retarder(const JonesVector *jv, double fast_axis_angle,
                           double retardance) {
    double theta = fast_axis_angle;
    double c = cos(theta);
    double s = sin(theta);
    double half = retardance / 2.0;

    /* Phase shifts in the eigen-coordinate system */
    double complex e_neg = cexp(-half * I);
    double complex e_pos = cexp( half * I);

    /* W(θ, Γ) = R(-θ) · diag(e^{-jΓ/2}, e^{+jΓ/2}) · R(θ)
     *
     * Compute step by step:
     *   1. Rotate to eigen-coordinates:  J' = R(θ)·J
     *   2. Apply retardance:             J'' = diag(...)·J'
     *   3. Rotate back:                  J_out = R(-θ)·J''
     *
     * R(θ)·J = [c·Ex - s·Ey,  s·Ex + c·Ey]
     * R(-θ)·J'' = [c·J''x + s·J''y, -s·J''x + c·J''y]
     */

    /* Step 1: rotate into eigen-coordinates of the retarder */
    double complex Jp_x =  c * jv->Ex + s * jv->Ey;
    double complex Jp_y = -s * jv->Ex + c * jv->Ey;

    /* Step 2: apply phase retardance */
    double complex Jpp_x = e_neg * Jp_x;
    double complex Jpp_y = e_pos * Jp_y;

    /* Step 3: rotate back to lab frame */
    JonesVector out;
    out.Ex = c * Jpp_x - s * Jpp_y;
    out.Ey = s * Jpp_x + c * Jpp_y;
    return out;
}

JonesVector apply_quarter_wave_plate(const JonesVector *jv,
                                     double fast_axis_angle) {
    return apply_retarder(jv, fast_axis_angle, M_PI_2);
}

JonesVector apply_half_wave_plate(const JonesVector *jv,
                                  double fast_axis_angle) {
    return apply_retarder(jv, fast_axis_angle, M_PI);
}

JonesVector apply_rotator(const JonesVector *jv, double theta) {
    double c = cos(theta);
    double s = sin(theta);
    JonesVector out;
    out.Ex = c * jv->Ex - s * jv->Ey;
    out.Ey = s * jv->Ex + c * jv->Ey;
    return out;
}

/* ---------------------------------------------------------------------------
 * Poincaré Sphere
 *
 * The Poincaré sphere maps each fully polarized state to a point on a sphere
 * of radius S₀:
 *
 *   (s₁, s₂, s₃) = (S₁/S₀, S₂/S₀, S₃/S₀)
 *
 * Spherical coordinates:
 *   2ψ = atan2(s₂, s₁)  (longitude: 2× orientation angle)
 *   2χ = atan2(s₃, √(s₁² + s₂²))  (latitude: 2× ellipticity angle)
 *
 * Orthogonal polarizations map to antipodal points on the sphere.
 * --------------------------------------------------------------------------- */

void poincare_sphere_coords(const StokesParams *sp,
                            double *s1, double *s2, double *s3) {
    if (sp->S0 <= 0.0) {
        *s1 = *s2 = *s3 = 0.0;
        return;
    }
    *s1 = sp->S1 / sp->S0;
    *s2 = sp->S2 / sp->S0;
    *s3 = sp->S3 / sp->S0;
}

double poincare_sphere_separation(const StokesParams *sp1,
                                  const StokesParams *sp2) {
    /* Great-circle angle between two points on the Poincaré sphere.
     * cos(2γ) = s₁·s₁' + s₂·s₂' + s₃·s₃'
     *
     * The angular separation on the Poincaré sphere is twice the
     * physical angular separation between the corresponding polarization states.
     */
    double s1a, s2a, s3a, s1b, s2b, s3b;
    poincare_sphere_coords(sp1, &s1a, &s2a, &s3a);
    poincare_sphere_coords(sp2, &s1b, &s2b, &s3b);

    double dot = s1a * s1b + s2a * s2b + s3a * s3b;
    /* Clamp for numerical safety */
    if (dot >  1.0) dot =  1.0;
    if (dot < -1.0) dot = -1.0;

    return acos(dot);
}
