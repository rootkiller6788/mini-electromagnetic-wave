/**
 * @file    plane_wave.h
 * @brief   Uniform Plane Wave — Core Definitions and Parameters
 *
 * References:
 *   - Ulaby & Ravaioli, "Fundamentals of Applied Electromagnetics" (2015), Ch.7
 *   - Balanis, "Advanced Engineering Electromagnetics" (2012), Ch.4
 *   - Jackson, "Classical Electrodynamics" (1998), Ch.7
 *
 * Courses: MIT 6.630, Stanford EE247, Berkeley EE117, ETH 227-0455
 *
 * Knowledge Coverage:
 *   L1 — Plane wave definition, wave vector, wave impedance, Poynting vector
 *   L2 — TEM wave, phase/group velocity, dispersion
 *   L3 — Complex phasor representation, Helmholtz equation
 *   L4 — Poynting theorem, wave equation from Maxwell
 */

#ifndef PLANE_WAVE_H
#define PLANE_WAVE_H

#include <complex.h>
#include <math.h>
#include <stddef.h>

/* ---------------------------------------------------------------------------
 * L1: Core Type Definitions
 * --------------------------------------------------------------------------- */

/** Material constitutive parameters */
typedef struct {
    double epsilon_r;   /**< Relative permittivity (dimensionless)              */
    double mu_r;        /**< Relative permeability (dimensionless)              */
    double sigma;       /**< Conductivity (S/m)                                */
    double epsilon_pp;  /**< Imaginary part of permittivity (dielectric loss)  */
    double mu_pp;       /**< Imaginary part of permeability (magnetic loss)    */
} MediumParams;

/** Wave propagation constants for a given medium */
typedef struct {
    double frequency;       /**< Frequency f (Hz)                              */
    double omega;           /**< Angular frequency ω = 2πf (rad/s)             */
    double wavelength;      /**< Wavelength λ = 2π/β (m)                      */
    double phase_constant;  /**< Phase constant β = Re{k} (rad/m)              */
    double attenuation;     /**< Attenuation constant α = Im{k} (Np/m)         */
    double wave_number;     /**< |k| magnitude (rad/m)                         */
    double complex k;       /**< Complex wave number k = β - jα               */
    double phase_velocity;  /**< v_p = ω/β (m/s)                              */
    double group_velocity;  /**< v_g = dω/dβ (m/s)                             */
    double intrinsic_impedance; /**< η = √(μ/ε) (Ω) — complex for lossy      */
    double complex eta;     /**< Complex intrinsic impedance (Ω)               */
    double skin_depth;      /**< δ = 1/α (m) for good conductors              */
    double loss_tangent;    /**< tan δ = σ/(ωε) or ε''/ε'                     */
} WaveParams;

/** Polarization state enumeration */
typedef enum {
    POL_LINEAR_X,           /**< Linear polarization along x                   */
    POL_LINEAR_Y,           /**< Linear polarization along y                   */
    POL_LINEAR_45,          /**< Linear at 45°                                */
    POL_LINEAR_135,         /**< Linear at 135° (-45°)                       */
    POL_CIRCULAR_RIGHT,     /**< Right-hand circular (RCP)                    */
    POL_CIRCULAR_LEFT,      /**< Left-hand circular (LCP)                     */
    POL_ELLIPTICAL          /**< General elliptical                           */
} PolarizationType;

/** Jones vector representation (complex 2-element column) */
typedef struct {
    double complex Ex;      /**< x-component (complex amplitude)               */
    double complex Ey;      /**< y-component (complex amplitude)               */
} JonesVector;

/** Stokes parameters (S0, S1, S2, S3) — real-valued */
typedef struct {
    double S0;              /**< Total intensity                               */
    double S1;              /**< Horizontal vs vertical preference             */
    double S2;              /**< +45° vs -45° preference                      */
    double S3;              /**< Right vs left circular preference             */
} StokesParams;

/** Poynting vector (instantaneous) */
typedef struct {
    double Sx;              /**< x-component of power flow (W/m²)             */
    double Sy;              /**< y-component of power flow (W/m²)             */
    double Sz;              /**< z-component of power flow (W/m²)             */
} PoyntingVector;

/** Time-averaged Poynting vector (complex) */
typedef struct {
    double complex Sav_x;   /**< x-component of complex Poynting vector       */
    double complex Sav_y;   /**< y-component of complex Poynting vector       */
    double complex Sav_z;   /**< z-component of complex Poynting vector       */
} PoyntingComplex;

/* ---------------------------------------------------------------------------
 * Physical Constants
 * --------------------------------------------------------------------------- */

/* Portable math constants (C11 does not mandate M_PI, M_PI_2 etc.) */
#ifndef M_PI
#define M_PI        3.14159265358979323846
#endif
#ifndef M_PI_2
#define M_PI_2      1.57079632679489661923
#endif
#ifndef M_PI_4
#define M_PI_4      0.78539816339744830962
#endif

#define EPSILON_0   8.8541878128e-12  /**< Vacuum permittivity (F/m)         */
#define MU_0        1.25663706212e-6  /**< Vacuum permeability (H/m)         */
#define C0          299792458.0       /**< Speed of light in vacuum (m/s)    */
#define ETA_0       376.730313668     /**< Intrinsic impedance of free space  */

/* ---------------------------------------------------------------------------
 * L2: Wave Parameter Computation
 * --------------------------------------------------------------------------- */

/**
 * Compute all wave parameters for a given medium at a given frequency.
 *
 * Derivation:
 *   ε = ε₀·ε_r, μ = μ₀·μ_r
 *   k = ω·√(μ·ε) complex for lossy media
 *   η = √(μ/ε) intrinsic wave impedance
 *
 * @param medium    Material constitutive parameters
 * @param freq_hz   Frequency in Hz
 * @param wp        [out] Computed wave parameters
 */
void compute_wave_params(const MediumParams *medium, double freq_hz,
                         WaveParams *wp);

/**
 * Compute the complex permittivity including conductivity losses.
 *   ε_c = ε₀·ε_r - j·(σ/ω + ε₀·ε_r·tanδ_equivalent)
 *
 * @param medium   Material parameters
 * @param omega    Angular frequency (rad/s)
 * @return         Complex permittivity ε_c
 */
double complex compute_complex_permittivity(const MediumParams *medium,
                                            double omega);

/**
 * Compute the complex permeability including magnetic losses.
 *   μ_c = μ₀·μ_r - j·μ₀·μ_pp
 *
 * @param medium   Material parameters
 * @param omega    Angular frequency (rad/s)
 * @return         Complex permeability μ_c
 */
double complex compute_complex_permeability(const MediumParams *medium,
                                            double omega);

/**
 * Compute the complex wave number.
 *   k = ω·√(μ_c·ε_c) = β - jα
 *
 * @param medium   Material parameters
 * @param omega    Angular frequency (rad/s)
 * @return         Complex wave number k
 */
double complex compute_wave_number(const MediumParams *medium, double omega);

/**
 * Compute intrinsic impedance of the medium.
 *   η = √(μ_c/ε_c) for uniform plane wave
 *
 * @param medium   Material parameters
 * @param omega    Angular frequency (rad/s)
 * @return         Complex intrinsic impedance η (Ω)
 */
double complex compute_intrinsic_impedance(const MediumParams *medium,
                                           double omega);

/**
 * Compute skin depth for good conductors.
 *   δ = √(2/(ω·μ·σ)) where σ ≫ ωε
 *
 * @param medium   Material parameters (must be conductive)
 * @param omega    Angular frequency (rad/s)
 * @return         Skin depth δ (m)
 */
double compute_skin_depth(const MediumParams *medium, double omega);

/* ---------------------------------------------------------------------------
 * L3: Phasor Field Evaluation
 * --------------------------------------------------------------------------- */

/**
 * Evaluate the complex phasor electric field of a +z propagating plane wave.
 *   E(z) = E₀·exp(-jkz)
 * where E₀ = (Ex0, Ey0) is the complex amplitude at z=0.
 *
 * @param E0       Complex amplitude vector at origin
 * @param k        Complex wave number
 * @param z        Position (m)
 * @param Ex       [out] Ex at position z
 * @param Ey       [out] Ey at position z
 */
void eval_plane_wave_phasor(const JonesVector *E0, double complex k,
                            double z, double complex *Ex, double complex *Ey);

/**
 * Evaluate the time-domain electric field.
 *   e(z,t) = Re{ E(z)·exp(jωt) }
 *
 * @param E0       Complex amplitude at origin
 * @param k        Wave number (real for lossless; complex for lossy)
 * @param z        Position (m)
 * @param omega    Angular frequency (rad/s)
 * @param t        Time (s)
 * @param Ex_t     [out] Instantaneous Ex
 * @param Ey_t     [out] Instantaneous Ey
 */
void eval_plane_wave_time(const JonesVector *E0, double complex k,
                          double z, double omega, double t,
                          double *Ex_t, double *Ey_t);

/**
 * Compute the associated H-field from E-field via the plane-wave relation.
 *   H = (k̂ × E) / η  where k̂ is the unit vector in propagation direction
 *
 * For +z propagation: Hy = Ex/η, Hx = -Ey/η
 *
 * @param E        Electric field components
 * @param eta      Complex intrinsic impedance
 * @param Hx       [out] x-component of H-field
 * @param Hy       [out] y-component of H-field
 */
void e_field_to_h_field(double complex Ex, double complex Ey,
                        double complex eta,
                        double complex *Hx, double complex *Hy);

/* ---------------------------------------------------------------------------
 * L4: Power and Poynting Vector
 * --------------------------------------------------------------------------- */

/**
 * Compute time-averaged Poynting vector for a plane wave.
 *   ⟨S⟩ = (1/2) Re{E × H*}
 *
 * For +z propagating TEM wave:
 *   ⟨Sz⟩ = (|Ex|² + |Ey|²) / (2·η₀) for lossless medium
 *
 * @param Ex       Complex Ex field component
 * @param Ey       Complex Ey field component
 * @param eta      Complex intrinsic impedance
 * @param Sav      [out] Time-averaged Poynting vector
 */
void compute_average_poynting(double complex Ex, double complex Ey,
                               double complex eta, PoyntingVector *Sav);

/**
 * Compute instantaneous Poynting vector at (z, t).
 *   S(z,t) = E(z,t) × H(z,t)
 *
 * @param E0       Complex amplitude at origin
 * @param k        Wave number
 * @param z        Position (m)
 * @param omega    Angular frequency
 * @param t        Time (s)
 * @param eta      Intrinsic impedance
 * @param S        [out] Instantaneous Poynting vector
 */
void compute_instantaneous_poynting(const JonesVector *E0, double complex k,
                                    double z, double omega, double t,
                                    double complex eta, PoyntingVector *S);

/**
 * Compute the power density (magnitude of time-averaged Poynting vector).
 *   |⟨S⟩| = (|Ex|² + |Ey|²) / (2·|η|) for lossless
 *
 * @param Ex, Ey   Complex field amplitudes
 * @param eta      Intrinsic impedance
 * @return         Power density (W/m²)
 */
double compute_power_density(double complex Ex, double complex Ey,
                              double complex eta);

/* ---------------------------------------------------------------------------
 * Dispersion and Velocity
 * --------------------------------------------------------------------------- */

/**
 * Compute phase velocity from β(ω).
 *   v_p = ω / β
 *
 * @param omega    Angular frequency (rad/s)
 * @param beta     Phase constant (rad/m)
 * @return         Phase velocity (m/s)
 */
double compute_phase_velocity(double omega, double beta);

/**
 * Compute group velocity via numerical derivative.
 *   v_g = dω/dβ ≈ Δω/Δβ
 *
 * @param omega1, omega2   Two nearby frequencies
 * @param beta1, beta2     Corresponding phase constants
 * @return                 Group velocity (m/s)
 */
double compute_group_velocity(double omega1, double omega2,
                               double beta1, double beta2);

/**
 * Compute the refractive index of a medium.
 *   n = √(ε_r·μ_r)  (real part for low-loss media)
 *
 * @param medium   Material parameters
 * @return         Refractive index n
 */
double compute_refractive_index(const MediumParams *medium);

#endif /* PLANE_WAVE_H */
