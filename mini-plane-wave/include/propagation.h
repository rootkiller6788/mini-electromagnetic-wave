/**
 * @file    propagation.h
 * @brief   Plane Wave Propagation — Solvers for Homogeneous & Inhomogeneous Media
 *
 * References:
 *   - Ulaby & Ravaioli, "Fundamentals of Applied Electromagnetics" (2015), Ch.7-8
 *   - Taflove & Hagness, "Computational Electrodynamics: FDTD" (2005)
 *   - Balanis, "Advanced Engineering Electromagnetics" (2012), Ch.5
 *
 * Courses: MIT 6.630, Michigan EECS 411, Georgia Tech ECE 6350
 *
 * Knowledge Coverage:
 *   L1 — Propagation constant, attenuation, phase constant, skin depth
 *   L2 — Lossy media propagation, good conductor approximation
 *   L3 — 1D FDTD method (Yee algorithm), Helmholtz equation discretization
 *   L4 — Poynting theorem verification in propagation
 *   L5 — Numerical wave propagation solvers
 *   L6 — Standing wave pattern, VSWR computation
 */

#ifndef PROPAGATION_H
#define PROPAGATION_H

#include "plane_wave.h"
#include <complex.h>

/* ---------------------------------------------------------------------------
 * L1: Propagation Constant Decomposition
 * --------------------------------------------------------------------------- */

/**
 * Extract attenuation constant α and phase constant β from complex k.
 *   α = -Im{k}  (if k = β - jα by convention)
 *   β = Re{k}
 *
 * Adjust sign based on convention: some texts use k = β - jα, others k = α + jβ.
 * We adopt k = β - jα (e^{-jkz} = e^{-αz}·e^{-jβz} for +z propagation).
 *
 * @param k        Complex wave number
 * @param alpha    [out] Attenuation constant (Np/m)
 * @param beta     [out] Phase constant (rad/m)
 */
void decompose_wave_number(double complex k, double *alpha, double *beta);

/**
 * Compute the attenuation in dB per meter from α.
 *   α_dB = 20·log10(e)·α ≈ 8.686·α (dB/m)
 *
 * @param alpha    Attenuation constant (Np/m)
 * @return         Attenuation (dB/m)
 */
double alpha_to_db_per_meter(double alpha);

/**
 * Convert attenuation from dB/m to Np/m.
 *   α = α_dB / (20·log10(e)) ≈ α_dB / 8.686
 */
double db_per_meter_to_alpha(double db_per_m);

/* ---------------------------------------------------------------------------
 * L2: Good Conductor and Low-Loss Approximations
 * --------------------------------------------------------------------------- */

/**
 * Check if a medium qualifies as a "good conductor" at given frequency.
 *   Criterion: σ / (ω·ε') ≥ 100
 *
 * @param medium   Material parameters
 * @param omega    Angular frequency (rad/s)
 * @return         1 if good conductor, 0 otherwise
 */
int is_good_conductor(const MediumParams *medium, double omega);

/**
 * Check if a medium qualifies as "low-loss dielectric".
 *   Criterion: σ / (ω·ε') ≤ 0.01 and μ'' ≪ μ'
 *
 * @param medium   Material parameters
 * @param omega    Angular frequency (rad/s)
 * @return         1 if low-loss dielectric, 0 otherwise
 */
int is_low_loss_dielectric(const MediumParams *medium, double omega);

/**
 * Good conductor approximation for α and β.
 *   α ≈ β ≈ √(π·f·μ·σ)  (both equal in good conductors)
 *   η ≈ (1+j)·√(π·f·μ/σ) — surface impedance
 *
 * @param medium   Material parameters
 * @param omega    Angular frequency (rad/s)
 * @param alpha    [out] Attenuation constant approximation
 * @param beta     [out] Phase constant approximation
 * @return         Complex surface impedance
 */
double complex good_conductor_approx(const MediumParams *medium, double omega,
                                     double *alpha, double *beta);

/**
 * Low-loss dielectric approximation.
 *   α ≈ (σ/2)·√(μ/ε') = (σ/2)·η
 *   β ≈ ω·√(μ·ε')
 *
 * @param medium   Material parameters
 * @param omega    Angular frequency (rad/s)
 * @param alpha    [out] Attenuation constant approximation
 * @param beta     [out] Phase constant approximation
 */
void low_loss_dielectric_approx(const MediumParams *medium, double omega,
                                double *alpha, double *beta);

/* ---------------------------------------------------------------------------
 * L3: 1D Propagation Solvers
 * --------------------------------------------------------------------------- */

/**
 * Propagate a plane wave through a homogeneous medium over distance d.
 *
 * E(z=d) = E(z=0)·exp(-jkd)
 * where k is the complex wave number.
 *
 * Power at distance d: |E(d)|² / (2·|η|) = |E(0)|²·exp(-2αd) / (2·|η|)
 *
 * @param E0       Complex field at z=0
 * @param k        Complex wave number
 * @param distance Propagation distance (m)
 * @param E_out    [out] Complex field at z=d
 */
void propagate_plane_wave(const JonesVector *E0, double complex k,
                          double distance, JonesVector *E_out);

/**
 * Compute the phase accumulation over propagation distance d.
 *   φ = β·d (radians)
 *
 * @param beta     Phase constant (rad/m)
 * @param distance Distance (m)
 * @return         Accumulated phase (rad)
 */
double phase_accumulation(double beta, double distance);

/**
 * Compute the attenuation factor over distance d.
 *   L = exp(-α·d)  (amplitude ratio)
 *
 * @param alpha    Attenuation constant (Np/m)
 * @param distance Distance (m)
 * @return         Amplitude attenuation factor (≤ 1)
 */
double attenuation_factor(double alpha, double distance);

/**
 * Compute propagation time (group delay) over distance d.
 *   τ_g = d / v_g = d/(dω/dβ) ≈ d·Δβ/Δω
 *
 * @param distance Distance (m)
 * @param vg       Group velocity (m/s)
 * @return         Group delay (s)
 */
double group_delay(double distance, double vg);

/* ---------------------------------------------------------------------------
 * L5: 1D Finite-Difference Time-Domain (FDTD)
 * --------------------------------------------------------------------------- */

/**
 * FDTD grid state for 1D plane wave propagation.
 *
 * Grid:  Ez[0..Nz] in space, sampled at integer time steps
 * Fields are staggered in space and time (Yee grid):
 *   Ez at integer spatial steps, Hy at half-integer spatial steps
 *   E at integer time, H at half-integer time
 */
typedef struct {
    int Nz;                 /**< Number of spatial cells                   */
    double dz;              /**< Spatial step (m)                          */
    double dt;              /**< Time step (s)                             */
    double *Ez;             /**< Electric field array (Nz+1 samples)       */
    double *Hy;             /**< Magnetic field array (Nz samples)         */
    double epsilon;         /**< Permittivity of medium (F/m)              */
    double mu;              /**< Permeability of medium (H/m)              */
    double sigma;           /**< Conductivity (S/m)                        */
    double sigma_star;      /**< Equivalent magnetic loss (Ω/m²)           */
} FDTD1D;

/**
 * Initialize a 1D FDTD grid.
 *
 * Stability criterion (Courant condition):
 *   dt ≤ dz / c  where c is the speed of light in the medium
 *
 * @param fdtd     [out] FDTD state
 * @param Nz       Number of spatial cells
 * @param dz       Spatial step (m)
 * @param epsilon  Permittivity (F/m)
 * @param mu       Permeability (H/m)
 * @param sigma    Conductivity (S/m)
 * @return         0 on success, -1 if parameters violate stability
 */
int fdtd1d_init(FDTD1D *fdtd, int Nz, double dz,
                double epsilon, double mu, double sigma);

/**
 * Advance the FDTD simulation by one time step (Yee leapfrog).
 *
 * Update sequence:
 *   1. Update H (magnetic field) at half-integer time
 *   2. Update E (electric field) at integer time
 *   3. Apply source excitation
 *   4. Apply boundary conditions
 *
 * @param fdtd     FDTD state
 */
void fdtd1d_step(FDTD1D *fdtd);

/**
 * Inject a source waveform at a given spatial index.
 *
 * Supported source types:
 *   - Gaussian pulse:  exp(-((t-t0)/τ)²)
 *   - Sine wave:       sin(ω·t)
 *   - Modulated sine:  sin(ω·t)·exp(-((t-t0)/τ)²)
 *
 * @param fdtd     FDTD state
 * @param src_idx  Grid index for source injection (0 to Nz)
 * @param t        Current simulation time (s)
 */
void fdtd1d_source_gaussian(FDTD1D *fdtd, int src_idx, double t,
                            double t0, double tau);

/**
 * Apply Mur first-order absorbing boundary condition at grid ends.
 *
 * @param fdtd     FDTD state
 */
void fdtd1d_mur_abc(FDTD1D *fdtd);

/**
 * Free FDTD grid memory.
 */
void fdtd1d_free(FDTD1D *fdtd);

/* ---------------------------------------------------------------------------
 * L6: Standing Wave and VSWR
 * --------------------------------------------------------------------------- */

/**
 * Compute the standing wave pattern along z for a given reflection.
 *
 *   |E(z)| = |E_inc|·√(1 + |Γ|² + 2|Γ|·cos(2βz - φ_Γ))
 *
 * where φ_Γ is the phase of the reflection coefficient.
 *
 * @param z        Array of positions (m)
 * @param nz       Number of positions
 * @param e_inc    Incident field amplitude
 * @param gamma    Complex reflection coefficient at load (z=0)
 * @param beta     Phase constant (rad/m)
 * @param e_mag    [out] |E| at each position
 */
void standing_wave_pattern(const double *z, int nz, double e_inc,
                           double complex gamma, double beta,
                           double *e_mag);

/**
 * Compute VSWR from reflection coefficient.
 *   VSWR = (1 + |Γ|)/(1 - |Γ|)
 *
 * @param gamma_mag    |Γ| (0 to 1)
 * @return             VSWR (≥ 1)
 */
double compute_vswr(double gamma_mag);

/**
 * Find the positions of voltage maxima and minima in a standing wave pattern.
 *
 * Maxima at: 2βz_max - φ_Γ = 2nπ  →  z_max = (2nπ + φ_Γ)/(2β)
 * Minima at: 2βz_min - φ_Γ = (2n+1)π → z_min = ((2n+1)π + φ_Γ)/(2β)
 *
 * @param gamma    Complex reflection coefficient
 * @param beta     Phase constant (rad/m)
 * @param n        Order (0 for first max/min from load)
 * @param z_max    [out] Position of nth maximum (m)
 * @param z_min    [out] Position of nth minimum (m)
 */
void voltage_max_min_positions(double complex gamma, double beta, int n,
                               double *z_max, double *z_min);

#endif /* PROPAGATION_H */
