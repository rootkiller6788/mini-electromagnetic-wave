/**
 * @file    multipole.h
 * @brief   Multipole Expansion — Spherical Harmonics and Far-Field Approximations
 *
 * @details Implements the multipole expansion technique for electrostatic and
 *          magnetostatic fields. When the source distribution is localized and
 *          the field point is far away (r ≫ r'), the potential can be expanded
 *          in powers of 1/r with coefficients given by multipole moments.
 *
 * Knowledge Mapping:
 *   L1: Monopole, dipole, quadrupole, octupole moments
 *   L2: Far-field approximation, convergence of multipole series
 *   L3: Spherical harmonics Y_{ℓm}, Legendre polynomials P_ℓ
 *   L4: Uniqueness of multipole expansion
 *   L5: Multipole-to-local translation (FMM basics)
 *   L6: Dipole-dipole interaction energy
 *
 * Reference: Jackson (1999), Ch.4
 *            Greengard & Rokhlin, "A Fast Algorithm for Particle Simulations" (1987)
 */

#ifndef MULTIPOLE_H
#define MULTIPOLE_H

#include "field_types.h"

/* ─── L3: Legendre Polynomials ────────────────────────────────────────────── */

/**
 * @brief Evaluate the Legendre polynomial P_ℓ(x) at argument x ∈ [-1, 1].
 *
 *        Defined by Rodrigues' formula:
 *        P_ℓ(x) = (1 / 2^ℓ·ℓ!) · d^ℓ/dx^ℓ [(x² - 1)^ℓ]
 *
 *        Recurrence relation:
 *        P₀(x) = 1
 *        P₁(x) = x
 *        P_{ℓ+1}(x) = [(2ℓ+1)·x·P_ℓ(x) - ℓ·P_{ℓ-1}(x)] / (ℓ+1)
 *
 * @param ell   Order ℓ (degree of polynomial)
 * @param x     Argument (-1 ≤ x ≤ 1)
 * @return      P_ℓ(x)
 *
 * Complexity: O(ℓ)
 */
double  legendre_P(int ell, double x);

/**
 * @brief Evaluate the associated Legendre function P_ℓ^m(x).
 *
 *        P_ℓ^m(x) = (-1)^m · (1 - x²)^{m/2} · d^m/dx^m P_ℓ(x)
 *
 *        Condon-Shortley phase convention.
 *
 * @param ell   Degree ℓ (0, 1, 2, ...)
 * @param m     Order m (0 ≤ m ≤ ℓ)
 * @param x     Argument (-1 ≤ x ≤ 1)
 * @return      P_ℓ^m(x)
 */
double  legendre_P_assoc(int ell, int m, double x);

/* ─── L3: Spherical Harmonics ─────────────────────────────────────────────── */

/**
 * @brief Evaluate the real spherical harmonic function Y_{ℓm}(θ, φ).
 *
 *        Real spherical harmonics form a complete orthonormal basis
 *        on the unit sphere S².
 *
 *        Orthonormality: ∫ Y_{ℓm}·Y_{ℓ'm'} dΩ = δ_{ℓℓ'}·δ_{mm'}
 *
 *        For m ≥ 0:  Y_{ℓm}(θ,φ) = N_{ℓm} · P_ℓ^m(cos θ) · cos(mφ)
 *        For m < 0:  Y_{ℓm}(θ,φ) = N_{ℓ|m|} · P_ℓ^{|m|}(cos θ) · sin(|m|φ)
 *
 * @param ell   Degree ℓ ≥ 0
 * @param m     Order -ℓ ≤ m ≤ ℓ
 * @param theta Polar angle [0, π] [rad]
 * @param phi   Azimuthal angle [0, 2π] [rad]
 * @return      Y_{ℓm}(θ, φ)
 */
double  spherical_harmonic_real(int ell, int m, double theta, double phi);

/**
 * @brief Evaluate the normalization factor N_{ℓm} for real spherical harmonics.
 *
 *        N_{ℓm} = √[(2ℓ+1)·(ℓ-|m|)! / (2π·δ_m·(ℓ+|m|)!)]
 *
 *        where δ_m = 2 if m = 0, else 1.
 */
double  spherical_harmonic_norm(int ell, int m);

/* ─── L1: Electrostatic Multipole Moments ──────────────────────────────────── */

/**
 * @brief Compute electrostatic multipole moments up to a given order
 *        from a discrete set of point charges.
 *
 *        Monopole (ℓ=0): Q = Σ q_i
 *        Dipole (ℓ=1):   p_α = Σ q_i·r_iα
 *        Quadrupole (ℓ=2): Q_{αβ} = Σ q_i·(3r_iα·r_iβ - r_i²·δ_{αβ})
 *
 *        These are Cartesian moments. The spherical multipole moments
 *        are: q_{ℓm} = Σ q_i·r_i^ℓ·Y_{ℓm}(θ_i, φ_i)
 *
 * @param charges   Array of point charges
 * @param N         Number of charges
 * @param max_order Maximum multipole order ℓ_max
 * @param result    Output multipole moments struct
 *
 * Complexity: O(N · ℓ_max²)
 */
void  multipole_compute_electrostatic(const PointCharge *charges,
                                       size_t N, int max_order,
                                       MultipoleMoments *result);

/**
 * @brief Compute electrostatic multipole moments from a continuous
 *        charge distribution ρ(r).
 *
 * @param dist      Volume charge distribution
 * @param max_order Maximum order
 * @param result    Output multipole moments
 */
void  multipole_compute_volume(const ChargeDistribution *dist,
                                int max_order,
                                MultipoleMoments *result);

/**
 * @brief Translate multipole moments from origin to a new center.
 *
 *        Given moments q_{ℓm} about origin O, compute moments q'_{ℓm}
 *        about a new center O' = O + d.
 *
 *        Uses the multipole-to-multipole (M2M) translation operator.
 *
 * @param moments      Input moments about original center
 * @param translation  Translation vector d
 * @param result       Output moments about new center
 */
void  multipole_translate(const MultipoleMoments *moments,
                           Vec3 translation,
                           MultipoleMoments *result);

/* ─── L5: Far-Field Potential from Multipole Moments ──────────────────────── */

/**
 * @brief Compute electrostatic potential at a far-field point using
 *        multipole expansion up to the computed order.
 *
 *        V(r) = (1/4πε₀·ε_r) Σ_{ℓ=0}^{ℓ_max} Σ_{m=-ℓ}^{ℓ}
 *               q_{ℓm} · Y_{ℓm}(θ, φ) / r^{ℓ+1}
 *
 * @param moments    Multipole moments
 * @param field_pt   Far-field evaluation point
 * @param epsilon_r  Relative permittivity
 * @return           Approximate potential V [V]
 */
double  multipole_potential(const MultipoleMoments *moments,
                             Vec3 field_pt,
                             double epsilon_r);

/**
 * @brief Compute electric field at a far-field point using multipole expansion.
 *
 *        E(r) = -∇V(r)  (computed analytically from the expansion)
 *
 * @param moments    Multipole moments
 * @param field_pt   Far-field evaluation point
 * @param epsilon_r  Relative permittivity
 * @return           Approximate electric field [V/m]
 */
ElectricField  multipole_electric_field(const MultipoleMoments *moments,
                                         Vec3 field_pt,
                                         double epsilon_r);

/**
 * @brief Estimate the truncation error of the multipole expansion.
 *
 *        For a source distribution of extent a, at distance r > a,
 *        the relative error after ℓ_max terms is approximately:
 *        ε ≈ (a/r)^{ℓ_max+1}
 *
 * @param extent     Source extent a [m]
 * @param distance   Field point distance r [m]
 * @param order      Highest order ℓ_max kept
 * @return           Estimated relative truncation error
 */
double  multipole_truncation_error(double extent, double distance,
                                    int order);

/* ─── L6: Dipole-Dipole Interaction ──────────────────────────────────────── */

/**
 * @brief Compute the interaction energy between two electric dipoles.
 *
 *        U_{12} = (1/4πε₀·ε_r·r³) · [p₁·p₂ - 3(p₁·r̂)(p₂·r̂)]
 *
 *        where r is the vector from dipole 2 to dipole 1.
 *
 * @param d1         First dipole
 * @param d2         Second dipole
 * @param epsilon_r  Relative permittivity
 * @return           Interaction energy [J]
 */
double  dipole_dipole_interaction_energy(const ElectricDipole *d1,
                                          const ElectricDipole *d2,
                                          double epsilon_r);

/**
 * @brief Compute the force between two electric dipoles.
 *
 *        F₁₂ = -∇U₁₂ (computed analytically)
 *
 * @param d1         First dipole
 * @param d2         Second dipole
 * @param epsilon_r  Relative permittivity
 * @return           Force vector on dipole 1 due to dipole 2 [N]
 */
Vec3  dipole_dipole_force(const ElectricDipole *d1,
                           const ElectricDipole *d2,
                           double epsilon_r);

#endif /* MULTIPOLE_H */
