/**
 * @file tl_parameters.h
 * @brief Transmission Line Distributed Parameters for Common Geometries
 *
 * Reference: Ulaby & Ravaioli (2015) §2.7, Pozar (2012) §3.8
 *            Wadell "Transmission Line Design Handbook" (1991)
 *
 * Knowledge: L1 (Definitions) — R,L,G,C for coax, microstrip, stripline,
 *             twin-lead, twisted pair, coplanar waveguide.
 *             L2 (Core Concepts) — geometry-to-parameter mapping.
 *             L3 (Math Structures) — analytic formulas from EM theory.
 */

#ifndef TL_PARAMETERS_H
#define TL_PARAMETERS_H

#include "transmission_line.h"

/* ---- Coaxial Cable ---------------------------------------------------- */

/**
 * Coax parameters:
 *   L = (μ₀ μᵣ / 2π) ln(b/a)                       [H/m]
 *   C = (2π ε₀ εᵣ) / ln(b/a)                       [F/m]
 *   R = (Rₛ / 2π) (1/a + 1/b)                       [Ω/m]
 *   G = (2π ω ε₀ εᵣ tan δ) / ln(b/a)               [S/m]
 *
 * where Rₛ = √(π f μ₀ μᵣ σ)  is surface resistance,
 *       a = inner radius, b = outer radius.
 */
typedef struct {
    double inner_radius_m;   /* a — inner conductor radius [m]  */
    double outer_radius_m;   /* b — outer conductor radius [m]  */
    double epsilon_r;        /* relative permittivity of dielectric */
    double mu_r;             /* relative permeability (≈1 for most) */
    double tan_delta;        /* dielectric loss tangent */
    double sigma_S_m;        /* conductor conductivity [S/m] */
} TL_CoaxGeometry;

TL_Parameters tl_coax_compute(const TL_CoaxGeometry *geo, double freq_Hz);

/* ---- Microstrip Line -------------------------------------------------- */

/**
 * Microstrip: conductor strip on dielectric substrate over ground plane.
 *
 * Effective permittivity (Hammerstad & Jensen, 1980):
 *   For W/h ≤ 1:
 *     ε_eff = (εᵣ+1)/2 + (εᵣ-1)/2 * [1/√(1+12h/W) + 0.04(1−W/h)²]
 *   For W/h ≥ 1:
 *     ε_eff = (εᵣ+1)/2 + (εᵣ-1)/2 * [1/√(1+12h/W)]
 *
 * Characteristic impedance:
 *   For W/h ≤ 1:
 *     Z₀ = (η₀ / (2π √ε_eff)) ln(8h/W + W/(4h))
 *   For W/h ≥ 1:
 *     Z₀ = (η₀ / √ε_eff) / [W/h + 1.393 + 0.667 ln(W/h + 1.444)]
 *
 * where η₀ = 120π Ω ≈ 376.73 Ω (free-space impedance).
 */
typedef struct {
    double width_m;          /* strip width W [m]       */
    double height_m;         /* substrate height h [m]  */
    double thickness_m;      /* conductor thickness t [m] */
    double epsilon_r;        /* substrate relative permittivity */
    double tan_delta;        /* substrate loss tangent */
    double sigma_S_m;        /* conductor conductivity [S/m] */
} TL_MicrostripGeometry;

TL_Parameters tl_microstrip_compute(const TL_MicrostripGeometry *geo, double freq_Hz);

/**
 * Microstrip synthesis: given desired Z₀ and εᵣ, compute W/h.
 *
 * W/h = (8 eᴬ) / (e²ᴬ − 2)  for W/h ≤ 2
 * W/h = (2/π)[B − 1 − ln(2B−1) + (εᵣ−1)/(2εᵣ)(ln(B−1)+0.39−0.61/εᵣ)]
 *        for W/h > 2
 *
 * where A = (Z₀/60) √((εᵣ+1)/2) + (εᵣ−1)/(εᵣ+1)(0.23 + 0.11/εᵣ)
 *       B = 377π / (2 Z₀ √εᵣ)
 */
double tl_microstrip_synthesize_W_over_h(double Z0_target, double epsilon_r);

/* ---- Stripline -------------------------------------------------------- */

/**
 * Stripline: conductor sandwiched between two ground planes.
 *
 * Z₀ = (30π / √εᵣ) * (h / W_eff)
 *   where W_eff = W + (t/π)(1 + ln(4πW/t)) for thin strips
 *
 * Stripline is a pure TEM mode (unlike microstrip which is quasi-TEM).
 */
typedef struct {
    double strip_width_m;    /* W [m]       */
    double ground_spacing_m; /* b = 2h [m]  */
    double thickness_m;      /* t [m]       */
    double epsilon_r;
    double tan_delta;
    double sigma_S_m;
} TL_StriplineGeometry;

TL_Parameters tl_stripline_compute(const TL_StriplineGeometry *geo, double freq_Hz);

/* ---- Twin-Lead (Two-Wire Line) ---------------------------------------- */

/**
 * Two parallel wires in air or dielectric.
 *
 * Z₀ = (η₀ / π) acosh(D/d) ≈ (276/√εᵣ) log₁₀(2D/d)
 * L = (μ₀/π) acosh(D/d),  C = (π ε₀ εᵣ) / acosh(D/d)
 *
 * where D = centre-to-centre spacing, d = wire diameter.
 */
typedef struct {
    double wire_diameter_m;  /* d [m]       */
    double spacing_m;        /* D [m]       */
    double epsilon_r;        /* surrounding medium */
    double sigma_S_m;
} TL_TwinLeadGeometry;

TL_Parameters tl_twin_lead_compute(const TL_TwinLeadGeometry *geo, double freq_Hz);

/* ---- Twisted Pair ----------------------------------------------------- */

/**
 * Twisted pair: two insulated wires twisted together.
 *
 * Z₀ ≈ (120/√εᵣ) acosh(1/p)  where p = pitch ratio
 *
 * Twisting reduces crosstalk and EMI susceptibility.
 * Effective εᵣ accounts for partial air/insulation fill.
 */
typedef struct {
    double wire_diameter_m;
    double insulation_thickness_m;
    double epsilon_r_insulation;
    double twist_pitch_m;    /* length per full twist */
    double sigma_S_m;
} TL_TwistedPairGeometry;

TL_Parameters tl_twisted_pair_compute(const TL_TwistedPairGeometry *geo, double freq_Hz);

/* ---- Coplanar Waveguide (CPW) ----------------------------------------- */

/**
 * CPW: centre strip + ground planes on same side of substrate.
 *
 * Z₀ = (30π / √ε_eff) * K(k') / K(k)
 *
 * where K is the complete elliptic integral of the first kind,
 *       k = W/(W+2G),  k' = √(1−k²).
 *
 * Advantage: no via holes needed for grounding.
 */
typedef struct {
    double centre_width_m;   /* W [m]       */
    double gap_width_m;      /* G [m]       */
    double substrate_height_m;
    double epsilon_r;
    double tan_delta;
    double sigma_S_m;
} TL_CPWGeometry;

TL_Parameters tl_cpw_compute(const TL_CPWGeometry *geo, double freq_Hz);

/* ---- Frequency-Dependent Loss Models ---------------------------------- */

/**
 * Skin-effect resistance:  R_ac = R_dc * (δ₀/δ(f))
 *
 * Skin depth:  δ(f) = √(ρ / (π μ₀ μᵣ f))
 *
 * At high frequencies, current flows only near the conductor surface,
 * increasing effective resistance proportionally to √f.
 */
double tl_skin_depth(double freq_Hz, double conductivity_S_m, double mu_r);

/**
 * Dielectric loss conductance:
 *   G(f) = 2π f C tan(δ)
 *
 * Proportional to frequency — dominates at mm-wave frequencies.
 */
double tl_dielectric_conductance(double freq_Hz, double C_per_m, double tan_delta);

/**
 * Compute frequency-dependent R_ac accounting for skin effect.
 *
 *   R_ac(f) ≈ R_dc * (1 + (t/δ)²/3)  for t ≪ δ  (thin conductor)
 *   R_ac(f) ≈ R_dc * (t/δ)            for t ≫ δ  (fully penetrated)
 */
double tl_ac_resistance(double R_dc, double freq_Hz, double thickness_m,
                        double conductivity_S_m);

/* ---- Composite Parameter Builder -------------------------------------- */

/**
 * Build a TL_Parameters struct from analytically computed R,L,G,C.
 *
 * This is the unified entry point after geometry-specific computations.
 */
TL_Parameters tl_params_build(double R, double L, double G, double C, double freq);

/**
 * Validate that TL parameters are physically realisable:
 *   R ≥ 0, L > 0, G ≥ 0, C > 0, freq > 0
 *
 * Returns 0 if valid, negative error code otherwise.
 */
int tl_params_validate(const TL_Parameters *p);

#endif /* TL_PARAMETERS_H */
