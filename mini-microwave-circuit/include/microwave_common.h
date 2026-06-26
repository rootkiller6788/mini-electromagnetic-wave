/**
 * @file microwave_common.h
 * @brief Common types, constants, and utilities for microwave circuit analysis
 *
 * Microwave circuit theory studies the behavior of circuits at frequencies
 * where the physical dimensions are comparable to the wavelength (λ).
 * At these frequencies, lumped-element approximations break down and
 * distributed effects dominate.
 *
 * Key references:
 *   - D. M. Pozar, "Microwave Engineering," 4th Ed., Wiley, 2012.
 *   - R. E. Collin, "Foundations for Microwave Engineering," 2nd Ed., IEEE Press, 2001.
 *   - G. Gonzalez, "Microwave Transistor Amplifiers," 2nd Ed., Prentice Hall, 1997.
 *
 * L1 Knowledge: Core definitions (complex impedance, S-parameters, VSWR, etc.)
 * L2 Knowledge: Core concepts (impedance matching, stability, network parameters)
 */

#ifndef MICROWAVE_COMMON_H
#define MICROWAVE_COMMON_H

#include <complex.h>
#include <math.h>
#include <stddef.h>
#include <stdint.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#ifndef M_SQRT2
#define M_SQRT2 1.41421356237309504880
#endif

/* ============================================================================
 * Physical Constants (L1: Definitions)
 * ============================================================================ */

/** Speed of light in vacuum (m/s) */
#define MICROWAVE_C0 2.99792458e8

/** Free-space impedance (Ω) — μ₀/ε₀ */
#define MICROWAVE_ETA0 376.730313668

/** Standard RF system impedance (Ω) */
#define MICROWAVE_Z0 50.0

/** Permeability of free space (H/m) */
#define MICROWAVE_MU0 (4.0 * M_PI * 1e-7)

/** Permittivity of free space (F/m) */
#define MICROWAVE_EPS0 (1.0 / (MICROWAVE_MU0 * MICROWAVE_C0 * MICROWAVE_C0))

/** Boltzmann constant (J/K) */
#define MICROWAVE_KB 1.380649e-23

/** Standard noise temperature (K) — T₀ = 290K */
#define MICROWAVE_T0 290.0

/* ============================================================================
 * Complex Number Type (L3: Mathematical Structures)
 * ============================================================================ */

/**
 * @brief Complex number using double-precision floating point.
 *
 * Mathematical structure: ℝ × ℝ with addition and multiplication defined
 * by (a+ib)(c+id) = (ac-bd) + i(ad+bc).
 *
 * This maps directly to C99 _Complex double but provides a named type
 * for clarity in microwave circuit code.
 */
typedef double complex complex_double;

/**
 * @brief Create a complex number from rectangular components.
 *
 * @param re Real part (in-phase component)
 * @param im Imaginary part (quadrature component)
 * @return complex_double a + jb
 */
static inline complex_double cmplx(double re, double im) {
    return re + im * I;
}

/**
 * @brief Complex magnitude (|z| = sqrt(re² + im²))
 */
static inline double cmplx_mag(complex_double z) {
    return cabs(z);
}

/**
 * @brief Complex phase angle in radians (arg(z) = atan2(im, re))
 */
static inline double cmplx_arg(complex_double z) {
    return carg(z);
}

/**
 * @brief Complex conjugate (z* = re - j·im)
 */
static inline complex_double cmplx_conj(complex_double z) {
    return conj(z);
}

/**
 * @brief Complex addition
 */
static inline complex_double cmplx_add(complex_double a, complex_double b) {
    return a + b;
}

/**
 * @brief Complex subtraction
 */
static inline complex_double cmplx_sub(complex_double a, complex_double b) {
    return a - b;
}

/**
 * @brief Complex multiplication (a·b)
 */
static inline complex_double cmplx_mul(complex_double a, complex_double b) {
    return a * b;
}

/**
 * @brief Complex division (a/b), returns 0+0j on b=0
 */
static inline complex_double cmplx_div(complex_double a, complex_double b) {
    if (cabs(b) < 1e-30) return cmplx(0.0, 0.0);
    return a / b;
}

/**
 * @brief Complex exponential exp(jθ) — Euler's formula
 */
static inline complex_double cmplx_expj(double theta) {
    return cmplx(cos(theta), sin(theta));
}

/**
 * @brief Reflection coefficient from impedance: Γ = (Z - Z₀)/(Z + Z₀)
 *
 * This is the fundamental bilinear transformation mapping the right
 * half Z-plane to the unit circle in the Γ-plane.  One-to-one analytic
 * map; conformal; maps the real axis to the real axis.
 *
 * L4: Bilinear transform — conformal mapping
 */
static inline complex_double gamma_from_impedance(complex_double Z, double Z0) {
    return cmplx_div(cmplx_sub(Z, cmplx(Z0, 0.0)),
                     cmplx_add(Z, cmplx(Z0, 0.0)));
}

/**
 * @brief Impedance from reflection coefficient: Z = Z₀·(1+Γ)/(1-Γ)
 *
 * Inverse bilinear transformation.
 */
static inline complex_double impedance_from_gamma(complex_double gamma, double Z0) {
    complex_double one = cmplx(1.0, 0.0);
    complex_double num = cmplx_add(one, gamma);
    complex_double den = cmplx_sub(one, gamma);
    complex_double ratio = cmplx_div(num, den);
    return cmplx(Z0 * creal(ratio), Z0 * cimag(ratio));
}

/**
 * @brief VSWR from reflection coefficient magnitude: VSWR = (1+|Γ|)/(1-|Γ|)
 *
 * L1 Definition: Voltage Standing Wave Ratio measures impedance mismatch.
 * VSWR = 1 for perfect match (|Γ|=0), VSWR → ∞ for complete mismatch (|Γ|→1).
 */
static inline double vswr_from_gamma_mag(double gamma_mag) {
    if (gamma_mag >= 1.0) return INFINITY;
    return (1.0 + gamma_mag) / (1.0 - gamma_mag);
}

/**
 * @brief Return loss in dB: RL = -20·log₁₀(|Γ|)
 *
 * L1 Definition: Return Loss quantifies how much power is reflected back
 * from a discontinuity.  Higher RL = better match.
 */
static inline double return_loss_db(double gamma_mag) {
    if (gamma_mag <= 1e-15) return INFINITY;
    return -20.0 * log10(gamma_mag);
}

/**
 * @brief Insertion loss in dB: IL = -20·log₁₀(|S₂₁|)
 */
static inline double insertion_loss_db(double s21_mag) {
    if (s21_mag <= 1e-15) return INFINITY;
    return -20.0 * log10(s21_mag);
}

/**
 * @brief Convert dB to magnitude: |x| = 10^(dB/20)
 */
static inline double db_to_mag(double db) {
    return pow(10.0, db / 20.0);
}

/**
 * @brief Convert magnitude to dB: dB = 20·log₁₀(|x|)
 */
static inline double mag_to_db(double mag) {
    if (mag <= 1e-15) return -INFINITY;
    return 20.0 * log10(mag);
}

/**
 * @brief Wavelength in free space: λ₀ = c₀ / f
 *
 * @param freq Frequency in Hz
 * @return Wavelength in meters
 */
static inline double free_space_wavelength(double freq) {
    return MICROWAVE_C0 / freq;
}

/**
 * @brief Wavelength in dielectric: λ = λ₀ / √εr
 */
static inline double guided_wavelength(double freq, double er) {
    return MICROWAVE_C0 / (freq * sqrt(er));
}

/**
 * @brief Electrical length (radians) for physical length at given frequency
 *
 * θ = β·ℓ = 2π·ℓ/λ
 *
 * @param physical_length Physical length in meters
 * @param freq Frequency in Hz
 * @param er Relative permittivity (1.0 for free space)
 * @return Electrical length in radians
 */
static inline double electrical_length(double physical_length, double freq, double er) {
    double lambda = guided_wavelength(freq, er);
    return 2.0 * M_PI * physical_length / lambda;
}

/* ============================================================================
 * Enumerations (L2: Core Concepts)
 * ============================================================================ */

/** Filter response types */
typedef enum {
    FILTER_LOWPASS = 0,
    FILTER_HIGHPASS,
    FILTER_BANDPASS,
    FILTER_BANDSTOP,
    FILTER_ALLPASS
} filter_type_t;

/** Filter approximation types */
typedef enum {
    FILTER_APPROX_BUTTERWORTH = 0,   /** Maximally flat */
    FILTER_APPROX_CHEBYSHEV,         /** Equal ripple */
    FILTER_APPROX_BESSEL,            /** Maximally flat group delay */
    FILTER_APPROX_ELLIPTIC           /** Equal ripple in both bands */
} filter_approx_t;

/** Matching network topologies: L-network configurations */
typedef enum {
    MATCH_L_SERIES_L_SHUNT_C = 0,    /** Series L, shunt C (low-pass) */
    MATCH_L_SHUNT_C_SERIES_L,        /** Shunt C, series L (low-pass) */
    MATCH_L_SERIES_C_SHUNT_L,        /** Series C, shunt L (high-pass) */
    MATCH_L_SHUNT_L_SERIES_C         /** Shunt L, series C (high-pass) */
} l_match_config_t;

/** Stub types */
typedef enum {
    STUB_OPEN = 0,   /** Open-circuited stub */
    STUB_SHORT        /** Short-circuited stub */
} stub_type_t;

/** Transmission line types */
typedef enum {
    TL_MICROSTRIP = 0,
    TL_STRIPLINE,
    TL_COPLANAR_WAVEGUIDE,
    TL_SLOTLINE,
    TL_GROUNDED_CPW
} tl_type_t;

/** Stability classification for two-port amplifiers */
typedef enum {
    STABILITY_UNCONDITIONAL = 0,  /** K > 1 and |Δ| < 1 */
    STABILITY_CONDITIONAL,        /** K < 1 or |Δ| > 1 */
    STABILITY_UNSTABLE            /** Oscillation guaranteed */
} stability_class_t;

/** Resonator types */
typedef enum {
    RESONATOR_SERIES_RLC = 0,
    RESONATOR_PARALLEL_RLC,
    RESONATOR_TL_HALF_WAVE,
    RESONATOR_TL_QUARTER_WAVE,
    RESONATOR_DIELECTRIC,
    RESONATOR_HAIRPIN
} resonator_type_t;

/** Coupler types */
typedef enum {
    COUPLER_BRANCH_LINE = 0,
    COUPLER_RAT_RACE,
    COUPLER_WILKINSON,
    COUPLER_DIRECTIONAL,
    COUPLER_LANGE,
    COUPLER_HYBRID_RING
} coupler_type_t;

/* ============================================================================
 * S-Parameter Matrix Type (L1: Definitions)
 * ============================================================================ */

/**
 * @brief S-parameter matrix for an N-port network.
 *
 * The scattering matrix S relates incident (a) and reflected (b) wave
 * amplitudes at all ports: b = S·a.
 *
 * For a 2-port network:
 *   b₁ = S₁₁·a₁ + S₁₂·a₂
 *   b₂ = S₂₁·a₁ + S₂₂·a₂
 *
 * S₁₁: Input reflection coefficient (Γ_in with matched output)
 * S₂₁: Forward transmission coefficient (gain)
 * S₁₂: Reverse transmission coefficient (isolation)
 * S₂₂: Output reflection coefficient (Γ_out with matched input)
 */
typedef struct {
    int n_ports;               /** Number of ports */
    complex_double *data;      /** Flattened n×n matrix: data[i*n + j] = S_{i+1,j+1} */
    double Z0;                 /** Reference impedance (typically 50Ω) */
} s_matrix_t;

/**
 * @brief Two-port S-parameter convenience type for amplifier analysis.
 */
typedef struct {
    complex_double s11;        /** Input reflection coefficient */
    complex_double s12;        /** Reverse transmission */
    complex_double s21;        /** Forward transmission (gain) */
    complex_double s22;        /** Output reflection coefficient */
    double freq;               /** Frequency in Hz */
    double Z0;                 /** Reference impedance */
} s_params_2port_t;

/**
 * @brief ABCD (transmission) matrix for a two-port network.
 *
 * Relates input voltage/current to output voltage/current:
 *   [V₁] = [A B] [ V₂ ]
 *   [I₁]   [C D] [-I₂ ]
 *
 * The ABCD matrix is particularly useful because the ABCD matrix
 * of cascaded two-ports is the product of the individual matrices.
 */
typedef struct {
    complex_double A, B, C, D;
} abcd_matrix_t;

/**
 * @brief Impedance (Z) matrix for a two-port network.
 *
 * [V₁] = [Z₁₁ Z₁₂] [I₁]
 * [V₂]   [Z₂₁ Z₂₂] [I₂]
 */
typedef struct {
    complex_double z11, z12, z21, z22;
} z_matrix_2port_t;

/**
 * @brief Admittance (Y) matrix for a two-port network.
 *
 * [I₁] = [Y₁₁ Y₁₂] [V₁]
 * [I₂]   [Y₂₁ Y₂₂] [V₂]
 */
typedef struct {
    complex_double y11, y12, y21, y22;
} y_matrix_2port_t;

/* ============================================================================
 * S-Matrix Allocation and Access (L1: Data structure operations)
 * ============================================================================ */

/**
 * @brief Allocate an N-port S-parameter matrix.
 *
 * All elements are initialized to zero.  S_{ii} = 0 means matched port
 * (no reflection) which is the ideal case.
 *
 * @param n_ports Number of ports (≥ 1)
 * @param Z0 Reference impedance (Ω)
 * @return Pointer to allocated s_matrix_t, or NULL on failure
 */
s_matrix_t *s_matrix_alloc(int n_ports, double Z0);

/**
 * @brief Free an S-parameter matrix.
 */
void s_matrix_free(s_matrix_t *s);

/**
 * @brief Set element S_{i,j} (1-indexed per convention).
 *
 * @param s Matrix pointer
 * @param i Row index (1 to n_ports)
 * @param j Column index (1 to n_ports)
 * @param value Complex S-parameter value
 */
void s_matrix_set(s_matrix_t *s, int i, int j, complex_double value);

/**
 * @brief Get element S_{i,j} (1-indexed).
 *
 * @return Complex S-parameter value, or 0+0j if out of bounds
 */
complex_double s_matrix_get(const s_matrix_t *s, int i, int j);

/**
 * @brief Copy an S-parameter matrix.
 *
 * @return Newly allocated copy, or NULL on failure
 */
s_matrix_t *s_matrix_copy(const s_matrix_t *src);

#endif /* MICROWAVE_COMMON_H */
