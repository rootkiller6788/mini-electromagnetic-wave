/**
 * @file microwave_filter.c
 * @brief Microwave filter design: prototype filters, transformations, distributed filters
 *
 * Implements the complete microwave filter design flow:
 *   1. Select filter approximation (Butterworth, Chebyshev)
 *   2. Compute low-pass prototype element values g_k
 *   3. Apply frequency transformation (LP→BP, LP→HP, LP→BS)
 *   4. Apply impedance scaling
 *   5. For distributed filters: apply Richards' transformation + Kuroda identities
 *
 * References:
 *   - G. L. Matthaei, L. Young, E. M. T. Jones, "Microwave Filters,
 *     Impedance-Matching Networks, and Coupling Structures," 1980.
 *   - J.-S. Hong, M. J. Lancaster, "Microstrip Filters for RF/Microwave
 *     Applications," 2nd Ed., Wiley, 2011.
 *   - D. M. Pozar, "Microwave Engineering," Ch. 8, Wiley, 2012.
 */

#include <math.h>
#include <stdlib.h>
#include <stdio.h>
#include <string.h>
#include "../include/microwave_filter.h"

/* ============================================================================
 * Butterworth Low-Pass Prototype (L5: Algorithm)
 * ============================================================================ */

int butterworth_lpf_prototype(int order, double *g) {
    if (order < 1 || order > 15) return 0;

    g[0] = 1.0;

    for (int k = 1; k <= order; k++) {
        /* g_k = 2·sin((2k-1)π/(2N)) */
        double angle = (2.0 * k - 1.0) * M_PI / (2.0 * order);
        g[k] = 2.0 * sin(angle);
    }

    g[order + 1] = 1.0; /* Load termination */

    return 1;
}

/* ============================================================================
 * Chebyshev Low-Pass Prototype (L5: Algorithm)
 * ============================================================================ */

double chebyshev_ripple_epsilon(double ripple_db) {
    return sqrt(pow(10.0, ripple_db / 10.0) - 1.0);
}

int chebyshev_lpf_prototype(int order, double ripple_db, double *g) {
    if (order < 1 || order > 15) return 0;
    if (ripple_db <= 0.0) return 0;

    double epsilon = chebyshev_ripple_epsilon(ripple_db);
    double beta = asinh(1.0 / epsilon) / order;

    g[0] = 1.0;

    for (int k = 1; k <= order; k++) {
        double a_k = sin((2.0 * k - 1.0) * M_PI / (2.0 * order));
        double b_k = sinh(beta) * sinh(beta) +
                     sin(k * M_PI / order) * sin(k * M_PI / order);

        if (k == 1) {
            g[1] = 2.0 * a_k / sinh(beta);
        } else {
            double a_k_minus_1 = sin((2.0 * (k - 1) - 1.0) * M_PI / (2.0 * order));
            double b_k_minus_1 = sinh(beta) * sinh(beta) +
                                 sin((k - 1) * M_PI / order) * sin((k - 1) * M_PI / order);
            g[k] = (4.0 * a_k_minus_1 * a_k) / (b_k_minus_1 * g[k - 1]);
        }
    }

    /* Load termination */
    if (order % 2 == 1) {
        g[order + 1] = 1.0;
    } else {
        double beta4 = beta / 2.0;
        double coth_b4 = cosh(beta4) / sinh(beta4);
        g[order + 1] = coth_b4 * coth_b4;
    }

    return 1;
}

/* ============================================================================
 * Frequency and Element Transformations (L5: Algorithms)
 * ============================================================================ */

void lpf_to_lpf_scale(const double *g, int order, double fc, double Z0,
                      double *C, double *L) {
    double omega_c = 2.0 * M_PI * fc;

    for (int k = 0; k < order; k++) {
        int idx = k + 1; /* g[1..order] */
        if (k % 2 == 0) {
            /* Odd g_k: series inductor */
            L[k] = g[idx] * Z0 / omega_c;
            C[k] = 0.0;
        } else {
            /* Even g_k: shunt capacitor */
            L[k] = 0.0;
            C[k] = g[idx] / (Z0 * omega_c);
        }
    }
}

void lpf_to_hpf_scale(const double *g, int order, double fc, double Z0,
                      double *C, double *L) {
    double omega_c = 2.0 * M_PI * fc;

    for (int k = 0; k < order; k++) {
        int idx = k + 1;
        if (k % 2 == 0) {
            /* Series inductor → series capacitor: C' = 1/(ω_c·Z₀·g) */
            C[k] = 1.0 / (omega_c * Z0 * g[idx]);
            L[k] = 0.0;
        } else {
            /* Shunt capacitor → shunt inductor: L' = Z₀/(ω_c·g) */
            C[k] = 0.0;
            L[k] = Z0 / (omega_c * g[idx]);
        }
    }
}

void lpf_to_bpf_scale(const double *g, int order, double fc, double bw,
                      double Z0, double *L, double *C) {
    double omega_0 = 2.0 * M_PI * fc;
    double Delta = bw / fc; /* Fractional bandwidth */

    for (int k = 0; k < order; k++) {
        int idx = k + 1;
        int i2 = 2 * k;

        if (k % 2 == 0) {
            /* Series inductor → series LC: L' = L/Δ, C' = Δ/(ω₀²·L) where L = g·Z₀/ω_c */
            double L_proto = g[idx] * Z0 / omega_0; /* Note: use ω₀ since prototype ω_c=1 maps to ω₀ */
            L[i2] = L_proto / Delta;
            C[i2] = Delta / (omega_0 * omega_0 * L_proto);
            L[i2 + 1] = 0.0;
            C[i2 + 1] = 0.0;
        } else {
            /* Shunt capacitor → parallel LC: C' = C/Δ, L' = Δ/(ω₀²·C) where C = g/(Z₀·ω_c) */
            double C_proto = g[idx] / (Z0 * omega_0);
            L[i2] = 0.0;
            C[i2] = 0.0;
            L[i2 + 1] = Delta / (omega_0 * omega_0 * C_proto);
            C[i2 + 1] = C_proto / Delta;
        }
    }
}

void lpf_to_bsf_scale(const double *g, int order, double fc, double bw,
                      double Z0, double *L, double *C) {
    double omega_0 = 2.0 * M_PI * fc;
    double Delta = bw / fc;

    for (int k = 0; k < order; k++) {
        int idx = k + 1;
        int i2 = 2 * k;

        if (k % 2 == 0) {
            /* Series inductor → parallel LC (dual of BP) */
            double L_proto = g[idx] * Z0 / omega_0;
            C[i2] = 1.0 / (omega_0 * omega_0 * L_proto * Delta);
            L[i2] = L_proto * Delta;
            L[i2 + 1] = 0.0;
            C[i2 + 1] = 0.0;
        } else {
            /* Shunt capacitor → series LC */
            double C_proto = g[idx] / (Z0 * omega_0);
            L[i2] = 0.0;
            C[i2] = 0.0;
            C[i2 + 1] = 1.0 / (omega_0 * omega_0 * C_proto * Delta);
            L[i2 + 1] = C_proto * Delta;
        }
    }
}

/* ============================================================================
 * Distributed Filter Design (L8: Advanced Topics)
 * ============================================================================ */

double richards_transform(double L_or_C, int is_inductor, double fc) {
    /* Ω = tan(βℓ) = tan(θ), with ℓ = λ/8 at ω_c → θ_c = π/4 → tan(θ_c) = 1
     *
     * For an inductor L: jωL → j·tan(θ)·L·ω_c
     * Equivalent short-circuited stub: Z₀_stub = L·ω_c
     *
     * For a capacitor C: jωC → j·tan(θ)·C·ω_c
     * Equivalent open-circuited stub: Z₀_stub = 1/(C·ω_c)
     */
    double omega_c = 2.0 * M_PI * fc;

    if (is_inductor) {
        return L_or_C * omega_c;
    } else {
        return 1.0 / (L_or_C * omega_c);
    }
}

int kuroda_identity_1(double Z_ue, double Z_stub,
                      double *Z_ue_out, double *Z_stub_out) {
    /* Kuroda Identity #1:
     * Series shorted stub (Z₁) followed by unit element (Z₂) →
     * Unit element (Z₁') followed by shunt open stub (Z₂')
     *
     * Let n = 1 + Z₁/Z₂
     * Z₁' = Z₁ + Z₂
     * Z₂' = Z₂·(Z₁+Z₂)/Z₁ = Z₂²·n/Z₁
     *
     * Actually (from Pozar):
     *   n² = 1 + Z₁/Z₂
     *   Z₁' = n·Z₁
     *   Z₂' = n·Z₂ */


    if (Z_ue < 1e-30 || Z_stub < 1e-30) return 0;

    double n_sq = 1.0 + Z_stub / Z_ue;
    if (n_sq < 0.0) return 0;
    double n = sqrt(n_sq);

    *Z_ue_out = n * Z_ue;
    *Z_stub_out = n * Z_stub;

    return 1;
}

int kuroda_identity_2(double Y_ue, double Y_stub,
                      double *Y_ue_out, double *Y_stub_out) {
    /* Kuroda Identity #2: dual of #1
     * Shunt open stub (Y₁) followed by unit element (Y₂) →
     * Unit element (Y₁') followed by series shorted stub (Y₂') */

    if (Y_ue < 1e-30 || Y_stub < 1e-30) return 0;

    double n_sq = 1.0 + Y_stub / Y_ue;
    if (n_sq < 0.0) return 0;
    double n = sqrt(n_sq);

    *Y_ue_out = n * Y_ue;
    *Y_stub_out = n * Y_stub;

    return 1;
}

/* ============================================================================
 * Stepped-Impedance Low-Pass Filter (L5: Algorithm)
 * ============================================================================ */

int stepped_impedance_lpf(int order, const double *g, double fc, double Z0,
                          double Z_high, double Z_low, double er,
                          double *lengths) {
    if (order < 1) return 0;

    double omega_c = 2.0 * M_PI * fc;

    for (int k = 0; k < order; k++) {
        int idx = k + 1;

        if (k % 2 == 0) {
            /* Inductive section: high-Z line
             * βl = L·ω_c·Z_high / ... hmm
             * Actually: βl = g_k · Z₀ / Z_high (approximation for high-Z lines) */
            double beta_l = g[idx] * Z0 / Z_high;
            if (beta_l > M_PI / 2.0) beta_l = M_PI / 2.0; /* Keep < λ/4 */
            lengths[k] = beta_l * MICROWAVE_C0 / (omega_c * sqrt(er));
        } else {
            /* Capacitive section: low-Z line
             * βl = g_k · Z_low / Z₀ */
            double beta_l = g[idx] * Z_low / Z0;
            if (beta_l > M_PI / 2.0) beta_l = M_PI / 2.0;
            lengths[k] = beta_l * MICROWAVE_C0 / (omega_c * sqrt(er));
        }
    }

    return 1;
}

/* ============================================================================
 * Coupled-Line Bandpass Filter (L5: Algorithm)
 * ============================================================================ */

int coupled_line_bandpass(int order, const double *g, double fc, double bw,
                          double Z0, double *Z0e, double *Z0o) {
    if (order < 1 || order > 15) return 0;

    double Delta = bw / fc;
    double theta_c = M_PI / 2.0; /* λ/4 resonators */

    /* Inverter constants J_{k,k+1} for coupled-line sections */
    double J[16]; /* J_{0,1} through J_{N,N+1} */

    J[0] = sqrt(M_PI * Delta / (2.0 * g[0] * g[1]));
    for (int k = 1; k < order; k++) {
        J[k] = M_PI * Delta / (2.0 * sqrt(g[k] * g[k + 1]));
    }
    J[order] = sqrt(M_PI * Delta / (2.0 * g[order] * g[order + 1]));

    /* Even/odd mode impedances from J-inverters:
     * (Z₀e)_{k,k+1} = Z₀ · (1 + J_{k,k+1}·Z₀ + (J_{k,k+1}·Z₀)²)
     * (Z₀o)_{k,k+1} = Z₀ · (1 - J_{k,k+1}·Z₀ + (J_{k,k+1}·Z₀)²) */

    for (int k = 0; k <= order; k++) {
        double JZ0 = J[k] * Z0;
        Z0e[k] = Z0 * (1.0 + JZ0 + JZ0 * JZ0);
        Z0o[k] = Z0 * (1.0 - JZ0 + JZ0 * JZ0);

        /* Physical realizability check */
        if (Z0o[k] < 5.0) Z0o[k] = 5.0;
        if (Z0e[k] > 250.0) Z0e[k] = 250.0;
        if (Z0e[k] < Z0o[k]) {
            double tmp = Z0e[k];
            Z0e[k] = Z0o[k];
            Z0o[k] = tmp;
        }
    }

    return 1;
}

/* ============================================================================
 * Filter Insertion Loss Computation (L4: Fundamental Law)
 * ============================================================================ */

/**
 * @brief Evaluate Chebyshev polynomial T_N(x) of degree N.
 *
 * T₀(x) = 1, T₁(x) = x
 * T_N(x) = 2x·T_{N-1}(x) - T_{N-2}(x)
 *
 * L3: Chebyshev polynomials — orthogonal on [-1, 1] with weight 1/√(1-x²)
 */
static double chebyshev_T(int n, double x) {
    if (n == 0) return 1.0;
    if (n == 1) return x;

    double T_n_minus_2 = 1.0;
    double T_n_minus_1 = x;
    double T_n = x;

    for (int i = 2; i <= n; i++) {
        T_n = 2.0 * x * T_n_minus_1 - T_n_minus_2;
        T_n_minus_2 = T_n_minus_1;
        T_n_minus_1 = T_n;
    }

    return T_n;
}

double filter_insertion_loss(double omega_norm, int order,
                              filter_approx_t approx, double ripple_db) {
    if (order < 1) return 0.0;

    switch (approx) {
    case FILTER_APPROX_BUTTERWORTH: {
        /* IL = 10·log₁₀(1 + Ω^(2N)) */
        double power = pow(omega_norm, 2.0 * order);
        return 10.0 * log10(1.0 + power);
    }
    case FILTER_APPROX_CHEBYSHEV: {
        /* IL = 10·log₁₀(1 + ε²·T_N²(Ω)) */
        double epsilon = chebyshev_ripple_epsilon(ripple_db);
        double Tn = chebyshev_T(order, omega_norm);
        return 10.0 * log10(1.0 + epsilon * epsilon * Tn * Tn);
    }
    case FILTER_APPROX_BESSEL: {
        /* Bessel: 3 dB at Ω=1 (approximate) */
        double power = pow(omega_norm, 2.0 * order);
        return 10.0 * log10(1.0 + 0.5 * power);
    }
    case FILTER_APPROX_ELLIPTIC: {
        /* Elliptic approximation (simplified): similar to Chebyshev with steeper roll-off */
        double epsilon = chebyshev_ripple_epsilon(ripple_db);
        double Tn = chebyshev_T(order, omega_norm);
        double Rn = Tn; /* Elliptic rational function approximated by T_N */
        return 10.0 * log10(1.0 + epsilon * epsilon * Rn * Rn);
    }
    default:
        return 0.0;
    }
}
