/**
 * @file    multilayer.c
 * @brief   Transfer Matrix Method for Multilayer Dielectric Structures
 *
 * Implements the full transfer matrix method (TMM) for computing reflection
 * and transmission of plane waves through arbitrary 1D layer stacks.
 *
 * ---------------------------------------------------------------
 * Theory: Transfer Matrix Method (TMM)
 *
 * For each layer j, the electric field can be written as a superposition
 * of forward (+) and backward (-) traveling waves:
 *
 *   E_j(z) = E_j⁺·e^{-jk_j·z} + E_j⁻·e^{+jk_j·z}
 *
 * The field amplitudes on either side of an interface are related by a 2×2
 * transfer matrix M. For a single layer of thickness d and index n at
 * normal incidence:
 *
 *   M_layer = [ cos(δ),      j·sin(δ)/Y  ]
 *             [ j·Y·sin(δ),  cos(δ)      ]
 *
 * where:
 *   δ = k₀·n·d = (2π/λ₀)·n·d  (phase thickness, normal incidence)
 *   Y = n·Y₀  (optical admittance, Y₀ = 1/η₀ for free space)
 *
 * For oblique incidence at angle θ:
 *   δ = (2π/λ₀)·n·d·cos(θ)  (phase thickness)
 *   Y_TE = n·Y₀·cos(θ)      (TE admittance)
 *   Y_TM = n·Y₀ / cos(θ)     (TM admittance)
 *
 * The total transfer matrix is the cascade product:
 *   M_total = M_1 · M_2 · ... · M_N
 *
 * Reflection and transmission coefficients are extracted from M_total:
 *   r = (m₁₁·Y_inc + m₁₂·Y_inc·Y_exit - m₂₁ - m₂₂·Y_exit) /
 *       (m₁₁·Y_inc + m₁₂·Y_inc·Y_exit + m₂₁ + m₂₂·Y_exit)
 *
 * ---------------------------------------------------------------
 * Periodic Structures and Photonic Bandgaps:
 *
 * For an infinite periodic stack (n_H·d_H, n_L·d_L repeating):
 *   cos(K·Λ) = (M₁₁ + M₂₂)/2
 *
 * where K is the Bloch wave number and Λ = d_H + d_L is the period.
 * |cos(K·Λ)| > 1 → bandgap (K is complex, waves are evanescent)
 * |cos(K·Λ)| ≤ 1 → passband (K is real, waves propagate)
 *
 * References:
 *   - Macleod (2010) "Thin-Film Optical Filters" Ch.2
 *   - Yeh (2005) "Optical Waves in Layered Media" Ch.5-6
 *   - Orfanidis (2016) "Electromagnetic Waves and Antennas" §5-7
 */

#include "multilayer.h"
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

/* ---------------------------------------------------------------------------
 * L1: Characteristic Matrix of a Single Layer
 *
 * The 2×2 characteristic matrix relates the tangential E and H fields
 * at the input and output of a layer:
 *
 *   [ E_in ]   [ m11  m12 ] [ E_out ]
 *   [ H_in ] = [ m21  m22 ] [ H_out ]
 *
 * where for normal incidence:
 *   δ = k₀·n·d·cosθ = (2π/λ₀)·n·d
 *   m11 = m22 = cos(δ)
 *   m12 = j·sin(δ)/γ
 *   m21 = j·γ·sin(δ)
 *
 * γ (gamma_factor) = n for normal incidence (admittance in units of Y₀).
 *
 * For a lossy layer (α > 0), the refractive index becomes complex:
 *   ñ = n - j·κα  where κ = α·λ₀/(4π) is the extinction coefficient.
 *   δ = (2π/λ₀)·ñ·d = (2π/λ₀)·(n - j·κα)·d
 * --------------------------------------------------------------------------- */

void characteristic_matrix(const DielectricLayer *layer,
                           double wavelength,
                           double gamma_factor,
                           double complex *m11, double complex *m12,
                           double complex *m21, double complex *m22) {
    /* Phase thickness: δ = (2π/λ)·n·d */
    double delta = (2.0 * M_PI / wavelength) * layer->n * layer->thickness;

    /* Loss: imaginary part from α
     * Complex n: ñ = n - j·(α·λ/(4π)) */
    double kappa = layer->alpha * wavelength / (4.0 * M_PI);
    double complex n_complex = layer->n - kappa * I;
    double complex delta_c = (2.0 * M_PI / wavelength)
                             * n_complex * layer->thickness;

    double complex cos_delta = ccos(delta_c);
    double complex sin_delta = csin(delta_c);

    *m11 = cos_delta;
    *m22 = cos_delta;
    *m12 = sin_delta * I / gamma_factor;
    *m21 = gamma_factor * sin_delta * I;

    /* Note: for lossless, n_complex = layer->n (real), so delta_c = delta (real) */
    /* The `delta` variable remains for reference */
    (void)delta;
}

/* ---------------------------------------------------------------------------
 * Matrix Cascade (2×2 Complex Multiplication)
 *
 * [ c11 c12 ] = [ a11 a12 ] · [ b11 b12 ]
 * [ c21 c22 ]   [ a21 a22 ]   [ b21 b22 ]
 *
 * c11 = a11·b11 + a12·b21
 * c12 = a11·b12 + a12·b22
 * c21 = a21·b11 + a22·b21
 * c22 = a21·b12 + a22·b22
 * --------------------------------------------------------------------------- */

void matrix_cascade_2x2(double complex a11, double complex a12,
                        double complex a21, double complex a22,
                        double complex b11, double complex b12,
                        double complex b21, double complex b22,
                        double complex *c11, double complex *c12,
                        double complex *c21, double complex *c22) {
    *c11 = a11 * b11 + a12 * b21;
    *c12 = a11 * b12 + a12 * b22;
    *c21 = a21 * b11 + a22 * b21;
    *c22 = a21 * b12 + a22 * b22;
}

/* ---------------------------------------------------------------------------
 * L2: Multilayer Reflection and Transmission
 *
 * Algorithm:
 *   1. Initialize total matrix M = I (identity)
 *   2. For each layer from first to last:
 *      a. Compute characteristic matrix M_layer
 *      b. Cascade: M = M · M_layer
 *   3. Extract r, t from total matrix M and admittances
 *
 * Complexity: O(N) for N layers
 * --------------------------------------------------------------------------- */

void multilayer_reflection_transmission(const MultilayerStack *stack,
                                        double wavelength,
                                        double complex *r, double *R,
                                        double complex *t, double *T) {
    /* Handle bare interface (no layers) */
    if (!stack || stack->num_layers <= 0) {
        /* Direct Fresnel reflection at bare interface */
        if (stack) {
            double n1 = stack->n_incident;
            double n2 = stack->n_exit;
            *r = (n1 - n2) / (n1 + n2);
            *R = creal((*r) * conj(*r));
            *t = 2.0 * n1 / (n1 + n2);
            *T = (n2 / n1) * creal((*t) * conj(*t));
        } else {
            *r = 0.0; *R = 0.0;
            *t = 1.0; *T = 1.0;
        }
        return;
    }

    /* Identity matrix */
    double complex M11 = 1.0, M12 = 0.0;
    double complex M21 = 0.0, M22 = 1.0;

    /* Cascade all layers (from incident side to exit side) */
    for (int i = 0; i < stack->num_layers; i++) {
        const DielectricLayer *layer = &stack->layers[i];

        /* For normal incidence, gamma_factor = n (admittance relative to free space) */
        double gamma = layer->n;

        double complex m11, m12, m21, m22;
        characteristic_matrix(layer, wavelength, gamma,
                              &m11, &m12, &m21, &m22);

        /* M_total = M_total · M_layer */
        double complex c11, c12, c21, c22;
        matrix_cascade_2x2(M11, M12, M21, M22,
                           m11, m12, m21, m22,
                           &c11, &c12, &c21, &c22);
        M11 = c11; M12 = c12;
        M21 = c21; M22 = c22;
    }

    /* Admittances of incident and exit media */
    double Y_inc  = stack->n_incident;
    double Y_exit = stack->n_exit;

    /* Reflection coefficient:
     * r = (M11·Y_inc + M12·Y_inc·Y_exit - M21 - M22·Y_exit) /
     *     (M11·Y_inc + M12·Y_inc·Y_exit + M21 + M22·Y_exit) */
    double complex den = M11 * Y_inc + M12 * Y_inc * Y_exit
                       + M21 + M22 * Y_exit;
    double complex num = M11 * Y_inc + M12 * Y_inc * Y_exit
                       - M21 - M22 * Y_exit;

    if (cabs(den) < 1e-30) {
        *r = 1.0; *R = 1.0;
        *t = 0.0; *T = 0.0;
        return;
    }

    *r = num / den;

    /* Transmission coefficient:
     * t = 2·Y_inc / (M11·Y_inc + M12·Y_inc·Y_exit + M21 + M22·Y_exit) */
    *t = 2.0 * Y_inc / den;

    /* Power coefficients */
    *R = creal((*r) * conj(*r));
    *T = (Y_exit / Y_inc) * creal((*t) * conj(*t));

    /* Clamp for numerical safety */
    if (*R > 1.0) *R = 1.0;
    if (*R < 0.0) *R = 0.0;
    if (*T > 1.0) *T = 1.0;
    if (*T < 0.0) *T = 0.0;
}

void multilayer_spectrum(const MultilayerStack *stack,
                         double wl_start, double wl_end, int n_points,
                         double *spectrum) {
    if (!stack || !spectrum || n_points <= 0) return;

    double step = (wl_end - wl_start) / (double)(n_points - 1);
    for (int i = 0; i < n_points; i++) {
        double wl = wl_start + i * step;
        double complex r, t;
        double R, T;
        multilayer_reflection_transmission(stack, wl, &r, &R, &t, &T);
        spectrum[i] = R;
    }
}

/* ---------------------------------------------------------------------------
 * L5: Coating Design Algorithms
 *
 * Quarter-Wave Anti-Reflection (V-coating):
 *
 *   Condition for R=0 at λ₀: n_coating = √(n_inc · n_sub)
 *   Thickness: d = λ₀ / (4·n_coating)
 *
 * This is the simplest AR coating — zero reflection at a single wavelength,
 * with reflectance increasing away from λ₀ in a V-shape.
 *
 * Limitation: Requires a coating material with exactly the right index,
 * which may not exist. Multi-layer designs address this.
 * --------------------------------------------------------------------------- */

MultilayerStack design_quarter_wave_ar(double n_inc, double n_sub,
                                        double lambda0) {
    MultilayerStack stack;
    stack.n_incident = n_inc;
    stack.n_exit     = n_sub;
    stack.num_layers = 1;

    stack.layers = (DielectricLayer *)malloc(sizeof(DielectricLayer));
    if (!stack.layers) {
        stack.num_layers = 0;
        return stack;
    }

    double n_coating = sqrt(n_inc * n_sub);
    double d = lambda0 / (4.0 * n_coating);

    stack.layers[0].n         = n_coating;
    stack.layers[0].thickness = d;
    stack.layers[0].alpha     = 0.0; /* Ideal lossless */

    return stack;
}

/* ---------------------------------------------------------------------------
 * Bragg Reflector (Distributed Bragg Reflector, DBR)
 *
 * Alternating layers: (HL)^N, each λ₀/(4n) thick.
 *
 * At the Bragg wavelength λ₀, all partial reflections from each interface
 * add in phase, producing high reflectance.
 *
 * Peak reflectance for N periods (lossless):
 *   R_max = [(1 - n_H^{2N}·n_exit/(n_L^{2N}·n_inc)) /
 *            (1 + n_H^{2N}·n_exit/(n_L^{2N}·n_inc))]²  (approximate)
 *
 * The stop-band width is determined by the index contrast Δn = n_H - n_L:
 *   Δλ/λ₀ ≈ (4/π)·arcsin((n_H - n_L)/(n_H + n_L))
 * --------------------------------------------------------------------------- */

MultilayerStack design_bragg_reflector(double n_high, double n_low,
                                        double lambda0, int n_periods,
                                        double n_inc, double n_exit) {
    MultilayerStack stack;
    stack.n_incident = n_inc;
    stack.n_exit     = n_exit;
    stack.num_layers = 2 * n_periods; /* Each period = HL */

    stack.layers = (DielectricLayer *)malloc(
        (size_t)stack.num_layers * sizeof(DielectricLayer));
    if (!stack.layers) {
        stack.num_layers = 0;
        return stack;
    }

    double d_high = lambda0 / (4.0 * n_high);
    double d_low  = lambda0 / (4.0 * n_low);

    for (int p = 0; p < n_periods; p++) {
        int i_high = 2 * p;
        int i_low  = 2 * p + 1;

        stack.layers[i_high].n         = n_high;
        stack.layers[i_high].thickness = d_high;
        stack.layers[i_high].alpha     = 0.0;

        stack.layers[i_low].n          = n_low;
        stack.layers[i_low].thickness  = d_low;
        stack.layers[i_low].alpha      = 0.0;
    }

    return stack;
}

/* ---------------------------------------------------------------------------
 * Broadband Anti-Reflection Coating (2-Layer W-coating)
 *
 * Two λ/4 layers with indices chosen to broaden the low-reflection region.
 *
 * Approximate optimal indices:
 *   n₁ = n_inc^{3/4} · n_sub^{1/4}
 *   n₂ = n_inc^{1/4} · n_sub^{3/4}
 *
 * This creates a W-shaped reflectance curve with two zeros instead of one.
 *
 * Reference: Macleod (2010) §3.3
 * --------------------------------------------------------------------------- */

MultilayerStack design_broadband_ar(double n_inc, double n_sub,
                                     double lambda0) {
    MultilayerStack stack;
    stack.n_incident = n_inc;
    stack.n_exit     = n_sub;
    stack.num_layers = 2;

    stack.layers = (DielectricLayer *)malloc(
        2 * sizeof(DielectricLayer));
    if (!stack.layers) {
        stack.num_layers = 0;
        return stack;
    }

    /* Optimal indices for broadband AR */
    double n1 = pow(n_inc, 0.75) * pow(n_sub, 0.25);
    double n2 = pow(n_inc, 0.25) * pow(n_sub, 0.75);

    double d1 = lambda0 / (4.0 * n1);
    double d2 = lambda0 / (4.0 * n2);

    /* Layer 1 (adjacent to incident medium) */
    stack.layers[0].n         = n1;
    stack.layers[0].thickness = d1;
    stack.layers[0].alpha     = 0.0;

    /* Layer 2 (adjacent to substrate) */
    stack.layers[1].n         = n2;
    stack.layers[1].thickness = d2;
    stack.layers[1].alpha     = 0.0;

    return stack;
}

/* ---------------------------------------------------------------------------
 * L3: Photonic Bandgap Analysis
 *
 * For an infinite periodic multilayer (e.g., Bragg stack continued infinitely),
 * the Bloch theorem gives the dispersion relation:
 *
 *   cos(K·Λ) = (M₁₁ + M₂₂) / 2
 *
 * where K is the Bloch wave number and Λ is the period.
 *
 * When |cos(K·Λ)| > 1:
 *   K = m·π/Λ ± j·Im{K}  →  imaginary part → evanescent Bloch mode → bandgap
 *
 * When |cos(K·Λ)| ≤ 1:
 *   K is real → propagating Bloch mode → passband
 * --------------------------------------------------------------------------- */

void bloch_wave_number(double n_high, double n_low,
                       double d_high, double d_low,
                       double wavelength,
                       double complex *K_bloch, int *in_bandgap) {
    /* Build the transfer matrix for one period (HL layers) */
    DielectricLayer layer_H = {n_high, d_high, 0.0};
    DielectricLayer layer_L = {n_low,  d_low,  0.0};

    double complex M_H11, M_H12, M_H21, M_H22;
    double complex M_L11, M_L12, M_L21, M_L22;

    characteristic_matrix(&layer_H, wavelength, n_high,
                          &M_H11, &M_H12, &M_H21, &M_H22);
    characteristic_matrix(&layer_L, wavelength, n_low,
                          &M_L11, &M_L12, &M_L21, &M_L22);

    /* M_period = M_H · M_L (HL stacked, wave enters H first) */
    double complex M11, M12, M21, M22;
    matrix_cascade_2x2(M_H11, M_H12, M_H21, M_H22,
                       M_L11, M_L12, M_L21, M_L22,
                       &M11, &M12, &M21, &M22);

    double complex half_trace = 0.5 * (M11 + M22);
    double trace_real = creal(half_trace);

    double Lambda = d_high + d_low;

    if (fabs(trace_real) <= 1.0) {
        /* Passband: K is real */
        *in_bandgap = 0;
        double K_real = acos(trace_real) / Lambda;
        *K_bloch = K_real; /* Real, zero imaginary part */
    } else {
        /* Bandgap: K is complex */
        *in_bandgap = 1;
        /* cos(K*Lambda) = cosh(kappa*Lambda) = |trace_real| → kappa = acosh(|trace_real|)/Lambda */
        double kappa = acosh(fabs(trace_real)) / Lambda;
        if (trace_real > 0.0) {
            *K_bloch = kappa * I; /* Purely imaginary */
        } else {
            *K_bloch = M_PI / Lambda + kappa * I; /* At zone boundary + decay */
        }
    }
}

void photonic_bandgap_map(double n_high, double n_low,
                          double d_high, double d_low,
                          double wl_start, double wl_end, int n_points,
                          int *bandgap_map) {
    if (!bandgap_map || n_points <= 0) return;

    double step = (wl_end - wl_start) / (double)(n_points - 1);
    for (int i = 0; i < n_points; i++) {
        double wl = wl_start + i * step;
        double complex K;
        int in_bg;
        bloch_wave_number(n_high, n_low, d_high, d_low, wl, &K, &in_bg);
        bandgap_map[i] = in_bg;
    }
}

/* ---------------------------------------------------------------------------
 * Utility Functions
 * --------------------------------------------------------------------------- */

void multilayer_free(MultilayerStack *stack) {
    if (stack) {
        free(stack->layers);
        stack->layers = NULL;
        stack->num_layers = 0;
    }
}

void multilayer_print(const MultilayerStack *stack, double lambda0) {
    if (!stack) {
        printf("MultilayerStack: NULL\n");
        return;
    }
    printf("Multilayer Stack: %d layers\n", stack->num_layers);
    printf("  n_incident = %.4f,  n_exit = %.4f\n",
           stack->n_incident, stack->n_exit);
    printf("  Reference wavelength λ₀ = %.4e m\n", lambda0);
    printf("  Layers:\n");

    for (int i = 0; i < stack->num_layers; i++) {
        const DielectricLayer *L = &stack->layers[i];
        double optical_thickness = L->n * L->thickness;
        double QWOT = optical_thickness / (lambda0 / 4.0); /* Quarter-wave optical thickness units */
        printf("    [%2d] n = %7.4f  d = %10.4e m  n·d = %10.4e m  QWOT = %6.2f",
               i, L->n, L->thickness, optical_thickness, QWOT);
        if (L->alpha > 0.0) {
            printf("  α = %.2e Np/m", L->alpha);
        }
        printf("\n");
    }
}
