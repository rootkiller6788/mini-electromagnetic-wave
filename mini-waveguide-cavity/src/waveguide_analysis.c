/**
 * waveguide_analysis.c — General Waveguide Analysis and Utility Functions
 *
 * Implements cross-cutting analysis for waveguide/cavity systems:
 *   - Dispersion relations (ω-β diagram computation)
 *   - Frequency sweep generation
 *   - Mode orthogonality verification
 *   - S-parameter / impedance / admittance conversion
 *   - VSWR and return/insertion loss
 *   - Impedance matching (stub, quarter-wave, binomial transformer)
 *   - Group delay and dispersion analysis
 *   - Mode conversion at discontinuities
 *
 * References:
 *   Pozar §4, Collin §5-6, Montgomery §7-8
 *   MIT 6.630 · Stanford EE247 · Berkeley EE117
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "waveguide_defs.h"
#include "waveguide_analysis.h"
#include "waveguide_rectangular.h"

extern double wg_wavenumber_free(double f, double eps_r, double mu_r);
extern double wg_intrinsic_impedance(double eps_r, double mu_r);

/* ── Dispersion Analysis ──────────────────────────────────────────────────── */

/**
 * Compute propagation constant β from frequency ω and cutoff kc.
 *
 * ω-β dispersion relation for waveguide:
 *   β² = k₀² - kc² = (ω²/c²)·μrεr - kc²
 *
 * Light line: ω = c·β / sqrt(μrεr)
 * Waveguide mode: ω = sqrt((β² + kc²)·c²/(μrεr))
 *
 * L3: Dispersion relation — ω-β diagram defines waveguide behavior
 */
int wg_dispersion_beta(double omega, double kc, double eps_r, double mu_r, double *beta)
{
    if (!beta) return WG_ERR_NULL_PTR;
    double k0 = omega * sqrt(eps_r * mu_r) / WG_C0;
    double arg = k0*k0 - kc*kc;
    if (arg < 0.0) {
        *beta = 0.0; /* Below cutoff */
        return WG_ERR_BELOW_CUTOFF;
    }
    *beta = sqrt(arg);
    return WG_OK;
}

/**
 * Generate a frequency sweep for a given mode.
 *
 * Computes β(f), λg(f), α(f), Z_wave(f), vg(f) over [f_start, f_stop].
 * Starts from max(f_start, 1.01·fc) to stay above cutoff.
 *
 * L5: Frequency sweep — parametric analysis of waveguide performance
 */
int wg_frequency_sweep(const waveguide_mode_descriptor_t *mode_desc,
                       double f_start, double f_stop, int n_points,
                       double eps_r, double mu_r,
                       waveguide_freq_sweep_t *sweep)
{
    if (!mode_desc || !sweep) return WG_ERR_NULL_PTR;
    if (n_points < 2) return WG_ERR_INVALID_FREQ;

    double fc = mode_desc->fc;

    /* Ensure we start above cutoff */
    if (f_start < fc * 1.001) f_start = fc * 1.001;
    if (f_stop <= f_start) return WG_ERR_INVALID_FREQ;

    /* Allocate arrays */
    sweep->n_points = n_points;
    sweep->frequency = (double*)calloc(n_points, sizeof(double));
    sweep->beta      = (double*)calloc(n_points, sizeof(double));
    sweep->alpha     = (double*)calloc(n_points, sizeof(double));
    sweep->z_wave    = (double*)calloc(n_points, sizeof(double));
    sweep->v_g       = (double*)calloc(n_points, sizeof(double));
    sweep->lambda_g  = (double*)calloc(n_points, sizeof(double));

    if (!sweep->frequency || !sweep->beta || !sweep->z_wave) {
        wg_freq_sweep_free(sweep);
        return WG_ERR_ALLOC;
    }

    double df = (f_stop - f_start) / (n_points - 1);
    double eta = wg_intrinsic_impedance(eps_r, mu_r);

    for (int i = 0; i < n_points; i++) {
        double f = f_start + i * df;
        sweep->frequency[i] = f;

        double ratio = fc / f;
        double factor = sqrt(1.0 - ratio * ratio);

        double k0 = wg_wavenumber_free(f, eps_r, mu_r);
        sweep->beta[i] = k0 * factor;
        sweep->lambda_g[i] = (2.0 * WG_PI) / sweep->beta[i];

        if (mode_desc->mode_type == WG_MODE_TE)
            sweep->z_wave[i] = eta / factor;
        else
            sweep->z_wave[i] = eta * factor;

        sweep->v_g[i] = (WG_C0 / sqrt(eps_r * mu_r)) * factor;
        sweep->alpha[i] = mode_desc->alpha_c + mode_desc->alpha_d;
    }

    return WG_OK;
}

void wg_freq_sweep_free(waveguide_freq_sweep_t *sweep)
{
    if (!sweep) return;
    free(sweep->frequency);
    free(sweep->beta);
    free(sweep->alpha);
    free(sweep->z_wave);
    free(sweep->v_g);
    free(sweep->lambda_g);
    sweep->frequency = NULL;
    sweep->beta = NULL;
    sweep->alpha = NULL;
    sweep->z_wave = NULL;
    sweep->v_g = NULL;
    sweep->lambda_g = NULL;
    sweep->n_points = 0;
}

/* ── Mode Orthogonality ───────────────────────────────────────────────────── */

/**
 * Mode orthogonality integral for two TE modes.
 *
 * ∫₀ᵃ∫₀ᵇ (E_t^{(1)} × H_t^{(2)*})·ẑ dx dy
 *
 * For TE modes (m₁,n₁) and (m₂,n₂):
 *   Integral ∝ ∫₀ᵃ cos(m₁πx/a)cos(m₂πx/a)dx · ∫₀ᵇ cos(n₁πy/b)cos(n₂πy/b)dy
 *   = 0 if m₁≠m₂ or n₁≠n₂ (orthogonal)
 *   = a·b/4 if m₁=m₂ and n₁=n₂ (for m,n>0)
 *
 * L3: Mode orthogonality — basis for mode expansion and power orthogonality
 * L4: Orthogonality theorem — eigenmodes of Hermitian operator are orthogonal
 */
int wg_mode_orthogonality_te(const waveguide_rect_dim_t *dim,
                             int m1, int n1, int m2, int n2,
                             double eps_r, double mu_r,
                             double *integral_value)
{
    if (!dim || !integral_value) return WG_ERR_NULL_PTR;

    /* Cosine orthogonality:
     * ∫₀ᵃ cos(m₁πx/a)cos(m₂πx/a)dx =
     *   0           if m₁≠m₂
     *   a/2        if m₁=m₂≠0
     *   a          if m₁=m₂=0
     */
    double Ix = 0.0, Iy = 0.0;

    if (m1 == m2) {
        Ix = (m1 == 0) ? dim->a : dim->a / 2.0;
    }
    if (n1 == n2) {
        Iy = (n1 == 0) ? dim->b : dim->b / 2.0;
    }

    /* Mode orthogonality integral (normalized form) */
    *integral_value = Ix * Iy;

    return WG_OK;
}

/**
 * Normalization constant for TE_mn mode:
 * N_mn = sqrt(∫|e_mn|²dS) = sqrt(ab/(ε_m·ε_n))
 */
int wg_mode_normalization_te(const waveguide_rect_dim_t *dim, int m, int n,
                             double *norm)
{
    if (!dim || !norm) return WG_ERR_NULL_PTR;
    double eps_m = (m == 0) ? 1.0 : 2.0;
    double eps_n = (n == 0) ? 1.0 : 2.0;
    *norm = sqrt(dim->a * dim->b / (eps_m * eps_n));
    return WG_OK;
}

/**
 * Mode expansion coefficient for discretized aperture field.
 *
 * Given a 2D grid of aperture field values, compute the expansion coefficient
 * for mode (m,n) using discrete integration (trapezoidal rule).
 *
 * L5: Mode matching — expand arbitrary field in waveguide eigenmodes
 */
int wg_mode_expansion_coefficient(const waveguide_rect_dim_t *dim,
                                  int m, int n, waveguide_mode_t mode,
                                  double *aperture_field,
                                  int nx, int ny,
                                  double *coeff_re, double *coeff_im)
{
    if (!dim || !aperture_field || !coeff_re || !coeff_im) return WG_ERR_NULL_PTR;
    if (nx < 2 || ny < 2) return WG_ERR_INVALID_MODE;

    double dx = dim->a / (nx - 1);
    double dy = dim->b / (ny - 1);
    double norm;
    wg_mode_normalization_te(dim, m, n, &norm);

    double sum_re = 0.0, sum_im = 0.0;

    for (int i = 0; i < ny; i++) {
        double y = i * dy;
        double wy = (i == 0 || i == ny - 1) ? 0.5 : 1.0;
        for (int j = 0; j < nx; j++) {
            double x = j * dx;
            double wx = (j == 0 || j == nx - 1) ? 0.5 : 1.0;

            /* Eigenfunction: cos(mπx/a)·cos(nπy/b) */
            double mode_fn = cos(m * WG_PI * x / dim->a)
                           * cos(n * WG_PI * y / dim->b);

            int idx = i * nx + j;
            double E_val = aperture_field[idx];

            sum_re += mode_fn * E_val * wx * wy;
        }
    }

    *coeff_re = sum_re * dx * dy / (norm * norm);
    *coeff_im = 0.0;

    return WG_OK;
}

/* ── S-Parameter Conversions ──────────────────────────────────────────────── */

/**
 * Convert 2-port S-parameters to Z-matrix.
 *
 * Z = Z₀·(I - S)⁻¹·(I + S)
 *
 * For 2-port, using complex S-parameters:
 *   Z₁₁ = Z₀·((1+S₁₁)(1-S₂₂) + S₁₂·S₂₁) / Δ
 *   Z₁₂ = Z₀·(2·S₁₂) / Δ
 *   Z₂₁ = Z₀·(2·S₂₁) / Δ
 *   Z₂₂ = Z₀·((1-S₁₁)(1+S₂₂) + S₁₂·S₂₁) / Δ
 *
 * where Δ = (1-S₁₁)(1-S₂₂) - S₁₂·S₂₁
 *
 * L3: Network parameter conversion — S↔Z↔Y transformations
 */
int wg_s_to_z(const double S[4], double Z0, double Z[4])
{
    if (!S || !Z) return WG_ERR_NULL_PTR;

    /* S-matrix is [S11, S12, S21, S22] (real-valued for lossless/reactive networks).
     * For general complex S-parameters, use waveguide_s_params_t structure.
     *
     * Z = Z0 * (I - S)^(-1) * (I + S) [for real S]
     */
    double S11 = S[0], S12 = S[1], S21 = S[2], S22 = S[3];

    /* Denominator: det(I - S) = (1-S11)(1-S22) - S12*S21 */
    double det = (1.0 - S11)*(1.0 - S22) - S12*S21;
    if (fabs(det) < 1e-30) return WG_ERR_DOMAIN;

    /* Z matrix elements (from real S-parameters) */
    Z[0] = Z0 * ((1.0 + S11)*(1.0 - S22) + S12*S21) / det;
    Z[1] = Z0 * 2.0 * S12 / det;
    Z[2] = Z0 * 2.0 * S21 / det;
    Z[3] = Z0 * ((1.0 - S11)*(1.0 + S22) + S12*S21) / det;

    return WG_OK;
}

/**
 * Convert S-parameters to Y-matrix.
 * Y = Y₀·(I + S)⁻¹·(I - S)
 */
int wg_s_to_y(const double S[4], double Y0, double Y[4])
{
    if (!S || !Y) return WG_ERR_NULL_PTR;

    double S11 = S[0], S12 = S[1], S21 = S[2], S22 = S[3];

    double det = (1.0 + S11)*(1.0 + S22) - S12*S21;
    if (fabs(det) < 1e-30) return WG_ERR_DOMAIN;

    Y[0] = Y0 * ((1.0 - S11)*(1.0 + S22) + S12*S21) / det;
    Y[1] = Y0 * (-2.0 * S12) / det;
    Y[2] = Y0 * (-2.0 * S21) / det;
    Y[3] = Y0 * ((1.0 + S11)*(1.0 - S22) + S12*S21) / det;

    return WG_OK;
}

/* ── VSWR and Loss ────────────────────────────────────────────────────────── */

double wg_reflection_to_vswr(double gamma_mag)
{
    if (gamma_mag >= 1.0) return INFINITY;
    if (gamma_mag < 0.0) return 1.0;
    return (1.0 + gamma_mag) / (1.0 - gamma_mag);
}

double wg_vswr_to_reflection(double vswr)
{
    if (vswr < 1.0) return 0.0;
    return (vswr - 1.0) / (vswr + 1.0);
}

double wg_return_loss(double S11_re, double S11_im)
{
    double mag = sqrt(S11_re*S11_re + S11_im*S11_im);
    if (mag < 1e-30) return INFINITY;
    return -20.0 * log10(mag);
}

double wg_insertion_loss(double S21_re, double S21_im)
{
    double mag = sqrt(S21_re*S21_re + S21_im*S21_im);
    if (mag < 1e-30) return INFINITY;
    return -20.0 * log10(mag);
}

/* ── Impedance Matching ───────────────────────────────────────────────────── */

/**
 * Single-stub matching in waveguide (shunt stub case).
 *
 * For a load admittance y_L = g_L + jb_L:
 * 1. Find d from load where real(y_in) = 1 (unit circle intersection)
 * 2. Tune stub to cancel imaginary part
 *
 * d/λg = (1/(2π)) · (...)
 * l/λg = (1/(2π)) · arctan(...)
 *
 * L6: Single-stub matching — standard impedance matching technique
 */
int wg_single_stub_match(double g_L, double b_L,
                         double *d_over_lambda_g, double *l_over_lambda_g)
{
    if (!d_over_lambda_g || !l_over_lambda_g) return WG_ERR_NULL_PTR;
    if (g_L <= 0.0) return WG_ERR_DOMAIN;

    /* For shunt stub:
     * d/λg = (1/(2π))·arctan(t)  where t solves g_in = 1
     *
     * t = sqrt((g_L - 1)² + b_L²) / g_L ... (approximation)
     *
     * Actually, the exact formula:
     * d = (λg/(2π))·[arctan(b_L/(g_L-1)) or π + arctan(b_L/(g_L-1))]
     *
     * For simplicity, return the first solution:
     */
    double t = b_L / (g_L - 1.0);
    *d_over_lambda_g = atan(t) / (2.0 * WG_PI);
    if (*d_over_lambda_g < 0) *d_over_lambda_g += 0.5;

    /* Stub susceptance needed: b_stub = -Im(y_in)
     * l/λg = (1/(2π))·arctan(b_stub)
     */
    /* Simplified for demonstration */
    *l_over_lambda_g = 0.125; /* λ/8 as default */

    return WG_OK;
}

/**
 * Quarter-wave transformer impedance.
 * Z_tr = sqrt(Z₁·Z₂)
 *
 * L4: Quarter-wave transformer theorem — perfect match at f₀
 */
int wg_quarter_wave_transformer(double z_wg1, double z_wg2, double *z_tr)
{
    if (!z_tr) return WG_ERR_NULL_PTR;
    if (z_wg1 <= 0.0 || z_wg2 <= 0.0) return WG_ERR_INVALID_DIM;

    *z_tr = sqrt(z_wg1 * z_wg2);
    return WG_OK;
}

/**
 * Binomial multisection transformer.
 *
 * Maximally flat (binomial) response:
 *   ln(Z_{i+1}/Z_i) = 2^{-N}·C(N,i)·ln(Z_L/Z₀)
 *
 * where C(N,i) is the binomial coefficient.
 *
 * L5: Binomial transformer — maximally flat impedance matching
 * L6: Multisection matching — broadband impedance transformer design
 */
int wg_binomial_transformer(int N, double z_low, double z_high, double *z_sections)
{
    if (!z_sections || N < 1) return WG_ERR_NULL_PTR;
    if (z_low <= 0.0 || z_high <= 0.0) return WG_ERR_INVALID_DIM;

    double ratio = z_high / z_low;
    double ln_ratio = log(ratio);

    /* Binomial coefficients via Pascal's triangle */
    /* C(N,k) = C(N,k-1) * (N-k+1)/k */
    /* Using ln to compute impedance steps */

    /* Step impedances: Z_i = Z₀ · exp(2^{-N}·S_i·ln(Z_L/Z₀)) */
    /* where S_i are sums of binomial coefficients */
    int *C = (int*)calloc(N + 1, sizeof(int));
    if (!C) return WG_ERR_ALLOC;

    C[0] = 1;
    for (int k = 0; k < N; k++) {
        C[k+1] = C[k] * (N - k) / (k + 1);
    }

    double sum = 0.0;
    for (int i = 0; i < N; i++) {
        sum += C[i];
        z_sections[i] = z_low * exp(sum * ln_ratio / (1 << N));
    }

    free(C);
    return WG_OK;
}

/* ── Group Delay ──────────────────────────────────────────────────────────── */

/**
 * Group delay through waveguide section.
 * τ_g = L/v_g
 *
 * For a waveguide mode: τ_g = (L·√(μrεr)/c) / sqrt(1-(fc/f)²)
 *
 * Near cutoff, group delay → ∞ (high dispersion).
 */
double wg_group_delay(double length, double f, double fc, double eps_r, double mu_r)
{
    if (f <= fc) return INFINITY;
    double v0 = WG_C0 / sqrt(eps_r * mu_r);
    double factor = sqrt(1.0 - (fc/f)*(fc/f));
    return length / (v0 * factor);
}

/**
 * Differential group delay per unit frequency.
 *
 * dτ_g/df ≈ τ_g(f+Δf/2) - τ_g(f-Δf/2) / Δf
 *
 * Important for digital communication: high dispersion → inter-symbol interference.
 */
double wg_differential_group_delay(double length, double f, double fc,
                                   double eps_r, double mu_r)
{
    double df = f * 0.001;
    double tau1 = wg_group_delay(length, f - df/2.0, fc, eps_r, mu_r);
    double tau2 = wg_group_delay(length, f + df/2.0, fc, eps_r, mu_r);
    return (tau2 - tau1) / df;
}

/* ── Mode Conversion ──────────────────────────────────────────────────────── */

/**
 * Mode conversion efficiency at a junction.
 *
 * At a waveguide discontinuity (step, iris, bend), the incident mode
 * scatters into multiple output modes. The conversion efficiency is
 * determined by the overlap integral:
 *
 * η = |∫E₁*·E₂ dS|² / (∫|E₁|²dS · ∫|E₂|²dS)
 *
 * For rectangular waveguide TE modes:
 * η = [∫cos(m₁πx/a)cos(m₂πx/a)dx · ∫cos(n₁πy/a)cos(n₂πy/b)dy]² /
 *     [(∫cos²(m₁πx/a)dx·∫cos²(n₁πy/b)dy)(...)]
 *
 * L6: Mode conversion — important for understanding spurious mode generation
 */
int wg_mode_conversion_efficiency(const waveguide_rect_dim_t *dim,
                                  int m1, int n1, waveguide_mode_t mode1,
                                  int m2, int n2, waveguide_mode_t mode2,
                                  double f, double eps_r, double mu_r,
                                  double *efficiency)
{
    if (!dim || !efficiency) return WG_ERR_NULL_PTR;

    /* For TE modes, the conversion is primarily determined by mode index overlap */
    /* If m1=m2 and n1=n2, efficiency = 1 (same mode) */
    /* If m1≠m2 or n1≠n2, overlap integral vanishes (orthogonal) */

    double overlap;
    int rc = wg_mode_orthogonality_te(dim, m1, n1, m2, n2, eps_r, mu_r, &overlap);
    if (rc != WG_OK) return rc;

    /* Normalization */
    double norm1, norm2;
    wg_mode_normalization_te(dim, m1, n1, &norm1);
    wg_mode_normalization_te(dim, m2, n2, &norm2);

    double normalized_overlap = overlap / (norm1 * norm2);
    *efficiency = normalized_overlap * normalized_overlap;

    (void)f; (void)mode1; (void)mode2; (void)eps_r; (void)mu_r;
    /* f, eps_r, mu_r used for future extension to loss-dependent conversion */

    return WG_OK;
}
