/**
 * @file tl_s_parameters.c
 * @brief S-Parameter Analysis, Conversion, Cascading & Stability
 *
 * Implements the full suite of two-port network parameter conversions
 * (S↔Z↔Y↔ABCD↔T), network cascading, gain definitions (transducer,
 * available, operating, unilateral), stability analysis (Rollett K,
 * Mu factor), conjugate matching, frequency sweeps, and de-embedding.
 *
 * Reference: Pozar "Microwave Engineering" §4.3–4.4, §11.2
 *            Gonzalez "Microwave Transistor Amplifiers" (1997)
 *            Rollett (1962), IRE Trans. Circuit Theory
 */

#include "tl_s_parameters.h"
#include <math.h>
#include <complex.h>
#include <stdlib.h>
#include <string.h>

#define PI      3.14159265358979323846
#define DBL_EPS 1e-15

/* ---- S ↔ Z Conversion -------------------------------------------------- */

void tl_S_to_Z(const TL_SParameters *S, double Z0,
               double complex *Z11, double complex *Z12,
               double complex *Z21, double complex *Z22)
{
    if (!S) return;

    double complex s11 = S->S11, s12 = S->S12;
    double complex s21 = S->S21, s22 = S->S22;

    /* Δ = (1−S₁₁)(1−S₂₂) − S₁₂S₂₁ */
    double complex den = (1.0 - s11) * (1.0 - s22) - s12 * s21;

    if (cabs(den) < DBL_EPS) {
        if (Z11) *Z11 = 1.0e12;
        if (Z12) *Z12 = 1.0e12;
        if (Z21) *Z21 = 1.0e12;
        if (Z22) *Z22 = 1.0e12;
        return;
    }

    if (Z11) *Z11 = Z0 * ((1.0 + s11) * (1.0 - s22) + s12 * s21) / den;
    if (Z12) *Z12 = Z0 * 2.0 * s12 / den;
    if (Z21) *Z21 = Z0 * 2.0 * s21 / den;
    if (Z22) *Z22 = Z0 * ((1.0 - s11) * (1.0 + s22) + s12 * s21) / den;
}

void tl_Z_to_S(double complex Z11, double complex Z12,
               double complex Z21, double complex Z22,
               double Z0, TL_SParameters *S)
{
    if (!S) return;

    /* Normalise */
    double complex z11 = Z11 / Z0;
    double complex z12 = Z12 / Z0;
    double complex z21 = Z21 / Z0;
    double complex z22 = Z22 / Z0;

    /* Denominator: (z11+1)(z22+1) − z12 z21 */
    double complex den = (z11 + 1.0) * (z22 + 1.0) - z12 * z21;

    if (cabs(den) < DBL_EPS) {
        S->S11 = 1.0;
        S->S12 = 0.0;
        S->S21 = 0.0;
        S->S22 = 1.0;
        return;
    }

    S->S11 = ((z11 - 1.0) * (z22 + 1.0) - z12 * z21) / den;
    S->S12 = 2.0 * z12 / den;
    S->S21 = 2.0 * z21 / den;
    S->S22 = ((z11 + 1.0) * (z22 - 1.0) - z12 * z21) / den;
}

/* ---- S ↔ Y Conversion -------------------------------------------------- */

void tl_S_to_Y(const TL_SParameters *S, double Y0,
               double complex *Y11, double complex *Y12,
               double complex *Y21, double complex *Y22)
{
    if (!S) return;

    double complex s11 = S->S11, s12 = S->S12;
    double complex s21 = S->S21, s22 = S->S22;

    /* Y = Y₀ (I−S)(I+S)⁻¹, where I is the identity matrix.
       Explicit formula:
       Y₁₁ = Y₀ ((1−S₁₁)(1+S₂₂) + S₁₂S₂₁) / Δ
       Y₁₂ = Y₀ (−2 S₁₂) / Δ
       Y₂₁ = Y₀ (−2 S₂₁) / Δ
       Y₂₂ = Y₀ ((1+S₁₁)(1−S₂₂) + S₁₂S₂₁) / Δ
       Δ = (1+S₁₁)(1+S₂₂) − S₁₂S₂₁
    */

    double complex den = (1.0 + s11) * (1.0 + s22) - s12 * s21;

    if (cabs(den) < DBL_EPS) {
        if (Y11) *Y11 = 1.0e12;
        if (Y12) *Y12 = 1.0e12;
        if (Y21) *Y21 = 1.0e12;
        if (Y22) *Y22 = 1.0e12;
        return;
    }

    if (Y11) *Y11 = Y0 * ((1.0 - s11) * (1.0 + s22) + s12 * s21) / den;
    if (Y12) *Y12 = Y0 * (-2.0 * s12) / den;
    if (Y21) *Y21 = Y0 * (-2.0 * s21) / den;
    if (Y22) *Y22 = Y0 * ((1.0 + s11) * (1.0 - s22) + s12 * s21) / den;
}

void tl_Y_to_S(double complex Y11, double complex Y12,
               double complex Y21, double complex Y22,
               double Y0, TL_SParameters *S)
{
    if (!S) return;

    double complex y11 = Y11 / Y0;
    double complex y12 = Y12 / Y0;
    double complex y21 = Y21 / Y0;
    double complex y22 = Y22 / Y0;

    double complex den = (1.0 + y11) * (1.0 + y22) - y12 * y21;

    if (cabs(den) < DBL_EPS) {
        S->S11 = 1.0; S->S12 = 0.0;
        S->S21 = 0.0; S->S22 = 1.0;
        return;
    }

    S->S11 = ((1.0 - y11) * (1.0 + y22) + y12 * y21) / den;
    S->S12 = -2.0 * y12 / den;
    S->S21 = -2.0 * y21 / den;
    S->S22 = ((1.0 + y11) * (1.0 - y22) + y12 * y21) / den;
}

/* ---- S ↔ T Conversion -------------------------------------------------- */

void tl_S_to_T(const TL_SParameters *S, TL_TParameters *T)
{
    if (!S || !T) return;

    /* Δ = S₁₁S₂₂ − S₁₂S₂₁ */
    double complex det_S = S->S11 * S->S22 - S->S12 * S->S21;

    if (cabs(S->S21) < DBL_EPS) {
        T->T11 = 0.0; T->T12 = 0.0;
        T->T21 = 0.0; T->T22 = 0.0;
        return;
    }

    T->T11 = -det_S / S->S21;
    T->T12 = S->S11 / S->S21;
    T->T21 = -S->S22 / S->S21;
    T->T22 = 1.0 / S->S21;
}

void tl_T_to_S(const TL_TParameters *T, TL_SParameters *S)
{
    if (!T || !S) return;

    if (cabs(T->T22) < DBL_EPS) {
        S->S11 = 0.0; S->S12 = 0.0;
        S->S21 = 0.0; S->S22 = 0.0;
        return;
    }

    S->S11 = T->T12 / T->T22;
    S->S12 = (T->T11 * T->T22 - T->T12 * T->T21) / T->T22;
    S->S21 = 1.0 / T->T22;
    S->S22 = -T->T21 / T->T22;
}

/* ---- Network Cascading ------------------------------------------------- */

TL_TParameters tl_T_cascade(const TL_TParameters *left,
                             const TL_TParameters *right)
{
    TL_TParameters out;
    out.T11 = left->T11 * right->T11 + left->T12 * right->T21;
    out.T12 = left->T11 * right->T12 + left->T12 * right->T22;
    out.T21 = left->T21 * right->T11 + left->T22 * right->T21;
    out.T22 = left->T21 * right->T12 + left->T22 * right->T22;
    return out;
}

TL_TParameters tl_T_cascade_N(const TL_TParameters *blocks, size_t N)
{
    TL_TParameters result;
    if (N == 0) {
        /* Identity T-matrix */
        result.T11 = 1.0; result.T12 = 0.0;
        result.T21 = 0.0; result.T22 = 1.0;
        return result;
    }

    result = blocks[0];
    for (size_t i = 1; i < N; i++) {
        result = tl_T_cascade(&result, &blocks[i]);
    }
    return result;
}

TL_ABCDMatrix tl_abcd_cascade_N(const TL_ABCDMatrix *blocks, size_t N)
{
    TL_ABCDMatrix result;
    if (N == 0) {
        result.A = 1.0; result.B = 0.0;
        result.C = 0.0; result.D = 1.0;
        return result;
    }

    result = blocks[0];
    for (size_t i = 1; i < N; i++) {
        result = tl_abcd_cascade(&result, &blocks[i]);
    }
    return result;
}

/* ---- Port Terminations ------------------------------------------------- */

double complex tl_Gamma_in(const TL_SParameters *S, double complex Gamma_L)
{
    if (!S) return 0.0;

    /* Γ_in = S₁₁ + S₁₂ S₂₁ Γ_L / (1 − S₂₂ Γ_L) */
    double complex den = 1.0 - S->S22 * Gamma_L;

    if (cabs(den) < DBL_EPS) return 1.0e6 + 0.0 * I;
    return S->S11 + S->S12 * S->S21 * Gamma_L / den;
}

double complex tl_Gamma_out(const TL_SParameters *S, double complex Gamma_S)
{
    if (!S) return 0.0;

    /* Γ_out = S₂₂ + S₁₂ S₂₁ Γ_S / (1 − S₁₁ Γ_S) */
    double complex den = 1.0 - S->S11 * Gamma_S;

    if (cabs(den) < DBL_EPS) return 1.0e6 + 0.0 * I;
    return S->S22 + S->S12 * S->S21 * Gamma_S / den;
}

/* ---- Power Gains ------------------------------------------------------- */

double tl_transducer_gain(const TL_SParameters *S,
                          double complex Gamma_S, double complex Gamma_L)
{
    if (!S) return 0.0;

    double S21_mag_sq = cabs(S->S21) * cabs(S->S21);
    double one_m_GS_sq = 1.0 - cabs(Gamma_S) * cabs(Gamma_S);
    double one_m_GL_sq = 1.0 - cabs(Gamma_L) * cabs(Gamma_L);

    double complex den = (1.0 - S->S11 * Gamma_S) * (1.0 - S->S22 * Gamma_L)
                       - S->S12 * S->S21 * Gamma_S * Gamma_L;
    double den_mag_sq = cabs(den) * cabs(den);

    if (den_mag_sq < DBL_EPS) return 0.0;

    return S21_mag_sq * one_m_GS_sq * one_m_GL_sq / den_mag_sq;
}

double tl_available_gain(const TL_SParameters *S, double complex Gamma_S)
{
    if (!S) return 0.0;

    double S21_mag_sq = cabs(S->S21) * cabs(S->S21);
    double one_m_GS_sq = 1.0 - cabs(Gamma_S) * cabs(Gamma_S);

    double complex Gamma_out = tl_Gamma_out(S, Gamma_S);
    double one_m_Gout_sq = 1.0 - cabs(Gamma_out) * cabs(Gamma_out);

    double den = cabs(1.0 - S->S11 * Gamma_S);
    double den_sq = den * den;

    if (den_sq < DBL_EPS || one_m_Gout_sq < DBL_EPS) return 0.0;

    return S21_mag_sq * one_m_GS_sq / (den_sq * one_m_Gout_sq);
}

double tl_operating_gain(const TL_SParameters *S, double complex Gamma_L)
{
    if (!S) return 0.0;

    double S21_mag_sq = cabs(S->S21) * cabs(S->S21);
    double one_m_GL_sq = 1.0 - cabs(Gamma_L) * cabs(Gamma_L);

    double complex Gamma_in = tl_Gamma_in(S, Gamma_L);
    double one_m_Gin_sq = 1.0 - cabs(Gamma_in) * cabs(Gamma_in);

    double den = cabs(1.0 - S->S22 * Gamma_L);
    double den_sq = den * den;

    if (den_sq < DBL_EPS || one_m_Gin_sq < DBL_EPS) return 0.0;

    return S21_mag_sq * one_m_GL_sq / (den_sq * one_m_Gin_sq);
}

double tl_max_unilateral_gain(const TL_SParameters *S)
{
    if (!S) return 0.0;

    double S21_mag_sq = cabs(S->S21) * cabs(S->S21);
    double one_m_S11_sq = 1.0 - cabs(S->S11) * cabs(S->S11);
    double one_m_S22_sq = 1.0 - cabs(S->S22) * cabs(S->S22);

    if (one_m_S11_sq < DBL_EPS || one_m_S22_sq < DBL_EPS) return INFINITY;
    return S21_mag_sq / (one_m_S11_sq * one_m_S22_sq);
}

/* ---- Stability Analysis (L8 Advanced) ---------------------------------- */

double tl_rollett_stability_K(const TL_SParameters *S)
{
    if (!S) return 0.0;

    double S11_mag_sq = cabs(S->S11) * cabs(S->S11);
    double S22_mag_sq = cabs(S->S22) * cabs(S->S22);

    double complex det_S = S->S11 * S->S22 - S->S12 * S->S21;
    double det_mag_sq = cabs(det_S) * cabs(det_S);

    double den = 2.0 * cabs(S->S12 * S->S21);

    if (den < DBL_EPS) return INFINITY;  /* unilateral → unconditionally stable */
    return (1.0 - S11_mag_sq - S22_mag_sq + det_mag_sq) / den;
}

double tl_mu_stability(const TL_SParameters *S)
{
    if (!S) return 0.0;

    double S11_mag_sq = cabs(S->S11) * cabs(S->S11);
    double complex det_S = S->S11 * S->S22 - S->S12 * S->S21;
    double complex conj_S11 = conj(S->S11);

    double num = 1.0 - S11_mag_sq;
    double den = cabs(S->S22 - det_S * conj_S11) + cabs(S->S12 * S->S21);

    if (den < DBL_EPS) return INFINITY;
    return num / den;
}

double tl_max_stable_gain_dB(const TL_SParameters *S)
{
    if (!S) return 0.0;

    if (cabs(S->S12) < DBL_EPS) return INFINITY;
    double msg = cabs(S->S21) / cabs(S->S12);
    return 10.0 * log10(msg);
}

double tl_max_available_gain_dB(const TL_SParameters *S)
{
    if (!S) return 0.0;

    double K = tl_rollett_stability_K(S);
    if (K < 1.0 - DBL_EPS) return -INFINITY;  /* not unconditionally stable */

    if (cabs(S->S12) < DBL_EPS) return INFINITY;

    double msg = cabs(S->S21) / cabs(S->S12);
    double factor = K - sqrt(K * K - 1.0);
    if (factor <= 0.0) return INFINITY;

    double mag = msg * factor;
    if (mag < DBL_EPS) return -INFINITY;
    return 10.0 * log10(mag);
}

/* ---- Simultaneous Conjugate Match -------------------------------------- */

int tl_conjugate_match_source(const TL_SParameters *S, double complex *Gamma_MS)
{
    if (!S || !Gamma_MS) return -1;

    double complex det_S = S->S11 * S->S22 - S->S12 * S->S21;

    /* B₁ = 1 + |S₁₁|² − |S₂₂|² − |Δ|² */
    double B1 = 1.0 + cabs(S->S11) * cabs(S->S11)
                - cabs(S->S22) * cabs(S->S22)
                - cabs(det_S) * cabs(det_S);

    /* C₁ = S₁₁ − Δ S₂₂* */
    double complex C1 = S->S11 - det_S * conj(S->S22);

    double C1_mag_sq = cabs(C1) * cabs(C1);

    /* discriminant */
    double disc = B1 * B1 - 4.0 * C1_mag_sq;

    if (disc < 0.0) return -1;  /* no solution */

    double sqrt_disc = sqrt(disc);
    double complex gamma1 = (B1 + sqrt_disc) / (2.0 * conj(C1));
    double complex gamma2 = (B1 - sqrt_disc) / (2.0 * conj(C1));

    /* Choose the solution with |Γ| < 1 */
    double mag1 = cabs(gamma1);
    double mag2 = cabs(gamma2);

    if (mag1 < 1.0 && mag2 >= 1.0) {
        *Gamma_MS = gamma1;
        return 0;
    } else if (mag2 < 1.0 && mag1 >= 1.0) {
        *Gamma_MS = gamma2;
        return 0;
    } else if (mag1 < 1.0 && mag2 < 1.0) {
        *Gamma_MS = (mag1 < mag2) ? gamma1 : gamma2;
        return 0;
    }

    return -1;  /* neither < 1 */
}

int tl_conjugate_match_load(const TL_SParameters *S, double complex *Gamma_ML)
{
    if (!S || !Gamma_ML) return -1;

    double complex det_S = S->S11 * S->S22 - S->S12 * S->S21;

    /* B₂ = 1 + |S₂₂|² − |S₁₁|² − |Δ|² */
    double B2 = 1.0 + cabs(S->S22) * cabs(S->S22)
                - cabs(S->S11) * cabs(S->S11)
                - cabs(det_S) * cabs(det_S);

    /* C₂ = S₂₂ − Δ S₁₁* */
    double complex C2 = S->S22 - det_S * conj(S->S11);

    double C2_mag_sq = cabs(C2) * cabs(C2);

    double disc = B2 * B2 - 4.0 * C2_mag_sq;

    if (disc < 0.0) return -1;

    double sqrt_disc = sqrt(disc);
    double complex gamma1 = (B2 + sqrt_disc) / (2.0 * conj(C2));
    double complex gamma2 = (B2 - sqrt_disc) / (2.0 * conj(C2));

    double mag1 = cabs(gamma1);
    double mag2 = cabs(gamma2);

    if (mag1 < 1.0 && mag2 >= 1.0) {
        *Gamma_ML = gamma1;
        return 0;
    } else if (mag2 < 1.0 && mag1 >= 1.0) {
        *Gamma_ML = gamma2;
        return 0;
    } else if (mag1 < 1.0 && mag2 < 1.0) {
        *Gamma_ML = (mag1 < mag2) ? gamma1 : gamma2;
        return 0;
    }

    return -1;
}

/* ---- Frequency Sweep --------------------------------------------------- */

void tl_frequency_sweep(const TransmissionLine *tl,
                        const double *freqs_Hz, size_t N,
                        TL_SParameters *S_out)
{
    if (!tl || !freqs_Hz || !S_out || N == 0) return;

    for (size_t i = 0; i < N; i++) {
        /* Create a copy with updated frequency */
        TransmissionLine tl_copy = *tl;
        tl_copy.params.freq = freqs_Hz[i];
        tl_copy.prop = tl_propagation_compute(&tl_copy.params);
        tl_copy.Z0   = tl_Z0_compute(&tl_copy.params);
        tl_copy.refl = tl_reflection_compute(tl_copy.Z_load, tl_copy.Z0.Z0);
        tl_copy.ABCD = tl_abcd_compute(&tl_copy);

        double Z0_ref = freqs_Hz[i] > 0 ? 50.0 : 50.0; /* standard 50 Ω ref */
        tl_sparams_compute(&tl_copy, Z0_ref, &S_out[i]);

        S_out[i].freq = freqs_Hz[i];
    }
}

TL_FreqSweep tl_freqsweep_alloc(size_t num_points)
{
    TL_FreqSweep fs;
    memset(&fs, 0, sizeof(fs));

    if (num_points == 0) return fs;

    fs.freq_Hz    = (double *)malloc(num_points * sizeof(double));
    fs.S11_mag_dB = (double *)malloc(num_points * sizeof(double));
    fs.S21_mag_dB = (double *)malloc(num_points * sizeof(double));
    fs.VSWR       = (double *)malloc(num_points * sizeof(double));
    fs.Z_in_real  = (double *)malloc(num_points * sizeof(double));
    fs.Z_in_imag  = (double *)malloc(num_points * sizeof(double));
    fs.num_points = num_points;

    return fs;
}

void tl_freqsweep_free(TL_FreqSweep *fs)
{
    if (!fs) return;
    free(fs->freq_Hz);
    free(fs->S11_mag_dB);
    free(fs->S21_mag_dB);
    free(fs->VSWR);
    free(fs->Z_in_real);
    free(fs->Z_in_imag);
    memset(fs, 0, sizeof(*fs));
}

void tl_freqsweep_run(const TransmissionLine *tl,
                      const double *freqs_Hz, size_t N,
                      TL_FreqSweep *fs)
{
    if (!tl || !freqs_Hz || !fs || N == 0) return;

    for (size_t i = 0; i < N; i++) {
        TransmissionLine tl_copy = *tl;
        tl_copy.params.freq = freqs_Hz[i];
        tl_copy.prop = tl_propagation_compute(&tl_copy.params);
        tl_copy.Z0   = tl_Z0_compute(&tl_copy.params);
        tl_copy.refl = tl_reflection_compute(tl_copy.Z_load, tl_copy.Z0.Z0);
        tl_copy.ABCD = tl_abcd_compute(&tl_copy);

        double Z0_ref = 50.0;
        TL_SParameters S;
        tl_sparams_compute(&tl_copy, Z0_ref, &S);

        double complex Z_in = tl_input_impedance(&tl_copy, tl_copy.length);

        fs->freq_Hz[i]    = freqs_Hz[i];
        fs->S11_mag_dB[i] = 20.0 * log10(cabs(S.S11) + DBL_EPS);
        fs->S21_mag_dB[i] = 20.0 * log10(cabs(S.S21) + DBL_EPS);
        fs->VSWR[i]       = tl_copy.refl.VSWR;
        fs->Z_in_real[i]  = creal(Z_in);
        fs->Z_in_imag[i]  = cimag(Z_in);
    }
}

/* ---- De-embedding ------------------------------------------------------ */

int tl_deembed(const TL_SParameters *S_meas,
               const TL_SParameters *S_fix_A,
               const TL_SParameters *S_fix_B,
               TL_SParameters *S_DUT)
{
    if (!S_meas || !S_fix_A || !S_fix_B || !S_DUT) return -1;

    /* Convert everything to T-parameters */
    TL_TParameters T_meas, T_fix_A, T_fix_B;
    tl_S_to_T(S_meas, &T_meas);
    tl_S_to_T(S_fix_A, &T_fix_A);
    tl_S_to_T(S_fix_B, &T_fix_B);

    /* T_meas = T_fix_A × T_DUT × T_fix_B
       T_DUT = T_fix_A⁻¹ × T_meas × T_fix_B⁻¹ */

    /* Compute inverse of T_fix_A:
       T⁻¹ = 1/(T11 T22 − T12 T21) [ T22  −T12 ]
                                    [ −T21  T11 ] */
    double complex det_A = T_fix_A.T11 * T_fix_A.T22 - T_fix_A.T12 * T_fix_A.T21;
    double complex det_B = T_fix_B.T11 * T_fix_B.T22 - T_fix_B.T12 * T_fix_B.T21;

    if (cabs(det_A) < DBL_EPS || cabs(det_B) < DBL_EPS) return -2;

    TL_TParameters inv_A, inv_B;
    inv_A.T11 =  T_fix_A.T22 / det_A;
    inv_A.T12 = -T_fix_A.T12 / det_A;
    inv_A.T21 = -T_fix_A.T21 / det_A;
    inv_A.T22 =  T_fix_A.T11 / det_A;

    inv_B.T11 =  T_fix_B.T22 / det_B;
    inv_B.T12 = -T_fix_B.T12 / det_B;
    inv_B.T21 = -T_fix_B.T21 / det_B;
    inv_B.T22 =  T_fix_B.T11 / det_B;

    /* T_DUT = inv_A × T_meas × inv_B */
    TL_TParameters T_temp = tl_T_cascade(&inv_A, &T_meas);
    TL_TParameters T_DUT  = tl_T_cascade(&T_temp, &inv_B);

    tl_T_to_S(&T_DUT, S_DUT);
    return 0;
}
