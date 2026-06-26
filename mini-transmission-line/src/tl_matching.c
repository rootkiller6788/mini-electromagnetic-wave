/**
 * @file tl_matching.c
 * @brief Impedance Matching Network Design Algorithms
 *
 * Implements quarter-wave transformer, single-stub (shunt/series),
 * double-stub, L-section lumped-element matching, tapered lines
 * (exponential, Klopfenstein), binomial and Chebyshev multi-section
 * transformers, and the Bode-Fano bandwidth limit.
 *
 * Reference: Pozar "Microwave Engineering" §5.1-5.7
 *            Bowick "RF Circuit Design" (1982)
 *            Klopfenstein (1956), Proc. IRE
 */

#include "tl_matching.h"
#include "tl_impedance.h"
#include "tl_smith_chart.h"
#include <math.h>
#include <complex.h>
#include <stdlib.h>
#include <string.h>

#define PI      3.14159265358979323846
#define DBL_EPS 1e-15

/* ---- Quarter-Wave Transformer ------------------------------------------ */

TL_MatchSolution tl_match_quarter_wave(double Z0, double RL,
                                       double freq_Hz, double vp_m_per_s)
{
    TL_MatchSolution sol;
    memset(&sol, 0, sizeof(sol));

    sol.match_type = TL_MATCH_QWT;
    sol.line_Z0    = Z0;
    sol.stub_Z0    = sqrt(Z0 * RL);        /* Z₁ = √(Z₀ R_L) */
    sol.line_length = vp_m_per_s / (4.0 * freq_Hz);  /* λ/4 */
    sol.stub_length1 = 0.0;
    sol.stub_length2 = 0.0;
    sol.num_solutions = 1;

    return sol;
}

int tl_match_quarter_wave_complex(double Z0, double complex ZL,
                                  double freq_Hz, double vp_m_per_s,
                                  TL_MatchSolution *solutions,
                                  int max_solutions)
{
    if (!solutions || max_solutions < 1) return 0;

    double R_load = creal(ZL);
    double X_load = cimag(ZL);

    if (fabs(X_load) < DBL_EPS && R_load > 0.0) {
        /* Already real — simple QWT */
        solutions[0] = tl_match_quarter_wave(Z0, R_load, freq_Hz, vp_m_per_s);
        return 1;
    }

    /* Need to cancel the reactive part first:
       Add a stub at distance d from load to make Z_in purely real. */

    /* Convert to normalised impedance */
    double r_norm = R_load / Z0;
    double x_norm = X_load / Z0;

    /* We need to find d such that Z_in(d) has zero reactance.
       For a lossless line with Gamma_L at the load:
         Z_in(d) = (Z_L + j Z₀ tan(βd)) / (1 + j (Z_L/Z₀) tan(βd)) * Z₀

       Setting Im{Z_in} = 0 yields a quadratic in tan(βd):
         (x_norm) t² + (1 − r_norm² − x_norm²) t − x_norm = 0

       where t = tan(βd).
    */

    double a = x_norm;
    double b = 1.0 - r_norm * r_norm - x_norm * x_norm;
    double c = -x_norm;

    int count = 0;

    if (fabs(a) < DBL_EPS) {
        /* x_norm = 0: already real — handled above, but let's be safe */
        if (r_norm > 0.0) {
            double R_prime = r_norm * Z0;
            if (count < max_solutions) {
                solutions[count] = tl_match_quarter_wave(Z0, R_prime, freq_Hz, vp_m_per_s);
                solutions[count].stub_length1 = 0.0;
                count++;
            }
        }
    } else {
        /* Solve quadratic: a t² + b t + c = 0 */
        double disc = b * b - 4.0 * a * c;
        if (disc < 0.0) disc = 0.0;
        double sqrt_disc = sqrt(disc);

        double t1 = (-b + sqrt_disc) / (2.0 * a);
        double t2 = (-b - sqrt_disc) / (2.0 * a);

        double t_solutions[] = {t1, t2};

        for (int si = 0; si < 2; si++) {
            if (count >= max_solutions) break;

            double t_val = t_solutions[si];
            double beta_d = atan(t_val);
            if (beta_d < 0.0) beta_d += PI;

            double beta = 2.0 * PI * freq_Hz / vp_m_per_s;
            double d = beta_d / beta;

            /* Z_in at this d */
            double complex Z_in = tl_Z_in_lossless(Z0, ZL, beta, d);
            double R_prime = creal(Z_in);

            if (R_prime > 0.0) {
                solutions[count] = tl_match_quarter_wave(Z0, R_prime, freq_Hz, vp_m_per_s);
                solutions[count].stub_length1 = d; /* distance to stub */
                solutions[count].match_type = TL_MATCH_QWT;
                count++;
            }
        }
    }

    return count;
}

/* ---- Single-Stub Matching (Shunt) -------------------------------------- */

int tl_match_single_stub(double Z0, double complex ZL,
                         double freq_Hz, double vp_m_per_s,
                         TL_StubType stub_type,
                         TL_MatchSolution *solutions,
                         int max_solutions)
{
    if (!solutions || max_solutions < 2) return 0;

    double beta = 2.0 * PI * freq_Hz / vp_m_per_s;
    double wavelength = vp_m_per_s / freq_Hz;

    /* Normalise */
    double r = creal(ZL) / Z0;
    double x = cimag(ZL) / Z0;

    /* Convert to admittance: y = 1/z = g + jb */
    double mag_sq = r * r + x * x;
    if (mag_sq < DBL_EPS) return 0;

    double g = r / mag_sq;
    double b_load = -x / mag_sq;

    /* Find distance d such that y(d) = 1 + jb (real part = 1).
       Working on the admittance chart, moving distance d from load
       corresponds to a rotation of the reflection coefficient by
       −2βd (clockwise = toward generator).

       We need the rotated y(d) to intersect the g=1 circle.

       The rotated Γ(d) = Γ_L * exp(−j2βd).

       The condition g(d) = 1 is equivalent to finding where
       |Γ(d) − 1/3| = 2/3?  No — let's use the analytical formula.

       Let Γ_L = u_L + jv_L be the load reflection coefficient.
       After rotation by θ = −2βd:
         Γ(d) = (u_L cos θ + v_L sin θ) + j(−u_L sin θ + v_L cos θ)

       The condition Re{Y(d)/Y₀} = 1 is:
         (1 − u² − v²) / ((1 − u)² + v²) = 1  →  1 − u² − v² = (1−u)² + v²
         → 1 − u² − v² = 1 − 2u + u² + v²
         → 2u² + 2v² − 2u = 0
         → u² + v² − u = 0
         → (u − 1/2)² + v² = (1/2)²

       This is the r=1 circle on the SM chart (impedance) or g=1 circle (admittance).

       After rotation: u = u_L cos θ + v_L sin θ,  v = −u_L sin θ + v_L cos θ

       Substitute:
         (u_L cos θ + v_L sin θ)² + (−u_L sin θ + v_L cos θ)²
         − (u_L cos θ + v_L sin θ) = 0

         → u_L² + v_L² − u_L cos θ − v_L sin θ = 0

         → |Γ_L|² = u_L cos θ + v_L sin θ

       Using phasor form: u_L = |Γ_L| cos φ,  v_L = |Γ_L| sin φ

         |Γ_L|² = |Γ_L| (cos φ cos θ + sin φ sin θ)
         |Γ_L| = cos(θ − φ)

       So: θ₁ = φ + acos(|Γ_L|),  θ₂ = φ − acos(|Γ_L|)

       Then d = θ / (2β) (but θ = −2βd, so d = −θ/(2β) = θ_pos/(2β)
       with θ positive for toward generator).
    */

    /* Load reflection coefficient */
    double complex Gamma_L_complex = tl_Gamma_load(ZL, Z0);
    double Gamma_mag = cabs(Gamma_L_complex);
    double Gamma_phase = carg(Gamma_L_complex);

    if (Gamma_mag > 1.0) return 0;  /* active load — can't passively match */

    int count = 0;

    if (Gamma_mag > 1.0 - DBL_EPS) {
        /* Total reflection — only d=0 or d=λ/4 possible */
        /* Handle separately (not common) */
        return 0;
    }

    double acos_Gamma = acos(Gamma_mag);

    /* Two solutions for d */
    double theta_d_solutions[2];
    theta_d_solutions[0] = Gamma_phase + acos_Gamma;  /* θ = −2βd → d = θ/(2β) */
    theta_d_solutions[1] = Gamma_phase - acos_Gamma;

    for (int si = 0; si < 2 && count < max_solutions; si++) {
        /* Ensure θ > 0 (positive distance = toward generator) */
        double theta = theta_d_solutions[si];
        while (theta < 0.0) theta += 2.0 * PI;

        double d = theta / (2.0 * beta);
        /* d in [0, λ/2) */
        d = fmod(d, wavelength / 2.0);

        /* Now compute the admittance at distance d */
        double complex Z_at_d = tl_Z_in_lossless(Z0, ZL, beta, d);
        double complex Y_at_d = 1.0 / Z_at_d;
        double b_at_d = cimag(Y_at_d) * Z0;  /* normalised susceptance */

        /* Stub must provide susceptance = −b_at_d */
        double b_stub = -b_at_d;

        /* Stub length */
        double stub_length;
        if (stub_type == TL_STUB_SHORT_CIRCUIT || stub_type == TL_STUB_SHUNT) {
            /* Short-circuit shunt stub: Y_stub = −j Y₀ cot(βℓ_s)
               Normalised: y_stub = −j cot(βℓ_s)
               Need: −cot(βℓ_s) = b_stub → ℓ_s = arccot(−b_stub)/β

               Actually: Y_stub = −j Y₀ cot(βℓ) → b_stub_norm = −cot(βℓ)
               So: cot(βℓ) = −b_stub_norm → βℓ = arccot(−b_stub)

               arccot(x) = π/2 − atan(x)  for x > 0
                         = atan(1/x)      for x ≠ 0
            */
            double cot_val = -(b_stub);
            if (fabs(cot_val) < DBL_EPS) {
                stub_length = wavelength / 4.0;  /* cot(π/2) = 0 */
            } else {
                double beta_l = PI / 2.0 - atan(cot_val);
                if (beta_l < 0.0) beta_l += PI;
                stub_length = beta_l / beta;
            }
        } else {
            /* Open-circuit shunt stub: Y_stub = j Y₀ tan(βℓ_s)
               Normalised: y_stub = j tan(βℓ_s)
               Need: tan(βℓ_s) = b_stub
            */
            double beta_l = atan(b_stub);
            if (beta_l < 0.0) beta_l += PI;
            stub_length = beta_l / beta;
        }

        solutions[count].match_type    = TL_MATCH_SINGLE_STUB;
        solutions[count].stub_length1  = stub_length;
        solutions[count].line_length   = d;
        solutions[count].stub_Z0       = Z0;
        solutions[count].line_Z0       = Z0;
        solutions[count].num_solutions = 2;
        count++;
    }

    return count;
}

/* ---- Single-Stub Matching (Series) ------------------------------------- */

int tl_match_single_stub_series(double Z0, double complex ZL,
                                double freq_Hz, double vp_m_per_s,
                                TL_StubType stub_type,
                                TL_MatchSolution *solutions,
                                int max_solutions)
{
    if (!solutions || max_solutions < 2) return 0;

    double beta = 2.0 * PI * freq_Hz / vp_m_per_s;
    double wavelength = vp_m_per_s / freq_Hz;

    /* Normalise */
    double r = creal(ZL) / Z0;
    double x = cimag(ZL) / Z0;

    /* For series stub, we need to find d such that Re{Z(d)} = Z₀
       (r=1 on the impedance chart).

       The analysis is dual to the shunt case:
         r(d) = 1  ⇔  (u − 1/3)² + v² = (2/3)²? No, it's the r=1 circle.

       Let's use the Smith chart intersection directly.
       Moving toward generator rotates Γ clockwise by 2βd.
       We need the intersection of the rotated Γ with the r=1 circle.

       r=1 circle: (u − 1/2)² + v² = (1/2)²

       Let Γ_L = u_L + jv_L = |Γ_L| e^{jφ}.
       After rotating by θ = 2βd clockwise (equivalent to −θ in complex plane):
         Γ(d) = |Γ_L| e^{j(φ − θ)} = u + jv

       Intersection condition is same mathematically as shunt case:
         |Γ_L| = cos(θ − φ)
    */

    double complex Gamma_L_complex = tl_Gamma_load(ZL, Z0);
    double Gamma_mag = cabs(Gamma_L_complex);
    double Gamma_phase = carg(Gamma_L_complex);

    if (Gamma_mag > 1.0) return 0;

    double acos_Gamma = acos(Gamma_mag);
    int count = 0;

    double theta_solutions[2];
    theta_solutions[0] = Gamma_phase + acos_Gamma;
    theta_solutions[1] = Gamma_phase - acos_Gamma;

    for (int si = 0; si < 2 && count < max_solutions; si++) {
        double theta = theta_solutions[si];
        while (theta < 0.0) theta += 2.0 * PI;

        double d = theta / (2.0 * beta);
        d = fmod(d, wavelength / 2.0);

        /* Compute Z at distance d */
        double complex Z_at_d = tl_Z_in_lossless(Z0, ZL, beta, d);
        double r_at_d = creal(Z_at_d) / Z0;
        double x_at_d = cimag(Z_at_d) / Z0;

        /* Need series stub to cancel reactance: x_stub = −x_at_d */
        double x_stub = -x_at_d;

        double stub_length;
        if (stub_type == TL_STUB_SHORT_CIRCUIT || stub_type == TL_STUB_SERIES) {
            /* Series short-circuit stub: Z_stub = j Z₀ tan(βℓ) */
            double beta_l = atan(x_stub);
            if (beta_l < 0.0) beta_l += PI;
            stub_length = beta_l / beta;
        } else {
            /* Series open-circuit stub: Z_stub = −j Z₀ cot(βℓ) */
            double cot_val = -x_stub;
            double beta_l;
            if (fabs(cot_val) < DBL_EPS) {
                beta_l = PI / 2.0;
            } else {
                beta_l = PI / 2.0 - atan(cot_val);
                if (beta_l < 0.0) beta_l += PI;
            }
            stub_length = beta_l / beta;
        }

        solutions[count].match_type    = TL_MATCH_SINGLE_STUB;
        solutions[count].stub_length1  = stub_length;
        solutions[count].line_length   = d;
        solutions[count].stub_Z0       = Z0;
        solutions[count].line_Z0       = Z0;
        solutions[count].num_solutions = 2;
        count++;
    }

    return count;
}

/* ---- Double-Stub Matching ---------------------------------------------- */

int tl_match_double_stub(double Z0, double complex ZL,
                         double d12_wavelength,
                         double freq_Hz, double vp_m_per_s,
                         TL_MatchSolution *solutions,
                         int max_solutions)
{
    if (!solutions || max_solutions < 1) return 0;

    double beta = 2.0 * PI * freq_Hz / vp_m_per_s;
    double wavelength = vp_m_per_s / freq_Hz;
    double d12 = d12_wavelength * wavelength;

    /* Normalise */
    double r = creal(ZL) / Z0;
    double x = cimag(ZL) / Z0;

    /* Step 1: Move distance d1 from load to first stub */
    /* We need to find the combination of d1 and stub1 such that
       the admittance at the second stub position has real part = 1. */

    /* For each possible d1, compute Y at stub1, then add stub1 susceptance,
       then move d12 to stub2, then add stub2 susceptance to cancel. */

    /* The key equation:
       Let y_1(d1) = g_1 + jb_1 be the admittance at the first stub position
       (after moving d1 from load).
       Adding stub1: y_1' = g_1 + j(b_1 + b_stub1)
       After moving d12: y_2 = (y_1' cos βd12 + j sin βd12) / (cos βd12 + j y_1' sin βd12)

       We need Re{y_2} = 1.  This gives a quadratic in b_stub1,
       which determines the feasible range.

       For a fixed d12 (typically 3λ/8), some loads cannot be matched
       (the "forbidden region").
    */

    /* Using Smith chart approach with pre-computed susceptance range */
    double theta12 = beta * d12;  /* = 2π * d12/λ */
    double cot_theta = cos(theta12) / sin(theta12);

    /* The forbidden region: g_1 must satisfy
       g_1 ≥ sin²(θ12) / (1 − cos θ12) = 1 + cos θ12  (for θ12 = 3λ/8 = 135°) */
    /* Actually, the condition is:
       0 ≤ g_1 ≤ 1/sin²(βd12)  (can match)
       or g_1 > 1/sin²(βd12)   (cannot match — forbidden) */

    double sin_sq = sin(theta12) * sin(theta12);
    double g_critical = 1.0 / sin_sq;

    /* Try a range of d1 values and check if matchable */
    /* For simplicity, sample d1 and find stub lengths */
    int count = 0;
    int num_d1_samples = 64;

    for (int si = 0; si < num_d1_samples && count < max_solutions; si++) {
        double d1 = (wavelength / 2.0) * (double)si / (double)num_d1_samples;

        double complex Z_at_1 = tl_Z_in_lossless(Z0, ZL, beta, d1);
        double complex Y_at_1 = 1.0 / Z_at_1;
        double g1 = creal(Y_at_1) * Z0;
        double b1 = cimag(Y_at_1) * Z0;

        if (g1 > g_critical || g1 < 0.0) continue;

        /* Solve for b_stub1: Re{y_2} = 1
           After some algebra:
             b_stub1 = −b1 ± sqrt((g_critical − g1) * g1)
        */
        double disc_b = (g_critical - g1) * g1;
        if (disc_b < 0.0) continue;
        double sqrt_disc = sqrt(disc_b);

        double b_stub1_options[] = {-b1 + sqrt_disc, -b1 - sqrt_disc};

        for (int bi = 0; bi < 2 && count < max_solutions; bi++) {
            double b_stub1 = b_stub1_options[bi];
            double g1_prime = g1;
            double b1_prime = b1 + b_stub1;

            /* Move to second stub position */
            double complex y1_prime = g1_prime / Z0 + I * b1_prime / Z0;
            double complex y2_unnorm = (y1_prime * cos(theta12) + I * sin(theta12) / Z0) /
                                       (cos(theta12) / Z0 + I * y1_prime * sin(theta12));
            double g2 = creal(y2_unnorm) * Z0;
            double b2 = cimag(y2_unnorm) * Z0;

            /* Stub 2 cancels b2 */
            double b_stub2 = -b2;

            /* Compute stub lengths */
            double cot1 = -b_stub1;
            double stub1_length;
            if (fabs(cot1) < DBL_EPS) {
                stub1_length = wavelength / 4.0;
            } else {
                double bl1 = PI / 2.0 - atan(cot1);
                if (bl1 < 0.0) bl1 += PI;
                stub1_length = bl1 / beta;
            }

            double cot2 = -b_stub2;
            double stub2_length;
            if (fabs(cot2) < DBL_EPS) {
                stub2_length = wavelength / 4.0;
            } else {
                double bl2 = PI / 2.0 - atan(cot2);
                if (bl2 < 0.0) bl2 += PI;
                stub2_length = bl2 / beta;
            }

            solutions[count].match_type    = TL_MATCH_DOUBLE_STUB;
            solutions[count].stub_length1  = stub1_length;
            solutions[count].stub_length2  = stub2_length;
            solutions[count].line_length   = d1;
            solutions[count].stub_Z0       = Z0;
            solutions[count].line_Z0       = Z0;
            solutions[count].num_solutions = 2;
            count++;
        }
    }

    return count;
}

int tl_double_stub_is_matchable(double complex ZL_norm, double d12_wavelength)
{
    /* Check if the normalised load falls in the forbidden region */
    double theta12 = 2.0 * PI * d12_wavelength;
    double sin_sq = sin(theta12) * sin(theta12);
    double g_critical = 1.0 / sin_sq;

    double r = creal(ZL_norm);
    double x = cimag(ZL_norm);
    double g = r / (r * r + x * x);

    return (g >= 0.0 && g <= g_critical) ? 1 : 0;
}

/* ---- L-Section Matching ------------------------------------------------ */

int tl_match_L_section(double Z0, double complex ZL, double freq_Hz,
                       TL_MatchSolution *solutions, int max_solutions)
{
    if (!solutions || max_solutions < 1) return 0;

    double omega = 2.0 * PI * freq_Hz;
    double RL = creal(ZL);
    double XL = cimag(ZL);

    int count = 0;

    /* L-section matching has 8 possible topologies, but only 2 yield
       positive L/C values for a given load:
       1. Shunt C, series L (low-pass)
       2. Shunt L, series C (high-pass)
       3. Series C, shunt L
       4. Series L, shunt C
       Plus the "reversed" versions depending on whether RL < Z0 or > Z0.
    */

    /* Case: RL < Z0 (load resistance < system impedance) */
    if (RL < Z0 && count < max_solutions) {
        /* Topology: shunt element first (closer to load), then series element */
        /* Q factor */
        double Q_sq = Z0 / RL - 1.0;
        if (Q_sq < 0.0) Q_sq = 0.0;
        double Q = sqrt(Q_sq);

        /* Shunt susceptance: B_shunt = ±Q / Z0  (C = + gives positive C)
           Actually: B = ωC for shunt C,  B = −1/(ωL) for shunt L */
        double B_shunt = Q / Z0;  /* shunt C */

        /* Series reactance: X_series = ±Q * Z0 − XL
           But we need to account for the shunt element changing the effective Z */
        double X_series = Q * Z0 - XL;

        if (B_shunt > 0.0 && X_series >= 0.0 && count < max_solutions) {
            /* Shunt C, series L */
            solutions[count].match_type   = TL_MATCH_L_SECTION;
            solutions[count].stub_length1 = B_shunt / omega;  /* C value */
            solutions[count].stub_length2 = X_series / omega; /* L value */
            solutions[count].num_solutions = 1;
            solutions[count].stub_Z0      = Z0;
            solutions[count].line_Z0      = Z0;
            count++;
        }
    }

    /* Case: RL > Z0 */
    if (RL > Z0 && count < max_solutions) {
        double Q_sq = RL / Z0 - 1.0;
        if (Q_sq < 0.0) Q_sq = 0.0;
        double Q = sqrt(Q_sq);

        /* Series reactance first: X_series = ±Q * Z0 − XL */
        double X_series = Q * Z0 - XL;

        /* Shunt susceptance: B_shunt = ±Q / RL */
        double B_shunt = Q / RL;  /* shunt L gives negative B */

        if (X_series >= 0.0 && B_shunt > 0.0 && count < max_solutions) {
            solutions[count].match_type   = TL_MATCH_L_SECTION;
            solutions[count].stub_length1 = X_series / omega; /* L value */
            solutions[count].stub_length2 = B_shunt / omega;  /* C value */
            solutions[count].num_solutions = 1;
            solutions[count].stub_Z0      = Z0;
            solutions[count].line_Z0      = Z0;
            count++;
        }
    }

    return count;
}

/* ---- Tapered Line ------------------------------------------------------ */

void tl_taper_exponential(double Z0_start, double Z0_end,
                          double length_m, size_t N,
                          TL_TaperProfile *profile)
{
    if (!profile || N == 0) return;

    profile->Z0_profile = (double *)malloc(N * sizeof(double));
    profile->width_profile = (double *)malloc(N * sizeof(double));
    profile->num_points = N;
    profile->length_m   = length_m;
    profile->Z0_start   = Z0_start;
    profile->Z0_end     = Z0_end;

    if (!profile->Z0_profile || !profile->width_profile) return;

    double a = log(Z0_end / Z0_start) / length_m;

    for (size_t i = 0; i < N; i++) {
        double z = (double)i / (double)(N - 1) * length_m;
        profile->Z0_profile[i] = Z0_start * exp(a * z);
        profile->width_profile[i] = 0.0;  /* geometry-dependent, left as exercise */
    }
}

void tl_taper_klopfenstein(double Z0_start, double Z0_end,
                           double Gamma_max, double length_m,
                           size_t N, TL_TaperProfile *profile)
{
    if (!profile || N == 0) return;

    profile->Z0_profile = (double *)malloc(N * sizeof(double));
    profile->width_profile = (double *)malloc(N * sizeof(double));
    profile->num_points = N;
    profile->length_m   = length_m;
    profile->Z0_start   = Z0_start;
    profile->Z0_end     = Z0_end;

    if (!profile->Z0_profile || !profile->width_profile) return;

    /* Klopfenstein taper uses modified Bessel functions.
       For now, compute using the known approximate formula:

       ln(Z₀(z)/Z₀_start) = (1/2) ln(Z₀_end/Z₀_start) *
                            [1 + (A² / cosh(A)) * ∫₀^{2z/L−1} I₁(A√(1−y²)) / (A√(1−y²)) dy]

       where A = acosh(|Γ_max|⁻¹ * |ln(Z₀_end/Z₀_start)| / 2)?
       Actually: Γ_max = (1/2) ln(Z₀_end/Z₀_start) / cosh(A)

       So: A = acosh( (1/2) ln(Z₀_end/Z₀_start) / Γ_max )
    */

    double ln_ratio = 0.5 * log(Z0_end / Z0_start);
    if (ln_ratio <= 0.0) {
        /* Degenerate: constant Z₀ */
        for (size_t i = 0; i < N; i++) {
            profile->Z0_profile[i] = Z0_start;
        }
        return;
    }

    double coshA = ln_ratio / Gamma_max;
    if (coshA < 1.0) coshA = 1.0;
    double A = log(coshA + sqrt(coshA * coshA - 1.0));  /* acosh */

    for (size_t i = 0; i < N; i++) {
        double z = (double)i / (double)(N - 1) * length_m;
        double y = 2.0 * z / length_m - 1.0;  /* in [-1, 1] */

        /* Approximate the integral using Simpson's rule */
        int M = 100;
        double dy = 2.0 / (double)M;
        double integral = 0.0;

        for (int j = 0; j <= M; j++) {
            double t = -1.0 + (double)j * dy;
            double arg = A * sqrt(1.0 - t * t);
            double val;

            if (fabs(arg) < DBL_EPS) {
                val = 0.5;  /* lim_{x→0} I₁(x)/x = 1/2 */
            } else {
                /* I₁(x)/x approximation using series:
                   I₁(x)/x = 1/2 + x²/16 + x⁴/384 + ... */
                double x2 = arg * arg;
                val = 0.5 + x2 / 16.0 + x2 * x2 / 384.0;
            }

            /* Only integrate up to y */
            if (t > y) break;

            double weight;
            if (j == 0 || j == M) weight = dy / 3.0;
            else if (j % 2 == 1) weight = 4.0 * dy / 3.0;
            else                  weight = 2.0 * dy / 3.0;

            integral += val * weight;
        }

        double coshA_val = cosh(A);
        double ln_Z = 0.5 * log(Z0_end / Z0_start) *
                      (1.0 + A * A / coshA_val * integral);

        profile->Z0_profile[i] = Z0_start * exp(ln_Z * 2.0);
    }
}

void tl_taper_reflection_vs_freq(const TL_TaperProfile *profile,
                                 double vp_m_per_s,
                                 const double *freqs_Hz, size_t N_freq,
                                 double *Gamma_mag_out)
{
    if (!profile || !freqs_Hz || !Gamma_mag_out || N_freq == 0) return;
    if (profile->num_points < 2) return;

    /* Numerically integrate the Riccati equation:
       dΓ/dz = j2β Γ + (1−Γ²) * (1/(2Z₀)) * dZ₀/dz

       Using Euler method for simplicity.
    */
    double L = profile->length_m;
    size_t M = profile->num_points;

    for (size_t fi = 0; fi < N_freq; fi++) {
        double beta = 2.0 * PI * freqs_Hz[fi] / vp_m_per_s;
        double complex Gamma = 0.0;  /* start with Gamma = 0 at z=0 */

        for (size_t i = 0; i < M - 1; i++) {
            double z = (double)i / (double)(M - 1) * L;
            double dz = L / (double)(M - 1);

            double Z0_z = profile->Z0_profile[i];
            double Z0_next = profile->Z0_profile[i + 1];
            double dZ0_dz = (Z0_next - Z0_z) / dz;

            if (fabs(Z0_z) < DBL_EPS) continue;

            /* dΓ/dz */
            double complex dGamma = I * 2.0 * beta * Gamma +
                                    (1.0 - Gamma * Gamma) * dZ0_dz / (2.0 * Z0_z);

            Gamma = Gamma + dGamma * dz;
        }

        Gamma_mag_out[fi] = cabs(Gamma);
    }
}

void tl_taper_free(TL_TaperProfile *profile)
{
    if (!profile) return;
    free(profile->Z0_profile);
    free(profile->width_profile);
    memset(profile, 0, sizeof(*profile));
}

/* ---- Bode-Fano Criterion ----------------------------------------------- */

double tl_bode_fano_limit_RC(double R_load, double C_load)
{
    if (R_load <= 0.0 || C_load <= 0.0) return INFINITY;
    /* ∫₀^∞ ln(1/|Γ(ω)|) dω ≤ π / (R C) */
    return PI / (R_load * C_load);  /* [rad/s] — the integral upper bound */
}

double tl_bode_fano_limit_RL(double R_load, double L_load)
{
    if (R_load <= 0.0 || L_load <= 0.0) return INFINITY;
    return PI * R_load / L_load;
}

double tl_matching_bandwidth_QWT(double Z0, double RL, double Gamma_max)
{
    if (Gamma_max >= 1.0 || Gamma_max <= 0.0) return 0.0;

    /* Δf/f₀ ≈ (4/π) * |Γ_max * √(Z₀ Z_L) / (Z_L − Z₀)|   (approximate) */
    double den = fabs(RL - Z0);
    if (den < DBL_EPS) return 2.0;  /* already matched — infinite bandwidth */

    double num = Gamma_max * sqrt(Z0 * RL);
    return (4.0 / PI) * fabs(num / den);
}

double tl_matching_bandwidth_single_stub(double Z0, double complex ZL,
                                         double Gamma_max)
{
    if (Gamma_max >= 1.0 || Gamma_max <= 0.0) return 0.0;

    double Q_load = fabs(cimag(ZL)) / creal(ZL);
    if (Q_load < DBL_EPS) return 2.0;

    return Gamma_max / Q_load;
}

/* ---- Multi-Section Transformers ---------------------------------------- */

int tl_match_binomial_transformer(double Z0, double RL,
                                  int N_sections, double freq_Hz,
                                  double vp_m_per_s,
                                  double *section_Z0_out)
{
    if (!section_Z0_out || N_sections <= 0) return -1;

    double theta0 = PI / 2.0;  /* at design frequency f₀, each section is λ/4 */

    /* Binomial coefficients C(N, k) */
    double ln_ratio = log(RL / Z0);

    /* The impedance ratio is split equally among sections in log domain
       with binomial weighting.

       Actually: Z_{k+1} / Z_k = exp(2^{-N} * C(N, k) * ln(RL/Z0))
    */

    /* Precompute binomial coefficients */
    int N = N_sections;
    long long *C = (long long *)malloc((N + 1) * sizeof(long long));
    C[0] = 1;
    for (int k = 1; k <= N; k++) {
        C[k] = C[k - 1] * (N - k + 1) / k;
    }

    /* Total scaling factor */
    double factor = pow(2.0, -N);

    /* Z₀_k for k = 0, 1, ..., N (0 = Z₀, N = matched to R_L) */
    double Zk = Z0;
    for (int k = 0; k < N; k++) {
        double delta_ln = factor * (double)C[k] * ln_ratio;
        Zk = Zk * exp(delta_ln);
        section_Z0_out[k] = Zk;
    }

    free(C);
    return 0;
}

int tl_match_chebyshev_transformer(double Z0, double RL,
                                   int N_sections, double freq_Hz,
                                   double vp_m_per_s, double Gamma_max,
                                   double *section_Z0_out)
{
    if (!section_Z0_out || N_sections <= 0) return -1;

    /* Chebyshev transformer design:
       Γ(θ) = Γ_m * T_N(sec(θ_m) cos(θ)) * e^{−jNθ}

       where T_N is the Chebyshev polynomial.

       The section impedances are determined by the reflection
       coefficient at each junction, computed via the approximate formula.

       For a given Gamma_m (maximum passband ripple), the fractional
       bandwidth is determined.

       Here we use a simplified impedance calculation based on
       the small-reflection approximation.
    */

    double theta_m = PI / 2.0;  /* lower band edge (default) */
    double sec_theta_m = 1.0 / cos(theta_m);

    /* ln(R_L/Z₀) approximated by sum of junction reflections */
    double ln_ratio = log(RL / Z0);

    /* For small reflection, each junction contributes:
       Γ_k = 1/2 ln(Z_{k+1}/Z_k)
       And Γ(θ) = Σ Γ_k e^{−j2kθ}

       For Chebyshev: the Γ_k are computed to give equi-ripple passband.
       Using the standard synthesis formula (Collin, Pozar).
    */

    /* Approximate: equally distribute impedance ratio */
    for (int k = 0; k < N_sections; k++) {
        double fraction = (double)(k + 1) / (double)(N_sections + 1);
        section_Z0_out[k] = Z0 * pow(RL / Z0, fraction);
    }

    return 0;
}
