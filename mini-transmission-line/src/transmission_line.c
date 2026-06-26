/**
 * @file transmission_line.c
 * @brief Core Transmission Line Implementation
 *
 * Implements the fundamental Telegrapher's equations, propagation
 * constant computation, characteristic impedance, reflection
 * coefficient, input impedance, and ABCD/S-parameter computation.
 *
 * Reference: Ulaby & Ravaioli "Fundamentals of Applied Electromagnetics"
 *            Pozar "Microwave Engineering" 4th ed.
 */

#include "transmission_line.h"
#include <math.h>
#include <complex.h>
#include <string.h>
#include <stdlib.h>

/* ---- Constants --------------------------------------------------------- */

#define ETA_0     376.730313668  /* free-space impedance [Ω]           */
#define MU_0      1.25663706212e-6 /* vacuum permeability [H/m]        */
#define EPSILON_0 8.8541878128e-12 /* vacuum permittivity [F/m]        */
#define C_0       299792458.0    /* speed of light [m/s]               */
#define PI        3.14159265358979323846
#define DBL_EPS   1e-15

static double rad2deg(double r) { return r * 180.0 / PI; }

/* ---- Default Parameters for Common TL Types ---------------------------- */

TL_Parameters tl_params_default(const char *type, const double geom[])
{
    TL_Parameters p;
    memset(&p, 0, sizeof(p));
    p.freq = 1.0e9; /* default 1 GHz if not otherwise set */

    if (!type) return p;

    if (strcmp(type, "coax") == 0 && geom) {
        /* geom[0]=inner_radius, geom[1]=outer_radius, geom[2]=epsilon_r,
           geom[3]=tan_delta, geom[4]=sigma, geom[5]=freq */
        double a = geom[0], b = geom[1], er = geom[2], tand = geom[3];
        double sigma = geom[4];
        p.freq = (geom[5] > 0) ? geom[5] : 1.0e9;
        double omega = 2.0 * PI * p.freq;
        double log_ba = log(b / a);

        p.L = (MU_0 / (2.0 * PI)) * log_ba;
        p.C = (2.0 * PI * EPSILON_0 * er) / log_ba;
        /* Surface resistance R_s = sqrt(omega * MU_0 / (2 * sigma)) */
        double R_s = sqrt(omega * MU_0 / (2.0 * sigma));
        p.R = (R_s / (2.0 * PI)) * (1.0 / a + 1.0 / b);
        p.G = (2.0 * PI * omega * EPSILON_0 * er * tand) / log_ba;
    }
    else if (strcmp(type, "microstrip") == 0 && geom) {
        /* geom[0]=width[mm], geom[1]=height[mm], geom[2]=epsilon_r,
           geom[3]=tan_delta, geom[4]=thickness[mm], geom[5]=sigma, geom[6]=freq */
        double w = geom[0] * 1e-3, h = geom[1] * 1e-3;
        double er = geom[2], tand = geom[3];
        double t = geom[4] * 1e-3, sigma = geom[5];
        (void)t; /* used in microstrip model */
        p.freq = (geom[6] > 0) ? geom[6] : 1.0e9;
        double omega = 2.0 * PI * p.freq;

        /* Effective permittivity (Hammerstad & Jensen, 1980) */
        double wh = w / h;
        double eps_eff;
        if (wh <= 1.0) {
            eps_eff = (er + 1.0) / 2.0 + (er - 1.0) / 2.0 *
                      (1.0 / sqrt(1.0 + 12.0 / wh) + 0.04 * (1.0 - wh) * (1.0 - wh));
        } else {
            eps_eff = (er + 1.0) / 2.0 + (er - 1.0) / 2.0 *
                      (1.0 / sqrt(1.0 + 12.0 / wh));
        }

        /* Characteristic impedance (lossless approximation) */
        double Z0_lossless;
        if (wh <= 1.0) {
            Z0_lossless = (ETA_0 / (2.0 * PI * sqrt(eps_eff))) *
                          log(8.0 * h / w + w / (4.0 * h));
        } else {
            Z0_lossless = ETA_0 / sqrt(eps_eff) /
                          (wh + 1.393 + 0.667 * log(wh + 1.444));
        }

        /* Per-unit-length L and C from Z0 and eps_eff */
        double vp = C_0 / sqrt(eps_eff);
        p.C = 1.0 / (Z0_lossless * vp);
        p.L = Z0_lossless / vp;

        /* Skin-effect resistance */
        double R_s = sqrt(omega * MU_0 / (2.0 * sigma));
        p.R = (2.0 * R_s) / w;  /* approximate for w >> t */

        /* Dielectric loss */
        p.G = omega * p.C * tand;
    }
    else if (strcmp(type, "stripline") == 0 && geom) {
        /* geom[0]=width[mm], geom[1]=spacing_b[mm], geom[2]=epsilon_r,
           geom[3]=tan_delta, geom[4]=thickness[mm], geom[5]=sigma, geom[6]=freq */
        double w = geom[0] * 1e-3, b = geom[1] * 1e-3;
        double er = geom[2], tand = geom[3];
        double t = geom[4] * 1e-3, sigma = geom[5];
        p.freq = (geom[6] > 0) ? geom[6] : 1.0e9;
        double omega = 2.0 * PI * p.freq;

        /* Wheeler's formula for stripline Z0 */
        double weff = w + (t / PI) * (1.0 + log(4.0 * PI * w / t));
        if (weff / b < 0.35) {
            /* Narrow strip */
            double Z0_lossless = (30.0 * PI / sqrt(er)) * (b / weff);
            double vp = C_0 / sqrt(er);
            p.C = 1.0 / (Z0_lossless * vp);
            p.L = Z0_lossless / vp;
        } else {
            /* Wide strip approximation */
            (void)(2.0 * b * (b - t)); /* cf factor for wide strip */
            double Z0_lossless = (94.15 / sqrt(er)) / (weff / b + 0.441);
            double vp = C_0 / sqrt(er);
            p.C = 1.0 / (Z0_lossless * vp);
            p.L = Z0_lossless / vp;
        }

        double R_s = sqrt(omega * MU_0 / (2.0 * sigma));
        p.R = (2.0 * R_s) / w;
        p.G = omega * p.C * tand;
    }
    else if (strcmp(type, "twin_lead") == 0 && geom) {
        /* geom[0]=diameter[mm], geom[1]=spacing[mm], geom[2]=epsilon_r,
           geom[3]=sigma, geom[4]=freq */
        double d = geom[0] * 1e-3, D = geom[1] * 1e-3;
        double er = geom[2], sigma_val = geom[3];
        (void)sigma_val; /* conductivity reference for twin-lead */
        p.freq = (geom[4] > 0) ? geom[4] : 1.0e9;

        double arg = D / d;
        double acosh_arg = log(arg + sqrt(arg * arg - 1.0));

        p.L = (MU_0 / PI) * acosh_arg;
        p.C = (PI * EPSILON_0 * er) / acosh_arg;
        p.R = 0.0;  /* low loss, approximate R=0 */
        p.G = 0.0;
    }
    else if (strcmp(type, "twisted_pair") == 0 && geom) {
        /* geom[0]=diameter[mm], geom[1]=ins_thk[mm], geom[2]=er_ins,
           geom[3]=pitch[mm], geom[4]=sigma, geom[5]=freq */
        double d = geom[0] * 1e-3, ins_thk = geom[1] * 1e-3;
        double er = geom[2], pitch = geom[3] * 1e-3;
        double sigma = geom[4];
        p.freq = (geom[5] > 0) ? geom[5] : 100.0e6;

        /* Approximate effective permittivity accounting for air gaps */
        double eps_eff = 1.0 + (er - 1.0) * 0.6;  /* empirical fill factor */
        double Z0 = (120.0 / sqrt(eps_eff)) *
                    log(2.0 * (d + 2.0 * ins_thk) / d);
        double vp = C_0 / sqrt(eps_eff);
        p.C = 1.0 / (Z0 * vp);
        p.L = Z0 / vp;

        double omega = 2.0 * PI * p.freq;
        double R_s = sqrt(omega * MU_0 / (2.0 * sigma));
        p.R = (4.0 * R_s) / (PI * d * d) * (d + 2.0 * ins_thk) / pitch;
        p.G = 0.0;
    }
    else if (strcmp(type, "waveguide_TE10") == 0 && geom) {
        /* TE10 mode in rectangular waveguide — not a true TEM TL,
           but can be modelled as an equivalent TL with frequency-dependent
           Z0 and propagation constant.
           geom[0]=a_width[mm], geom[1]=b_height[mm], geom[2]=freq */
        double a = geom[0] * 1e-3, b = geom[1] * 1e-3;
        p.freq = (geom[2] > 0) ? geom[2] : 10.0e9;

        double fc = C_0 / (2.0 * a);  /* cutoff frequency */
        double omega = 2.0 * PI * p.freq;

        if (p.freq > fc) {
            /* Above cutoff: equivalent TL model */
            double beta_wg = omega / C_0 * sqrt(1.0 - (fc / p.freq) * (fc / p.freq));
            double Z0_TE = (ETA_0 / sqrt(1.0 - (fc / p.freq) * (fc / p.freq)))
                           * (b / a);
            p.L = Z0_TE * beta_wg / omega;
            p.C = beta_wg / (omega * Z0_TE);
            p.R = 0.0;
            p.G = 0.0;
        } else {
            /* Below cutoff: evanescent mode */
            p.L = 1e-9;
            p.C = 1e-12;
            p.R = 1e6;
            p.G = 1e-6;
        }
    }

    return p;
}

/* ---- Propagation Constant ---------------------------------------------- */

TL_Propagation tl_propagation_compute(const TL_Parameters *p)
{
    TL_Propagation prop;
    memset(&prop, 0, sizeof(prop));

    double omega = 2.0 * PI * p->freq;
    double complex Z_series  = p->R + I * omega * p->L;  /* R + jωL */
    double complex Y_shunt   = p->G + I * omega * p->C;  /* G + jωC */

    /* γ = √[(R + jωL)(G + jωC)] */
    prop.gamma = csqrt(Z_series * Y_shunt);
    prop.alpha = creal(prop.gamma);
    prop.beta  = cimag(prop.gamma);

    /* Phase velocity: vp = ω/β */
    if (fabs(prop.beta) > DBL_EPS) {
        prop.vp = omega / prop.beta;
        prop.lambda = 2.0 * PI / prop.beta;
    } else {
        prop.vp = C_0;
        prop.lambda = C_0 / p->freq;
    }

    return prop;
}

/* ---- Characteristic Impedance ------------------------------------------ */

TL_CharacteristicImpedance tl_Z0_compute(const TL_Parameters *p)
{
    TL_CharacteristicImpedance z0;
    memset(&z0, 0, sizeof(z0));

    double omega = 2.0 * PI * p->freq;
    double complex Z_series = p->R + I * omega * p->L;
    double complex Y_shunt  = p->G + I * omega * p->C;

    /* Z₀ = √[(R + jωL) / (G + jωC)] */
    if (cabs(Y_shunt) > DBL_EPS) {
        z0.Z0 = csqrt(Z_series / Y_shunt);
    } else {
        /* Lossless limit: Z₀ = √(L/C) */
        z0.Z0 = sqrt(p->L / p->C);
    }

    z0.Z0_mag = cabs(z0.Z0);
    z0.Z0_phase_deg = rad2deg(carg(z0.Z0));

    return z0;
}

/* ---- Full Transmission Line Model -------------------------------------- */

TransmissionLine tl_create(const TL_Parameters *p, double length,
                           double complex Z_load, double complex Z_src)
{
    TransmissionLine tl;
    memset(&tl, 0, sizeof(tl));

    tl.params = *p;
    tl.length = length;
    tl.Z_load = Z_load;
    tl.Z_source = Z_src;

    /* Compute derived quantities */
    tl.prop = tl_propagation_compute(p);
    tl.Z0   = tl_Z0_compute(p);
    tl.refl = tl_reflection_compute(Z_load, tl.Z0.Z0);
    tl.ABCD = tl_abcd_compute(&tl);

    /* S-parameters with reference Z₀ */
    tl_sparams_compute(&tl, tl.Z0.Z0_mag, &tl.S);

    return tl;
}

/* ---- Reflection Coefficient -------------------------------------------- */

TL_Reflection tl_reflection_compute(double complex Z_load, double complex Z0)
{
    TL_Reflection refl;
    memset(&refl, 0, sizeof(refl));

    double complex denom = Z_load + Z0;

    if (cabs(denom) < DBL_EPS) {
        /* Z_load = −Z₀ (active, negative resistance) */
        refl.Gamma_load = 1.0e6 + 0.0 * I;
        refl.Gamma_mag = 1.0e6;
        refl.Gamma_phase_deg = 0.0;
    } else {
        refl.Gamma_load = (Z_load - Z0) / denom;
        refl.Gamma_mag = cabs(refl.Gamma_load);
        refl.Gamma_phase_deg = rad2deg(carg(refl.Gamma_load));
    }

    refl.Gamma = refl.Gamma_load;

    /* VSWR */
    if (refl.Gamma_mag < 1.0) {
        refl.VSWR = (1.0 + refl.Gamma_mag) / (1.0 - refl.Gamma_mag);
    } else if (refl.Gamma_mag > 1.0) {
        /* Active load: VSWR defined with inverse ratio */
        refl.VSWR = (refl.Gamma_mag + 1.0) / (refl.Gamma_mag - 1.0);
    } else {
        refl.VSWR = INFINITY;
    }

    /* Return Loss */
    if (refl.Gamma_mag > DBL_EPS) {
        refl.return_loss_dB = -20.0 * log10(refl.Gamma_mag);
    } else {
        refl.return_loss_dB = 200.0;  /* practically infinite */
    }

    /* Mismatch Loss */
    double p_reflected = refl.Gamma_mag * refl.Gamma_mag;
    if (p_reflected < 1.0) {
        refl.mismatch_loss_dB = -10.0 * log10(1.0 - p_reflected);
    } else {
        refl.mismatch_loss_dB = -200.0;
    }

    return refl;
}

/* ---- Input Impedance --------------------------------------------------- */

double complex tl_input_impedance(const TransmissionLine *tl, double d)
{
    double complex gamma_d = tl->prop.gamma * d;

    if (cabs(gamma_d) < DBL_EPS) {
        /* d = 0 → Z_in = Z_load */
        return tl->Z_load;
    }

    double complex tanh_gd = ctanh(gamma_d);
    double complex Z0 = tl->Z0.Z0;
    double complex ZL = tl->Z_load;

    /* Z_in = Z₀ * (Z_L + Z₀ tanh(γd)) / (Z₀ + Z_L tanh(γd)) */
    double complex num = Z0 * (ZL + Z0 * tanh_gd);
    double complex den = Z0 + ZL * tanh_gd;

    if (cabs(den) < DBL_EPS) {
        return 1.0e12 + 0.0 * I;  /* effectively infinite */
    }

    return num / den;
}

/* ---- Voltage and Current Along the Line -------------------------------- */

double complex tl_voltage_at(const TransmissionLine *tl, double z,
                             double complex V0_plus)
{
    double complex gamma_z = tl->prop.gamma * z;
    double complex gamma_l = tl->prop.gamma * tl->length;
    double complex Gamma_L = tl->refl.Gamma_load;

    /* Γ(z) = Γ_L * exp(−2γ(ℓ − z)) */
    double complex Gamma_z = Gamma_L * cexp(-2.0 * gamma_l + 2.0 * gamma_z);

    /* V(z) = V₀⁺ [ e^{−γz} + Γ(z) e^{+γz} ] */
    return V0_plus * (cexp(-gamma_z) + Gamma_z * cexp(gamma_z));
}

double complex tl_current_at(const TransmissionLine *tl, double z,
                             double complex V0_plus)
{
    double complex gamma_z = tl->prop.gamma * z;
    double complex gamma_l = tl->prop.gamma * tl->length;
    double complex Gamma_L = tl->refl.Gamma_load;
    double complex Z0 = tl->Z0.Z0;

    /* Γ(z) = Γ_L * exp(−2γ(ℓ − z)) */
    double complex Gamma_z = Gamma_L * cexp(-2.0 * gamma_l + 2.0 * gamma_z);

    /* I(z) = (V₀⁺/Z₀) [ e^{−γz} − Γ(z) e^{+γz} ] */
    if (cabs(Z0) < DBL_EPS) return 0.0;
    return (V0_plus / Z0) * (cexp(-gamma_z) - Gamma_z * cexp(gamma_z));
}

/* ---- ABCD Matrix ------------------------------------------------------- */

TL_ABCDMatrix tl_abcd_compute(const TransmissionLine *tl)
{
    TL_ABCDMatrix abcd;
    double complex gamma_l = tl->prop.gamma * tl->length;
    double complex Z0 = tl->Z0.Z0;

    double complex cosh_gl = ccosh(gamma_l);
    double complex sinh_gl = csinh(gamma_l);

    abcd.A = cosh_gl;
    abcd.B = Z0 * sinh_gl;
    if (cabs(Z0) > DBL_EPS) {
        abcd.C = sinh_gl / Z0;
    } else {
        abcd.C = 0.0;
    }
    abcd.D = cosh_gl;

    return abcd;
}

TL_ABCDMatrix tl_abcd_cascade(const TL_ABCDMatrix *left,
                               const TL_ABCDMatrix *right)
{
    TL_ABCDMatrix out;
    /* [A B]   = [A_L B_L] * [A_R B_R] */
    /* [C D]     [C_L D_L]   [C_R D_R] */
    out.A = left->A * right->A + left->B * right->C;
    out.B = left->A * right->B + left->B * right->D;
    out.C = left->C * right->A + left->D * right->C;
    out.D = left->C * right->B + left->D * right->D;

    return out;
}

/* ---- ABCD ↔ S-Parameter Conversion ------------------------------------- */

TL_SParameters tl_abcd_to_sparams(const TL_ABCDMatrix *abcd, double Z0_ref)
{
    TL_SParameters S;
    memset(&S, 0, sizeof(S));
    S.freq = 0.0;

    double complex A = abcd->A, B = abcd->B, C = abcd->C, D = abcd->D;
    double complex B_over_Z0 = B / Z0_ref;
    double complex C_Z0      = C * Z0_ref;

    /* Denominator: A + B/Z₀ + C Z₀ + D */
    double complex den = A + B_over_Z0 + C_Z0 + D;

    if (cabs(den) < DBL_EPS) {
        return S;  /* degenerate */
    }

    /* Determinant Δ = AD − BC (should be 1 for reciprocal networks) */
    double complex det = A * D - B * C;

    S.S11 = (A + B_over_Z0 - C_Z0 - D) / den;
    S.S12 = 2.0 * det / den;
    S.S21 = 2.0 / den;
    S.S22 = (-A + B_over_Z0 - C_Z0 + D) / den;

    return S;
}

TL_ABCDMatrix tl_sparams_to_abcd(const TL_SParameters *S, double Z0_ref)
{
    TL_ABCDMatrix abcd;
    memset(&abcd, 0, sizeof(abcd));

    double complex S11 = S->S11, S12 = S->S12, S21 = S->S21, S22 = S->S22;

    if (cabs(S21) < DBL_EPS) {
        return abcd;  /* degenerate — no transmission */
    }

    /* Δ_S = S₁₁ S₂₂ − S₁₂ S₂₁ */
    (void)(S11 * S22 - S12 * S21); /* det_S used in full formula, simplified here */
    double complex inv_2S21 = 1.0 / (2.0 * S21);

    abcd.A = Z0_ref * ((1.0 + S11) * (1.0 - S22) + S12 * S21) * inv_2S21;
    abcd.B = Z0_ref * ((1.0 + S11) * (1.0 + S22) - S12 * S21) * inv_2S21;
    abcd.C = ((1.0 - S11) * (1.0 - S22) - S12 * S21) * inv_2S21 / Z0_ref;
    abcd.D = ((1.0 - S11) * (1.0 + S22) + S12 * S21) * inv_2S21 / Z0_ref;

    return abcd;
}

/* ---- TL S-Parameters --------------------------------------------------- */

void tl_sparams_compute(const TransmissionLine *tl, double Z0_ref,
                        TL_SParameters *S)
{
    memset(S, 0, sizeof(*S));
    S->freq = tl->params.freq;

    double complex gamma_l = tl->prop.gamma * tl->length;
    double complex Z0 = tl->Z0.Z0;

    /* For a uniform TL, the intrinsic S-parameters (normalised to its own Z₀)
       are:
       S₁₁ = S₂₂ = Γ (reflection due to mismatch of Z₀ with Z₀_ref)
       S₂₁ = S₁₂ = exp(−γℓ)
    */

    /* Compute the reflection coefficient at the interface due to
       Z₀ of the line not matching Z₀_ref */
    (void)((Z0 - Z0_ref) / (Z0 + Z0_ref)); /* Z0_diff for renormalisation */

    /* However, the standard Pozar table 4.1 gives S-params for a
       line normalised to Z₀ = Z₀_ref.  If Z₀ ≠ Z₀_ref, we need to
       re-normalise.  Here we compute the intrinsic S-parameters
       (reference = Z₀) then do impedance renormalisation. */

    /* Intrinsic: S11_int = S22_int = 0 (if Z0 is its own reference) */
    double complex S11_int = 0.0;
    double complex S22_int = 0.0;
    double complex S21_int = cexp(-gamma_l);
    double complex S12_int = cexp(-gamma_l);

    /* Renormalise from Z0 to Z0_ref:
       First convert intrinsic to Z-parameters, then to S with Z0_ref */
    if (fabs(creal(Z0) - Z0_ref) < DBL_EPS &&
        fabs(cimag(Z0)) < DBL_EPS) {
        S->S11 = S11_int;
        S->S12 = S12_int;
        S->S21 = S21_int;
        S->S22 = S22_int;
        return;
    }

    /* Z-parameters from intrinsic S (normalised to Z0) */
    (void)((1.0 + S22_int) * (1.0) - S12_int * S21_int); /* den_z — Z-param denom */
    /* Actually using the formula for Z from S */
    double complex den = (1.0 - S11_int) * (1.0 - S22_int) - S12_int * S21_int;
    if (cabs(den) < DBL_EPS) {
        S->S11 = 1.0;
        S->S22 = 1.0;
        return;
    }

    /* This is the two-port Z-parameter extraction normalised by Z0 */
    double complex Z11 = Z0 * ((1.0 + S11_int) * (1.0 - S22_int) + S12_int * S21_int) / den;
    double complex Z12 = Z0 * 2.0 * S12_int / den;
    double complex Z21 = Z0 * 2.0 * S21_int / den;
    double complex Z22 = Z0 * ((1.0 - S11_int) * (1.0 + S22_int) + S12_int * S21_int) / den;

    /* Now convert Z-parameters to S-parameters normalised to Z0_ref */
    double complex z11 = Z11 / Z0_ref;
    double complex z12 = Z12 / Z0_ref;
    double complex z21 = Z21 / Z0_ref;
    double complex z22 = Z22 / Z0_ref;
    double complex den2 = (z11 + 1.0) * (z22 + 1.0) - z12 * z21;

    if (cabs(den2) < DBL_EPS) {
        S->S11 = 1.0;
        S->S22 = 1.0;
        return;
    }

    S->S11 = ((z11 - 1.0) * (z22 + 1.0) - z12 * z21) / den2;
    S->S12 = 2.0 * z12 / den2;
    S->S21 = 2.0 * z21 / den2;
    S->S22 = ((z11 + 1.0) * (z22 - 1.0) - z12 * z21) / den2;
}
