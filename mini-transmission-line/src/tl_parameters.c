/**
 * @file tl_parameters.c
 * @brief Geometry-Specific TL Parameter Computations
 *
 * Implements analytical formulas for R, L, G, C for common
 * transmission line geometries: coaxial, microstrip, stripline,
 * twin-lead, twisted pair, coplanar waveguide.
 *
 * Also includes frequency-dependent loss models (skin effect,
 * dielectric loss).
 *
 * Reference: Ulaby & Ravaioli §2.7, Pozar §3.8
 *            Wadell "Transmission Line Design Handbook" (1991)
 *            Hammerstad & Jensen (1980) — Microstrip formulas
 */

#include "tl_parameters.h"
#include <math.h>
#include <complex.h>
#include <string.h>

/* ---- Constants --------------------------------------------------------- */
#define MU_0      1.25663706212e-6
#define EPSILON_0 8.8541878128e-12
#define C_0       299792458.0
#define ETA_0     376.730313668
#define PI        3.14159265358979323846
#define DBL_EPS   1e-15

/* ---- Coaxial Cable ---------------------------------------------------- */

TL_Parameters tl_coax_compute(const TL_CoaxGeometry *geo, double freq_Hz)
{
    TL_Parameters p;
    memset(&p, 0, sizeof(p));
    p.freq = freq_Hz;

    double a = geo->inner_radius_m;
    double b = geo->outer_radius_m;
    double er = geo->epsilon_r;
    double mu_r = geo->mu_r;
    double tand = geo->tan_delta;
    double sigma = geo->sigma_S_m;
    double omega = 2.0 * PI * freq_Hz;

    if (a <= 0.0 || b <= a) return p;

    double log_ba = log(b / a);

    /* L = (mu_0 mu_r / 2 pi) * ln(b/a) */
    p.L = (MU_0 * mu_r / (2.0 * PI)) * log_ba;

    /* C = (2 pi eps_0 eps_r) / ln(b/a) */
    p.C = (2.0 * PI * EPSILON_0 * er) / log_ba;

    /* Surface resistance */
    double R_s = sqrt(omega * MU_0 * mu_r / (2.0 * sigma));
    /* R = R_s/(2 pi) * (1/a + 1/b) */
    p.R = (R_s / (2.0 * PI)) * (1.0 / a + 1.0 / b);

    /* G = 2 pi omega C tan(delta) — but C already accounts for eps_0*eps_r */
    /* G = omega * C * tan_delta */
    p.G = omega * p.C * tand;

    return p;
}

/* ---- Microstrip -------------------------------------------------------- */

TL_Parameters tl_microstrip_compute(const TL_MicrostripGeometry *geo,
                                    double freq_Hz)
{
    TL_Parameters p;
    memset(&p, 0, sizeof(p));
    p.freq = freq_Hz;

    double w = geo->width_m;
    double h = geo->height_m;
    double t = geo->thickness_m;
    double er = geo->epsilon_r;
    double tand = geo->tan_delta;
    double sigma = geo->sigma_S_m;
    double omega = 2.0 * PI * freq_Hz;

    if (w <= 0.0 || h <= 0.0) return p;

    double wh = w / h;

    /* Effective permittivity: Hammerstad & Jensen (1980) */
    double eps_eff;
    if (wh <= 1.0) {
        double term = 1.0 / sqrt(1.0 + 12.0 / wh);
        eps_eff = (er + 1.0) / 2.0 + (er - 1.0) / 2.0 *
                  (term + 0.04 * (1.0 - wh) * (1.0 - wh));
    } else {
        double term = 1.0 / sqrt(1.0 + 12.0 / wh);
        eps_eff = (er + 1.0) / 2.0 + (er - 1.0) / 2.0 * term;
    }

    /* Characteristic impedance (lossless) */
    double Z0;
    if (wh <= 1.0) {
        Z0 = (ETA_0 / (2.0 * PI * sqrt(eps_eff))) *
             log(8.0 * h / w + w / (4.0 * h));
    } else {
        Z0 = ETA_0 / (sqrt(eps_eff) * (wh + 1.393 + 0.667 * log(wh + 1.444)));
    }

    /* L and C from Z0 and eps_eff */
    double vp = C_0 / sqrt(eps_eff);
    p.C = 1.0 / (Z0 * vp);
    p.L = Z0 / vp;

    /* Conductor loss (skin effect) */
    double R_s = sqrt(omega * MU_0 / (2.0 * sigma));
    /* Effective width including thickness correction */
    double w_eff = w + (t / PI) * (1.0 + log(2.0 * w / t));
    if (t <= 0.0) w_eff = w;
    p.R = (2.0 * R_s) / w_eff;

    /* Dielectric loss */
    p.G = omega * p.C * tand;

    return p;
}

double tl_microstrip_synthesize_W_over_h(double Z0_target, double epsilon_r)
{
    /* Synthesize W/h for a given Z0 and epsilon_r */
    /* Wheeler's synthesis formulas */

    double A = (Z0_target / 60.0) * sqrt((epsilon_r + 1.0) / 2.0) +
               (epsilon_r - 1.0) / (epsilon_r + 1.0) *
               (0.23 + 0.11 / epsilon_r);

    double B = 377.0 * PI / (2.0 * Z0_target * sqrt(epsilon_r));

    /* Determine W/h ratio */
    double wh2 = (exp(A) * 8.0) / (exp(2.0 * A) - 2.0);  /* W/h for W/h < 2 */

    if (wh2 <= 2.0) {
        return wh2;
    }

    /* W/h for W/h > 2 */
    double wh = (2.0 / PI) * (B - 1.0 - log(2.0 * B - 1.0) +
                (epsilon_r - 1.0) / (2.0 * epsilon_r) *
                (log(B - 1.0) + 0.39 - 0.61 / epsilon_r));
    return wh;
}

/* ---- Stripline --------------------------------------------------------- */

TL_Parameters tl_stripline_compute(const TL_StriplineGeometry *geo,
                                   double freq_Hz)
{
    TL_Parameters p;
    memset(&p, 0, sizeof(p));
    p.freq = freq_Hz;

    double w = geo->strip_width_m;
    double b = geo->ground_spacing_m;
    double t = geo->thickness_m;
    double er = geo->epsilon_r;
    double tand = geo->tan_delta;
    double sigma = geo->sigma_S_m;
    double omega = 2.0 * PI * freq_Hz;

    if (w <= 0.0 || b <= 0.0) return p;

    /* Effective width (Cohn, 1955) */
    double x = t / b;
    double m = 2.0 / (1.0 + 2.0 * x / 3.0 / (1.0 - x));
    double w_eff = w + t * log(4.0 * exp(1.0)) / PI * m;

    /* Characteristic impedance */
    double Z0 = (30.0 * PI / sqrt(er)) * (1.0 - w_eff / b) /
                (w_eff / b + 0.441);

    double vp = C_0 / sqrt(er);
    p.C = 1.0 / (Z0 * vp);
    p.L = Z0 / vp;

    double R_s = sqrt(omega * MU_0 / (2.0 * sigma));
    p.R = (2.0 * R_s) / w;
    p.G = omega * p.C * tand;

    return p;
}

/* ---- Twin-Lead --------------------------------------------------------- */

TL_Parameters tl_twin_lead_compute(const TL_TwinLeadGeometry *geo,
                                   double freq_Hz)
{
    TL_Parameters p;
    memset(&p, 0, sizeof(p));
    p.freq = freq_Hz;

    double d = geo->wire_diameter_m;
    double D = geo->spacing_m;
    double er = geo->epsilon_r;
    double sigma = geo->sigma_S_m;
    double omega = 2.0 * PI * freq_Hz;

    if (d <= 0.0 || D <= d) return p;

    /* acosh(x) = ln(x + sqrt(x² − 1)) */
    double ratio = D / d;
    double acosh_val = log(ratio + sqrt(ratio * ratio - 1.0));

    p.L = (MU_0 / PI) * acosh_val;
    p.C = (PI * EPSILON_0 * er) / acosh_val;

    /* Loss: conductor surface resistance for two wires */
    double R_s = sqrt(omega * MU_0 / (2.0 * sigma));
    p.R = (2.0 * R_s) / (PI * d);

    p.G = 0.0;  /* air dielectric — negligible */

    return p;
}

/* ---- Twisted Pair ------------------------------------------------------ */

TL_Parameters tl_twisted_pair_compute(const TL_TwistedPairGeometry *geo,
                                      double freq_Hz)
{
    TL_Parameters p;
    memset(&p, 0, sizeof(p));
    p.freq = freq_Hz;

    double d = geo->wire_diameter_m;
    double ins = geo->insulation_thickness_m;
    double er = geo->epsilon_r_insulation;
    double pitch = geo->twist_pitch_m;
    double sigma = geo->sigma_S_m;
    double omega = 2.0 * PI * freq_Hz;

    if (d <= 0.0) return p;

    /* Effective permittivity: weighted average of insulation and air */
    double fill_factor = 0.65;  /* empirically ~0.6-0.7 for typical twist */
    double eps_eff = 1.0 + (er - 1.0) * fill_factor;

    /* Separation ≈ d + 2*insulation (wires touch through insulation) */
    double D_eff = d + 2.0 * ins;
    double ratio = D_eff / d;

    /* Adjust for twist: extra length factor ≈ sqrt(pitch² + (π·D_eff)²)/pitch */
    double twist_factor = sqrt(pitch * pitch + PI * PI * D_eff * D_eff) / pitch;

    double acosh_val = log(ratio + sqrt(ratio * ratio - 1.0));

    p.L = (MU_0 / PI) * acosh_val * twist_factor;
    p.C = (PI * EPSILON_0 * eps_eff) / acosh_val * twist_factor;

    double R_s = sqrt(omega * MU_0 / (2.0 * sigma));
    p.R = (2.0 * R_s) / (PI * d) * twist_factor;

    p.G = 0.0;

    return p;
}

/* ---- Coplanar Waveguide (CPW) ------------------------------------------ */

/**
 * Approximation for the complete elliptic integral ratio K(k)/K(k').
 *
 * Uses the approximation:
 *   K(k)/K(k') ≈ (1/π) ln(2 (1+√k')/(1−√k'))  for k near 0
 *   K(k)/K(k') ≈ π / ln(2 (1+√k)/(1−√k))      for k near 1
 */
static double elliptic_K_ratio(double k)
{
    if (k < DBL_EPS) return 1.0;
    double kp = sqrt(1.0 - k * k);

    if (k <= 0.707) {
        /* k ≤ 1/√2: use log formula for K/K' */
        return PI / log(2.0 * (1.0 + sqrt(kp)) / (1.0 - sqrt(kp)));
    } else {
        return log(2.0 * (1.0 + sqrt(k)) / (1.0 - sqrt(k))) / PI;
    }
}

TL_Parameters tl_cpw_compute(const TL_CPWGeometry *geo, double freq_Hz)
{
    TL_Parameters p;
    memset(&p, 0, sizeof(p));
    p.freq = freq_Hz;

    double w = geo->centre_width_m;
    double g = geo->gap_width_m;
    double h = geo->substrate_height_m;
    double er = geo->epsilon_r;
    double tand = geo->tan_delta;
    double sigma = geo->sigma_S_m;
    double omega = 2.0 * PI * freq_Hz;

    if (w <= 0.0 || g <= 0.0) return p;

    /* Effective permittivity of CPW */
    double k1 = w / (w + 2.0 * g);
    double k2 = sinh(PI * w / (4.0 * h)) / sinh(PI * (w + 2.0 * g) / (4.0 * h));

    double Kratio1 = elliptic_K_ratio(k1);
    double Kratio2 = elliptic_K_ratio(k2);

    double eps_eff = 1.0 + (er - 1.0) / 2.0 * Kratio2 / Kratio1;

    /* Characteristic impedance */
    double Z0 = (30.0 * PI / sqrt(eps_eff)) * elliptic_K_ratio(k1);

    double vp = C_0 / sqrt(eps_eff);
    p.C = 1.0 / (Z0 * vp);
    p.L = Z0 / vp;

    double R_s = sqrt(omega * MU_0 / (2.0 * sigma));
    p.R = (R_s) / (w + 2.0 * g);  /* approximate */

    p.G = omega * p.C * tand;

    return p;
}

/* ---- Frequency-Dependent Loss Models ---------------------------------- */

double tl_skin_depth(double freq_Hz, double conductivity_S_m, double mu_r)
{
    if (freq_Hz <= 0.0 || conductivity_S_m <= 0.0) return INFINITY;
    return sqrt(1.0 / (PI * freq_Hz * MU_0 * mu_r * conductivity_S_m));
}

double tl_dielectric_conductance(double freq_Hz, double C_per_m, double tan_delta)
{
    return 2.0 * PI * freq_Hz * C_per_m * tan_delta;
}

double tl_ac_resistance(double R_dc, double freq_Hz, double thickness_m,
                        double conductivity_S_m)
{
    double delta = tl_skin_depth(freq_Hz, conductivity_S_m, 1.0);

    if (delta > 10.0 * thickness_m) {
        /* Thin compared to skin depth: uniform current distribution */
        double t_over_d = thickness_m / delta;
        return R_dc * (1.0 + t_over_d * t_over_d / 3.0);
    } else {
        /* Thick compared to skin depth: current only in skin */
        return R_dc * (thickness_m / delta);
    }
}

/* ---- Composite Builder and Validator ----------------------------------- */

TL_Parameters tl_params_build(double R, double L, double G, double C,
                              double freq)
{
    TL_Parameters p;
    p.R = R;
    p.L = L;
    p.G = G;
    p.C = C;
    p.freq = freq;
    return p;
}

int tl_params_validate(const TL_Parameters *p)
{
    if (!p) return -1;
    if (p->R < 0.0) return -2;
    if (p->L <= 0.0) return -3;
    if (p->G < 0.0) return -4;
    if (p->C <= 0.0) return -5;
    if (p->freq <= 0.0) return -6;
    return 0;
}
