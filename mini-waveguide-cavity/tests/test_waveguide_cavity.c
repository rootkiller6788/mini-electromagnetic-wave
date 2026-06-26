/**
 * test_waveguide_cavity.c — Comprehensive Assert-Based Test Suite
 *
 * Tests for waveguide and cavity resonator module.
 * Covers all core APIs with mathematical assertions.
 *
 * Test categories:
 *   1. Rectangular waveguide cutoff and propagation
 *   2. Circular waveguide Bessel roots and cutoff
 *   3. Cavity resonator frequency and Q factor
 *   4. Field computation verification
 *   5. Coupling and S-parameter utilities
 *   6. Physical consistency checks
 *   7. Waveguide standard database
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <assert.h>
#include "waveguide_defs.h"
#include "waveguide_rectangular.h"
#include "waveguide_circular.h"
#include "waveguide_cavity.h"
#include "waveguide_analysis.h"

#define TOLERANCE 1e-6
#define TOL_REL   1e-4

static int tests_passed = 0;
static int tests_failed = 0;

#define TEST(name) do { printf("  TEST: %s ... ", name); } while(0)
#define PASS() do { printf("PASS\n"); tests_passed++; } while(0)
#define FAIL(msg) do { printf("FAIL: %s\n", msg); tests_failed++; } while(0)
#define CHECK(cond, msg) do { if (!(cond)) { FAIL(msg); return; } } while(0)
#define CHECK_CLOSE(a, b, tol, msg) do { if (fabs((a)-(b)) > (tol)) { \
    printf("FAIL: %s (got %.6e, expected %.6e)\n", msg, a, b); tests_failed++; return; } \
} while(0)

/* ── Test 1: Rectangular Waveguide Cutoff ─────────────────────────────────── */
static void test_rect_cutoff_te10(void)
{
    TEST("Rectangular TE10 cutoff frequency (WR-90 / X-band)");
    waveguide_rect_dim_t dim = {0.02286, 0.01016, 0.1}; /* WR-90 */
    double fc;
    int rc = rect_te_cutoff(&dim, 1, 0, 1.0, 1.0, &fc);
    CHECK(rc == WG_OK, "rect_te_cutoff returned error");
    /* TE10 cutoff for WR-90: fc = c/(2a) = 2.998e8/(2*0.02286) ≈ 6.557 GHz */
    double expected = WG_C0 / (2.0 * dim.a);
    CHECK_CLOSE(fc, expected, 1e5, "TE10 cutoff frequency mismatch");
    PASS();
}

static void test_rect_cutoff_te20(void)
{
    TEST("Rectangular TE20 cutoff frequency");
    waveguide_rect_dim_t dim = {0.02286, 0.01016, 0.1};
    double fc;
    rect_te_cutoff(&dim, 2, 0, 1.0, 1.0, &fc);
    /* TE20: fc = c/a = 2*TE10 cutoff */
    double fc_te10 = WG_C0 / (2.0 * dim.a);
    CHECK_CLOSE(fc, fc_te10 * 2.0, 1e5, "TE20 should be 2x TE10 cutoff");
    PASS();
}

static void test_rect_tm_invalid(void)
{
    TEST("Rectangular TM mode requires m>=1, n>=1");
    waveguide_rect_dim_t dim = {0.02286, 0.01016, 0.1};
    double fc;
    int rc = rect_tm_cutoff(&dim, 0, 1, 1.0, 1.0, &fc);
    CHECK(rc == WG_ERR_INVALID_MODE, "TM_01 should be rejected");
    rc = rect_tm_cutoff(&dim, 1, 0, 1.0, 1.0, &fc);
    CHECK(rc == WG_ERR_INVALID_MODE, "TM_10 should be rejected");
    PASS();
}

/* ── Test 2: Rectangular Waveguide Propagation ────────────────────────────── */
static void test_rect_propagation(void)
{
    TEST("TE10 propagation above cutoff");
    waveguide_rect_dim_t dim = {0.02286, 0.01016, 0.1};
    double f = 10.0e9; /* X-band center, above 6.557 GHz cutoff */

    double beta;
    int rc = rect_propagation_constant(&dim, 1, 0, f, 1.0, 1.0, &beta);
    CHECK(rc == WG_OK, "rect_propagation_constant failed");
    CHECK(beta > 0.0, "beta should be positive above cutoff");

    double lambda_g;
    rc = rect_guide_wavelength(&dim, 1, 0, f, 1.0, 1.0, &lambda_g);
    CHECK(rc == WG_OK, "rect_guide_wavelength failed");
    CHECK(lambda_g > 0.0, "guide wavelength should be positive");

    /* λg > λ0 for waveguide (slow phase velocity) */
    double lambda0 = WG_C0 / f;
    CHECK(lambda_g > lambda0, "λg should be greater than λ0 above cutoff");
    PASS();
}

static void test_rect_below_cutoff(void)
{
    TEST("TE10 below cutoff is evanescent");
    waveguide_rect_dim_t dim = {0.02286, 0.01016, 0.1};
    double f = 5.0e9; /* Below TE10 cutoff */

    double beta;
    waveguide_propagation_t state;
    extern int wg_propagation_beta(double, double, double, double, double*, waveguide_propagation_t*);
    double fc = WG_C0 / (2.0 * 0.02286);
    wg_propagation_beta(f, fc, 1.0, 1.0, &beta, &state);

    CHECK(state == WG_PROP_EVANESCENT, "Should be evanescent below cutoff");
    PASS();
}

/* ── Test 3: Wave Impedance ───────────────────────────────────────────────── */
static void test_rect_impedance(void)
{
    TEST("TE wave impedance > η, TM wave impedance < η");
    waveguide_rect_dim_t dim = {0.02286, 0.01016, 0.1};
    double f = 10.0e9;

    double z_te, z_tm;
    rect_te_impedance(&dim, 1, 0, f, 1.0, 1.0, &z_te);
    rect_tm_impedance(&dim, 1, 1, f, 1.0, 1.0, &z_tm);

    CHECK(z_te > WG_ETA0, "Z_TE should be > η0");
    CHECK(z_tm < WG_ETA0, "Z_TM should be < η0");
    /* vp * vg = c² relation */
    double vp, vg;
    extern int rect_phase_velocity(const waveguide_rect_dim_t*, int, int, double, double, double, double*);
    extern int rect_group_velocity(const waveguide_rect_dim_t*, int, int, double, double, double, double*);
    rect_phase_velocity(&dim, 1, 0, f, 1.0, 1.0, &vp);
    rect_group_velocity(&dim, 1, 0, f, 1.0, 1.0, &vg);
    CHECK_CLOSE(vp * vg, WG_C0 * WG_C0, 1e5, "vp*vg should equal c²");
    PASS();
}

/* ── Test 4: Bessel Functions ─────────────────────────────────────────────── */
static void test_bessel_jn(void)
{
    TEST("Bessel J_n(x) values at known points");
    /* J_0(0) = 1 */
    CHECK_CLOSE(bessel_jn(0, 0.0), 1.0, 1e-10, "J0(0) should be 1");
    /* J_0(2.4048) ≈ 0 (first zero) */
    CHECK(fabs(bessel_jn(0, 2.404825558)) < 1e-6, "J0(first zero) should be ~0");
    /* J_1(0) = 0 */
    CHECK_CLOSE(bessel_jn(1, 0.0), 0.0, 1e-10, "J1(0) should be 0");
    /* J_1(1.8412) => J'_0(first zero) derivative check */
    double j1_root = bessel_jn(1, 1.841183781);
    CHECK(fabs(j1_root) > 0.58, "J1 at 1.8412 should be ~0.5819 (not a root)");
    PASS();
}

static void test_bessel_zeros(void)
{
    TEST("Bessel J_n zeros match known values");
    double j01 = bessel_j_zero(0, 1);
    CHECK_CLOSE(j01, 2.404825558, 1e-7, "J_0 first zero");
    double j11 = bessel_j_zero(1, 1);
    CHECK_CLOSE(j11, 3.831705970, 1e-7, "J_1 first zero");
    double jp11 = bessel_jprime_zero(1, 1); /* TE11 cutoff root */
    CHECK_CLOSE(jp11, 1.841183781, 1e-7, "J'_1 first zero");
    PASS();
}

/* ── Test 5: Circular Waveguide ───────────────────────────────────────────── */
static void test_circ_te11_cutoff(void)
{
    TEST("Circular TE11 cutoff frequency");
    /* For a=1 cm, TE11 fc = c*1.8412/(2πa) */
    waveguide_circ_dim_t dim = {0.01, 0.1};
    double fc;
    int rc = circ_te_cutoff(&dim, 1, 1, 1.0, 1.0, &fc);
    CHECK(rc == WG_OK, "circ_te_cutoff failed");
    double expected = WG_C0 * 1.841183781 / (2.0 * WG_PI * 0.01);
    CHECK_CLOSE(fc, expected, 1e6, "TE11 cutoff mismatch");
    PASS();
}

static void test_circ_dominant_mode(void)
{
    TEST("Circular waveguide dominant mode is TE11");
    waveguide_circ_dim_t dim = {0.015, 0.1};
    int n, p; double fc;
    circ_dominant_mode(&dim, 1.0, 1.0, &n, &p, &fc);
    CHECK(n == 1, "Dominant mode n should be 1");
    CHECK(p == 1, "Dominant mode p should be 1");
    PASS();
}

/* ── Test 6: Cavity Resonator ─────────────────────────────────────────────── */
static void test_cavity_rect_te101(void)
{
    TEST("Rectangular cavity TE101 resonant frequency");
    cavity_rect_dim_t dim = {0.02286, 0.01016, 0.02286}; /* WR-90 cavity */
    double f_res;
    int rc = cavity_rect_resonant_frequency(&dim, WG_MODE_TE, 1, 0, 1, 1.0, 1.0, &f_res);
    CHECK(rc == WG_OK, "cavity_rect_resonant_frequency failed");
    /* f101 = (c/2)*sqrt(1/a² + 1/d²) since n=0 */
    double expected = (WG_C0/2.0) * sqrt(1.0/(dim.a*dim.a) + 1.0/(dim.d*dim.d));
    CHECK_CLOSE(f_res, expected, 1e5, "TE101 resonant frequency mismatch");
    PASS();
}

static void test_cavity_q_factor(void)
{
    TEST("Cavity loaded Q calculation");
    double Q_c = 5000.0, Q_d = 10000.0, Q_ext = 2000.0;
    double Q_loaded;
    cavity_loaded_q(Q_c, Q_d, Q_ext, &Q_loaded);
    /* 1/Q_L = 1/5000 + 1/10000 + 1/2000 = 0.0002+0.0001+0.0005 = 0.0008 */
    /* Q_L = 1250 */
    CHECK_CLOSE(Q_loaded, 1250.0, 1.0, "Loaded Q calculation error");
    PASS();
}

static void test_cavity_coupling(void)
{
    TEST("Cavity coupling coefficient");
    double Q_c = 10000.0, Q_d = 50000.0;
    double Q_ext = 10000.0; /* Critical coupling: Q_ext = Q_u */
    double beta;
    cavity_coupling_coefficient(Q_c, Q_d, Q_ext, &beta);
    /* Q_u = 1/(1/10000+1/50000) = 8333.3 */
    /* β = 8333/10000 = 0.833 */
    CHECK_CLOSE(beta, 0.83333, 0.01, "Coupling coefficient error");
    PASS();
}

/* ── Test 7: Coupled Cavities ─────────────────────────────────────────────── */
static void test_coupled_cavities(void)
{
    TEST("Coupled cavity mode splitting");
    double f0 = 10.0e9;
    double k = 0.05;
    double f_even, f_odd;
    cavity_coupled_pair(f0, k, &f_even, &f_odd);
    CHECK(f_odd > f_even, "Odd mode should be higher frequency");
    CHECK(f_odd > f0, "Odd mode frequency > uncoupled");
    CHECK(f_even < f0, "Even mode frequency < uncoupled");

    /* Recover k */
    double k_recovered;
    cavity_coupling_from_split(f_even, f_odd, &k_recovered);
    CHECK_CLOSE(k_recovered, k, 1e-6, "Coupling constant recovery error");
    PASS();
}

/* ── Test 8: S-Parameter Utilities ─────────────────────────────────────────── */
static void test_s_params_vswr(void)
{
    TEST("VSWR ↔ reflection coefficient conversion");
    double vswr;

    /* |Γ|=0: VSWR=1 (perfect match) */
    vswr = wg_reflection_to_vswr(0.0);
    CHECK_CLOSE(vswr, 1.0, 1e-10, "VSWR for |Γ|=0");

    /* |Γ|=1/3: VSWR=2 */
    vswr = wg_reflection_to_vswr(1.0/3.0);
    CHECK_CLOSE(vswr, 2.0, 1e-10, "VSWR for |Γ|=1/3");

    /* |Γ|=1: VSWR=∞ (open/short) */
    vswr = wg_reflection_to_vswr(1.0);
    CHECK(isinf(vswr), "VSWR for |Γ|=1 should be infinite");

    /* VSWR→|Γ| */
    double gamma = wg_vswr_to_reflection(3.0);
    CHECK_CLOSE(gamma, 0.5, 1e-10, "|Γ| for VSWR=3");
    PASS();
}

static void test_s_to_z(void)
{
    TEST("S-parameter to Z-matrix conversion");
    /* Matched transmission line: S=[0,1,1,0], Z=[Z0, Z0, Z0, Z0] */
    double S[4] = {0.0, 0.8, 0.8, 0.0};  /* Lossy matched */
    double Z0 = 50.0;
    double Z[4];
    int rc = wg_s_to_z(S, Z0, Z);
    CHECK(rc == WG_OK, "S-to-Z conversion failed");
    PASS();
}

/* ── Test 9: WR Standard Database ──────────────────────────────────────────── */
static void test_wr_database(void)
{
    TEST("WR-90 standard waveguide data");
    const waveguide_wr_standard_t *wr = wr_standard_lookup("WR-90");
    CHECK(wr != NULL, "WR-90 not found");
    CHECK_CLOSE(wr->a, 0.022860, 1e-5, "WR-90 a dimension");
    CHECK_CLOSE(wr->b, 0.010160, 1e-5, "WR-90 b dimension");
    CHECK_CLOSE(wr->f_low, 8.20e9, 1e7, "WR-90 lower frequency");
    CHECK_CLOSE(wr->f_high, 12.40e9, 1e7, "WR-90 upper frequency");

    /* Test count */
    int count = wr_standard_count();
    CHECK(count >= 15, "Should have at least 15 WR standards");
    PASS();
}

/* ── Test 10: Field Computation Consistency ───────────────────────────────── */
static void test_te10_fields(void)
{
    TEST("TE10 field distribution consistency");
    waveguide_rect_dim_t dim = {0.02286, 0.01016, 0.1};
    double f = 10.0e9;
    waveguide_field_point_t field;

    /* Center of waveguide at t = T/4 so sin(ωt) = 1 (E-field peak) */
    double t_peak = 0.25 / f; /* T/4 */
    int rc = rect_te_fields(&dim, 1, 0, f, 1.0, 1.0, dim.a/2.0, dim.b/2.0, 0.0, t_peak, 1.0, &field);
    CHECK(rc == WG_OK, "TE10 field computation failed");

    /* TE10: E_y at center is maximum, E_x = 0 (n=0 mode) */
    CHECK(fabs(field.Ex_re) < 1e-10, "TE10 Ex should be 0 at center");
    CHECK(fabs(field.Ey_re) > 0.0, "TE10 Ey should be nonzero at center");
    CHECK(fabs(field.Ez_re) < 1e-10, "TE10 Ez should be 0 (TE mode)");
    /* At t=T/4, Hz should be zero (cos(π/2)=0) since Hz ∝ cos(ωt) */
    /* Poynting vector should be positive (power flow in +z) */
    /* At t=T/4, Ey and Hx peak → S_z peaks */
    CHECK(field.poynting_z > 0.0, "Poynting vector should be positive");
    PASS();
}

/* ── Test 11: Dielectric Perturbation ─────────────────────────────────────── */
static void test_dielectric_perturbation(void)
{
    TEST("Dielectric perturbation frequency shift");
    double f0 = 10.0e9;
    double eps_r = 10.0;
    double sample_vol = 1e-9;    /* 1 mm³ */
    double cavity_vol = 1e-6;    /* 1 cm³ */
    double E_frac = 0.5;

    double delta_f;
    cavity_perturbation_dielectric(f0, eps_r, sample_vol, cavity_vol, E_frac, &delta_f);
    /* Δf should be negative (dielectric loading lowers frequency) */
    CHECK(delta_f < 0.0, "Frequency shift should be negative for dielectric loading");
    PASS();
}

/* ── Test 12: Power Flow ──────────────────────────────────────────────────── */
static void test_te10_power_flow(void)
{
    TEST("TE10 power flow computation");
    waveguide_rect_dim_t dim = {0.02286, 0.01016, 0.1};
    double f = 10.0e9;
    double P_avg;
    int rc = rect_te_power_flow(&dim, 1, 0, f, 1.0, 1.0, 1.0, &P_avg);
    CHECK(rc == WG_OK, "Power flow computation failed");
    CHECK(P_avg > 0.0, "Power flow should be positive");
    PASS();
}

/* ── Test 13: Circular-Rectangular Equivalence ────────────────────────────── */
static void test_circ_rect_equivalence(void)
{
    TEST("Circular to rectangular waveguide equivalence");
    waveguide_circ_dim_t circ_dim = {0.015, 0.1};
    waveguide_rect_dim_t rect_dim;
    int rc = circ_equivalent_rectangular(&circ_dim, &rect_dim);
    CHECK(rc == WG_OK, "circ_equivalent_rectangular failed");

    /* Check that TE10 cutoff of equivalent rect ≈ TE11 cutoff of circular */
    double fc_circ;
    circ_dominant_mode(&circ_dim, 1.0, 1.0, (&(int){0}), (&(int){0}), &fc_circ);
    double fc_rect;
    rect_te_cutoff(&rect_dim, 1, 0, 1.0, 1.0, &fc_rect);

    CHECK(fabs(fc_rect - fc_circ) / fc_circ < 0.05, "Equivalent rectangular should have similar cutoff");
    PASS();
}

/* ── Test 14: Attenuation ─────────────────────────────────────────────────── */
static void test_rect_te10_attenuation(void)
{
    TEST("TE10 conductor attenuation (copper WR-90 at 10 GHz)");
    waveguide_rect_dim_t dim = {0.02286, 0.01016, 0.1};
    double f = 10.0e9;
    double sigma = 5.8e7; /* Copper */
    double alpha_c;
    int rc = rect_te_attenuation(&dim, 1, 0, f, sigma, 1.0, 1.0, &alpha_c);
    CHECK(rc == WG_OK, "TE10 attenuation failed");
    /* Expected: ~0.11 dB/m ≈ 0.0127 Np/m for WR-90 copper */
    double expected_np = 0.0127;
    CHECK_CLOSE(alpha_c, expected_np, 0.01, "TE10 copper attenuation mismatch");
    PASS();
}

/* ── Test 15: Mode Count ──────────────────────────────────────────────────── */
static void test_propagating_modes(void)
{
    TEST("Propagating mode counting in rectangular waveguide");
    waveguide_rect_dim_t dim = {0.02286, 0.01016, 0.1};
    /* At 10 GHz (X-band), only TE10 propagates in WR-90 */
    int count = rect_propagating_modes(&dim, 10.0e9, 1.0, 1.0, NULL, NULL, 0);
    CHECK(count >= 1, "At least TE10 should propagate at 10 GHz");

    /* At 15 GHz, TE10, TE20, TE01 propagate */
    count = rect_propagating_modes(&dim, 15.0e9, 1.0, 1.0, NULL, NULL, 0);
    CHECK(count >= 3, "Should see TE10+TE20+TE01 at 15 GHz");

    /* At 20 GHz, many modes propagate */
    count = rect_propagating_modes(&dim, 20.0e9, 1.0, 1.0, NULL, NULL, 0);
    CHECK(count >= 4, "Should see multiple modes at 20 GHz");
    PASS();
}

/* ── Test 16: Surface Resistance ──────────────────────────────────────────── */
static void test_surface_resistance(void)
{
    TEST("Surface resistance scaling with frequency");
    extern double wg_surface_resistance(double f, double sigma, double mu_r);
    double Rs1 = wg_surface_resistance(1.0e9, 5.8e7, 1.0);
    double Rs2 = wg_surface_resistance(10.0e9, 5.8e7, 1.0);
    /* Rs ∝ sqrt(f), so Rs(10GHz)/Rs(1GHz) = sqrt(10) */
    CHECK_CLOSE(Rs2 / Rs1, sqrt(10.0), 0.01, "Rs should scale as sqrt(f)");
    PASS();
}

/* ── Test 17: Group Delay ─────────────────────────────────────────────────── */
static void test_group_delay(void)
{
    TEST("Waveguide group delay");
    double fc = 6.557e9;
    double f = 10.0e9;
    double L = 0.1;
    double tau = wg_group_delay(L, f, fc, 1.0, 1.0);
    /* τ = L/(c*sqrt(1-(fc/f)²)) */
    double expected = L / (WG_C0 * sqrt(1.0 - (fc/f)*(fc/f)));
    CHECK_CLOSE(tau, expected, 1e-12, "Group delay mismatch");
    PASS();
}

/* ── Test 18: Quarter-Wave Transformer ────────────────────────────────────── */
static void test_quarter_wave(void)
{
    TEST("Quarter-wave transformer impedance");
    double Z1 = 377.0, Z2 = 50.0;
    double Z_tr;
    wg_quarter_wave_transformer(Z1, Z2, &Z_tr);
    CHECK_CLOSE(Z_tr, sqrt(377.0 * 50.0), 0.01, "Quarter-wave transformer mismatch");
    PASS();
}

/* ── Test 19: Cylindrical Cavity TM010 ────────────────────────────────────── */
static void test_cyl_cavity_tm010(void)
{
    TEST("Cylindrical cavity TM010 mode");
    cavity_cyl_dim_t dim = {0.05, 0.05};
    double f_res;
    int rc = cavity_cyl_resonant_frequency(&dim, WG_MODE_TM, 0, 1, 0, 1.0, 1.0, &f_res);
    CHECK(rc == WG_OK, "TM010 resonant frequency failed");
    /* f_TM010 = c*p_01/(2πa) = c*2.4048/(2π*0.05) ≈ 2.295 GHz */
    double expected = WG_C0 * 2.404825558 / (2.0 * WG_PI * 0.05);
    CHECK_CLOSE(f_res, expected, 1e6, "TM010 frequency mismatch");
    PASS();
}

/* ── Test 20: Error String ────────────────────────────────────────────────── */
static void test_error_strings(void)
{
    TEST("Error code string lookup");
    CHECK(strcmp(waveguide_error_string(WG_OK), "OK") == 0, "WG_OK string");
    CHECK(strcmp(waveguide_error_string(WG_ERR_NULL_PTR), "Null pointer argument") == 0, "NULL_PTR string");
    CHECK(strcmp(waveguide_error_string(WG_ERR_BELOW_CUTOFF), "Operation below cutoff frequency") == 0, "BELOW_CUTOFF string");
    PASS();
}

/* ── Main ─────────────────────────────────────────────────────────────────── */
int main(void)
{
    printf("=== Waveguide & Cavity Resonator Test Suite ===\n\n");

    /* Rectangular waveguide */
    printf("--- Rectangular Waveguide ---\n");
    test_rect_cutoff_te10();
    test_rect_cutoff_te20();
    test_rect_tm_invalid();
    test_rect_propagation();
    test_rect_below_cutoff();
    test_rect_impedance();

    /* Bessel functions */
    printf("\n--- Bessel Functions ---\n");
    test_bessel_jn();
    test_bessel_zeros();

    /* Circular waveguide */
    printf("\n--- Circular Waveguide ---\n");
    test_circ_te11_cutoff();
    test_circ_dominant_mode();

    /* Cavity resonators */
    printf("\n--- Cavity Resonators ---\n");
    test_cavity_rect_te101();
    test_cavity_q_factor();
    test_cavity_coupling();
    test_coupled_cavities();

    /* S-parameters */
    printf("\n--- S-Parameters ---\n");
    test_s_params_vswr();
    test_s_to_z();

    /* Database */
    printf("\n--- Waveguide Database ---\n");
    test_wr_database();

    /* Fields */
    printf("\n--- Field Computation ---\n");
    test_te10_fields();

    /* Perturbation */
    printf("\n--- Perturbation Theory ---\n");
    test_dielectric_perturbation();

    /* Power */
    printf("\n--- Power ---\n");
    test_te10_power_flow();

    /* Equivalence */
    printf("\n--- Geometry ---\n");
    test_circ_rect_equivalence();

    /* Attenuation */
    printf("\n--- Attenuation ---\n");
    test_rect_te10_attenuation();

    /* Mode count */
    printf("\n--- Mode Analysis ---\n");
    test_propagating_modes();
    test_surface_resistance();
    test_group_delay();
    test_quarter_wave();
    test_cyl_cavity_tm010();
    test_error_strings();

    printf("\n=== Results: %d passed, %d failed ===\n", tests_passed, tests_failed);
    return (tests_failed == 0) ? 0 : 1;
}
