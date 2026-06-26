/**
 * @file    test_fresnel.c
 * @brief   Tests for fresnel.h — Fresnel equations, Snell's law, special angles
 *
 * Covers: L1-L4 Fresnel coefficients, Brewster angle, critical angle,
 *         normal incidence, TIR, power reflectance/transmittance.
 */

#include "fresnel.h"
#include <assert.h>
#include <complex.h>
#include <math.h>
#include <stdio.h>

#define TOL 1e-9

static int tests_run = 0;
static int tests_passed = 0;

#define TEST(name) do { tests_run++; printf("  TEST: %s ... ", name); } while(0)
#define PASS() do { tests_passed++; printf("PASS\n"); } while(0)
#define FAIL(msg) do { printf("FAIL: %s\n", msg); } while(0)
#define ASSERT_NEAR(a, b, tol) do { \
    if (fabs((a) - (b)) > (tol)) { \
        printf("FAIL: %.12f != %.12f (diff=%.2e)\n", (double)(a), (double)(b), fabs((a)-(b))); \
        return; \
    } \
} while(0)
#define ASSERT_TRUE(cond) do { if (!(cond)) { FAIL("condition false"); return; } } while(0)

/* ---------------------------------------------------------------------------
 * Test: Snell's Law — Air to Glass
 *
 * n₁=1.0, n₂=1.5, θ_i=30° → θ_t=arcsin(sin30°/1.5)=arcsin(0.3333)≈19.47°
 * --------------------------------------------------------------------------- */
static void test_snells_law_air_glass(void) {
    TEST("Snell's law: air (n=1) to glass (n=1.5) at 30°");
    double theta_t;
    int ret = snells_law(1.0, 1.5, M_PI/6.0, &theta_t);

    double expected = asin(sin(M_PI/6.0) / 1.5);
    ASSERT_TRUE(ret == 0);
    ASSERT_NEAR(theta_t, expected, TOL);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: Snell's Law — Total Internal Reflection
 *
 * n₁=1.5, n₂=1.0, θ_i=60° > θ_c=arcsin(1/1.5)=41.81°
 * --------------------------------------------------------------------------- */
static void test_snells_law_tir(void) {
    TEST("Snell's law: TIR (glass to air at 60°)");
    double theta_t;
    int ret = snells_law(1.5, 1.0, 60.0 * M_PI / 180.0, &theta_t);

    ASSERT_TRUE(ret == -1);  /* TIR detected */
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: Critical Angle
 *
 * Glass (n=1.5) to air (n=1.0): θ_c = arcsin(1/1.5) ≈ 41.81°
 * --------------------------------------------------------------------------- */
static void test_critical_angle(void) {
    TEST("Critical angle: glass to air");
    double theta_c = critical_angle(1.5, 1.0);
    double expected = asin(1.0 / 1.5);
    ASSERT_NEAR(theta_c, expected, TOL);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: Critical Angle — No TIR (n1 < n2)
 * --------------------------------------------------------------------------- */
static void test_critical_angle_no_tir(void) {
    TEST("Critical angle: air to glass (no TIR)");
    double theta_c = critical_angle(1.0, 1.5);
    ASSERT_TRUE(isnan(theta_c));
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: Brewster Angle
 *
 * Air (n=1) to glass (n=1.5): θ_B = arctan(1.5) ≈ 56.31°
 * --------------------------------------------------------------------------- */
static void test_brewster_angle(void) {
    TEST("Brewster angle: air to glass");
    double theta_B = brewster_angle(1.0, 1.5);
    double expected = atan(1.5);
    ASSERT_NEAR(theta_B, expected, TOL);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: Fresnel Normal Incidence — Air to Glass
 *
 * r = (n₁-n₂)/(n₁+n₂) = (1-1.5)/(1+1.5) = -0.2
 * t = 2n₁/(n₁+n₂) = 2/2.5 = 0.8
 * R = |r|² = 0.04 (4% reflectance for bare glass)
 * --------------------------------------------------------------------------- */
static void test_fresnel_normal_incidence(void) {
    TEST("Fresnel normal incidence: air to glass");
    double complex eta1 = ETA_0 / 1.0;
    double complex eta2 = ETA_0 / 1.5;
    double complex r = fresnel_normal_incidence(eta1, eta2);

    double r_expected = (1.0 - 1.5) / (1.0 + 1.5);
    ASSERT_NEAR(creal(r), r_expected, TOL);
    ASSERT_NEAR(cabs(r) * cabs(r), r_expected * r_expected, TOL);

    /* R should be 4% */
    double R_te = fresnel_R_te(eta1, eta2, 0.0, 0.0);
    ASSERT_NEAR(R_te, 0.04, TOL);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: Fresnel at Brewster Angle — TM Reflection = 0
 *
 * At θ_B = arctan(1.5/1.0), r_TM should be ≈ 0
 * --------------------------------------------------------------------------- */
static void test_brewster_tm_zero(void) {
    TEST("Brewster angle: TM reflection vanishes");
    double theta_B = brewster_angle(1.0, 1.5);
    double theta_t;
    snells_law(1.0, 1.5, theta_B, &theta_t);

    double complex eta1 = ETA_0 / 1.0;
    double complex eta2 = ETA_0 / 1.5;
    double R_tm = fresnel_R_tm(eta1, eta2, theta_B, theta_t);

    ASSERT_NEAR(R_tm, 0.0, 1e-10);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: Energy Conservation (lossless)
 *
 * For lossless dielectrics: R + T = 1
 * --------------------------------------------------------------------------- */
static void test_energy_conservation(void) {
    TEST("Energy conservation: R + T = 1 (lossless)");
    double theta_i = 45.0 * M_PI / 180.0;
    double theta_t;
    snells_law(1.0, 1.5, theta_i, &theta_t);

    double complex eta1 = ETA_0 / 1.0;
    double complex eta2 = ETA_0 / 1.5;

    double R_te = fresnel_R_te(eta1, eta2, theta_i, theta_t);
    double T_te = fresnel_T_te(eta1, eta2, theta_i, theta_t);
    ASSERT_NEAR(R_te + T_te, 1.0, 1e-10);

    double R_tm = fresnel_R_tm(eta1, eta2, theta_i, theta_t);
    double T_tm = fresnel_T_tm(eta1, eta2, theta_i, theta_t);
    ASSERT_NEAR(R_tm + T_tm, 1.0, 1e-10);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: Full Fresnel Solution
 * --------------------------------------------------------------------------- */
static void test_full_fresnel_solution(void) {
    TEST("Full Fresnel solution (air → glass, 45°)");
    FresnelResult result;
    int ret = fresnel_full_solution(1.0, 1.5, 45.0 * M_PI / 180.0, &result);

    ASSERT_TRUE(ret == 0);
    ASSERT_NEAR(result.theta_r, 45.0 * M_PI / 180.0, TOL);
    ASSERT_TRUE(result.theta_t < result.theta_i);
    ASSERT_TRUE(result.R_te >= 0.0 && result.R_te <= 1.0);
    ASSERT_TRUE(result.T_te >= 0.0 && result.T_te <= 1.0);
    ASSERT_NEAR(result.R_te + result.T_te, 1.0, 1e-10);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: Full Fresnel with TIR
 * --------------------------------------------------------------------------- */
static void test_full_fresnel_tir(void) {
    TEST("Full Fresnel solution with TIR");
    FresnelResult result;
    int ret = fresnel_full_solution(1.5, 1.0, 60.0 * M_PI / 180.0, &result);

    ASSERT_TRUE(ret == -1);  /* TIR */
    ASSERT_NEAR(result.R_te, 1.0, TOL);
    ASSERT_NEAR(result.R_tm, 1.0, TOL);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: Goos-Hänchen Phase Shift
 * --------------------------------------------------------------------------- */
static void test_goos_hanchen(void) {
    TEST("Goos-Hänchen phase shift (TIR regime)");
    double phi_te, phi_tm;
    int ret = goos_hanchen_phase(1.5, 1.0, 60.0 * M_PI / 180.0,
                                  &phi_te, &phi_tm);

    ASSERT_TRUE(ret == 0);
    ASSERT_TRUE(phi_te > 0.0);
    ASSERT_TRUE(phi_tm > 0.0);
    /* In TIR, TM phase shift > TE phase shift (for n₁ > n₂) */
    ASSERT_TRUE(phi_tm > phi_te);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: SWR from Reflection
 * --------------------------------------------------------------------------- */
static void test_swr(void) {
    TEST("SWR from reflection coefficient");
    /* |Γ| = 0.2 → SWR = (1+0.2)/(1-0.2) = 1.2/0.8 = 1.5 */
    double swr = swr_from_reflection(0.2);
    ASSERT_NEAR(swr, 1.5, TOL);

    /* |Γ| = 0 → SWR = 1 */
    double swr2 = swr_from_reflection(0.0);
    ASSERT_NEAR(swr2, 1.0, TOL);

    /* SWR → |Γ| */
    double gamma = reflection_from_swr(1.5);
    ASSERT_NEAR(gamma, 0.2, TOL);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: Fresnel Phase on Reflection
 * --------------------------------------------------------------------------- */
static void test_fresnel_phase(void) {
    TEST("Fresnel phase on reflection (normal incidence)");
    /* Air to glass (n₂ > n₁): r < 0 → phase = π */
    double complex eta1 = ETA_0 / 1.0;
    double complex eta2 = ETA_0 / 1.5;
    double phi_te = fresnel_phase_te(eta1, eta2, 0.0, 0.0);
    double phi_tm = fresnel_phase_tm(eta1, eta2, 0.0, 0.0);

    /* Both should be π (or -π) for normal incidence n₂ > n₁ */
    ASSERT_NEAR(fabs(phi_te), M_PI, TOL);
    ASSERT_NEAR(fabs(phi_tm), M_PI, TOL);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: Amplitude Coefficients at Normal Incidence
 * --------------------------------------------------------------------------- */
static void test_amplitude_coefficients_normal(void) {
    TEST("Fresnel amplitude coefficients at normal incidence");
    /* t should = 2n₁/(n₁+n₂) for both polarizations */
    double complex eta1 = ETA_0 / 1.0;
    double complex eta2 = ETA_0 / 1.5;

    double complex t_te = fresnel_t_te(eta1, eta2, 0.0, 0.0);
    double complex t_tm = fresnel_t_tm(eta1, eta2, 0.0, 0.0);

    double t_expected = 2.0 / (1.0 + 1.5);
    ASSERT_NEAR(creal(t_te), t_expected, TOL);
    ASSERT_NEAR(creal(t_tm), t_expected, TOL);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test Runner
 * --------------------------------------------------------------------------- */
int main(void) {
    printf("=== Fresnel Equations Tests ===\n\n");

    test_snells_law_air_glass();
    test_snells_law_tir();
    test_critical_angle();
    test_critical_angle_no_tir();
    test_brewster_angle();
    test_fresnel_normal_incidence();
    test_brewster_tm_zero();
    test_energy_conservation();
    test_full_fresnel_solution();
    test_full_fresnel_tir();
    test_goos_hanchen();
    test_swr();
    test_fresnel_phase();
    test_amplitude_coefficients_normal();

    printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
