/**
 * @file    test_propagation.c
 * @brief   Tests for propagation.h — propagation, FDTD, standing waves
 *
 * Covers: L1-L6 propagation, medium classification, FDTD, VSWR.
 */

#include "propagation.h"
#include <assert.h>
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#define TOL 1e-9

static int tests_run = 0;
static int tests_passed = 0;

#define TEST(name) do { tests_run++; printf("  TEST: %s ... ", name); } while(0)
#define PASS() do { tests_passed++; printf("PASS\n"); } while(0)
#define FAIL(msg) do { printf("FAIL: %s\n", msg); } while(0)
#define ASSERT_NEAR(a, b, tol) do { \
    if (fabs((a) - (b)) > (tol)) { \
        printf("FAIL: %.12f != %.12f\n", (double)(a), (double)(b)); \
        return; \
    } \
} while(0)
#define ASSERT_TRUE(cond) do { if (!(cond)) { FAIL("condition false"); return; } } while(0)

/* ---------------------------------------------------------------------------
 * Test: Wave Number Decomposition
 * --------------------------------------------------------------------------- */
static void test_decompose_wave_number(void) {
    TEST("Decompose wave number k = β - jα");
    double complex k = 20.0 - 0.5*I;
    double alpha, beta;
    decompose_wave_number(k, &alpha, &beta);

    ASSERT_NEAR(beta, 20.0, TOL);
    ASSERT_NEAR(alpha, 0.5, TOL);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: Attenuation Conversion
 * --------------------------------------------------------------------------- */
static void test_attenuation_conversion(void) {
    TEST("α (Np/m) ↔ α_dB (dB/m) conversion");
    double alpha = 1.0;  /* 1 Np/m */
    double db_per_m = alpha_to_db_per_meter(alpha);
    double alpha_back = db_per_meter_to_alpha(db_per_m);

    /* 1 Np/m ≈ 8.686 dB/m */
    ASSERT_NEAR(db_per_m, 20.0 / log(10.0), TOL);
    ASSERT_NEAR(alpha_back, alpha, TOL);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: Good Conductor Classification
 *
 * Copper at 1 GHz: σ/(ωε) ≈ 5.8e7/(2π×1e9×8.85e-12) ≈ 1.04×10⁹ ≫ 100
 * --------------------------------------------------------------------------- */
static void test_good_conductor(void) {
    TEST("Good conductor classification: copper at 1 GHz");
    MediumParams cu = {1.0, 1.0, 5.8e7, 0.0, 0.0};
    double omega = 2.0 * M_PI * 1.0e9;
    ASSERT_TRUE(is_good_conductor(&cu, omega) == 1);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: Low-Loss Dielectric Classification
 *
 * Teflon at 10 GHz: σ ≈ 0, ε_r = 2.1, tanδ ≈ 0.0003
 * σ/(ωε) ≈ 0 → low-loss
 * --------------------------------------------------------------------------- */
static void test_low_loss_dielectric(void) {
    TEST("Low-loss dielectric classification: Teflon at 10 GHz");
    MediumParams tef = {2.1, 1.0, 0.0, 0.0003, 0.0};
    double omega = 2.0 * M_PI * 10.0e9;
    ASSERT_TRUE(is_low_loss_dielectric(&tef, omega) == 1);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: Good Conductor Approximation
 * --------------------------------------------------------------------------- */
static void test_good_conductor_approx(void) {
    TEST("Good conductor approximation: copper at 1 GHz");
    MediumParams cu = {1.0, 1.0, 5.8e7, 0.0, 0.0};
    double omega = 2.0 * M_PI * 1.0e9;
    double alpha, beta;
    good_conductor_approx(&cu, omega, &alpha, &beta);

    /* α ≈ β ≈ √(ω·μ·σ/2) */
    double expected = sqrt(omega * MU_0 * 5.8e7 / 2.0);
    ASSERT_NEAR(alpha, expected, 0.01 * expected);
    ASSERT_NEAR(beta, expected, 0.01 * expected);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: Low-Loss Dielectric Approximation
 * --------------------------------------------------------------------------- */
static void test_low_loss_dielectric_approx(void) {
    TEST("Low-loss dielectric approximation: Teflon at 10 GHz");
    MediumParams tef = {2.1, 1.0, 0.0, 0.0003, 0.0};
    double omega = 2.0 * M_PI * 10.0e9;
    double alpha, beta;
    low_loss_dielectric_approx(&tef, omega, &alpha, &beta);

    /* β ≈ ω·√(μ₀·ε₀·2.1) = ω·√(2.1)/c₀ */
    double n = sqrt(2.1);
    double beta_expected = omega * n / C0;
    ASSERT_NEAR(beta, beta_expected, 0.01 * beta_expected);
    /* α should be small */
    ASSERT_TRUE(alpha < 0.1);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: Plane Wave Propagation Over Distance
 * --------------------------------------------------------------------------- */
static void test_propagate_plane_wave(void) {
    TEST("Propagate plane wave: lossless, phase only");
    JonesVector E0 = {1.0 + 0.0*I, 0.0 + 0.0*I};
    double complex k = 20.0 + 0.0*I;
    double d = M_PI / 20.0;  /* Half wavelength: β·d = π → phase reversal */

    JonesVector E_out;
    propagate_plane_wave(&E0, k, d, &E_out);

    /* exp(-j·20·π/20) = exp(-jπ) = -1 */
    ASSERT_NEAR(creal(E_out.Ex), -1.0, TOL);
    ASSERT_NEAR(cimag(E_out.Ex), 0.0, TOL);
    PASS();
}

static void test_propagate_lossy(void) {
    TEST("Propagate plane wave: lossy (attenuation)");
    JonesVector E0 = {1.0 + 0.0*I, 0.0 + 0.0*I};
    double complex k = 20.0 - 1.0*I;  /* β=20, α=1 */
    double d = 1.0;

    JonesVector E_out;
    propagate_plane_wave(&E0, k, d, &E_out);

    /* Amplitude: exp(-α·d) = exp(-1) ≈ 0.3679 */
    double expected_amp = exp(-1.0);
    ASSERT_NEAR(cabs(E_out.Ex), expected_amp, TOL);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: Phase Accumulation and Attenuation Factor
 * --------------------------------------------------------------------------- */
static void test_phase_and_attenuation(void) {
    TEST("Phase accumulation and attenuation factor");
    double phase = phase_accumulation(20.0, 1.0);
    ASSERT_NEAR(phase, 20.0, TOL);

    double att = attenuation_factor(0.5, 2.0);
    ASSERT_NEAR(att, exp(-1.0), TOL);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: Group Delay
 * --------------------------------------------------------------------------- */
static void test_group_delay(void) {
    TEST("Group delay computation");
    double tau = group_delay(300.0, 3.0e8);
    ASSERT_NEAR(tau, 1.0e-6, 1e-12);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: FDTD Initialization
 * --------------------------------------------------------------------------- */
static void test_fdtd1d_init(void) {
    TEST("FDTD 1D initialization");
    FDTD1D fdtd;
    int ret = fdtd1d_init(&fdtd, 100, 0.01, EPSILON_0, MU_0, 0.0);
    ASSERT_TRUE(ret == 0);
    ASSERT_TRUE(fdtd.Ez != NULL);
    ASSERT_TRUE(fdtd.Hy != NULL);
    ASSERT_TRUE(fdtd.dt > 0.0);
    ASSERT_TRUE(fdtd.dt <= fdtd.dz / C0);  /* Courant condition */
    fdtd1d_free(&fdtd);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: FDTD Step (Basic)
 * --------------------------------------------------------------------------- */
static void test_fdtd1d_step(void) {
    TEST("FDTD 1D: single time step");
    FDTD1D fdtd;
    fdtd1d_init(&fdtd, 50, 0.01, EPSILON_0, MU_0, 0.0);

    /* Inject a unit pulse at center */
    fdtd.Ez[25] = 1.0;
    fdtd1d_step(&fdtd);

    /* After one step, energy should have spread */
    ASSERT_TRUE(fdtd.Ez[25] < 0.99);  /* No longer at full amplitude */
    fdtd1d_free(&fdtd);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: FDTD Source Injection
 * --------------------------------------------------------------------------- */
static void test_fdtd1d_source(void) {
    TEST("FDTD 1D: Gaussian source injection");
    FDTD1D fdtd;
    fdtd1d_init(&fdtd, 100, 0.01, EPSILON_0, MU_0, 0.0);

    /* Inject at t=0 (peak of Gaussian) */
    fdtd1d_source_gaussian(&fdtd, 50, 0.0, 0.0, 5.0e-9);
    ASSERT_NEAR(fdtd.Ez[50], 1.0, TOL);

    /* Reset grid and test off-peak injection */
    for (int k = 0; k <= fdtd.Nz; k++) fdtd.Ez[k] = 0.0;
    fdtd1d_source_gaussian(&fdtd, 50, 10.0e-9, 0.0, 5.0e-9);
    /* At t=10ns, tau=5ns: pulse = exp(-(10/5)^2) = exp(-4) ≈ 0.0183 */
    ASSERT_TRUE(fdtd.Ez[50] < 0.1);

    fdtd1d_free(&fdtd);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: FDTD Multiple Steps (Wave Propagation)
 * --------------------------------------------------------------------------- */
static void test_fdtd1d_propagation(void) {
    TEST("FDTD 1D: wave propagation across grid");
    FDTD1D fdtd;
    int Nz = 200;
    double dz = 0.005;  /* 5 mm spatial step */
    fdtd1d_init(&fdtd, Nz, dz, EPSILON_0, MU_0, 0.0);

    /* Inject Gaussian pulse at source */
    double t0 = 20.0 * fdtd.dt;
    double tau = 10.0 * fdtd.dt;

    for (int n = 0; n < 300; n++) {
        double t = n * fdtd.dt;
        fdtd1d_source_gaussian(&fdtd, 10, t, t0, tau);
        fdtd1d_step(&fdtd);
    }

    /* Check that energy has propagated beyond source */
    double energy_near = 0.0, energy_far = 0.0;
    for (int k = 10; k <= 20; k++) energy_near += fabs(fdtd.Ez[k]);
    for (int k = 40; k <= 80; k++) energy_far  += fabs(fdtd.Ez[k]);

    ASSERT_TRUE(energy_far > 0.0);  /* Energy reached far field */
    fdtd1d_free(&fdtd);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: Standing Wave Pattern
 * --------------------------------------------------------------------------- */
static void test_standing_wave(void) {
    TEST("Standing wave pattern");
    double z[3] = {0.0, 0.1, 0.2};
    double e_mag[3];

    /* Γ = -1 (short circuit), β = 20.0 */
    double complex gamma = -1.0 + 0.0*I;
    standing_wave_pattern(z, 3, 1.0, gamma, 20.0, e_mag);

    /* At z=0 (short): E = 0 */
    ASSERT_NEAR(e_mag[0], 0.0, TOL);
    /* At z=λ/4 (βz=π/2): maximum */
    ASSERT_TRUE(e_mag[1] > 1.0);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: VSWR
 * --------------------------------------------------------------------------- */
static void test_vswr(void) {
    TEST("VSWR computation");
    /* |Γ| = 0: VSWR = 1 */
    ASSERT_NEAR(compute_vswr(0.0), 1.0, TOL);
    /* |Γ| = 1/3: VSWR = (1+1/3)/(1-1/3) = (4/3)/(2/3) = 2 */
    ASSERT_NEAR(compute_vswr(1.0/3.0), 2.0, TOL);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: Voltage Max/Min Positions
 * --------------------------------------------------------------------------- */
static void test_voltage_positions(void) {
    TEST("Voltage max/min positions");
    double complex gamma = -1.0 + 0.0*I;  /* φ = π */
    double beta = 20.0;
    double z_max, z_min;
    voltage_max_min_positions(gamma, beta, 0, &z_max, &z_min);

    /* For φ=π: first maximum at βz = π/2 → z = π/(2×20) */
    double expected_max = M_PI / (2.0 * beta);
    ASSERT_NEAR(z_max, expected_max, TOL);
    /* First minimum at z=0 (φ=π → arg=-π → z=0 gives cos(-π)=-1) */
    ASSERT_NEAR(z_min, 0.0, TOL);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test Runner
 * --------------------------------------------------------------------------- */
int main(void) {
    printf("=== Propagation Tests ===\n\n");

    test_decompose_wave_number();
    test_attenuation_conversion();
    test_good_conductor();
    test_low_loss_dielectric();
    test_good_conductor_approx();
    test_low_loss_dielectric_approx();
    test_propagate_plane_wave();
    test_propagate_lossy();
    test_phase_and_attenuation();
    test_group_delay();
    test_fdtd1d_init();
    test_fdtd1d_step();
    test_fdtd1d_source();
    test_fdtd1d_propagation();
    test_standing_wave();
    test_vswr();
    test_voltage_positions();

    printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
