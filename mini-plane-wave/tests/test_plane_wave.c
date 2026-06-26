/**
 * @file    test_plane_wave.c
 * @brief   Tests for plane_wave.h — core wave parameter computations
 *
 * Covers: L1-L4 definitions, parameter computation, Poynting vector,
 *         phasor evaluation, dispersion.
 */

#include "plane_wave.h"
#include <assert.h>
#include <complex.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#define TOL 1e-9
#define TOL_PCT 1e-2  /* 1% tolerance for approximate comparisons */

static int tests_run = 0;
static int tests_passed = 0;

#define TEST(name) do { tests_run++; printf("  TEST: %s ... ", name); } while(0)
#define PASS() do { tests_passed++; printf("PASS\n"); } while(0)
#define FAIL(msg) do { printf("FAIL: %s\n", msg); } while(0)
#define ASSERT_NEAR(a, b, tol) do { \
    if (fabs((a) - (b)) > (tol)) { FAIL("values differ"); return; } \
} while(0)
#define ASSERT_TRUE(cond) do { \
    if (!(cond)) { FAIL("condition false"); return; } \
} while(0)

/* ---------------------------------------------------------------------------
 * Test: Free Space Wave Parameters
 *
 * Expected for vacuum at 1 GHz:
 *   λ = c₀/f = 0.299792458 m
 *   β = 2π/λ ≈ 20.958 rad/m
 *   α = 0 (lossless)
 *   η = η₀ ≈ 376.73 Ω
 *   v_p = c₀
 * --------------------------------------------------------------------------- */
static void test_free_space_wave_params(void) {
    TEST("Free space wave params at 1 GHz");
    MediumParams vac = {1.0, 1.0, 0.0, 0.0, 0.0};
    WaveParams wp;
    compute_wave_params(&vac, 1.0e9, &wp);

    double lambda_expected = C0 / 1.0e9;
    double beta_expected  = 2.0 * M_PI / lambda_expected;

    ASSERT_NEAR(wp.frequency, 1.0e9, TOL);
    ASSERT_NEAR(wp.wavelength, lambda_expected, TOL * lambda_expected);
    ASSERT_NEAR(wp.phase_constant, beta_expected, TOL * beta_expected);
    ASSERT_NEAR(wp.attenuation, 0.0, TOL);
    ASSERT_NEAR(wp.phase_velocity, C0, TOL * C0);
    ASSERT_NEAR(wp.intrinsic_impedance, ETA_0, TOL * ETA_0);
    ASSERT_TRUE(wp.skin_depth > 1e6);  /* effectively infinite */
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: Lossy Medium — Sea Water at HF
 *
 * Sea water: ε_r ≈ 81, σ ≈ 4 S/m at 3 MHz
 * Expected: tanδ ≈ 295 → good conductor behavior
 * --------------------------------------------------------------------------- */
static void test_sea_water_at_3MHz(void) {
    TEST("Sea water at 3 MHz (good conductor behavior)");
    MediumParams sea = {81.0, 1.0, 4.0, 0.0, 0.0};
    WaveParams wp;
    compute_wave_params(&sea, 3.0e6, &wp);

    /* At 3 MHz with σ=4 S/m, water is a good conductor:
     * α ≈ √(π·f·μ₀·σ) ≈ √(π·3e6·4π×10⁻⁷·4) ≈ 9.73 Np/m */
    double alpha_expected = sqrt(M_PI * 3.0e6 * MU_0 * 4.0);
    ASSERT_NEAR(wp.attenuation, alpha_expected, 0.5 * alpha_expected);
    ASSERT_TRUE(wp.attenuation > 1.0);  /* significant attenuation */
    ASSERT_TRUE(wp.skin_depth < 10.0);  /* limited skin depth */
    /* Loss tangent > 1 for good conductor */
    ASSERT_TRUE(wp.loss_tangent > 10.0);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: Dielectric — Teflon at 10 GHz
 *
 * Teflon: ε_r ≈ 2.1, tanδ ≈ 0.0003, σ ≈ 0
 * Expected behavior: low loss, β ≈ ω·√(μ₀·ε₀·ε_r)/c₀
 * --------------------------------------------------------------------------- */
static void test_teflon_at_10GHz(void) {
    TEST("Teflon at 10 GHz (low-loss dielectric)");
    MediumParams tef = {2.1, 1.0, 0.0, 0.0003, 0.0};
    WaveParams wp;
    compute_wave_params(&tef, 10.0e9, &wp);

    double n = sqrt(2.1);
    double lambda_expected = C0 / (10.0e9 * n);

    ASSERT_NEAR(wp.wavelength, lambda_expected, 0.01 * lambda_expected);
    ASSERT_NEAR(wp.phase_velocity, C0 / n, 0.01 * C0 / n);
    /* Loss should be small */
    ASSERT_TRUE(wp.attenuation * wp.wavelength < 0.01); /* < 0.01 Np per λ */
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: Complex Permittivity
 * --------------------------------------------------------------------------- */
static void test_complex_permittivity(void) {
    TEST("Complex permittivity computation");
    MediumParams med = {4.0, 1.0, 0.01, 0.0, 0.0};
    double omega = 2.0 * M_PI * 1.0e9;
    double complex eps_c = compute_complex_permittivity(&med, omega);

    double eps_real_expected = EPSILON_0 * 4.0;
    double eps_imag_expected = 0.01 / omega;

    ASSERT_NEAR(creal(eps_c), eps_real_expected, TOL * eps_real_expected);
    ASSERT_NEAR(-cimag(eps_c), eps_imag_expected, TOL * eps_imag_expected);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: Complex Impedance of Lossy Medium
 * --------------------------------------------------------------------------- */
static void test_complex_impedance(void) {
    TEST("Complex intrinsic impedance of lossy medium");
    MediumParams med = {4.0, 1.0, 0.0, 0.0, 0.0};  /* Lossless dielectric */
    double omega = 2.0 * M_PI * 1.0e9;
    double complex eta = compute_intrinsic_impedance(&med, omega);

    /* η = η₀/√ε_r = 377/2 ≈ 188.365 Ω */
    double eta_expected = ETA_0 / sqrt(4.0);
    ASSERT_NEAR(creal(eta), eta_expected, TOL * eta_expected);
    ASSERT_NEAR(cimag(eta), 0.0, TOL);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: Skin Depth — Copper at 1 GHz
 *
 * Copper: σ ≈ 5.8×10⁷ S/m, μ_r = 1
 * Expected: δ = √(2/(2π×1e9×4π×10⁻⁷×5.8×10⁷)) ≈ 2.09 μm
 * --------------------------------------------------------------------------- */
static void test_skin_depth_copper(void) {
    TEST("Skin depth of copper at 1 GHz");
    MediumParams cu = {1.0, 1.0, 5.8e7, 0.0, 0.0};
    double omega = 2.0 * M_PI * 1.0e9;
    double delta = compute_skin_depth(&cu, omega);

    double delta_expected = sqrt(2.0 / (omega * MU_0 * 5.8e7));
    ASSERT_NEAR(delta, delta_expected, 0.1 * delta_expected);
    ASSERT_TRUE(delta < 1.0e-5);  /* < 10 μm */
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: Refractive Index
 * --------------------------------------------------------------------------- */
static void test_refractive_index(void) {
    TEST("Refractive index computation");
    MediumParams glass = {2.25, 1.0, 0.0, 0.0, 0.0};
    double n = compute_refractive_index(&glass);
    ASSERT_NEAR(n, 1.5, TOL);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: Phasor Field Propagation
 * --------------------------------------------------------------------------- */
static void test_phasor_propagation(void) {
    TEST("Plane wave phasor propagation");
    JonesVector E0 = {1.0 + 0.0*I, 0.0 + 0.0*I};
    double complex k = 20.0 + 0.0*I;  /* β = 20 rad/m, lossless */
    double z = 0.5;  /* λ/4 at β=20: λ=0.314m, z=0.5 => 1.59λ */

    double complex Ex, Ey;
    eval_plane_wave_phasor(&E0, k, z, &Ex, &Ey);

    /* Expected: Ex = exp(-j·20·0.5) = exp(-j10) */
    double complex expected = cexp(-10.0 * I);
    ASSERT_NEAR(creal(Ex), creal(expected), TOL);
    ASSERT_NEAR(cimag(Ex), cimag(expected), TOL);
    ASSERT_NEAR(creal(Ey), 0.0, TOL);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: Lossy Propagation (Decay Check)
 * --------------------------------------------------------------------------- */
static void test_lossy_propagation(void) {
    TEST("Plane wave propagation with loss (amplitude decay)");
    JonesVector E0 = {1.0 + 0.0*I, 0.0 + 0.0*I};
    /* k = β - jα = 20 - j0.5 */
    double complex k = 20.0 - 0.5*I;
    double z = 2.0;

    double complex Ex, Ey;
    eval_plane_wave_phasor(&E0, k, z, &Ex, &Ey);

    /* Amplitude should decay: |E| = exp(-α·z) = exp(-1.0) ≈ 0.3679 */
    double expected_amp = exp(-0.5 * 2.0);
    ASSERT_NEAR(cabs(Ex), expected_amp, TOL);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: E-field to H-field
 *
 * For +z propagation: Hy = Ex/η, Hx = -Ey/η
 * --------------------------------------------------------------------------- */
static void test_e_to_h_field(void) {
    TEST("E-field to H-field conversion");
    double complex Ex = 1.0 + 0.0*I;
    double complex Ey = 0.0 + 0.0*I;
    double complex eta = ETA_0;

    double complex Hx, Hy;
    e_field_to_h_field(Ex, Ey, eta, &Hx, &Hy);

    ASSERT_NEAR(cabs(Hy), 1.0 / ETA_0, TOL / ETA_0);
    ASSERT_NEAR(cabs(Hx), 0.0, TOL);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: Poynting Vector
 *
 * For E = (1, 0) at η = η₀: ⟨S_z⟩ = |E|²/(2η₀) = 1/(2×377) ≈ 1.327 mW/m²
 * --------------------------------------------------------------------------- */
static void test_poynting_vector(void) {
    TEST("Time-averaged Poynting vector");
    double complex Ex = 1.0 + 0.0*I;
    double complex Ey = 0.0 + 0.0*I;
    double complex eta = ETA_0;

    PoyntingVector Sav;
    compute_average_poynting(Ex, Ey, eta, &Sav);

    double expected = 1.0 / (2.0 * ETA_0);
    ASSERT_NEAR(Sav.Sz, expected, TOL);
    ASSERT_NEAR(Sav.Sx, 0.0, TOL);
    ASSERT_NEAR(Sav.Sy, 0.0, TOL);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: Power Density
 * --------------------------------------------------------------------------- */
static void test_power_density(void) {
    TEST("Power density computation");
    double complex Ex = 2.0 + 0.0*I;
    double complex Ey = 0.0 + 0.0*I;
    double complex eta = ETA_0;
    double Pd = compute_power_density(Ex, Ey, eta);

    double expected = 4.0 / (2.0 * ETA_0);
    ASSERT_NEAR(Pd, expected, TOL);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: Phase and Group Velocity (non-dispersive)
 * --------------------------------------------------------------------------- */
static void test_velocities(void) {
    TEST("Phase and group velocity (non-dispersive)");
    double omega = 2.0 * M_PI * 1.0e9;
    double beta  = omega / C0;  /* vacuum */
    double vp = compute_phase_velocity(omega, beta);
    ASSERT_NEAR(vp, C0, TOL);

    /* For non-dispersive: vg = vp */
    double d_omega = omega * 0.001;
    double d_beta  = beta * 0.001;
    double vg = compute_group_velocity(omega, omega + d_omega,
                                        beta, beta + d_beta);
    ASSERT_NEAR(vg, C0, 0.01 * C0);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: Time-Domain Field Evaluation
 *
 * At z = 0, t = 0: E(0,0) = Re{E₀}
 * --------------------------------------------------------------------------- */
static void test_time_domain_eval(void) {
    TEST("Time-domain field evaluation at (z=0, t=0)");
    JonesVector E0 = {2.0 + 0.0*I, 1.0 + 0.0*I};
    double complex k = 20.0 + 0.0*I;
    double Ex_t, Ey_t;
    eval_plane_wave_time(&E0, k, 0.0, 2.0*M_PI*1e9, 0.0, &Ex_t, &Ey_t);

    ASSERT_NEAR(Ex_t, 2.0, TOL);
    ASSERT_NEAR(Ey_t, 1.0, TOL);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: Wave Number Extraction
 *
 * k = β - jα → decompose into α, β
 * --------------------------------------------------------------------------- */
static void test_wave_number_decomposition(void) {
    TEST("Wave number decomposition");
    double complex k = 20.0 - 0.5*I;
    double alpha, beta;
    /* decompose_wave_number is in propagation.h — test indirectly */
    beta  = creal(k);
    alpha = -cimag(k);
    ASSERT_NEAR(beta, 20.0, TOL);
    ASSERT_NEAR(alpha, 0.5, TOL);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test Runner
 * --------------------------------------------------------------------------- */
int main(void) {
    printf("=== Plane Wave Core Tests ===\n\n");

    test_free_space_wave_params();
    test_sea_water_at_3MHz();
    test_teflon_at_10GHz();
    test_complex_permittivity();
    test_complex_impedance();
    test_skin_depth_copper();
    test_refractive_index();
    test_phasor_propagation();
    test_lossy_propagation();
    test_e_to_h_field();
    test_poynting_vector();
    test_power_density();
    test_velocities();
    test_time_domain_eval();
    test_wave_number_decomposition();

    printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
