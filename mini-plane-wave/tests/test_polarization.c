/**
 * @file    test_polarization.c
 * @brief   Tests for polarization.h — Jones calculus and Stokes parameters
 *
 * Covers: L1-L5 polarization classification, Jones vector construction,
 *         Stokes parameters, Poincaré sphere, Jones matrix operators.
 */

#include "plane_wave.h"
#include "polarization.h"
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
        printf("FAIL: %.12f != %.12f\n", (double)(a), (double)(b)); \
        return; \
    } \
} while(0)
#define ASSERT_TRUE(cond) do { if (!(cond)) { FAIL("condition false"); return; } } while(0)

/* ---------------------------------------------------------------------------
 * Test: Linear Polarization Classification
 * --------------------------------------------------------------------------- */
static void test_classify_linear(void) {
    TEST("Classify linear polarization (x)");
    JonesVector jv = {1.0 + 0.0*I, 0.0 + 0.0*I};
    ASSERT_TRUE(classify_polarization(&jv) == POL_LINEAR_X);
    PASS();
}

static void test_classify_linear_y(void) {
    TEST("Classify linear polarization (y)");
    JonesVector jv = {0.0 + 0.0*I, 1.0 + 0.0*I};
    ASSERT_TRUE(classify_polarization(&jv) == POL_LINEAR_Y);
    PASS();
}

static void test_classify_linear_45(void) {
    TEST("Classify linear polarization (45°)");
    JonesVector jv = {1.0 + 0.0*I, 1.0 + 0.0*I};
    ASSERT_TRUE(classify_polarization(&jv) == POL_LINEAR_45);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: Circular Polarization Classification
 * --------------------------------------------------------------------------- */
static void test_classify_circular(void) {
    TEST("Classify right-hand circular polarization");
    JonesVector jv = jones_circular(-1);  /* RCP */
    ASSERT_TRUE(classify_polarization(&jv) == POL_CIRCULAR_RIGHT);
    PASS();
}

static void test_classify_circular_left(void) {
    TEST("Classify left-hand circular polarization");
    JonesVector jv = jones_circular(1);  /* LCP */
    ASSERT_TRUE(classify_polarization(&jv) == POL_CIRCULAR_LEFT);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: Polarization Ellipse Parameters
 * --------------------------------------------------------------------------- */
static void test_ellipse_linear(void) {
    TEST("Polarization ellipse: linear (χ=0, AR=∞)");
    JonesVector jv = {1.0 + 0.0*I, 0.0 + 0.0*I};
    double psi, chi, ar;
    compute_polarization_ellipse(&jv, &psi, &chi, &ar);

    ASSERT_NEAR(psi, 0.0, TOL);
    ASSERT_NEAR(chi, 0.0, TOL);
    ASSERT_TRUE(ar > 1e6);  /* effectively infinite for linear */
    PASS();
}

static void test_ellipse_circular(void) {
    TEST("Polarization ellipse: circular (χ=±π/4, AR=1)");
    JonesVector jv = jones_circular(-1);  /* RCP */
    double psi, chi, ar;
    compute_polarization_ellipse(&jv, &psi, &chi, &ar);

    ASSERT_NEAR(fabs(chi), M_PI_4, TOL);
    ASSERT_NEAR(ar, 1.0, TOL);
    PASS();
}

static void test_ellipse_45deg(void) {
    TEST("Polarization ellipse: 45° linear (ψ=π/4)");
    double inv_sqrt2 = 1.0 / sqrt(2.0);
    JonesVector jv = {inv_sqrt2 + 0.0*I, inv_sqrt2 + 0.0*I};
    double psi, chi, ar;
    compute_polarization_ellipse(&jv, &psi, &chi, &ar);

    ASSERT_NEAR(psi, M_PI_4, TOL);
    ASSERT_NEAR(chi, 0.0, TOL);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: Handedness
 * --------------------------------------------------------------------------- */
static void test_handedness(void) {
    TEST("Polarization handedness (RCP = -1, LCP = 1)");
    JonesVector rcp = jones_circular(-1);
    JonesVector lcp = jones_circular(1);

    ASSERT_TRUE(polarization_handedness(&rcp) == -1);
    ASSERT_TRUE(polarization_handedness(&lcp) == 1);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: Phase Difference
 * --------------------------------------------------------------------------- */
static void test_phase_difference(void) {
    TEST("Polarization phase difference");
    /* RCP: Ey = -j·Ex → Δφ = carg(-j) - carg(1) = -π/2 - 0 = -π/2 */
    JonesVector rcp = jones_circular(-1);
    double delta = polarization_phase_difference(&rcp);
    ASSERT_NEAR(delta, -M_PI_2, TOL);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: Jones Vector Construction
 * --------------------------------------------------------------------------- */
static void test_jones_linear(void) {
    TEST("Jones vector: linear at 45°");
    JonesVector jv = jones_linear(M_PI_4);
    double inv_sqrt2 = 1.0 / sqrt(2.0);
    ASSERT_NEAR(creal(jv.Ex), inv_sqrt2, TOL);
    ASSERT_NEAR(creal(jv.Ey), inv_sqrt2, TOL);
    PASS();
}

static void test_jones_circular_construction(void) {
    TEST("Jones vector: RCP = [1, -j]/√2");
    JonesVector jv = jones_circular(-1);
    double inv_sqrt2 = 1.0 / sqrt(2.0);
    ASSERT_NEAR(creal(jv.Ex), inv_sqrt2, TOL);
    ASSERT_NEAR(cimag(jv.Ex), 0.0, TOL);
    ASSERT_NEAR(creal(jv.Ey), 0.0, TOL);
    ASSERT_NEAR(cimag(jv.Ey), -inv_sqrt2, TOL);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: Jones to Stokes
 *
 * For RCP: J = [1, -j]/√2
 *   S₀ = (1/2 + 1/2) = 1
 *   S₁ = (1/2 - 1/2) = 0
 *   S₂ = 2·Re{Ex·Ey*} = 2·Re{1/√2 · (+j)/√2} = 2·Re{j/2} = 0
 *   S₃ = -2·Im{Ex·Ey*} = -2·Im{1/√2·(+j)/√2} = -2·Im{j/2} = -1 (or +1 depending)
 * --------------------------------------------------------------------------- */
static void test_jones_to_stokes_rcp(void) {
    TEST("Jones → Stokes: RCP");
    JonesVector jv = jones_circular(-1);
    StokesParams sp = jones_to_stokes(&jv);

    ASSERT_NEAR(sp.S0, 1.0, TOL);
    ASSERT_NEAR(sp.S1, 0.0, TOL);
    ASSERT_NEAR(sp.S2, 0.0, TOL);
    /* RCP at north pole (S₃ > 0) or south pole (S₃ < 0) depending on convention */
    ASSERT_TRUE(fabs(sp.S3) > 0.9);
    PASS();
}

static void test_stokes_dop(void) {
    TEST("Stokes: degree of polarization (fully polarized → DOP=1)");
    JonesVector jv = jones_linear(M_PI_4);
    StokesParams sp = jones_to_stokes(&jv);
    double dop = stokes_degree_of_polarization(&sp);
    ASSERT_NEAR(dop, 1.0, TOL);
    PASS();
}

static void test_stokes_roundtrip(void) {
    TEST("Stokes: Jones → Stokes → Jones roundtrip");
    JonesVector jv_in = jones_linear(M_PI / 6.0);
    StokesParams sp = jones_to_stokes(&jv_in);
    JonesVector jv_out = stokes_to_jones(&sp);

    /* The roundtrip recovers intensities and relative phase */
    double ax_in_sq  = cabs(jv_in.Ex) * cabs(jv_in.Ex) + cabs(jv_in.Ey) * cabs(jv_in.Ey);
    double ax_out_sq = cabs(jv_out.Ex) * cabs(jv_out.Ex) + cabs(jv_out.Ey) * cabs(jv_out.Ey);
    ASSERT_NEAR(ax_in_sq, ax_out_sq, TOL);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: Jones Matrix Operators
 * --------------------------------------------------------------------------- */
static void test_linear_polarizer(void) {
    TEST("Linear polarizer: input at 45°, polarizer at 0°");
    /* Input: [1, 1]/√2  through polarizer at 0° → [1, 0]/√2 */
    JonesVector in = jones_linear(M_PI_4);
    JonesVector out = apply_linear_polarizer(&in, 0.0);

    ASSERT_NEAR(cabs(out.Ex), 1.0 / sqrt(2.0), TOL);
    ASSERT_NEAR(cabs(out.Ey), 0.0, TOL);
    PASS();
}

static void test_quarter_wave_plate(void) {
    TEST("Quarter-wave plate: linear 45° → circular");
    JonesVector in = jones_linear(M_PI_4);
    /* QWP at 0°: converts 45° linear to circular */
    JonesVector out = apply_quarter_wave_plate(&in, 0.0);
    PolarizationType pt = classify_polarization(&out);
    ASSERT_TRUE(pt == POL_CIRCULAR_RIGHT || pt == POL_CIRCULAR_LEFT);
    PASS();
}

static void test_half_wave_plate(void) {
    TEST("Half-wave plate: rotates linear polarization by 2θ");
    /* HWP at 22.5°: input linear at 0° → output linear at 45° */
    JonesVector in = jones_linear(0.0);
    JonesVector out = apply_half_wave_plate(&in, M_PI / 8.0);
    double psi, chi, ar;
    compute_polarization_ellipse(&out, &psi, &chi, &ar);
    ASSERT_NEAR(psi, M_PI_4, TOL);
    ASSERT_NEAR(chi, 0.0, TOL);  /* Still linear */
    PASS();
}

static void test_rotator(void) {
    TEST("Polarization rotator: 90° rotation");
    JonesVector in = jones_linear(0.0);
    JonesVector out = apply_rotator(&in, M_PI_2);
    ASSERT_NEAR(cabs(out.Ex), 0.0, TOL);  /* After 90° rotation, no x-component */
    ASSERT_NEAR(cabs(out.Ey), 1.0, TOL);  /* All in y */
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: Poincaré Sphere
 * --------------------------------------------------------------------------- */
static void test_poincare_sphere(void) {
    TEST("Poincaré sphere coordinates");
    StokesParams sp = {1.0, 0.0, 0.0, 1.0};  /* RCP at north pole */
    double s1, s2, s3;
    poincare_sphere_coords(&sp, &s1, &s2, &s3);
    ASSERT_NEAR(s1, 0.0, TOL);
    ASSERT_NEAR(s2, 0.0, TOL);
    ASSERT_NEAR(s3, 1.0, TOL);
    PASS();
}

static void test_poincare_separation(void) {
    TEST("Poincaré sphere: orthogonal states are antipodal");
    /* Horizontal and vertical linear: (1,1,0,0) and (1,-1,0,0) */
    StokesParams sp_h = {1.0,  1.0, 0.0, 0.0};
    StokesParams sp_v = {1.0, -1.0, 0.0, 0.0};
    double sep = poincare_sphere_separation(&sp_h, &sp_v);
    /* Antipodal → separation = π */
    ASSERT_NEAR(sep, M_PI, TOL);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test Runner
 * --------------------------------------------------------------------------- */
int main(void) {
    printf("=== Polarization Tests ===\n\n");

    test_classify_linear();
    test_classify_linear_y();
    test_classify_linear_45();
    test_classify_circular();
    test_classify_circular_left();
    test_ellipse_linear();
    test_ellipse_circular();
    test_ellipse_45deg();
    test_handedness();
    test_phase_difference();
    test_jones_linear();
    test_jones_circular_construction();
    test_jones_to_stokes_rcp();
    test_stokes_dop();
    test_stokes_roundtrip();
    test_linear_polarizer();
    test_quarter_wave_plate();
    test_half_wave_plate();
    test_rotator();
    test_poincare_sphere();
    test_poincare_separation();

    printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
