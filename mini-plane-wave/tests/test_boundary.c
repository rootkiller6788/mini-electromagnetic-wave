/**
 * @file    test_boundary.c
 * @brief   Tests for boundary.h — EM boundary conditions
 *
 * Covers: L1-L4 PEC, PMC, dielectric interface, impedance BC, surface current.
 */

#include "boundary.h"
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
 * Test: PEC Boundary — E-field Reversal
 * --------------------------------------------------------------------------- */
static void test_pec_apply(void) {
    TEST("PEC: E_ref = -E_inc");
    double complex E_inc[2] = {1.0 + 0.0*I, 2.0 + 0.0*I};
    double complex E_ref[2];
    bc_pec_apply(E_inc, E_ref);

    ASSERT_NEAR(creal(E_ref[0]), -1.0, TOL);
    ASSERT_NEAR(creal(E_ref[1]), -2.0, TOL);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: PMC Boundary — H-field Reversal
 * --------------------------------------------------------------------------- */
static void test_pmc_apply(void) {
    TEST("PMC: H_ref = -H_inc");
    double complex H_inc[2] = {3.0 + 0.0*I, 4.0 + 0.0*I};
    double complex H_ref[2];
    bc_pmc_apply(H_inc, H_ref);

    ASSERT_NEAR(creal(H_ref[0]), -3.0, TOL);
    ASSERT_NEAR(creal(H_ref[1]), -4.0, TOL);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: Dielectric Interface — Normal Incidence
 *
 * Air→glass: E_trans = t·E_inc, E_refl = r·E_inc
 * where t = 2·η₂/(η₁+η₂), r = (η₂-η₁)/(η₁+η₂)
 * --------------------------------------------------------------------------- */
static void test_dielectric_interface(void) {
    TEST("Dielectric interface: air → glass (normal incidence)");
    double complex eta1 = 377.0 + 0.0*I;
    double complex eta2 = 377.0 / 1.5 + 0.0*I;

    double complex Et_x, Et_y, Ht_x, Ht_y;
    double complex Er_x, Er_y, Hr_x, Hr_y;

    bc_dielectric_interface(1.0, 0.0,  1.0/377.0, 0.0,
                            eta1, eta2,
                            &Et_x, &Et_y, &Ht_x, &Ht_y,
                            &Er_x, &Er_y, &Hr_x, &Hr_y);

    /* E_trans > 0, E_refl < 0 (for n₂ > n₁) */
    ASSERT_TRUE(creal(Et_x) > 0.0);
    ASSERT_TRUE(creal(Er_x) < 0.0);
    /* Tangential E continuity: E_inc + E_refl = E_trans */
    ASSERT_NEAR(creal(1.0 + Er_x), creal(Et_x), TOL);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: Impedance Boundary Condition
 * --------------------------------------------------------------------------- */
static void test_impedance_bc(void) {
    TEST("Impedance BC: E_tan = Z_s × (n̂ × H_tan)");
    double complex E_x = 0.0, E_y = 0.0;
    double complex H_x = 1.0, H_y = 0.0;
    double complex Z_s = 10.0 + 0.0*I;
    int normal_sign = 1;

    bc_impedance_apply(&E_x, &E_y, &H_x, &H_y, Z_s, normal_sign);

    /* n̂ = +z: E_x = -Z_s·H_y = 0, E_y = +Z_s·H_x = 10 */
    ASSERT_NEAR(creal(E_x), 0.0, TOL);
    ASSERT_NEAR(creal(E_y), 10.0, TOL);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: Surface Current on PEC
 * --------------------------------------------------------------------------- */
static void test_surface_current(void) {
    TEST("Surface current on PEC");
    double complex H_above[2] = {1.0 + 0.0*I, 2.0 + 0.0*I};
    double complex H_below[2] = {0.0 + 0.0*I, 0.0 + 0.0*I};
    double complex Js_x, Js_y;

    surface_current_pec(H_above, H_below, 1, &Js_x, &Js_y);

    /* J_s = n̂ × H: n̂=+z → Js_x=-Hy, Js_y=Hx */
    ASSERT_NEAR(creal(Js_x), -2.0, TOL);
    ASSERT_NEAR(creal(Js_y),  1.0, TOL);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: Surface Charge Density
 * --------------------------------------------------------------------------- */
static void test_surface_charge(void) {
    TEST("Surface charge density at dielectric interface");
    double complex E1n = 5.0 + 0.0*I;
    double complex E2n = 3.0 + 0.0*I;
    double eps1 = 2.0 * 8.8541878128e-12;
    double eps2 = 1.0 * 8.8541878128e-12;

    double complex rho_s = surface_charge_density(E1n, E2n, eps1, eps2);
    /* ρ_s = ε₁·E₁_n - ε₂·E₂_n = 2ε₀·5 - ε₀·3 = ε₀·7 */
    double expected = 7.0 * 8.8541878128e-12;
    ASSERT_NEAR(creal(rho_s), expected, TOL);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: Boundary Condition Verification
 * --------------------------------------------------------------------------- */
static void test_bc_verify(void) {
    TEST("BC verification: all satisfied → 0xF");
    TangentialFields fields = {
        .E1x = 1.0, .E1y = 2.0,
        .H1x = 0.1, .H1y = 0.2,
        .E2x = 1.0, .E2y = 2.0,  /* E_tan continuous */
        .H2x = 0.1, .H2y = 0.2   /* H_tan continuous */
    };
    double complex D1n = 1.0, D2n = 1.0;  /* D_norm continuous */
    double complex B1n = 1.0, B2n = 1.0;  /* B_norm continuous */

    int result = bc_verify_continuity(&fields, D1n, D2n, B1n, B2n, 1e-6);
    ASSERT_TRUE(result == 0xF);
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test: BC Verification — Discontinuity Detected
 * --------------------------------------------------------------------------- */
static void test_bc_verify_fail(void) {
    TEST("BC verification: E discontinuity detected");
    TangentialFields fields = {
        .E1x = 1.0, .E1y = 2.0,
        .H1x = 0.1, .H1y = 0.2,
        .E2x = 5.0, .E2y = 2.0,  /* E_x discontinuous! */
        .H2x = 0.1, .H2y = 0.2
    };
    double complex D1n = 1.0, D2n = 1.0;
    double complex B1n = 1.0, B2n = 1.0;

    int result = bc_verify_continuity(&fields, D1n, D2n, B1n, B2n, 1e-6);
    ASSERT_TRUE((result & 0x1) == 0);  /* Bit 0 (E continuity) NOT set */
    ASSERT_TRUE((result & 0xE) == 0xE); /* Other bits set */
    PASS();
}

/* ---------------------------------------------------------------------------
 * Test Runner
 * --------------------------------------------------------------------------- */
int main(void) {
    printf("=== Boundary Condition Tests ===\n\n");

    test_pec_apply();
    test_pmc_apply();
    test_dielectric_interface();
    test_impedance_bc();
    test_surface_current();
    test_surface_charge();
    test_bc_verify();
    test_bc_verify_fail();

    printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
