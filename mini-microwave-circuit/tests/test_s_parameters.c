/**
 * @file test_s_parameters.c
 * @brief Unit tests for S-parameter matrix operations and conversions
 */
#include <stdio.h>
#include <math.h>
#include <assert.h>
#include "../include/s_parameters.h"

static int tests_run = 0;
static int tests_passed = 0;
#define TEST(name) do { tests_run++; printf("  TEST: %s ... ", name); } while(0)
#define PASS() do { tests_passed++; printf("PASS\n"); } while(0)
#define FAIL(msg) do { printf("FAIL: %s\n", msg); } while(0)

int main(void) {
    printf("=== S-Parameter Unit Tests ===\n\n");

    /* Test 1: S-matrix allocation */
    TEST("s_matrix_alloc 2-port");
    s_matrix_t *s2 = s_matrix_alloc(2, 50.0);
    assert(s2 != NULL);
    assert(s2->n_ports == 2);
    assert(s2->Z0 == 50.0);
    PASS();

    /* Test 2: S-matrix set/get */
    TEST("s_matrix_set/get");
    s_matrix_set(s2, 1, 1, cmplx(0.1, -0.2));
    complex_double s11 = s_matrix_get(s2, 1, 1);
    assert(fabs(creal(s11) - 0.1) < 1e-9);
    assert(fabs(cimag(s11) + 0.2) < 1e-9);
    PASS();

    /* Test 3: S-matrix copy */
    TEST("s_matrix_copy");
    s_matrix_t *s2_copy = s_matrix_copy(s2);
    assert(s2_copy != NULL);
    assert(s2_copy->n_ports == 2);
    assert(fabs(creal(s_matrix_get(s2_copy, 1, 1)) - 0.1) < 1e-9);
    s_matrix_free(s2_copy);
    PASS();

    s_matrix_free(s2);

    /* Test 4: S to Z conversion (matched 2-port) */
    TEST("s_to_z — matched through");
    s_params_2port_t s_matched;
    s_matched.s11 = cmplx(0.0, 0.0);
    s_matched.s12 = cmplx(0.0, 0.0);
    s_matched.s21 = cmplx(1.0, 0.0);
    s_matched.s22 = cmplx(0.0, 0.0);
    s_matched.Z0 = 50.0;
    z_matrix_2port_t z = s_to_z_2port(&s_matched);
    /* For matched through: Z11 = Z22 = Z0, Z12 = Z21 = 0 */
    assert(fabs(creal(z.z11) - 50.0) < 1e-6);
    assert(fabs(creal(z.z22) - 50.0) < 1e-6);
    PASS();

    /* Test 5: Z to S conversion (round-trip) */
    TEST("z_to_s round-trip");
    z_matrix_2port_t z_orig;
    z_orig.z11 = cmplx(75.0, 30.0);
    z_orig.z12 = cmplx(10.0, 5.0);
    z_orig.z21 = cmplx(10.0, 5.0);
    z_orig.z22 = cmplx(75.0, 30.0);
    s_params_2port_t s_from_z = z_to_s_2port(&z_orig, 50.0);
    z_matrix_2port_t z_back = s_to_z_2port(&s_from_z);
    assert(fabs(creal(z_back.z11) - 75.0) < 1e-3);
    assert(fabs(creal(z_back.z22) - 75.0) < 1e-3);
    PASS();

    /* Test 6: Lossless check */
    TEST("s_is_lossless");
    s_params_2port_t s_lossless;
    s_lossless.s11 = cmplx(0.0, 0.0);
    s_lossless.s21 = cmplx(0.0, -1.0);
    s_lossless.s12 = cmplx(0.0, -1.0);
    s_lossless.s22 = cmplx(0.0, 0.0);
    s_lossless.Z0 = 50.0;
    assert(s_is_lossless(&s_lossless, 1e-9));
    PASS();

    /* Test 7: Not lossless */
    TEST("s_is_lossless — resistive");
    s_params_2port_t s_lossy;
    s_lossy.s11 = cmplx(0.5, 0.0);
    s_lossy.s21 = cmplx(0.5, 0.0);
    s_lossy.s12 = cmplx(0.5, 0.0);
    s_lossy.s22 = cmplx(0.5, 0.0);
    s_lossy.Z0 = 50.0;
    assert(!s_is_lossless(&s_lossy, 1e-9));
    PASS();

    /* Test 8: Reciprocity */
    TEST("s_is_reciprocal");
    s_params_2port_t s_recip;
    s_recip.s12 = cmplx(0.3, -0.1);
    s_recip.s21 = cmplx(0.3, -0.1);
    assert(s_is_reciprocal(&s_recip, 1e-9));
    PASS();

    /* Test 9: Stability factor K */
    TEST("rollett_k_factor");
    s_params_2port_t s_stable;
    s_stable.s11 = cmplx(0.3, 0.2);
    s_stable.s21 = cmplx(3.0, 1.0);
    s_stable.s12 = cmplx(0.05, 0.01);
    s_stable.s22 = cmplx(0.2, -0.1);
    s_stable.Z0 = 50.0;
    double K = rollett_k_factor(&s_stable);
    assert(K > 1.0); /* Should be stable */
    PASS();

    /* Test 10: MAG computation */
    TEST("maximum_available_gain");
    double mag = maximum_available_gain(&s_stable);
    assert(mag > 0.0);
    assert(isfinite(mag));
    PASS();

    /* Test 11: S to T matrix conversion */
    TEST("s_to_t_matrix and cascade");
    s_params_2port_t s1;
    s1.s11 = cmplx(0.1, 0.0); s1.s12 = cmplx(0.05, 0.0);
    s1.s21 = cmplx(2.0, 0.0);  s1.s22 = cmplx(0.1, 0.0);
    s1.Z0 = 50.0;
    s_params_2port_t s2p;
    s2p.s11 = cmplx(0.1, 0.0); s2p.s12 = cmplx(0.05, 0.0);
    s2p.s21 = cmplx(2.0, 0.0);  s2p.s22 = cmplx(0.1, 0.0);
    s2p.Z0 = 50.0;
    s_params_2port_t s_casc = s_cascade_2port(&s1, &s2p);
    assert(cmplx_mag(s_casc.s21) > 0.0);
    PASS();

    /* Test 12: VSWR from S11 */
    TEST("vswr_from_gamma_mag");
    double vswr = vswr_from_gamma_mag(0.333);
    assert(fabs(vswr - 2.0) < 0.01);
    PASS();

    /* Test 13: Return loss */
    TEST("return_loss_db");
    double rl = return_loss_db(0.1);
    assert(fabs(rl - 20.0) < 0.1);
    PASS();

    /* Test 14: gamma_in and gamma_out */
    TEST("gamma_in");
    complex_double gin = gamma_in(&s_stable, cmplx(0.0, 0.0));
    /* With Γ_L = 0, Γ_in = S11 */
    assert(fabs(creal(gin) - 0.3) < 1e-6);
    PASS();

    /* Test 15: simultaneous conjugate match */
    TEST("simultaneous_conjugate_match");
    complex_double gms, gml;
    int ret = simultaneous_conjugate_match(&s_stable, &gms, &gml);
    assert(ret == 1);
    assert(cmplx_mag(gms) < 1.0);
    assert(cmplx_mag(gml) < 1.0);
    PASS();

    printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
