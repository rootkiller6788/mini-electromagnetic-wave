#include <stdio.h>
#include <math.h>
#include <assert.h>
#include "../include/smith_chart.h"

static int tests_run = 0, tests_passed = 0;
#define TEST(n) do { tests_run++; printf("  TEST: %s ... ", n); } while(0)
#define PASS() do { tests_passed++; printf("PASS\n"); } while(0)

int main(void) {
    printf("=== Smith Chart Unit Tests ===\n\n");

    TEST("z=1 → Γ=0");
    complex_double g0 = smith_z_to_gamma(cmplx(1.0, 0.0));
    assert(cmplx_mag(g0) < 1e-9);
    PASS();

    TEST("z=0 → Γ=-1 (short)");
    complex_double gs = smith_z_to_gamma(cmplx(0.0, 0.0));
    assert(fabs(creal(gs) + 1.0) < 1e-9);
    assert(fabs(cimag(gs)) < 1e-9);
    PASS();

    TEST("z=∞ → Γ=1 (open)");
    complex_double go = smith_z_to_gamma(cmplx(1e30, 0.0));
    assert(fabs(creal(go) - 1.0) < 1e-6);
    PASS();

    TEST("Γ=0 → z=1");
    complex_double z1 = smith_gamma_to_z(cmplx(0.0, 0.0));
    assert(fabs(creal(z1) - 1.0) < 1e-9);
    PASS();

    TEST("constant r-circle: r=1");
    double cr, rad;
    smith_constant_r_circle(1.0, &cr, &rad);
    assert(fabs(cr - 0.5) < 1e-9);
    assert(fabs(rad - 0.5) < 1e-9);
    PASS();

    TEST("constant x-circle: x=1");
    double cxr, cxi, cxrad;
    smith_constant_x_circle(1.0, &cxr, &cxi, &cxrad);
    assert(fabs(cxr - 1.0) < 1e-9);
    assert(fabs(cxi - 1.0) < 1e-9);
    assert(fabs(cxrad - 1.0) < 1e-9);
    PASS();

    TEST("constant VSWR circle: VSWR=2");
    double vswr_rad;
    smith_constant_vswr_circle(2.0, &vswr_rad);
    assert(fabs(vswr_rad - 1.0/3.0) < 1e-9);
    PASS();

    TEST("rotate toward generator 90°");
    complex_double gL = cmplx(0.5, 0.0);
    complex_double g_rot = smith_rotate_toward_generator(gL, 90.0);
    /* Γ rotates by -180° on chart ≡ multiply by -1 */
    assert(fabs(creal(g_rot) + 0.5) < 1e-6);
    PASS();

    TEST("λ/4 impedance transformation: ZL=100, Z0=50 → Z(λ/4)=25");
    complex_double Z_at_qw = tl_impedance_at_distance(cmplx(100.0, 0.0), 50.0, M_PI/2.0);
    assert(fabs(creal(Z_at_qw) - 25.0) < 1e-6);
    PASS();

    TEST("VSWR extrema from Γ");
    double zmax, zmin;
    smith_vswr_extrema_from_gamma(cmplx(0.333, 0.0), 50.0, &zmax, &zmin);
    assert(fabs(zmax - 100.0) < 1.0);
    assert(fabs(zmin - 25.0) < 1.0);
    PASS();

    TEST("Q factor of impedance: z=1+j2 → Q=2");
    double Q = smith_impedance_quality_factor(cmplx(1.0, 2.0));
    assert(fabs(Q - 2.0) < 1e-9);
    PASS();

    printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
