#include <stdio.h>
#include <math.h>
#include <assert.h>
#include "../include/microwave_filter.h"

int tests_run = 0, tests_passed = 0;
#define TEST(n) do { tests_run++; printf("  TEST: %s ... ", n); } while(0)
#define PASS() do { tests_passed++; printf("PASS\n"); } while(0)

int main(void) {
    printf("=== Microwave Filter Unit Tests ===\n\n");

    TEST("Butterworth prototype N=3");
    double g[6];
    int ret = butterworth_lpf_prototype(3, g);
    assert(ret == 1);
    assert(fabs(g[0] - 1.0) < 1e-9);
    assert(fabs(g[4] - 1.0) < 1e-9);
    PASS();

    TEST("Chebyshev prototype N=3, 0.1dB ripple");
    ret = chebyshev_lpf_prototype(3, 0.1, g);
    assert(ret == 1);
    assert(g[0] > 0.0);
    PASS();

    TEST("Ripple epsilon: 0.1dB");
    double eps = chebyshev_ripple_epsilon(0.1);
    assert(eps > 0.0 && eps < 1.0);
    PASS();

    TEST("LPF to LPF scale");
    double C[3], L[3];
    lpf_to_lpf_scale(g, 3, 2.4e9, 50.0, C, L);
    assert(L[0] > 0.0 || C[0] > 0.0);
    PASS();

    TEST("LPF to BPF scale");
    double L_bp[6], C_bp[6];
    double g_butter[5];
    butterworth_lpf_prototype(3, g_butter);
    lpf_to_bpf_scale(g_butter, 3, 2.4e9, 100e6, 50.0, L_bp, C_bp);
    assert(L_bp[0] > 0.0 || C_bp[0] > 0.0);
    PASS();

    TEST("Richards transform: L=1nH at 2.4GHz");
    double Z_stub = richards_transform(1e-9, 1, 2.4e9);
    assert(Z_stub > 0.0);
    PASS();

    TEST("Kuroda identity #1");
    double Zue, Zstub;
    ret = kuroda_identity_1(50.0, 30.0, &Zue, &Zstub);
    assert(ret == 1);
    assert(Zue > 0.0 && Zstub > 0.0);
    PASS();

    TEST("Coupled line BPF N=3");
    double Z0e[4], Z0o[4];
    ret = coupled_line_bandpass(3, g_butter, 5.0e9, 200e6, 50.0, Z0e, Z0o);
    assert(ret == 1);
    assert(Z0e[0] > Z0o[0]);
    PASS();

    TEST("Butterworth IL at Ω=2, N=3");
    double il = filter_insertion_loss(2.0, 3, FILTER_APPROX_BUTTERWORTH, 0.0);
    assert(il > 15.0); /* ~18 dB */
    PASS();

    TEST("Chebyshev IL at Ω=2, N=3, 0.5dB ripple");
    double il_c = filter_insertion_loss(2.0, 3, FILTER_APPROX_CHEBYSHEV, 0.5);
    assert(il_c > 18.0); /* steeper than Butterworth */
    PASS();

    printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
