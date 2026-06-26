#include <stdio.h>
#include <math.h>
#include <assert.h>
#include "../include/matching_network.h"
#include "../include/smith_chart.h"

int tests_run = 0, tests_passed = 0;
#define TEST(n) do { tests_run++; printf("  TEST: %s ... ", n); } while(0)
#define PASS() do { tests_passed++; printf("PASS\n"); } while(0)

int main(void) {
    printf("=== Matching Network Unit Tests ===\n\n");

    TEST("L-match: ZL=100+j0, Z0=50");
    l_match_config_t config;
    double Lv, Cv, rv2; int is_cap2;
    int ret = l_match_design(cmplx(100.0, 0.0), 50.0, 2.4e9, &config, &Lv, &Cv, &rv2, &is_cap2);
    assert(ret == 1);
    assert(Lv > 0.0 || Cv > 0.0);
    PASS();

    TEST("L-match: ZL=25+j0, Z0=50");
    ret = l_match_design(cmplx(25.0, 0.0), 50.0, 2.4e9, &config, &Lv, &Cv, &rv2, &is_cap2);
    assert(ret == 1);
    PASS();

    TEST("Single stub match: ZL=60+j80, Z0=50");
    double d1, l1, d2, l2;
    int ns = single_stub_match(cmplx(60.0, 80.0), 50.0, 2.5e9, 1.0, STUB_SHORT, &d1, &l1, &d2, &l2);
    assert(ns >= 1);
    assert(d1 >= 0.0);
    assert(l1 >= 0.0);
    PASS();

    TEST("Quarter-wave transformer: ZL=100, Z0=50");
    double Z1, len, d_off;
    ret = quarter_wave_transformer_design(cmplx(100.0, 0.0), 50.0, 3.0e9, 1.0, &Z1, &len, &d_off);
    assert(ret == 1);
    assert(fabs(Z1 - sqrt(50.0*100.0)) < 0.1);
    PASS();

    TEST("Binomial transformer: N=3, ZL=75, Z0=50");
    double Zs[3], gm;
    ret = binomial_transformer(3, 75.0, 50.0, Zs, &gm);
    assert(ret == 1);
    assert(Zs[2] > 50.0);
    PASS();

    TEST("Chebyshev transformer: N=3, ZL=75, Z0=50");
    ret = chebyshev_transformer(3, 75.0, 50.0, 0.05, Zs);
    assert(ret == 1);
    PASS();

    TEST("Transformer bandwidth");
    double fbw;
    ret = transformer_bandwidth(3, 75.0, 50.0, 0.05, &fbw);
    assert(ret == 1);
    assert(fbw > 0.0 && fbw <= 2.0);
    PASS();

    TEST("Bode-Fano RC limit");
    double gm_db;
    ret = bode_fano_limit_rc(50.0, 1e-12, 2.0*M_PI*1e9, &gm_db);
    assert(ret == 1);
    assert(gm_db > 0.0); /* Bode-Fano: min achievable return loss is positive dB (good match) */
    PASS();

    TEST("Tapered line: exponential");
    double z_exp = tapered_line_exponential(0.005, 0.01, 100.0, 50.0);
    assert(z_exp >= 50.0 && z_exp <= 100.0);
    PASS();

    TEST("Tapered line: triangular");
    double z_tri = tapered_line_triangular(0.005, 0.01, 100.0, 50.0);
    assert(z_tri >= 50.0 && z_tri <= 100.0);
    PASS();

    printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
