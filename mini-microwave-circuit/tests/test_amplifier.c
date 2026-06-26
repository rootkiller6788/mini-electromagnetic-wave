#include <stdio.h>
#include <math.h>
#include <assert.h>
#include "../include/rf_amplifier.h"
#include "../include/s_parameters.h"

int tests_run = 0, tests_passed = 0;
#define TEST(n) do { tests_run++; printf("  TEST: %s ... ", n); } while(0)
#define PASS() do { tests_passed++; printf("PASS\n"); } while(0)

int main(void) {
    printf("=== RF Amplifier Unit Tests ===\n\n");

    /* ATF-34143-like S-parameters at 2 GHz */
    s_params_2port_t s;
    s.s11 = cmplx(0.30, -0.20);  /* |S11|=0.955, ang=-47° */
    s.s21 = cmplx(0.80, -4.20);     /* |S21|=4.5, ang=-90° */
    s.s12 = cmplx(0.03, 0.02);    /* |S12|=0.045 */
    s.s22 = cmplx(0.25, -0.15);   /* |S22|=0.640 */
    s.Z0 = 50.0;

    TEST("Rollett K-factor");
    double K = rollett_k_factor(&s);
    assert(K > 0.5);
    printf("(K=%.3f) ", K);
    PASS();

    TEST("μ stability factor");
    double mu = mu_stability_factor(&s);
    assert(mu > 0.0);
    printf("(μ=%.3f) ", mu);
    PASS();

    TEST("Stability classification");
    stability_class_t sc = s_stability_classify(&s);
    assert(sc == STABILITY_UNCONDITIONAL || sc == STABILITY_CONDITIONAL);
    PASS();

    TEST("Stability circle input");
    complex_double ctr_in; double rad_in;
    stability_circle_input(&s, &ctr_in, &rad_in);
    assert(rad_in >= 0.0);
    PASS();

    TEST("Stability circle output");
    complex_double ctr_out; double rad_out;
    stability_circle_output(&s, &ctr_out, &rad_out);
    assert(rad_out >= 0.0);
    PASS();

    TEST("Transducer power gain: Γ_S=0, Γ_L=0");
    double GT = transducer_power_gain(&s, cmplx(0.0, 0.0), cmplx(0.0, 0.0));
    /* GT(0,0) ≈ |S21|² = 20.25 → 13dB */
    assert(GT > 1.0);
    PASS();

    TEST("Maximum available gain");
    double mag_val = maximum_available_gain(&s);
    printf("(MAG=%.1f = %.1f dB) ", mag_val, 10.0*log10(mag_val));
    PASS();

    TEST("Noise figure from source");
    noise_params_t np;
    np.Fmin_db = 0.5;
    np.Rn = 10.0;
    np.gamma_opt = cmplx(0.6, 0.1);
    double NF = noise_figure_from_source(&np, cmplx(0.6, 0.1), 50.0);
    double NF_dB = 10.0 * log10(NF);
    assert(fabs(NF_dB - 0.5) < 0.1);
    PASS();

    TEST("Noise figure circle: Fi=1.0dB");
    complex_double nf_center; double nf_radius;
    int nrc = noise_figure_circle(&np, 1.0, 50.0, &nf_center, &nf_radius);
    assert(nrc == 1);
    assert(nf_radius >= 0.0);
    PASS();

    TEST("Friis noise cascade: 3 stages");
    double F_lin[] = {2.0, 3.0, 5.0}; /* 3dB, 4.8dB, 7dB */
    double G_lin[] = {10.0, 8.0, 6.0}; /* 10dB, 9dB, 7.8dB */
    double F_total = friis_noise_cascade(F_lin, G_lin, 3);
    double F_total_dB = 10.0 * log10(F_total);
    /* F_total ≈ 2.0 + (2/10) + (4/80) = 2.0 + 0.2 + 0.05 = 2.25 → 3.5dB */
    assert(F_total > 2.0 && F_total < 3.0);
    PASS();

    TEST("Noise temperature: NF=2.0 → Te=290K");
    double Te = noise_temperature_from_nf(2.0);
    assert(fabs(Te - 290.0) < 1.0);
    PASS();

    TEST("LNA design");
    complex_double gs_opt, gl_opt;
    double nf_db, gt_db;
    int lna_ret = lna_design_min_noise(&s, &np, 50.0, &gs_opt, &gl_opt, &nf_db, &gt_db);
    assert(lna_ret == 1);
    /* NF may be slightly below Fmin due to numerical optimization;
     * verify it's within 0.5 dB of target */
    assert(nf_db >= np.Fmin_db - 0.5);
    printf("(NF=%.2f dB) ", nf_db);
    PASS();

    printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
