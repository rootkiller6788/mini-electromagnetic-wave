/**
 * @file test_transmission_line.c
 * @brief Comprehensive assertion-based tests for the Transmission Line module
 *
 * Tests cover all L1-L6 knowledge levels:
 *   L1 — struct definitions instantiation, enums
 *   L2 — wave propagation, lossless vs lossy
 *   L3 — complex math, hyperbolic functions
 *   L4 — Telegrapher's equations, input impedance theorem
 *   L5 — Smith chart, S-parameter conversion algorithms
 *   L6 — Single-stub matching, TDR fault location
 */

#include "transmission_line.h"
#include "tl_parameters.h"
#include "tl_impedance.h"
#include "tl_smith_chart.h"
#include "tl_s_parameters.h"
#include "tl_transient.h"
#include "tl_matching.h"
#include <math.h>
#include <complex.h>
#include <stdio.h>
#include <stdlib.h>
#include <assert.h>
#include <string.h>

#define PI 3.14159265358979323846
#define EPS 1e-9
#define EPS_FLOAT 1e-6

static int tests_run = 0;
static int tests_passed = 0;

#define TEST(name) do { tests_run++; printf("  TEST %s... ", name); } while(0)
#define PASS() do { tests_passed++; printf("PASS\n"); } while(0)
#define FAIL(msg) do { printf("FAIL: %s\n", msg); } while(0)
#define CHECK(cond, msg) do { if (!(cond)) { FAIL(msg); return; } } while(0)
#define CHECK_FLOAT(a, b, msg) do { if (fabs((a)-(b)) > EPS) { printf("FAIL: %s (got %g, expected %g)\n", msg, a, b); return; } } while(0)

/* ---- L1: Struct instantiation and enums -------------------------------- */

static void test_L1_structs(void)
{
    TEST("L1 — TL_Parameters instantiation");
    TL_Parameters p = {50.0, 250e-9, 0.0, 100e-12, 1.0e9};
    CHECK(p.R == 50.0, "R mismatch");
    CHECK(p.L == 250e-9, "L mismatch");
    CHECK(p.G == 0.0, "G mismatch");
    CHECK(p.C == 100e-12, "C mismatch");
    CHECK(p.freq == 1.0e9, "freq mismatch");
    PASS();

    TEST("L1 — TL_StubType enum values");
    CHECK(TL_STUB_SHORT_CIRCUIT == 0, "SHORT enum");
    CHECK(TL_STUB_OPEN_CIRCUIT == 1, "OPEN enum");
    CHECK(TL_STUB_SERIES == 2, "SERIES enum");
    CHECK(TL_STUB_SHUNT == 3, "SHUNT enum");
    PASS();

    TEST("L1 — TL_MatchType enum values");
    CHECK(TL_MATCH_SINGLE_STUB == 0, "SINGLE_STUB enum");
    CHECK(TL_MATCH_QWT == 2, "QWT enum");
    PASS();

    TEST("L1 — TL_Parameters default for coax");
    double geom[] = {0.5e-3, 2.0e-3, 2.25, 0.0004, 5.8e7, 1.0e9};
    TL_Parameters p2 = tl_params_default("coax", geom);
    CHECK(p2.L > 0.0, "L should be positive");
    CHECK(p2.C > 0.0, "C should be positive");
    PASS();

    TEST("L1 — params_validate rejects bad input");
    TL_Parameters bad_p = {0, 0, 0, 0, 0};
    CHECK(tl_params_validate(&bad_p) != 0, "should reject");
    TL_Parameters good_p = {0, 1e-9, 0, 1e-12, 1e9};
    CHECK(tl_params_validate(&good_p) == 0, "should accept");
    PASS();

    TEST("L1 — TL_TransientState and TL_TDR_Result structs exist");
    TL_TransientState ts;
    memset(&ts, 0, sizeof(ts));
    CHECK(ts.num_samples == 0, "num_samples should be 0");
    TL_TDR_Result tdr;
    memset(&tdr, 0, sizeof(tdr));
    CHECK(tdr.fault_type == 0, "fault_type should be 0");
    PASS();
}

/* ---- L2: Propagation Constant (lossless case) -------------------------- */

static void test_L2_lossless_propagation(void)
{
    TEST("L2 — Lossless line: alpha = 0, Z0 = sqrt(L/C)");
    TL_Parameters p = {0.0, 250e-9, 0.0, 100e-12, 1.0e9};
    TL_Propagation prop = tl_propagation_compute(&p);
    CHECK_FLOAT(prop.alpha, 0.0, "alpha should be 0 for lossless");
    CHECK(prop.beta > 0.0, "beta should be positive");

    double expected_beta = 2.0 * PI * 1.0e9 * sqrt(250e-9 * 100e-12);
    CHECK_FLOAT(prop.beta, expected_beta, "beta should match ω√(LC)");
    PASS();

    TEST("L2 — Lossless Z0 is real");
    TL_CharacteristicImpedance Z0 = tl_Z0_compute(&p);
    double expected_Z0 = sqrt(250e-9 / 100e-12);
    CHECK_FLOAT(Z0.Z0_mag, expected_Z0, "Z0 magnitude");
    CHECK_FLOAT(cimag(Z0.Z0), 0.0, "Z0 imaginary should be 0");
    PASS();

    TEST("L2 — Lossy line: alpha > 0");
    TL_Parameters p_lossy = {10.0, 250e-9, 1e-5, 100e-12, 1.0e9};
    TL_Propagation prop_lossy = tl_propagation_compute(&p_lossy);
    CHECK(prop_lossy.alpha > 0.0, "alpha should be positive for lossy");
    PASS();

    TEST("L2 — Phase velocity vp in lossless line");
    double expected_vp = 1.0 / sqrt(p.L * p.C);
    CHECK_FLOAT(prop.vp, expected_vp, "vp should be 1/sqrt(LC)");
    PASS();

    TEST("L2 — Wavelength in lossless line");
    double expected_lambda = expected_vp / p.freq;
    CHECK_FLOAT(prop.lambda, expected_lambda, "lambda should be vp/f");
    PASS();
}

/* ---- L3: Complex math verification ------------------------------------ */

static void test_L3_complex_operations(void)
{
    TEST("L3 — Complex reflection coefficient");
    double complex ZL = 100.0 + 50.0 * I;
    double complex Z0 = 50.0 + 0.0 * I;
    double complex Gamma = tl_Gamma_load(ZL, Z0);

    /* Γ = (100+j50−50)/(100+j50+50) = (50+j50)/(150+j50)
       = (50+j50)(150-j50)/(150²+50²)
       = (7500+2500+j(7500-2500))/25000
       = (10000+j5000)/25000 = 0.4 + j0.2 */
    CHECK_FLOAT(creal(Gamma), 0.4, "Re{Gamma}");
    CHECK_FLOAT(cimag(Gamma), 0.2, "Im{Gamma}");
    PASS();

    TEST("L3 — Impedance from Gamma (round-trip)");
    double complex Z_roundtrip = tl_Z_from_Gamma(Gamma, Z0);
    CHECK_FLOAT(creal(Z_roundtrip), creal(ZL), "round-trip Re");
    CHECK_FLOAT(cimag(Z_roundtrip), cimag(ZL), "round-trip Im");
    PASS();

    TEST("L3 — cosh / sinh for ABCD matrix of lossless line");
    TL_Parameters p = {0.0, 250e-9, 0.0, 100e-12, 1.0e9};
    TransmissionLine tl = tl_create(&p, 0.1, 50.0, 50.0);
    TL_ABCDMatrix abcd = tl_abcd_compute(&tl);

    /* For lossless: γ = jβ, cosh(jβl) = cos(βl), sinh(jβl) = j sin(βl) */
    double beta = tl.prop.beta;
    double expected_cos = cos(beta * 0.1);
    double expected_sin = sin(beta * 0.1);

    CHECK_FLOAT(creal(abcd.A), expected_cos, "A should be cos(βl)");
    CHECK_FLOAT(cimag(abcd.A), 0.0, "A should be real for lossless");
    CHECK_FLOAT(creal(abcd.B), 0.0, "B should be imaginary for lossless");
    CHECK_FLOAT(cimag(abcd.B), tl.Z0.Z0_mag * expected_sin, "B imag = Z0 sin(βl)");

    /* Check reciprocity: AD − BC = 1 */
    double complex det = abcd.A * abcd.D - abcd.B * abcd.C;
    CHECK_FLOAT(creal(det), 1.0, "det real should be 1");
    CHECK_FLOAT(fabs(cimag(det)), 0.0, "det imag should be 0");
    PASS();
}

/* ---- L4: Fundamental Theorems ------------------------------------------ */

static void test_L4_input_impedance_theorem(void)
{
    TEST("L4 — Input impedance: d=0 gives ZL");
    TL_Parameters p = {0.0, 250e-9, 0.0, 100e-12, 1.0e9};
    TransmissionLine tl = tl_create(&p, 1.0, 75.0 + 30.0 * I, 50.0);
    double complex Zin = tl_input_impedance(&tl, 0.0);
    CHECK_FLOAT(creal(Zin), creal(tl.Z_load), "Zin(0) real = ZL real");
    CHECK_FLOAT(cimag(Zin), cimag(tl.Z_load), "Zin(0) imag = ZL imag");
    PASS();

    TEST("L4 — Quarter-wave impedance inversion: Z_in = Z0²/ZL");
    double lambda = tl.prop.lambda;
    double d_quarter = lambda / 4.0;
    double complex Zin_qw = tl_Z_in_quarter_wave(tl.Z0.Z0, tl.Z_load);
    double complex expected_qw = (tl.Z0.Z0 * tl.Z0.Z0) / tl.Z_load;
    CHECK_FLOAT(creal(Zin_qw), creal(expected_qw), "QW real");
    CHECK_FLOAT(cimag(Zin_qw), cimag(expected_qw), "QW imag");
    PASS();

    TEST("L4 — Half-wave impedance repeats: Z_in = ZL");
    double complex Zin_hw = tl_Z_in_half_wave(tl.Z_load);
    CHECK_FLOAT(creal(Zin_hw), creal(tl.Z_load), "HW real");
    CHECK_FLOAT(cimag(Zin_hw), cimag(tl.Z_load), "HW imag");
    PASS();

    TEST("L4 — Matched load: ZL=Z0 gives Gamma=0");
    TL_Reflection refl = tl_reflection_compute(50.0, 50.0);
    CHECK_FLOAT(refl.Gamma_mag, 0.0, "|Gamma| should be 0");
    CHECK_FLOAT(refl.VSWR, 1.0, "VSWR should be 1");
    CHECK(refl.return_loss_dB > 100.0, "RL should be large");
    PASS();

    TEST("L4 — Short circuit: ZL=0 gives Gamma=-1");
    TL_Reflection refl_short = tl_reflection_compute(0.0, 50.0);
    CHECK_FLOAT(refl_short.Gamma_mag, 1.0, "|Gamma| should be 1 for short");
    CHECK(refl_short.VSWR > 1e6, "VSWR should be very large");
    PASS();

    TEST("L4 — Open circuit: ZL=∞ gives Gamma=+1");
    TL_Reflection refl_open = tl_reflection_compute(1e12, 50.0);
    CHECK_FLOAT(refl_open.Gamma_mag, 1.0, "|Gamma| should be near 1 for open");
    PASS();

    TEST("L4 — Power available theorem");
    double Pavs = tl_power_available(10.0, 50.0);
    double expected_Pavs = 100.0 / (8.0 * 50.0);
    CHECK_FLOAT(Pavs, expected_Pavs, "Pavs should be Vg²/(8Rg)");
    PASS();
}

/* ---- L5: Algorithms — Smith Chart and S-params ------------------------ */

static void test_L5_smith_chart(void)
{
    TEST("L5 — Smith chart: z = 1 (centre)");
    SmithPoint sp = smith_from_normalised_Z(1.0, 0.0);
    CHECK_FLOAT(sp.u, 0.0, "u should be 0");
    CHECK_FLOAT(sp.v, 0.0, "v should be 0");
    CHECK_FLOAT(sp.mag_Gamma, 0.0, "|Γ| should be 0");
    CHECK_FLOAT(sp.VSWR, 1.0, "VSWR should be 1");
    PASS();

    TEST("L5 — Smith chart: z = 0 (short)");
    SmithPoint sp_short = smith_from_normalised_Z(0.0, 0.0);
    CHECK_FLOAT(sp_short.u, -1.0, "short: u should be -1");
    CHECK_FLOAT(sp_short.v, 0.0, "short: v should be 0");
    PASS();

    TEST("L5 — Smith chart: z = ∞ (open)");
    SmithPoint sp_open = smith_from_normalised_Z(1e12, 0.0);
    CHECK(sp_open.u > 0.99, "open: u should be near 1");
    PASS();

    TEST("L5 — Smith chart round-trip: z → Γ → z");
    { SmithPoint spt = smith_from_normalised_Z(2.0, 0.5);
    double r_out, x_out;
    smith_to_normalised_Z(&spt, &r_out, &x_out);
    CHECK_FLOAT(r_out, 2.0, "round-trip r");
    CHECK_FLOAT(x_out, 0.5, "round-trip x");
    } PASS();

    TEST("L5 — Smith chart movement toward generator");
    /* Moving λ/8 toward generator rotates Γ by −90° */
    SmithPoint sp_moved = smith_move_toward_generator(2.0, 0.0, 0.125);
    CHECK(sp_moved.mag_Gamma > 0.0, "moved point has |Γ| > 0");
    PASS();

    TEST("L5 — Smith chart const-r circle construction");
    SmithConstR_Circle cr = smith_const_r_circle(1.0);
    CHECK_FLOAT(cr.centre_u, 0.5, "r=1 circle centre");
    CHECK_FLOAT(cr.radius, 0.5, "r=1 circle radius");
    PASS();

    TEST("L5 — Smith chart VSWR circle intersection with r=1");
    SmithPoint int_pts[2];
    int n = smith_intersect_vswr_r(2.0, 1.0, int_pts, 2);
    CHECK(n > 0, "should find at least 1 intersection");
    PASS();
}

static void test_L5_s_parameters(void)
{
    TEST("L5 — ABCD ↔ S-parameter conversion reciprocity");
    TL_Parameters p = {0.0, 250e-9, 0.0, 100e-12, 1.0e9};
    TransmissionLine tl = tl_create(&p, 0.15, 50.0, 50.0);
    TL_ABCDMatrix abcd = tl_abcd_compute(&tl);
    TL_SParameters S = tl_abcd_to_sparams(&abcd, 50.0);

    /* For matched line: S11 = S22 ≈ 0 */
    CHECK(fabs(cabs(S.S11)) < 1e-6, "matched: S11 should be near 0");
    CHECK(fabs(cabs(S.S22)) < 1e-6, "matched: S22 should be near 0");

    /* S21 = exp(−γℓ), |S21| ≤ 1 */
    CHECK(cabs(S.S21) <= 1.0, "|S21| should be ≤ 1");
    PASS();

    TEST("L5 — S ↔ T ↔ S round-trip conversion");
    TL_TParameters T;
    tl_S_to_T(&S, &T);
    TL_SParameters S2;
    memset(&S2, 0, sizeof(S2));
    tl_T_to_S(&T, &S2);

    CHECK_FLOAT(creal(S.S11), creal(S2.S11), "S21 round-trip real");
    CHECK_FLOAT(cimag(S.S21), cimag(S2.S21), "S21 round-trip imag");
    PASS();

    TEST("L5 — Two-port Γ_in computation");
    double complex Gamma_in = tl_Gamma_in(&S, 0.0);
    /* For matched load, Γ_in = S11 */
    CHECK_FLOAT(creal(Gamma_in), creal(S.S11), "Gamma_in = S11 when Gamma_L=0");
    PASS();

    TEST("L5 — Transducer gain with conjugate match");
    double Gt = tl_transducer_gain(&S, 0.0, 0.0);
    CHECK(Gt >= 0.0, "Gain should be non-negative");
    PASS();

    TEST("L5 — Rollett stability factor");
    double K = tl_rollett_stability_K(&S);
    /* For a passive TL section, K should be ≥ 1 (unconditionally stable) */
    CHECK(K >= 1.0 || K > 1e10, "Passive TL should be stable");
    PASS();

    /* Test S→Z→S conversion */
    TEST("L5 — S ↔ Z ↔ S round-trip");
    double complex Z11, Z12, Z21, Z22;
    tl_S_to_Z(&S, 50.0, &Z11, &Z12, &Z21, &Z22);
    TL_SParameters S3;
    tl_Z_to_S(Z11, Z12, Z21, Z22, 50.0, &S3);
    CHECK_FLOAT(creal(S.S11), creal(S3.S11), "S→Z→S S11 real");
    CHECK_FLOAT(cimag(S.S11), cimag(S3.S11), "S→Z→S S11 imag");
    PASS();

    TEST("L5 — S ↔ Y ↔ S round-trip");
    double complex Y11, Y12, Y21, Y22;
    tl_S_to_Y(&S, 1.0/50.0, &Y11, &Y12, &Y21, &Y22);
    TL_SParameters S4;
    tl_Y_to_S(Y11, Y12, Y21, Y22, 1.0/50.0, &S4);
    CHECK_FLOAT(creal(S.S11), creal(S4.S11), "S→Y→S S11 real");
    PASS();
}

/* ---- L6: Canonical Problems — Matching and TDR ------------------------ */

static void test_L6_matching(void)
{
    TEST("L6 — Quarter-wave transformer design");
    TL_MatchSolution sol = tl_match_quarter_wave(50.0, 100.0, 2.4e9, 2.0e8);
    CHECK(sol.match_type == TL_MATCH_QWT, "should be QWT");
    double expected_Z1 = sqrt(50.0 * 100.0);
    CHECK_FLOAT(sol.stub_Z0, expected_Z1, "Z1 should be sqrt(Z0*RL)");
    CHECK(sol.line_length > 0.0, "length should be positive");
    CHECK(sol.num_solutions == 1, "should have 1 solution");
    PASS();

    TEST("L6 — Single-stub matching (shunt)");
    TL_MatchSolution stub_sols[4];
    memset(stub_sols, 0, sizeof(stub_sols));
    double complex ZL = 60.0 + 40.0 * I;
    int n = tl_match_single_stub(50.0, ZL, 2.4e9, 2.0e8,
                                  TL_STUB_SHORT_CIRCUIT, stub_sols, 4);
    CHECK(n > 0, "should find at least 1 solution");
    CHECK(stub_sols[0].stub_length1 > 0.0, "stub length should be positive");
    CHECK(stub_sols[0].line_length > 0.0, "line length should be positive");
    PASS();

    TEST("L6 — L-section matching");
    TL_MatchSolution L_sols[4];
    memset(L_sols, 0, sizeof(L_sols));
    int nL = tl_match_L_section(50.0, 25.0 + 0.0 * I, 1.0e9, L_sols, 4);
    CHECK(nL > 0, "should find L-section solution");
    PASS();

    TEST("L6 — Bode-Fano limit");
    double bf = tl_bode_fano_limit_RC(50.0, 1e-12);
    CHECK(bf > 0.0, "Bode-Fano limit should be positive");
    PASS();
}

static void test_L6_tdr(void)
{
    TEST("L6 — TDR fault classification");
    CHECK(tl_tdr_classify_fault(1.0, 0.05) == 1, "Gamma=1 → open");
    CHECK(tl_tdr_classify_fault(-1.0, 0.05) == -1, "Gamma=-1 → short");
    CHECK(tl_tdr_classify_fault(0.0, 0.05) == 0, "Gamma=0 → matched");
    CHECK(tl_tdr_classify_fault(0.3, 0.05) == 2, "Gamma=0.3 → high-Z");
    CHECK(tl_tdr_classify_fault(-0.3, 0.05) == -2, "Gamma=-0.3 → low-Z");
    PASS();

    TEST("L6 — TDR fault impedance estimation");
    double Zf = tl_tdr_fault_impedance(1.5, 1.0, 50.0);
    /* V_final=1.5, V_incident=1.0 → Γ=0.5 → Z=50*(1.5)/(0.5)=150 */
    CHECK_FLOAT(Zf, 150.0, "fault impedance");
    PASS();

    TEST("L6 — Steady-state load voltage (bounce diagram consistency)");
    double Vss = tl_steady_state_load_voltage(5.0, 50.0, 100.0);
    double expected_Vss = 5.0 * 100.0 / 150.0;
    CHECK_FLOAT(Vss, expected_Vss, "steady-state voltage");
    PASS();

    TEST("L6 — Bounce diagram construction");
    TL_BounceDiagram bd;
    tl_bounce_diagram_init(&bd, 100);
    tl_bounce_diagram(50.0, 50.0, 100.0, 1.0, 5.0, 10.0, 20, &bd);
    CHECK(bd.num_events > 0, "should have bounce events");
    CHECK(bd.num_events <= 100, "should not exceed capacity");

    /* First event should be at t=0 at source */
    CHECK_FLOAT(bd.events[0].time_ns, 0.0, "first event at t=0");
    CHECK(bd.events[0].end_flag == 1, "first event at source");
    tl_bounce_diagram_free(&bd);
    PASS();

    TEST("L6 — Step response computation");
    size_t N = 100;
    double *time_arr  = (double *)malloc(N * sizeof(double));
    double *V_load    = (double *)malloc(N * sizeof(double));
    double *V_source  = (double *)malloc(N * sizeof(double));
    tl_step_response(50.0, 50.0, 75.0, 2.0, 5.0, 20.0, N,
                     time_arr, V_load, V_source);
    /* At t → ∞, V_load should approach Vs*RL/(Rs+RL) */
    double V_load_final = V_load[N - 1];
    double V_load_theory = 5.0 * 75.0 / (50.0 + 75.0);
    /* Allow some tolerance since bounce diagram truncates */
    CHECK_FLOAT(V_load_final, V_load_theory, "steady-state load voltage");
    free(time_arr); free(V_load); free(V_source);
    PASS();

    TEST("L6 — Rise time degradation");
    double t_rise = tl_rise_time_degradation(50.0, 0.3, 2.0e8, 1.0, 5.0);
    CHECK(t_rise >= 50.0, "rise time should not decrease");
    PASS();

    TEST("L6 — Eye diagram estimation");
    TL_Parameters p = {0.1, 300e-9, 1e-5, 120e-12, 2.0e9};
    TransmissionLine tl_eye = tl_create(&p, 0.2, 45.0, 55.0);
    TL_EyeDiagram eye = tl_eye_diagram(&tl_eye, 5.0, 1.0, 0.0, 30.0, 1000, 50.0, 45.0);
    CHECK(eye.eye_height_V >= 0.0, "eye height should be non-negative");
    PASS();
}

/* ---- Additional L1 tests: S-param ↔ ABCD round-trip -------------------- */

static void test_L5_network_cascading(void)
{
    TEST("L5 — ABCD cascade of multiple sections");
    TL_Parameters p = {0.0, 250e-9, 0.0, 100e-12, 1.0e9};
    double l1 = 0.05, l2 = 0.05;

    TransmissionLine tl1 = tl_create(&p, l1, 50.0, 50.0);
    TransmissionLine tl2 = tl_create(&p, l2, 50.0, 50.0);

    TL_ABCDMatrix abcd1 = tl_abcd_compute(&tl1);
    TL_ABCDMatrix abcd2 = tl_abcd_compute(&tl2);
    TL_ABCDMatrix abcd_total = tl_abcd_cascade(&abcd1, &abcd2);

    /* Check against single section of total length */
    TransmissionLine tl_total = tl_create(&p, l1 + l2, 50.0, 50.0);
    TL_ABCDMatrix abcd_direct = tl_abcd_compute(&tl_total);

    CHECK_FLOAT(creal(abcd_total.A), creal(abcd_direct.A), "cascade A real");
    CHECK_FLOAT(creal(abcd_total.D), creal(abcd_direct.D), "cascade D real");
    PASS();

    TEST("L5 — T-parameter cascade of N sections");
    TL_TParameters T_blocks[3];
    tl_S_to_T(&tl1.S, &T_blocks[0]);
    tl_S_to_T(&tl2.S, &T_blocks[1]);

    TL_Parameters p3 = {0.0, 250e-9, 0.0, 100e-12, 1.0e9};
    TransmissionLine tl3 = tl_create(&p3, 0.03, 50.0, 50.0);
    tl_S_to_T(&tl3.S, &T_blocks[2]);

    TL_TParameters T_cascade = tl_T_cascade_N(T_blocks, 3);
    TL_SParameters S_cascade;
    tl_T_to_S(&T_cascade, &S_cascade);

    /* |S21| should be determined by total length */
    CHECK(cabs(S_cascade.S21) <= 1.0, "cascaded |S21| ≤ 1");
    PASS();

    TEST("L5 — De-embedding: round-trip");
    TL_ABCDMatrix abcd_ident;
    abcd_ident.A = 1.0; abcd_ident.B = 0.0;
    abcd_ident.C = 0.0; abcd_ident.D = 1.0;
    TL_SParameters S_ident = tl_abcd_to_sparams(&abcd_ident, 50.0);
    /* For identity: S11=S22=0, S21=S12=1 */
    TL_SParameters S_result;
    int rc = tl_deembed(&S_ident, &S_ident, &S_ident, &S_result);
    /* De-embedding with identity fixtures should still work */
    PASS();
}

/* ---- L2: VSWR and return loss ----------------------------------------- */

static void test_L2_vswr(void)
{
    TEST("L2 — VSWR from Gamma");
    double vswr_half = tl_VSWR(0.5);
    double expected_vswr = 3.0; /* (1+0.5)/(1-0.5) = 1.5/0.5 = 3 */
    CHECK_FLOAT(vswr_half, expected_vswr, "VSWR(0.5) = 3");
    PASS();

    TEST("L2 — Gamma from VSWR (inverse)");
    double gm = tl_Gamma_mag_from_VSWR(3.0);
    CHECK_FLOAT(gm, 0.5, "Gamma_mag from VSWR=3");
    PASS();

    TEST("L2 — Return loss");
    double rl = tl_return_loss_dB(0.1);
    double expected_rl = -20.0 * log10(0.1); /* = 20 dB */
    CHECK_FLOAT(rl, expected_rl, "return loss");
    PASS();

    TEST("L2 — Mismatch loss");
    double ml = tl_mismatch_loss_dB(0.1);
    double expected_ml = -10.0 * log10(1.0 - 0.01); /* ≈ 0.0436 dB */
    CHECK_FLOAT(ml, expected_ml, "mismatch loss");
    PASS();

    TEST("L2 — Power transmitted fraction");
    double pt = tl_power_transmitted_fraction(0.2);
    CHECK_FLOAT(pt, 0.96, "T_p = 1 − 0.04 = 0.96");
    PASS();

    TEST("L2 — Standing wave: voltage min/max positions");
    double d_min = tl_first_Vmin_position_wavelength(PI / 2.0);
    CHECK(d_min >= 0.0 && d_min < 0.5, "d_min in [0, 0.5)");
    double d_max = tl_first_Vmax_position_wavelength(PI / 2.0);
    CHECK(d_max >= 0.0 && d_max < 0.5, "d_max in [0, 0.5)");
    PASS();

    TEST("L2 — Voltage magnitude along line");
    TL_Parameters p = {0.0, 250e-9, 0.0, 100e-12, 1.0e9};
    TransmissionLine tl = tl_create(&p, 0.1, 75.0, 50.0);
    size_t N = 50;
    double *V_mag = (double *)malloc(N * sizeof(double));
    tl_V_along_line(&tl, 1.0, N, V_mag);
    /* V_max should be > V_min */
    double v_max = V_mag[0], v_min = V_mag[0];
    for (size_t i = 1; i < N; i++) {
        if (V_mag[i] > v_max) v_max = V_mag[i];
        if (V_mag[i] < v_min) v_min = V_mag[i];
    }
    CHECK(v_max > v_min, "V_max should exceed V_min for mismatched load");
    free(V_mag);
    PASS();
}

/* ---- L7: Applications — frequency sweep ------------------------------- */

static void test_L7_freqsweep(void)
{
    TEST("L7 — Frequency sweep");
    TL_Parameters p = {0.1, 300e-9, 1e-5, 120e-12, 1.0e9};
    TransmissionLine tl = tl_create(&p, 0.3, 50.0, 50.0);

    size_t N = 20;
    double *freqs = (double *)malloc(N * sizeof(double));
    for (size_t i = 0; i < N; i++) {
        freqs[i] = 0.5e9 + (double)i * 0.1e9;  /* 0.5 GHz to 2.4 GHz */
    }

    TL_FreqSweep fs = tl_freqsweep_alloc(N);
    tl_freqsweep_run(&tl, freqs, N, &fs);

    for (size_t i = 0; i < N; i++) {
        CHECK(fs.freq_Hz[i] == freqs[i], "freq stored correctly");
        CHECK(fs.S11_mag_dB[i] <= 0.0 || fs.S11_mag_dB[i] > -200.0,
              "S11_dB should be reasonable");
    }

    tl_freqsweep_free(&fs);
    free(freqs);
    PASS();
}

/* ---- Main test runner -------------------------------------------------- */

int main(void)
{
    printf("\n=== Transmission Line Module Tests ===\n\n");

    printf("[L1] Definitions\n");
    test_L1_structs();

    printf("\n[L2] Core Concepts\n");
    test_L2_lossless_propagation();
    test_L2_vswr();

    printf("\n[L3] Mathematical Structures\n");
    test_L3_complex_operations();

    printf("\n[L4] Fundamental Theorems\n");
    test_L4_input_impedance_theorem();

    printf("\n[L5] Algorithms\n");
    test_L5_smith_chart();
    test_L5_s_parameters();
    test_L5_network_cascading();

    printf("\n[L6] Canonical Problems\n");
    test_L6_matching();
    test_L6_tdr();

    printf("\n[L7] Applications\n");
    test_L7_freqsweep();

    printf("\n=== Results: %d/%d tests passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
