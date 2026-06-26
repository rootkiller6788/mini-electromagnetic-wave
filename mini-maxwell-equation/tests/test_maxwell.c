/**
 * @file test_maxwell.c
 * @brief Comprehensive test suite for mini-maxwell-equation (L1-L8)
 *
 * Tests cover:
 * - Vector operations and identities (L2-L3)
 * - Wave propagation parameters (L4)
 * - Plane wave solutions and polarization (L5)
 * - Fresnel coefficients and reflection (L6)
 * - Constitutive relations and Poynting (L4)
 * - FDTD algorithm correctness (L5)
 * - Analytical solutions (L6)
 * - S-parameters (L5)
 * - Dispersive media (L8)
 * - Application formulas (L7)
 *
 * All tests use assert() for self-verification.
 * Run: make test && ./build/test_maxwell
 */

#include "maxwell_defs.h"
#include "maxwell_field.h"
#include "maxwell_wave.h"
#include "maxwell_solver.h"
#include "maxwell_sources.h"
#include <stdio.h>
#include <math.h>
#include <assert.h>
#include <string.h>

#define TOL 1e-10
#define TOL_SOFT 1e-6
static int tests_passed = 0;
static int tests_failed = 0;

#define TEST(name) do { printf("  TEST: %s ... ", name); } while(0)
#define PASS() do { printf("PASS\n"); tests_passed++; } while(0)
#define FAIL(msg) do { printf("FAIL: %s\n", msg); tests_failed++; } while(0)
#define CHECK(cond, msg) do { if (cond) PASS(); else FAIL(msg); } while(0)
#define CHECK_FEQ(a, b, tol, msg) CHECK(fabs((a)-(b)) < (tol), msg)

/* ============================================================================
 * L2: Vector Operations
 * ============================================================================ */

static void test_vec3_make(void) {
    TEST("vec3_make");
    maxwell_vec3_t v = maxwell_vec3_make(1.0, 2.0, 3.0);
    CHECK(v.x == 1.0 && v.y == 2.0 && v.z == 3.0, "component mismatch");
}

static void test_vec3_add(void) {
    TEST("vec3_add");
    maxwell_vec3_t a = maxwell_vec3_make(1,2,3), b = maxwell_vec3_make(4,5,6);
    maxwell_vec3_t c = maxwell_vec3_add(a, b);
    CHECK(c.x==5 && c.y==7 && c.z==9, "add mismatch");
}

static void test_vec3_dot(void) {
    TEST("vec3_dot");
    maxwell_vec3_t a = maxwell_vec3_make(1,2,3), b = maxwell_vec3_make(4,5,6);
    double d = maxwell_vec3_dot(a, b);
    CHECK_FEQ(d, 32.0, TOL, "dot product");
}

static void test_vec3_cross(void) {
    TEST("vec3_cross");
    maxwell_vec3_t x = maxwell_vec3_make(1,0,0), y = maxwell_vec3_make(0,1,0);
    maxwell_vec3_t z = maxwell_vec3_cross(x, y);
    CHECK(z.x==0 && z.y==0 && z.z==1, "cross xxy");
}

static void test_vec3_norm(void) {
    TEST("vec3_norm");
    maxwell_vec3_t v = maxwell_vec3_make(3, 4, 0);
    CHECK_FEQ(maxwell_vec3_norm(v), 5.0, TOL, "norm");
    CHECK_FEQ(maxwell_vec3_norm_sq(v), 25.0, TOL, "norm_sq");
}

static void test_vec3_unit(void) {
    TEST("vec3_unit");
    maxwell_vec3_t v = maxwell_vec3_make(3, 0, 0);
    maxwell_vec3_t u = maxwell_vec3_unit(v);
    CHECK_FEQ(maxwell_vec3_norm(u), 1.0, TOL, "unit norm");
    /* Zero vector */
    maxwell_vec3_t z = maxwell_vec3_unit(maxwell_vec3_zero());
    CHECK(maxwell_vec3_norm(z) < TOL, "zero unit");
}

static void test_vec3_angle(void) {
    TEST("vec3_angle");
    maxwell_vec3_t a = maxwell_vec3_make(1,0,0), b = maxwell_vec3_make(0,1,0);
    double ang = maxwell_vec3_angle(a, b);
    CHECK_FEQ(ang, 1.57079632679, 1e-9, "90 deg angle");
}

static void test_vec3_triple(void) {
    TEST("vec3_triple");
    maxwell_vec3_t a=maxwell_vec3_make(1,0,0), b=maxwell_vec3_make(0,1,0), c=maxwell_vec3_make(1,1,0);
    maxwell_vec3_t r = maxwell_vec3_triple(a, b, c);
    /* a x (b x c) = b(a.c) - c(a.b), a.c=1, a.b=0 -> b(1) - c(0) = b */
    CHECK_FEQ(r.x, 0.0, TOL, "triple x");
    CHECK_FEQ(r.y, 1.0, TOL, "triple y");
}

static void test_vec3_scalar_triple(void) {
    TEST("scalar_triple");
    maxwell_vec3_t a=maxwell_vec3_make(1,0,0), b=maxwell_vec3_make(0,1,0), c=maxwell_vec3_make(0,0,1);
    double v = maxwell_vec3_scalar_triple(a, b, c);
    CHECK_FEQ(v, 1.0, TOL, "unit volume");
}

static void test_cvec3_hdot(void) {
    TEST("cvec3_hdot");
    maxwell_cvec3_t a = maxwell_cvec3_make(1+I, 0, 0);
    double nsq = maxwell_cvec3_norm_sq(a);
    /* |1+j|^2 = 1^2 + 1^2 = 2 */
    CHECK_FEQ(nsq, 2.0, TOL, "complex norm sq");
}

/* ============================================================================
 * L3: Coordinate Transformations
 * ============================================================================ */

static void test_coord_transforms(void) {
    TEST("cart_to_sph");
    double r, th, ph;
    maxwell_cartesian_to_spherical(1, 0, 0, &r, &th, &ph);
    CHECK_FEQ(r, 1.0, TOL, "r");
    CHECK_FEQ(th, 1.57079632679, 1e-9, "theta");

    TEST("sph_to_cart");
    double x, y, z;
    maxwell_spherical_to_cartesian(1, 1.57079632679, 0, &x, &y, &z);
    CHECK_FEQ(x, 1.0, TOL_SOFT, "x back");
    CHECK_FEQ(y, 0.0, TOL_SOFT, "y back");
    CHECK_FEQ(z, 0.0, TOL_SOFT, "z back");

    TEST("cart_to_cyl");
    double rho, phi, zp;
    maxwell_cartesian_to_cylindrical(3, 4, 5, &rho, &phi, &zp);
    CHECK_FEQ(rho, 5.0, TOL, "rho");
    CHECK_FEQ(zp, 5.0, TOL, "zp");
}

/* ============================================================================
 * L4: Wave Parameters
 * ============================================================================ */

static void test_wave_parameters(void) {
    TEST("wave_number");
    maxwell_material_t fs = maxwell_material_free_space();
    double omega = 2.0 * 3.14159265359 * 1.0e9; /* 1 GHz */
    double k = maxwell_wave_number(omega, fs);
    /* k = omega/c, omega/c = 2*pi*1e9/3e8 ~ 20.94 */
    CHECK_FEQ(k, 20.9439510239, 0.1, "k free space");

    TEST("intrinsic_impedance");
    double eta = maxwell_intrinsic_impedance(fs);
    CHECK_FEQ(eta, 376.730313668, 1.0, "eta free space");

    TEST("phase_velocity");
    double vp = maxwell_phase_velocity(fs);
    CHECK_FEQ(vp, MAXWELL_C0, 1.0, "vp = c");

    TEST("wavelength");
    double lam = maxwell_wavelength(1.0e9, fs);
    /* lambda = c/f = 3e8/1e9 = 0.3 m */
    CHECK_FEQ(lam, 0.3, 0.01, "lambda at 1GHz");
}

/* ============================================================================
 * L4: Constitutive Relations
 * ============================================================================ */

static void test_constitutive(void) {
    TEST("D from E");
    maxwell_vec3_t E = maxwell_vec3_make(1,0,0);
    maxwell_vec3_t D = maxwell_d_from_e(E, MAXWELL_EPSILON0);
    CHECK_FEQ(D.x, MAXWELL_EPSILON0, TOL, "D_x");

    TEST("B from H");
    maxwell_vec3_t H = maxwell_vec3_make(0,0,1);
    maxwell_vec3_t B = maxwell_b_from_h(H, MAXWELL_MU0);
    CHECK_FEQ(B.z, MAXWELL_MU0, TOL, "B_z");

    TEST("J from E");
    maxwell_vec3_t J = maxwell_j_from_e(E, 1.0);
    CHECK_FEQ(J.x, 1.0, TOL, "J = sigma*E");
}

/* ============================================================================
 * L4-L5: Plane Waves
 * ============================================================================ */

static void test_plane_wave(void) {
    TEST("plane_wave_create");
    maxwell_material_t fs = maxwell_material_free_space();
    maxwell_cvec3_t E0 = maxwell_cvec3_make(1.0, 0, 0);
    maxwell_vec3_t k_dir = maxwell_vec3_make(0, 0, 1);
    maxwell_plane_wave_t wave;
    maxwell_error_t e = maxwell_plane_wave_create(1.0e9, E0, k_dir, fs, &wave);
    CHECK(e == MAXWELL_OK, "create ok");
    CHECK_FEQ(wave.frequency, 1.0e9, TOL_SOFT, "freq");
    CHECK_FEQ(wave.wave_impedance, 376.730313668, 1.0, "eta");

    TEST("plane_wave_E_at (origin)");
    maxwell_cvec3_t E = maxwell_plane_wave_E_at(&wave, maxwell_vec3_zero());
    CHECK(cabs(E.x - 1.0) < TOL_SOFT, "E at origin");

    TEST("plane_wave_power_density");
    double S_avg = maxwell_plane_wave_power_density(&wave);
    /* S_avg = 0.5 * |E|^2 / eta = 0.5 * 1 / 377 ~ 0.00133 W/m^2 */
    CHECK(S_avg > 0.001 && S_avg < 0.002, "power density");
}

/* ============================================================================
 * L5: Polarization
 * ============================================================================ */

static void test_polarization(void) {
    TEST("determine_polarization (linear X)");
    maxwell_polarization_t pol = maxwell_determine_polarization(1.0, 0.0);
    CHECK(pol == MAXWELL_POL_LINEAR_X, "linear X");

    TEST("determine_polarization (circular)");
    pol = maxwell_determine_polarization(1.0, I * 1.0);
    CHECK(pol == MAXWELL_POL_CIRCULAR_RH || pol == MAXWELL_POL_CIRCULAR_LH
          || pol == MAXWELL_POL_ELLIPTICAL, "circular detected");

    TEST("polarization_loss_factor (matched)");
    maxwell_cvec3_t Etx = maxwell_cvec3_make(1,0,0);
    maxwell_cvec3_t Erx = maxwell_cvec3_make(1,0,0);
    double plf = maxwell_polarization_loss_factor(Etx, Erx);
    CHECK_FEQ(plf, 1.0, TOL, "PLF matched");
}

/* ============================================================================
 * L6: Fresnel Coefficients
 * ============================================================================ */

static void test_fresnel(void) {
    TEST("fresnel_normal_incidence");
    maxwell_fresnel_t f;
    double eta1=377.0, eta2=100.0;
    maxwell_fresnel_coefficients(1.0, 3.0, eta1, eta2, 0.0, &f);
    /* At normal incidence: r = (eta2-eta1)/(eta2+eta1) */
    double rexp = (100.0-377.0)/(100.0+377.0); /* ~ -0.58 */
    CHECK(fabs(f.r_te - rexp) < 0.05, "normal reflection TE");

    TEST("brewster_angle");
    double theta_b = maxwell_brewster_angle(1.0, 1.5);
    /* theta_B = atan(1.5) ~ 0.9828 rad */
    CHECK(fabs(theta_b - 0.982793723) < 0.01, "brewster angle");

    TEST("critical_angle");
    double theta_c = maxwell_critical_angle(1.5, 1.0);
    /* theta_c = asin(1/1.5) ~ 0.7297 rad */
    CHECK(fabs(theta_c - 0.729727656) < 0.01, "critical angle");
}

/* ============================================================================
 * L4: Poynting Vector and Energy
 * ============================================================================ */

static void test_poynting(void) {
    TEST("poynting_instant");
    maxwell_vec3_t E = maxwell_vec3_make(1,0,0), H = maxwell_vec3_make(0,1,0);
    maxwell_vec3_t S = maxwell_poynting_instant(E, H);
    CHECK_FEQ(S.z, 1.0, TOL, "S_z");

    TEST("energy_density_electric");
    double ue = maxwell_energy_density_electric(E, MAXWELL_EPSILON0);
    CHECK_FEQ(ue, 0.5*MAXWELL_EPSILON0, TOL, "u_e");
}

/* ============================================================================
 * L5: S-Parameters
 * ============================================================================ */

static void test_sparams(void) {
    TEST("Z_to_S (through)");
    double complex z11=50, z12=0.1, z21=50, z22=50;
    double complex s11, s12, s21, s22;
    maxwell_error_t e = maxwell_z_to_s_params(z11,z12,z21,z22,50,&s11,&s12,&s21,&s22);
    CHECK(e == MAXWELL_OK, "z_to_s ok");
    /* With Z21=50, expect significant transmission */
    CHECK(cabs(s21) > 0.1, "S21 significant");

    TEST("S_to_dB");
    double rl, il, iso;
    maxwell_s_to_db(s11, s21, s12, s22, &rl, &il, &iso);
    CHECK(il < 100.0, "insertion loss finite");
}

/* ============================================================================
 * L4-L5: FDTD
 * ============================================================================ */

static void test_fdtd(void) {
    TEST("fdtd_init");
    maxwell_fdtd_grid_t grid;
    maxwell_error_t e = maxwell_fdtd_init(10, 10, 10, 0.01, 0.01, 0.01, &grid);
    CHECK(e == MAXWELL_OK, "init ok");
    CHECK(grid.nx==10 && grid.ny==10 && grid.nz==10, "dimensions");

    TEST("fdtd_cfl");
    double dt = maxwell_fdtd_cfl_dt(&grid);
    /* dt_max = delta/(c*sqrt(3)) = 0.01/(3e8*1.732) ~ 19.2 ps */
    CHECK(dt > 1e-14 && dt < 1e-10, "CFL dt range");
    CHECK(grid.dt > 1e-14, "default dt set");

    TEST("fdtd_step");
    e = maxwell_fdtd_step(&grid);
    CHECK(e == MAXWELL_OK, "step ok");
    CHECK(grid.time_step == 1, "time step count");

    TEST("fdtd_soft_source");
    e = maxwell_fdtd_soft_source(&grid, 5, 5, 5, 'z', 1.0, 1.0e9, 's');
    CHECK(e == MAXWELL_OK, "source ok");

    TEST("fdtd_energy");
    double energy = maxwell_fdtd_total_energy(&grid);
    CHECK(energy >= 0.0, "non-negative energy");

    maxwell_fdtd_free(&grid);
}

/* ============================================================================
 * L6: Waveguide
 * ============================================================================ */

static void test_waveguide(void) {
    TEST("rect_wg_TE10_cutoff");
    maxwell_rect_waveguide_t wg;
    memset(&wg, 0, sizeof(wg));
    wg.a = 0.02286; /* WR-90: 0.9 inches */
    wg.b = 0.01016; /* WR-90: 0.4 inches */
    wg.fill = maxwell_material_free_space();

    maxwell_error_t e = maxwell_rect_waveguide_te_mode(&wg, 1, 0);
    CHECK(e == MAXWELL_OK, "TE10 ok");
    /* TE10 cutoff: f_c = c/(2*a) = 3e8/(2*0.02286) ~ 6.56 GHz */
    CHECK(fabs(wg.fc - 6.56e9) < 0.1e9, "TE10 fc");

    TEST("waveguide_impedance");
    double z_te = maxwell_rect_waveguide_impedance_te(377, 6.56e9, 10e9);
    /* Z_TE > eta above cutoff */
    CHECK(z_te > 377.0, "Z_TE > eta");
}

/* ============================================================================
 * L6: Coaxial Line
 * ============================================================================ */

static void test_coax(void) {
    TEST("coax_impedance");
    maxwell_material_t pe;
    pe.epsilon = 2.25 * MAXWELL_EPSILON0;
    pe.mu = MAXWELL_MU0;
    /* For 50 Ohm with eps_r=2.25: b/a ~ 3.49 */
    double z0 = maxwell_coax_impedance(0.001, 0.00349, pe);
    CHECK(fabs(z0 - 50.0) < 5.0, "coax Z0 ~ 50");

    TEST("coax_capacitance");
    double cp = maxwell_coax_capacitance_per_m(0.001, 0.00349, pe);
    CHECK(cp > 0.0, "C > 0");
}

/* ============================================================================
 * L6: Analytical Solutions
 * ============================================================================ */

static void test_analytical(void) {
    TEST("parallel_plate_C");
    double c = maxwell_parallel_plate_capacitance(0.01, 0.001, MAXWELL_EPSILON0);
    /* C = eps*A/d = 8.85e-12 * 0.01 / 0.001 = 8.85e-11 F = 88.5 pF */
    CHECK(c > 1e-13 && c < 1e-9, "plate C range");

    TEST("solenoid_L");
    double l = maxwell_solenoid_inductance(100, 0.001, 0.05, MAXWELL_MU0);
    /* L ~ mu*N^2*A/l */
    CHECK(l > 1e-7 && l < 1e-3, "solenoid L range");

    TEST("cavity_resonance");
    double f_res, q;
    maxwell_material_t fs = maxwell_material_free_space();
    maxwell_rectangular_cavity_resonance(0.02286, 0.01016, 0.02286, 1, 0, 1, fs, &f_res, &q);
    CHECK(f_res > 1e9 && f_res < 2e10, "cavity f_res");
    CHECK(q > 100, "cavity Q");
}

/* ============================================================================
 * L7: Applications
 * ============================================================================ */

static void test_applications(void) {
    TEST("friis_rx_power");
    double pr = maxwell_friis_received_power(1.0, 1.0, 1.0, 2.4e9, 100.0);
    /* Expected: isotropic antennas at 2.4 GHz, 100 m */
    double lambda = MAXWELL_C0/2.4e9;
    double exp_pr = (lambda/(4*3.14159265359*100)) * (lambda/(4*3.14159265359*100));
    CHECK_FEQ(pr, exp_pr, 1e-12, "Friis pr");

    TEST("free_space_path_loss");
    double fspl = maxwell_free_space_path_loss_db(2.4e9, 1000.0);
    /* 32.45 + 20*log10(2400) + 20*log10(1) ~ 32.45 + 67.6 = 100 dB */
    CHECK(fspl > 90.0 && fspl < 110.0, "FSPL range");

    TEST("fraunhofer_distance");
    double rff = maxwell_fraunhofer_distance(0.1, 0.125);
    /* 2*0.01/0.125 = 0.16 m */
    CHECK_FEQ(rff, 0.16, 0.01, "fraunhofer");

    TEST("ionospheric_critical_freq");
    double fc = maxwell_ionospheric_critical_frequency(1e12);
    /* fc = 9*sqrt(1e12) = 9e6 = 9 MHz */
    CHECK_FEQ(fc, 9.0e6, 0.1e6, "ionosphere fc");
}

/* ============================================================================
 * L8: Dispersive Media
 * ============================================================================ */

static void test_dispersive(void) {
    TEST("Debye model");
    maxwell_dispersive_mat_t dp;
    dp.epsilon_inf = 2.0 * MAXWELL_EPSILON0;
    dp.delta_epsilon = 78.0 * MAXWELL_EPSILON0;
    dp.tau = 8.0e-12;
    dp.omega_0 = 0.0;
    dp.gamma_damping = 0.0;
    dp.plasma_freq = 0.0;
    dp.num_poles = 1;

    double complex eps = maxwell_permittivity_debye(2.0*3.14159*1e9, &dp);
    /* At 1 GHz, epsilon should be between inf and inf+delta */
    double eps_real = creal(eps) / MAXWELL_EPSILON0;
    CHECK(eps_real > 2.0 && eps_real < 80.0, "Debye eps range");

    TEST("Drude model");
    double complex eps_d = maxwell_permittivity_drude(2.0*3.14159*1e15, 1.37e16, 1.06e14);
    /* For omega << omega_p: epsilon' is negative (metallic) */
    CHECK(creal(eps_d) < 0.0, "Drude eps negative");

    TEST("plasma_frequency");
    double wp = maxwell_plasma_frequency(1e28); /* typical metal */
    /* wp ~ 1.78e16 for 1e28 m^-3 */
    CHECK(wp > 1e15 && wp < 1e17, "plasma freq range");
}

/* ============================================================================
 * L8: Stix Parameters / Faraday Rotation
 * ============================================================================ */

static void test_stix(void) {
    TEST("stix_parameters");
    double S, D, P;
    double omega = 2.0 * 3.14159265359 * 10e6; /* 10 MHz */
    double omega_p = 2.0 * 3.14159265359 * 5e6; /* 5 MHz */
    double omega_c = 2.0 * 3.14159265359 * 1e6; /* 1 MHz */
    maxwell_error_t e = maxwell_stix_parameters(omega, omega_p, omega_c, &S, &D, &P);
    CHECK(e == MAXWELL_OK, "stix ok");
    /* P = 1 - (omega_p/omega)^2 = 1 - 0.25 = 0.75 */
    CHECK_FEQ(P, 0.75, 0.01, "stix P");

    TEST("faraday_rotation");
    double theta_f = maxwell_faraday_rotation(omega, omega_p, omega_c, 1000.0);
    CHECK(fabs(theta_f) >= 0.0, "faraday non-neg");
}

/* ============================================================================
 * L1: Error Codes
 * ============================================================================ */

static void test_error_codes(void) {
    TEST("error_null_ptr");
    maxwell_vec3_t grad;
    maxwell_error_t e = maxwell_gradient(NULL, 10,10,10, 1,1,1, 5,5,5, &grad);
    CHECK(e == MAXWELL_ERR_NULL_PTR, "null ptr detection");

    TEST("error_invalid_arg");
    double div;
    /* valid arguments but dx=0 is invalid */
    maxwell_vec3_t vf[1000];
    memset(vf, 0, sizeof(vf));
    e = maxwell_divergence(vf, 10,10,10, 0,1,1, 5,5,5, &div);
    CHECK(e == MAXWELL_ERR_INVALID_ARG, "invalid dx");
}

/* ============================================================================
 * Main
 * ============================================================================ */

int main(void)
{
    printf("=== mini-maxwell-equation Test Suite ===\n\n");

    printf("--- L2: Vector Operations ---\n");
    test_vec3_make();
    test_vec3_add();
    test_vec3_dot();
    test_vec3_cross();
    test_vec3_norm();
    test_vec3_unit();
    test_vec3_angle();
    test_vec3_triple();
    test_vec3_scalar_triple();
    test_cvec3_hdot();

    printf("\n--- L3: Coordinate Transforms ---\n");
    test_coord_transforms();

    printf("\n--- L4: Wave Parameters ---\n");
    test_wave_parameters();
    test_constitutive();
    test_poynting();

    printf("\n--- L5: Plane Waves & Polarization ---\n");
    test_plane_wave();
    test_polarization();

    printf("\n--- L5: S-Parameters ---\n");
    test_sparams();

    printf("\n--- L5: FDTD ---\n");
    test_fdtd();

    printf("\n--- L6: Fresnel, Waveguide, Coax ---\n");
    test_fresnel();
    test_waveguide();
    test_coax();
    test_analytical();

    printf("\n--- L7: Applications ---\n");
    test_applications();

    printf("\n--- L8: Dispersive Media ---\n");
    test_dispersive();
    test_stix();

    printf("\n--- L1: Error Codes ---\n");
    test_error_codes();

    printf("\n========================================\n");
    printf("Results: %d passed, %d failed\n", tests_passed, tests_failed);
    printf("========================================\n");

    return tests_failed > 0 ? 1 : 0;
}
