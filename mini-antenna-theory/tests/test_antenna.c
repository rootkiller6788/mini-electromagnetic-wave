/**
 * test_antenna.c — Comprehensive Tests for Antenna Theory Module
 *
 * Tests cover: L1 definitions, L2 concepts, L3 math structures,
 * L4 fundamental laws, L5 algorithms.
 */

#include "antenna_theory.h"
#include "antenna_types.h"
#include "antenna_array.h"
#include "antenna_radiation.h"
#include "antenna_math.h"
#include "antenna_impedance.h"
#include "antenna_numerical.h"
#include <assert.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

static const double TOL = 1e-6;

/* ============================================================================
 * L1: Definitions Tests
 * ============================================================================ */

static void test_wavelength(void)
{
    double lambda = antenna_wavelength(1e9);
    assert(fabs(lambda - 0.299792458) < TOL);

    double lambda2 = antenna_wavelength(3e8);
    assert(fabs(lambda2 - 0.999308) < 0.01);

    assert(antenna_wavelength(0.0) < 0.0);
    assert(antenna_wavelength(-1.0) < 0.0);
    printf("  PASS: test_wavelength\n");
}

static void test_wavenumber(void)
{
    double k = antenna_wavenumber(1e9);
    double expected = 2.0 * M_PI / 0.299792458;
    assert(fabs(k - expected) < TOL);
    printf("  PASS: test_wavenumber\n");
}

static void test_directivity(void)
{
    /* Isotropic pattern: U = 1 everywhere -> D = 1 */
    size_t n_theta = 19, n_phi = 37;
    double *theta = malloc(n_theta * sizeof(double));
    double *phi = malloc(n_phi * sizeof(double));
    double *u = malloc(n_theta * n_phi * sizeof(double));
    assert(theta && phi && u);

    for (size_t i = 0; i < n_theta; i++)
        theta[i] = M_PI * (double)i / (double)(n_theta - 1);
    for (size_t j = 0; j < n_phi; j++)
        phi[j] = 2.0 * M_PI * (double)j / (double)(n_phi - 1);
    for (size_t i = 0; i < n_theta * n_phi; i++)
        u[i] = 1.0;

    double D = antenna_directivity_compute(theta, phi, u, n_theta, n_phi);
    assert(fabs(D - 1.0) < 0.1); /* Numerical integration accuracy */

    free(theta); free(phi); free(u);
    printf("  PASS: test_directivity\n");
}

static void test_gamma_vswr_rl(void)
{
    /* Perfect match: Zin = 50, Z0 = 50 -> Gamma = 0, VSWR = 1, RL = oo */
    double complex gamma = antenna_gamma_compute(50.0 + 0.0*I, 50.0);
    assert(cabs(gamma) < TOL);

    double vswr = antenna_vswr_compute(cabs(gamma));
    assert(fabs(vswr - 1.0) < TOL);

    double rl = antenna_return_loss_db(0.0);
    assert(rl > 60.0); /* Very large */

    /* Partial mismatch: Zin=100, Z0=50 -> Gamma=1/3, VSWR=2, RL≈9.54 */
    double complex gamma2 = antenna_gamma_compute(100.0 + 0.0*I, 50.0);
    assert(fabs(cabs(gamma2) - 1.0/3.0) < TOL);

    double vswr2 = antenna_vswr_compute(cabs(gamma2));
    assert(fabs(vswr2 - 2.0) < TOL);

    double rl2 = antenna_return_loss_db(1.0/3.0);
    assert(fabs(rl2 - 9.542425) < 0.01);
    printf("  PASS: test_gamma_vswr_rl\n");
}

static void test_effective_aperture(void)
{
    /* Isotropic antenna: G=1, lambda=1m -> A_e = 1/(4*pi) ≈ 0.0796 */
    double ae = antenna_effective_aperture(1.0, 1.0);
    assert(fabs(ae - 1.0/(4.0*M_PI)) < TOL);

    /* Half-wave dipole: G≈1.64, A_e = G*lambda^2/(4*pi) */
    double ae_dipole = antenna_effective_aperture(1.64, 0.5);
    double expected = 1.64 * 0.25 / (4.0 * M_PI);
    assert(fabs(ae_dipole - expected) < TOL);
    printf("  PASS: test_effective_aperture\n");
}

static void test_radiation_resistance(void)
{
    double r_rad = antenna_radiation_resistance(1.0, 1.0);
    assert(fabs(r_rad - 2.0) < TOL);

    double r_rad2 = antenna_radiation_resistance(10.0, 2.0);
    assert(fabs(r_rad2 - 5.0) < TOL);
    printf("  PASS: test_radiation_resistance\n");
}

static void test_pattern_normalize(void)
{
    double linear[] = {0.5, 1.0, 0.25, 0.75};
    double db[4];
    antenna_pattern_normalize(linear, 4, db);
    assert(fabs(db[1]) < TOL); /* Peak = 0 dB */
    assert(db[0] < -1.0);     /* Half power ≈ -3 dB */
    assert(db[2] < -5.0);
    printf("  PASS: test_pattern_normalize\n");
}

/* ============================================================================
 * L3: Math Structures Tests
 * ============================================================================ */

static void test_simpson(void)
{
    /* ∫_0^pi sin(x) dx = 2 */
    size_t n = 100;
    double *y = malloc((n+1) * sizeof(double));
    double h = M_PI / (double)n;
    for (size_t i = 0; i <= n; i++) y[i] = sin((double)i * h);
    double integral = math_simpson_integrate(y, h, n);
    assert(fabs(integral - 2.0) < 1e-4);
    free(y);
    printf("  PASS: test_simpson\n");
}

static void test_bessel(void)
{
    /* J_0(0) = 1 */
    double j0_0 = math_bessel_j0(0.0);
    assert(fabs(j0_0 - 1.0) < TOL);

    /* J_0(2.4048) ≈ 0 (first zero) */
    double j0_root = math_bessel_j0(2.4048);
    assert(fabs(j0_root) < 0.01);

    double j1_0 = math_bessel_j1(0.0);
    assert(fabs(j1_0) < TOL);
    printf("  PASS: test_bessel\n");
}

static void test_sinc(void)
{
    assert(fabs(math_sinc(0.0) - 1.0) < TOL);
    assert(fabs(math_sinc(M_PI)) < TOL);
    assert(fabs(math_sinc(M_PI/2.0) - 2.0/M_PI) < TOL);
    printf("  PASS: test_sinc\n");
}

static void test_vector_ops(void)
{
    vec3_t a = {1, 2, 3}, b = {4, 5, 6};

    vec3_t c = math_vec3_cross(&a, &b);
    assert(fabs(c.x - (-3)) < TOL);
    assert(fabs(c.y - 6) < TOL);
    assert(fabs(c.z - (-3)) < TOL);

    double dot = math_vec3_dot(&a, &b);
    assert(fabs(dot - 32.0) < TOL);

    double mag = math_vec3_mag(&a);
    assert(fabs(mag - sqrt(14.0)) < TOL);

    vec3_t u = math_vec3_unit(&a);
    assert(fabs(math_vec3_mag(&u) - 1.0) < TOL);

    double dist = math_vec3_distance(&a, &b);
    assert(fabs(dist - sqrt(27.0)) < TOL);
    printf("  PASS: test_vector_ops\n");
}

static void test_coordinate_transform(void)
{
    double x, y, z;
    math_spherical_to_cartesian(1.0, M_PI/2.0, 0.0, &x, &y, &z);
    assert(fabs(x - 1.0) < TOL);
    assert(fabs(y) < TOL);
    assert(fabs(z) < TOL);

    double r, theta, phi;
    math_cartesian_to_spherical(0.0, 0.0, 1.0, &r, &theta, &phi);
    assert(fabs(r - 1.0) < TOL);
    assert(fabs(theta) < TOL);
    printf("  PASS: test_coordinate_transform\n");
}

/* ============================================================================
 * L4: Fundamental Laws Tests
 * ============================================================================ */

static void test_friis(void)
{
    /* Two isotropic antennas at 1m, lambda=0.3m (1 GHz):
       P_r = P_t * 1 * 1 * (0.3/(4*pi*1))^2 = P_t * (0.3/(4*pi))^2
       = P_t * 5.70e-4 */
    double pr = friis_received_power(1.0, 1.0, 1.0, 0.3, 1.0);
    double expected = pow(0.3/(4.0*M_PI), 2.0);
    assert(fabs(pr - expected) < 1e-8);

    double fspl = friis_path_loss_db(1000.0, 0.3);
    /* FSPL = 20*log10(4*pi*1000/0.3) ≈ 92.4 dB */
    assert(fabs(fspl - 92.44) < 0.5);
    printf("  PASS: test_friis\n");
}

static void test_radar_range(void)
{
    /* Monostatic radar: G_t=G_r=100 (20 dBi), lambda=0.1m, RCS=1m^2, R=10km
       P_r = 1W * 100 * 100 * 0.01 * 1 / ((4*pi)^3 * 10^4^4)
         = 10000 * 0.01 / (64*pi^3 * 1e16) ≈ very small */
    double pr = radar_range_power(1.0, 100.0, 100.0, 0.1, 1.0, 10000.0);
    assert(pr > 1e-20 && pr < 1.0); /* Sanity check */

    double rmax = radar_max_range(1e6, 100.0, 100.0, 0.1, 1.0, 1e-12);
    assert(rmax > 1000.0); /* Should be in km range */
    printf("  PASS: test_radar_range\n");
}

/* ============================================================================
 * L5: Array Synthesis Tests
 * ============================================================================ */

static void test_linear_array_af(void)
{
    linear_array_t array;
    memset(&array, 0, sizeof(array));
    array.num_elements = 4;
    array.spacing_m = 0.15;
    array.spacing_wl = 0.5;
    array.beam_type = ARRAY_BROADSIDE;
    double amp[4] = {1.0, 1.0, 1.0, 1.0};
    double ph[4] = {0.0, 0.0, 0.0, 0.0};
    array.amplitudes = amp;
    array.phases_rad = ph;
    array.af.wavenumber_k = 2.0 * M_PI;

    size_t n = 181;
    double *theta = malloc(n * sizeof(double));
    double *af_db = malloc(n * sizeof(double));
    double *af_lin = malloc(n * sizeof(double));
    assert(theta && af_db && af_lin);

    for (size_t i = 0; i < n; i++)
        theta[i] = M_PI * (double)i / (double)(n - 1);
    linear_array_af_compute(&array, theta, n, af_db, af_lin);

    /* At broadside (theta=90°=pi/2), all elements in phase -> max */
    assert(af_db[n/2] > -1.0);

    free(theta); free(af_db); free(af_lin);
    printf("  PASS: test_linear_array_af\n");
}

static void test_array_weights(void)
{
    double w4[4];
    array_weights_uniform(4, w4);
    double sum = 0;
    for (int i = 0; i < 4; i++) sum += w4[i];
    assert(fabs(sum - 1.0) < TOL);

    array_weights_binomial(4, w4);
    sum = 0;
    for (int i = 0; i < 4; i++) sum += w4[i];
    assert(fabs(sum - 1.0) < TOL);

    double w5[5];
    int ret = array_weights_chebyshev(5, -30.0, w5);
    assert(ret == 0);
    /* Weights should be symmetric */
    assert(fabs(w5[0] - w5[4]) < TOL);
    assert(fabs(w5[1] - w5[3]) < TOL);
    printf("  PASS: test_array_weights\n");
}

static void test_steering_phases(void)
{
    double phases[8];
    array_steering_phases(8, 0.15, 2.0*M_PI, M_PI/3.0, phases);
    /* Progressive phase should be linear */
    for (int i = 1; i < 8; i++) {
        double diff = phases[i] - phases[i-1];
        assert(fabs(diff - phases[1]) < TOL);
    }
    printf("  PASS: test_steering_phases\n");
}

/* ============================================================================
 * L1: Polarization Tests
 * ============================================================================ */

static void test_polarization(void)
{
    /* Linear x-pol */
    polarization_t pol;
    antenna_polarization_determine(1.0 + 0.0*I, 0.0 + 0.0*I, &pol);
    assert(pol.type == POL_LINEAR_X);

    /* RHCP: Ex=1, Ey=j -> equal mag, delta=+90° */
    antenna_polarization_determine(1.0 + 0.0*I, 0.0 + 1.0*I, &pol);
    assert(pol.type == POL_CIRCULAR_RHCP);
    assert(fabs(pol.axial_ratio - 1.0) < 0.01);

    /* LHCP: Ex=1, Ey=-j -> delta=-90° */
    antenna_polarization_determine(1.0 + 0.0*I, 0.0 - 1.0*I, &pol);
    assert(pol.type == POL_CIRCULAR_LHCP);
    printf("  PASS: test_polarization\n");
}

/* ============================================================================
 * L2: Reciprocity Test
 * ============================================================================ */

static void test_reciprocity(void)
{
    assert(antenna_check_reciprocity(25.0+10.0*I, 25.0+10.0*I, 1e-6) == 1);
    assert(antenna_check_reciprocity(25.0+10.0*I, 30.0+15.0*I, 1e-6) == 0);
    printf("  PASS: test_reciprocity\n");
}

/* ============================================================================
 * L5: Numerical Methods Tests
 * ============================================================================ */

static void test_mom_wire(void)
{
    mom_wire_t mom;
    memset(&mom, 0, sizeof(mom));
    int ret = mom_wire_init(&mom, 5, 1e-3, 1e9, MOM_BASIS_PULSE, MOM_TEST_POINT);
    assert(ret == 0);
    assert(mom.n_segments == 5);
    assert(mom.z_matrix != NULL);

    /* Set up a z-directed wire */
    for (size_t i = 0; i < 5; i++) {
        mom.segment_lengths[i] = 0.1;
        mom.segment_centers[i].x = 0.0;
        mom.segment_centers[i].y = 0.0;
        mom.segment_centers[i].z = (double)i * 0.1 - 0.2;
    }

    ret = mom_wire_fill_impedance(&mom);
    assert(ret == 0);

    ret = mom_wire_compute_current(&mom, 1.0, 50.0);
    assert(ret == 0);

    mom_wire_free(&mom);
    printf("  PASS: test_mom_wire\n");
}

static void test_smith_chart(void)
{
    double rc[2], rr[2], xc[2], xr[2];
    impedance_smith_chart_rx(50.0 + 0.0*I, 50.0, rc, rr, xc, xr);
    /* Normalized z=1: r=1 circle center at (0.5,0), radius=0.5 */
    assert(fabs(rc[0] - 0.5) < TOL);
    assert(fabs(rr[0] - 0.5) < TOL);
    printf("  PASS: test_smith_chart\n");
}

/* ============================================================================
 * Main Test Runner
 * ============================================================================ */

int main(void)
{
    printf("=== Antenna Theory Comprehensive Tests ===\n");

    printf("\n--- L1: Definitions ---\n");
    test_wavelength();
    test_wavenumber();
    test_directivity();
    test_gamma_vswr_rl();
    test_effective_aperture();
    test_radiation_resistance();
    test_pattern_normalize();
    test_polarization();

    printf("\n--- L3: Math Structures ---\n");
    test_simpson();
    test_bessel();
    test_sinc();
    test_vector_ops();
    test_coordinate_transform();

    printf("\n--- L4: Fundamental Laws ---\n");
    test_friis();
    test_radar_range();

    printf("\n--- L5: Array Synthesis ---\n");
    test_linear_array_af();
    test_array_weights();
    test_steering_phases();

    printf("\n--- L2/L5: Reciprocity + Numerical ---\n");
    test_reciprocity();
    test_mom_wire();
    test_smith_chart();

    printf("\n=== All tests passed ===\n");
    return 0;
}
