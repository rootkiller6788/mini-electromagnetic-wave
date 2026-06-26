/**
 * @file    test_static_field.c
 * @brief   Comprehensive test suite for mini-static-field
 *
 * Tests cover all core APIs across electrostatics, magnetostatics,
 * multipole expansion, boundary value problems, numerical methods,
 * and Green's functions.
 * Uses standard assert() for verification.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <assert.h>

#include "field_types.h"
#include "electrostatics.h"
#include "magnetostatics.h"
#include "multipole.h"
#include "boundary_value.h"
#include "numerical_methods.h"
#include "green_functions.h"

static const double TOL = 1e-8;

/* ─── Test: Vector Operations ─────────────────────────────────────────────── */

static void test_vec3_operations(void) {
    Vec3 a = {3.0, 0.0, 0.0};
    Vec3 b = {0.0, 4.0, 0.0};

    assert(fabs(vec3_magnitude(a) - 3.0) < TOL);
    assert(fabs(vec3_magnitude(b) - 4.0) < TOL);
    assert(fabs(vec3_dot(a, b) - 0.0) < TOL);

    Vec3 c = vec3_cross(a, b);
    assert(fabs(c.x - 0.0) < TOL);
    assert(fabs(c.y - 0.0) < TOL);
    assert(fabs(c.z - 12.0) < TOL);

    Vec3 sum = vec3_add(a, b);
    assert(fabs(sum.x - 3.0) < TOL);
    assert(fabs(sum.y - 4.0) < TOL);

    Vec3 unit = vec3_unit(a);
    assert(fabs(unit.x - 1.0) < TOL);
    assert(fabs(vec3_magnitude(unit) - 1.0) < TOL);

    double dist = vec3_distance(a, b);
    assert(fabs(dist - 5.0) < TOL);

    printf("  PASS: test_vec3_operations\n");
}

/* ─── Test: Coordinate Transformations ────────────────────────────────────── */

static void test_coordinate_transforms(void) {
    /* Point on +z axis: (0, 0, 5) → (r=5, θ=0, φ=0) */
    Vec3 cart = {0.0, 0.0, 5.0};
    SphVec3 sph = cartesian_to_spherical(cart);
    assert(fabs(sph.r - 5.0) < TOL);
    assert(fabs(sph.theta - 0.0) < TOL);

    /* Point on +x axis: (3, 0, 0) → (r=3, θ=π/2, φ=0) */
    cart.x = 3.0; cart.y = 0.0; cart.z = 0.0;
    sph = cartesian_to_spherical(cart);
    assert(fabs(sph.r - 3.0) < TOL);
    assert(fabs(sph.theta - M_PI/2.0) < TOL);
    assert(fabs(sph.phi - 0.0) < TOL);

    /* Round-trip: cart → spherical → cart */
    Vec3 restored = spherical_to_cartesian(sph);
    assert(fabs(restored.x - 3.0) < TOL);
    assert(fabs(restored.y - 0.0) < TOL);
    assert(fabs(restored.z - 0.0) < TOL);

    /* Cylindrical: (ρ=5, φ=π/2, z=10) → (x=0, y=5, z=10) */
    CylVec3 cyl = {5.0, M_PI/2.0, 10.0};
    Vec3 cart2 = cylindrical_to_cartesian(cyl);
    assert(fabs(cart2.x - 0.0) < 1e-7);
    assert(fabs(cart2.y - 5.0) < TOL);
    assert(fabs(cart2.z - 10.0) < TOL);

    printf("  PASS: test_coordinate_transforms\n");
}

/* ─── Test: Coulomb's Law ─────────────────────────────────────────────────── */

static void test_coulomb_law(void) {
    /* Point charge +1C at origin */
    PointCharge q;
    q.position.x = 0.0; q.position.y = 0.0; q.position.z = 0.0;
    q.charge = 1.0;

    /* Field at (1, 0, 0): should be radial outward */
    Vec3 field_pt = {1.0, 0.0, 0.0};
    ElectricField E = coulomb_field_point(&q, field_pt, 1.0);

    /* E ≈ k/r² ≈ 8.9875e9 V/m */
    double expected_mag = COULOMB_K * 1.0 / (1.0 * 1.0);
    assert(fabs(E.magnitude - expected_mag) / expected_mag < TOL);
    assert(E.vector.x > 0.0);  /* radially outward */

    /* Potential V = k·q/r */
    double V = coulomb_potential_point(&q, field_pt, 1.0);
    assert(fabs(V - COULOMB_K) / COULOMB_K < TOL);

    /* Field at (2, 0, 0): 1/4 the magnitude */
    Vec3 far_pt = {2.0, 0.0, 0.0};
    ElectricField E2 = coulomb_field_point(&q, far_pt, 1.0);
    double ratio = E.magnitude / E2.magnitude;
    assert(fabs(ratio - 4.0) < 0.1);

    printf("  PASS: test_coulomb_law\n");
}

/* ─── Test: Superposition ─────────────────────────────────────────────────── */

static void test_superposition(void) {
    PointCharge charges[2];
    charges[0].position.x = -1.0; charges[0].position.y = 0.0; charges[0].position.z = 0.0;
    charges[0].charge = 1.0;
    charges[1].position.x = 1.0; charges[1].position.y = 0.0; charges[1].position.z = 0.0;
    charges[1].charge = 1.0;

    /* Field at origin should be zero by symmetry */
    Vec3 origin = {0.0, 0.0, 0.0};
    ElectricField E = coulomb_field_multi(charges, 2, origin, 1.0);
    assert(fabs(E.magnitude) < TOL);

    /* Field at (0, 1, 0): should point in +y direction */
    Vec3 pt = {0.0, 1.0, 0.0};
    E = coulomb_field_multi(charges, 2, pt, 1.0);
    assert(E.vector.y > 0.0);

    printf("  PASS: test_superposition\n");
}

/* ─── Test: Dipole ────────────────────────────────────────────────────────── */

static void test_dipole(void) {
    ElectricDipole dipole;
    dipole.position.x = 0.0; dipole.position.y = 0.0; dipole.position.z = 0.0;
    dipole.moment.x = 0.0; dipole.moment.y = 0.0; dipole.moment.z = 1.0;  /* p = ẑ */
    dipole.charge = 1.0;
    dipole.separation = 0.01;

    /* Field along z-axis: E ∝ 2p/r³ in +z direction */
    Vec3 pt = {0.0, 0.0, 1.0};
    ElectricField E = dipole_field(&dipole, pt, 1.0);
    assert(E.vector.z > 0.0);

    /* Field in equatorial plane: E ∝ -p/r³ (opposite direction) */
    Vec3 pt2 = {1.0, 0.0, 0.0};
    ElectricField E2 = dipole_field(&dipole, pt2, 1.0);
    assert(E2.vector.z < 0.0);

    printf("  PASS: test_dipole\n");
}

/* ─── Test: Gauss's Law ───────────────────────────────────────────────────── */

static void test_gauss_law(void) {
    PointCharge q;
    q.position.x = 0.0; q.position.y = 0.0; q.position.z = 0.0;
    q.charge = 1e-6;  /* 1 μC */

    double error = gauss_law_check_sphere(&q, 1.0, 1.0, 1000);
    /* Error should be small (discrete sampling) */
    assert(error < 1e-7);

    printf("  PASS: test_gauss_law\n");
}

/* ─── Test: Method of Images — Plane ──────────────────────────────────────── */

static void test_images_plane(void) {
    PointCharge q;
    q.position.x = 0.0; q.position.y = 0.0; q.position.z = 1.0;  /* 1m above */
    q.charge = 1.0;

    BoundaryPlane plane;
    plane.point.x = 0.0; plane.point.y = 0.0; plane.point.z = 0.0;
    plane.normal.x = 0.0; plane.normal.y = 0.0; plane.normal.z = 1.0;

    /* Field point on the plane: E should be purely in -z direction */
    Vec3 pt = {1.0, 0.0, 0.0};  /* on the plane z=0 */
    ElectricField E = method_of_images_plane(&q, &plane, pt, 1.0);
    assert(E.vector.z < 0.0);  /* points downward */

    /* Field point high above: should approach single-charge field */
    Vec3 high_pt = {0.0, 0.0, 100.0};
    ElectricField E_high = method_of_images_plane(&q, &plane, high_pt, 1.0);
    assert(E_high.vector.z > 0.0);

    /* Induced surface charge at ρ=0: σ = -q/(2πh²) */
    double sigma = induced_surface_charge_plane(&q, &plane, 0.0, 1.0);
    assert(sigma < 0.0);

    printf("  PASS: test_images_plane\n");
}

/* ─── Test: Capacitance ───────────────────────────────────────────────────── */

static void test_capacitance(void) {
    /* Parallel plate: C = ε₀·A/d */
    double C_pp = capacitance_parallel_plate(1.0, 1.0, 1.0);  /* A=1, d=1 */
    assert(fabs(C_pp - EPSILON_0) < 1e-15);

    /* Coaxial: C = 2πε₀L / ln(b/a) */
    double C_coax = capacitance_coaxial(0.001, 0.005, 1.0, 1.0);
    double expected = 2.0 * M_PI * EPSILON_0 * 1.0 / log(5.0);
    assert(fabs(C_coax - expected) / expected < TOL);

    /* Spherical capacitor: C = 4πε₀·a·b/(b-a) */
    double C_sph = capacitance_spherical(0.01, 0.02, 1.0);
    double c_exp = 4.0 * M_PI * EPSILON_0 * 0.01 * 0.02 / 0.01;
    assert(fabs(C_sph - c_exp) / c_exp < TOL);

    /* Isolated sphere: C = 4πε₀·a */
    double C_iso = capacitance_isolated_sphere(0.01, 1.0);
    double iso_exp = 4.0 * M_PI * EPSILON_0 * 0.01;
    assert(fabs(C_iso - iso_exp) / iso_exp < TOL);

    printf("  PASS: test_capacitance\n");
}

/* ─── Test: Electrostatic Energy ──────────────────────────────────────────── */

static void test_electrostatic_energy(void) {
    double C = 1e-6;  /* 1 μF */
    double V = 10.0;
    double W = electrostatic_energy_capacitor(C, V);
    assert(fabs(W - 5e-5) < TOL);

    /* System of two charges */
    PointCharge charges[2];
    charges[0].position.x = 0.0; charges[0].position.y = 0.0; charges[0].position.z = 0.0;
    charges[0].charge = 1e-6;
    charges[1].position.x = 1.0; charges[1].position.y = 0.0; charges[1].position.z = 0.0;
    charges[1].charge = 1e-6;

    double W_sys = electrostatic_energy_charges(charges, 2, 1.0);
    assert(W_sys > 0.0);  /* repulsive → positive energy */

    printf("  PASS: test_electrostatic_energy\n");
}

/* ─── Test: Biot-Savart Law ───────────────────────────────────────────────── */

static void test_biot_savart(void) {
    /* Infinite wire: H = I/(2πρ) */
    MagneticFieldIntensity H = H_infinite_wire(1.0, 1.0, 1.0);
    assert(fabs(H.magnitude - 1.0/(2.0*M_PI)) < TOL);

    /* Solenoid: B = μ₀·μ_r·n·I */
    MagneticFluxDensity B = B_solenoid_ideal(1000.0, 1.0, 1.0);
    assert(fabs(B.magnitude - MU_0 * 1000.0) < TOL);

    /* Toroid: B = μ₀·μ_r·N·I/(2πρ) */
    MagneticFluxDensity Bt = B_toroid(100.0, 1.0, 0.1, 1.0);
    double b_expected = MU_0 * 100.0 * 1.0 / (2.0 * M_PI * 0.1);
    assert(fabs(Bt.magnitude - b_expected) / b_expected < TOL);

    printf("  PASS: test_biot_savart\n");
}

/* ─── Test: Inductance ────────────────────────────────────────────────────── */

static void test_inductance(void) {
    /* Solenoid: L = μ₀·μ_r·N²·A/l */
    double L = inductance_solenoid(100.0, 0.01, 0.5, 1.0);
    double l_exp = MU_0 * 100.0 * 100.0 * 0.01 / 0.5;
    assert(fabs(L - l_exp) / l_exp < TOL);

    /* Coax per meter: L' = μ₀/(2π)·ln(b/a) */
    double Lp = inductance_coaxial_per_meter(0.001, 0.005, 1.0);
    double lp_exp = MU_0 * log(5.0) / (2.0 * M_PI);
    assert(fabs(Lp - lp_exp) / lp_exp < TOL);

    printf("  PASS: test_inductance\n");
}

/* ─── Test: Magnetic Dipole ───────────────────────────────────────────────── */

static void test_magnetic_dipole(void) {
    CircularLoop loop;
    loop.center.x = 0.0; loop.center.y = 0.0; loop.center.z = 0.0;
    loop.normal.x = 0.0; loop.normal.y = 0.0; loop.normal.z = 1.0;
    loop.radius = 0.1;
    loop.current = 1.0;

    Vec3 m = magnetic_dipole_moment(&loop);
    double area = M_PI * 0.1 * 0.1;
    assert(fabs(m.z - 1.0 * area) < TOL);

    printf("  PASS: test_magnetic_dipole\n");
}

/* ─── Test: Legendre Polynomials ──────────────────────────────────────────── */

static void test_legendre(void) {
    assert(fabs(legendre_P(0, 0.0) - 1.0) < TOL);
    assert(fabs(legendre_P(1, 0.5) - 0.5) < TOL);
    assert(fabs(legendre_P(2, 0.0) + 0.5) < TOL);  /* P₂(0) = -1/2 */
    assert(fabs(legendre_P(3, 0.0) - 0.0) < TOL);   /* P₃(0) = 0 */

    printf("  PASS: test_legendre\n");
}

/* ─── Test: Multipole Moments ──────────────────────────────────────────────── */

static void test_multipole(void) {
    /* Single charge at origin → only monopole term */
    PointCharge q[1];
    q[0].position.x = 0.0; q[0].position.y = 0.0; q[0].position.z = 0.0;
    q[0].charge = 1.0;

    MultipoleMoments moments;
    multipole_compute_electrostatic(q, 1, 2, &moments);

    assert(fabs(moments.monopole - 1.0) < TOL);
    assert(fabs(moments.dipole.x) < TOL);
    assert(fabs(moments.dipole.y) < TOL);
    assert(fabs(moments.dipole.z) < TOL);

    /* Dipole: +q at (0,0,1), -q at (0,0,-1) */
    PointCharge charges[2];
    charges[0].position.x = 0.0; charges[0].position.y = 0.0; charges[0].position.z = 1.0;
    charges[0].charge = 1.0;
    charges[1].position.x = 0.0; charges[1].position.y = 0.0; charges[1].position.z = -1.0;
    charges[1].charge = -1.0;

    multipole_compute_electrostatic(charges, 2, 2, &moments);
    assert(fabs(moments.monopole) < TOL);  /* zero net charge */
    assert(fabs(moments.dipole.z - 2.0) < 0.5);  /* p_z ≈ 2 [C·m] */

    printf("  PASS: test_multipole\n");
}

/* ─── Test: Boundary Value Problem (SOR) ──────────────────────────────────── */

static void test_bvp_sor(void) {
    size_t nx = 50, ny = 50;
    ScalarField2D field;
    scalar_field2d_alloc(&field, nx, ny);
    field.dx = 0.02; field.dy = 0.02;

    /* Dirichlet: V=1 on top, V=0 elsewhere → linear ramp */
    bvp_set_dirichlet_boundary(&field, 0.0, 0.0, 0.0, 1.0);

    size_t iters = bvp_solve_sor(&field, 1.8, 10000, 1e-6);
    assert(iters > 0);

    /* Check interior value is between boundary values */
    double mid_val = field.values[25 + 25 * nx];
    assert(mid_val > 0.0 && mid_val < 1.0);

    /* Top-edge value should be near 1.0 */
    assert(fabs(field.values[25 + 49 * nx] - 1.0) < 1e-3);

    scalar_field2d_free(&field);
    printf("  PASS: test_bvp_sor\n");
}

/* ─── Test: Uniqueness ────────────────────────────────────────────────────── */

static void test_uniqueness(void) {
    size_t nx = 30, ny = 30;
    ScalarField2D sol1, sol2;
    scalar_field2d_alloc(&sol1, nx, ny);
    scalar_field2d_alloc(&sol2, nx, ny);
    sol1.dx = sol1.dy = sol2.dx = sol2.dy = 0.04;

    /* Set same boundary conditions */
    bvp_set_dirichlet_boundary(&sol1, 0.0, 0.0, 0.0, 10.0);
    bvp_set_dirichlet_boundary(&sol2, 0.0, 0.0, 0.0, 10.0);

    bvp_solve_sor(&sol1, 1.8, 5000, 1e-6);
    bvp_solve_sor(&sol2, 1.8, 5000, 1e-6);

    double max_diff = uniqueness_verify(&sol1, &sol2);
    assert(max_diff < 1e-4);

    scalar_field2d_free(&sol1);
    scalar_field2d_free(&sol2);
    printf("  PASS: test_uniqueness\n");
}

/* ─── Test: Sphere in Uniform Field ───────────────────────────────────────── */

static void test_sphere_uniform_field(void) {
    double a = 1.0, E0 = 1000.0;

    /* At the sphere surface (r=a, θ=0): V = 0 (grounded) */
    double V = sphere_in_uniform_field_potential(a, E0, 1.0, a, 0.0);
    assert(fabs(V) < TOL);

    /* Far field (r≫a): V ≈ -E₀·r·cos θ */
    double V_far = sphere_in_uniform_field_potential(a, E0, 1.0, 100.0, 0.0);
    double V_expected = -E0 * 100.0;  /* cos(0)=1 */
    assert(fabs(V_far - V_expected) < 1.0);

    printf("  PASS: test_sphere_uniform_field\n");
}

/* ─── Test: Green's Functions ─────────────────────────────────────────────── */

static void test_green_functions(void) {
    Vec3 r = {1.0, 0.0, 0.0};
    Vec3 rp = {0.0, 0.0, 0.0};

    /* 3D free-space: G = 1/(4πε₀r) */
    double G = green_function_3d_free(r, rp);
    double expected = 1.0 / (4.0 * M_PI * EPSILON_0 * 1.0);
    assert(fabs(G - expected) / expected < TOL);

    /* Dirichlet for grounded plane at z=0: field point and source above */
    Vec3 rf = {0.0, 0.0, 2.0};
    Vec3 rs = {0.0, 0.0, 1.0};
    double Gd = green_function_dirichlet_plane(rf, rs);
    /* Should be less than free-space Green's value */
    double Gf = green_function_3d_free(rf, rs);
    assert(Gd < Gf);

    /* Neumann Green's function: larger than free-space for same points */
    double Gn = green_function_neumann_plane(rf, rs);
    assert(Gn > Gf);

    printf("  PASS: test_green_functions\n");
}

/* ─── Test: Reciprocity ───────────────────────────────────────────────────── */

static void test_reciprocity(void) {
    PointCharge set1[1], set2[1];
    set1[0].position.x = 0.0; set1[0].position.y = 0.0; set1[0].position.z = 0.0;
    set1[0].charge = 1e-6;
    set2[0].position.x = 1.0; set2[0].position.y = 0.0; set2[0].position.z = 0.0;
    set2[0].charge = 2e-6;

    double error = reciprocity_theorem_check(set1, 1, set2, 1, 1.0);
    assert(error < TOL);

    printf("  PASS: test_reciprocity\n");
}

/* ─── Test: Bessel Functions ──────────────────────────────────────────────── */

static void test_bessel(void) {
    assert(fabs(bessel_J0(0.0) - 1.0) < TOL);
    assert(fabs(bessel_J1(0.0) - 0.0) < TOL);

    /* J₀(2.4048) ≈ 0 (first zero) */
    assert(fabs(bessel_J0(2.4048)) < 0.01);

    printf("  PASS: test_bessel\n");
}

/* ─── Test: Capacitance with Fringing ─────────────────────────────────────── */

static void test_capacitance_fringing(void) {
    double A = 1.0, d = 0.1;
    double C_ideal = capacitance_parallel_plate(A, d, 1.0);
    double C_fringe = capacitance_parallel_plate_fringing(A, d, 1.0);

    /* Fringing increases capacitance */
    assert(C_fringe > C_ideal);

    printf("  PASS: test_capacitance_fringing\n");
}

/* ─── Test: Mutual Inductance ─────────────────────────────────────────────── */

static void test_mutual_inductance(void) {
    /* Two identical coaxial loops of radius 0.1m separated by 0.1m */
    double M = mutual_inductance_coaxial_loops(0.1, 0.1, 0.1, 1.0);
    assert(M > 0.0 && M < 1e-6);  /* reasonable range */

    printf("  PASS: test_mutual_inductance\n");
}

/* ─── Test: Dipole-Dipole Interaction ─────────────────────────────────────── */

static void test_dipole_interaction(void) {
    ElectricDipole d1, d2;
    d1.position.x = 0.0; d1.position.y = 0.0; d1.position.z = 0.0;
    d1.moment.x = 0.0; d1.moment.y = 0.0; d1.moment.z = 1.0;
    d1.charge = 1.0; d1.separation = 0.01;

    d2.position.x = 0.0; d2.position.y = 0.0; d2.position.z = 1.0;
    d2.moment.x = 0.0; d2.moment.y = 0.0; d2.moment.z = 1.0;
    d2.charge = 1.0; d2.separation = 0.01;

    /* Two aligned dipoles along axis → negative energy (attractive) */
    double U = dipole_dipole_interaction_energy(&d1, &d2, 1.0);
    assert(U < 0.0);

    printf("  PASS: test_dipole_interaction\n");
}

/* ─── Test: Lorentz Force ─────────────────────────────────────────────────── */

static void test_lorentz_force(void) {
    ElectricField E;
    E.vector.x = 1000.0; E.vector.y = 0.0; E.vector.z = 0.0;
    E.magnitude = 1000.0;

    MagneticFluxDensity B;
    B.vector.x = 0.0; B.vector.y = 0.0; B.vector.z = 1.0;
    B.magnitude = 1.0;

    Vec3 v = {0.0, 1.0, 0.0};
    Vec3 F = lorentz_force(1.0, v, &E, &B);
    /* F_e = qE = (1000, 0, 0), F_m = q(v×B) = (1, 0, 0),
       total = (1001, 0, 0) */
    assert(F.x > 1000.0);
    assert(fabs(F.y) < TOL);

    printf("  PASS: test_lorentz_force\n");
}

/* ─── Test: FEM Element Stiffness ─────────────────────────────────────────── */

static void test_fem_stiffness(void) {
    FEMNode nodes[3];
    nodes[0].x = 0.0; nodes[0].y = 0.0;
    nodes[1].x = 1.0; nodes[1].y = 0.0;
    nodes[2].x = 0.0; nodes[2].y = 1.0;

    FEMElement elem;
    elem.n1 = 0; elem.n2 = 1; elem.n3 = 2;
    elem.epsilon_r = 1.0;
    elem.area = 0.5;

    double Ke[9];
    fem_element_stiffness(&elem, nodes, Ke);

    /* Stiffness matrix should be positive semi-definite */
    assert(Ke[0] > 0.0);  /* diagonal entries positive */
    assert(Ke[4] > 0.0);
    assert(Ke[8] > 0.0);

    printf("  PASS: test_fem_stiffness\n");
}

/* ─── Test: Conjugate Gradient ────────────────────────────────────────────── */

static void test_conjugate_gradient(void) {
    /* Solve a simple 2×2 SPD system */
    size_t n = 2;
    double A[4] = {4.0, 1.0, 1.0, 3.0};
    double b[2] = {1.0, 2.0};
    double x[2] = {0.0, 0.0};

    size_t iters = conjugate_gradient_solve(A, b, x, n, 100, 1e-10);
    assert(iters > 0);

    /* 4x + y = 1, x + 3y = 2 → x ≈ 0.0909, y ≈ 0.6364 */
    assert(fabs(x[0] - 1.0/11.0) < 1e-6);
    assert(fabs(x[1] - 7.0/11.0) < 1e-6);

    printf("  PASS: test_conjugate_gradient\n");
}

/* ─── Test: Field Grid Operations ─────────────────────────────────────────── */

static void test_grid_operations(void) {
    size_t nx = 10, ny = 10;
    ScalarField2D field;
    VectorField2D grad;

    scalar_field2d_alloc(&field, nx, ny);
    vector_field2d_alloc(&grad, nx, ny);
    field.dx = field.dy = 0.1;
    grad.dx = grad.dy = 0.1;

    /* Linear ramp in x: V(x,y) = x */
    for (size_t j = 0; j < ny; j++) {
        for (size_t i = 0; i < nx; i++) {
            field.values[i + j * nx] = (double)i * field.dx;
        }
    }

    scalar_field_gradient_2d(&field, &grad);

    /* Interior: dV/dx ≈ 1.0, dV/dy ≈ 0.0 */
    assert(fabs(grad.vectors[5 + 5 * nx].x - 1.0) < 0.01);
    assert(fabs(grad.vectors[5 + 5 * nx].y) < 0.01);

    scalar_field2d_free(&field);
    vector_field2d_free(&grad);
    printf("  PASS: test_grid_operations\n");
}

/* ─── Test: MoM Impedance Element ─────────────────────────────────────────── */

static void test_mom_impedance(void) {
    Vec3 ri = {0.0, 0.0, 0.0};
    Vec3 rj = {1.0, 0.0, 0.0};

    /* Mutual impedance between two patches */
    double Z = mom_impedance_element(ri, rj, 0.01, 1.0);
    assert(Z > 0.0);

    /* Self-impedance should be much larger */
    double Z_self = mom_impedance_element(ri, ri, 0.01, 1.0);
    assert(Z_self > Z);

    printf("  PASS: test_mom_impedance\n");
}

/* ─── Test: Eigenfunction Expansion ───────────────────────────────────────── */

static void test_eigenfunctions(void) {
    double *lambda = laplacian_eigenvalues_2d(1.0, 1.0, 3, 3);
    assert(lambda != NULL);

    /* λ_{11} = π² + π² = 2π² */
    assert(fabs(lambda[0] - 2.0 * M_PI * M_PI) / (2.0 * M_PI * M_PI) < TOL);

    /* λ_{12} = π² + 4π² = 5π² */
    assert(fabs(lambda[1] - 5.0 * M_PI * M_PI) / (5.0 * M_PI * M_PI) < TOL);

    free(lambda);

    /* Eigenfunction at boundaries should be zero */
    double phi = laplacian_eigenfunction_2d(1, 1, 0.0, 0.5, 1.0, 1.0);
    assert(fabs(phi) < TOL);

    printf("  PASS: test_eigenfunctions\n");
}

/* ─── Test: Vector Field Divergence ───────────────────────────────────────── */

static void test_divergence(void) {
    size_t nx = 10, ny = 10;
    VectorField2D vfield;
    ScalarField2D div_field;
    vector_field2d_alloc(&vfield, nx, ny);
    scalar_field2d_alloc(&div_field, nx, ny);
    vfield.dx = vfield.dy = 0.1;
    div_field.dx = div_field.dy = 0.1;

    /* Uniform field → div = 0 */
    for (size_t j = 0; j < ny; j++) {
        for (size_t i = 0; i < nx; i++) {
            vfield.vectors[i + j * nx].x = 1.0;
            vfield.vectors[i + j * nx].y = 0.0;
            vfield.vectors[i + j * nx].z = 0.0;
        }
    }

    vector_field_divergence_2d(&vfield, &div_field);
    assert(fabs(div_field.values[5 + 5 * nx]) < 0.01);

    vector_field2d_free(&vfield);
    scalar_field2d_free(&div_field);
    printf("  PASS: test_divergence\n");
}

/* ─── main ────────────────────────────────────────────────────────────────── */

int main(void) {
    printf("\n=== mini-static-field Test Suite ===\n\n");

    printf("Vector Operations:\n");
    test_vec3_operations();
    test_coordinate_transforms();

    printf("\nElectrostatics:\n");
    test_coulomb_law();
    test_superposition();
    test_dipole();
    test_gauss_law();
    test_images_plane();
    test_capacitance();
    test_capacitance_fringing();
    test_electrostatic_energy();

    printf("\nMagnetostatics:\n");
    test_biot_savart();
    test_inductance();
    test_magnetic_dipole();
    test_mutual_inductance();
    test_lorentz_force();
    test_dipole_interaction();

    printf("\nMultipole Expansion:\n");
    test_legendre();
    test_multipole();

    printf("\nBoundary Value Problems:\n");
    test_bvp_sor();
    test_uniqueness();
    test_sphere_uniform_field();
    test_bessel();
    test_eigenfunctions();

    printf("\nGreen's Functions:\n");
    test_green_functions();
    test_reciprocity();

    printf("\nNumerical Methods:\n");
    test_fem_stiffness();
    test_conjugate_gradient();
    test_grid_operations();
    test_divergence();
    test_mom_impedance();

    printf("\n=== All tests PASSED ===\n\n");
    return 0;
}
