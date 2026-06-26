/**
 * @file maxwell_analytical.c
 * @brief Analytical solutions to canonical EM problems (L6-L8)
 *
 * Implements exact analytical solutions for:
 * - Static field configurations (parallel plate, spherical capacitor)
 * - Wave equation solutions in canonical geometries
 * - Scattering from simple objects (Rayleigh, Mie regimes)
 * - Resonant cavity analysis
 *
 * Reference: Jackson (1999); Harrington (1961); Balanis (2012)
 * Nine-School: MIT 6.630, Stanford EE247, Tsinghua EM
 */

#include "maxwell_defs.h"
#include "maxwell_field.h"
#include "maxwell_wave.h"
#include <math.h>
#include <string.h>

/* ============================================================================
 * L6: Parallel-Plate Capacitor ? Fringing Field Correction
 * ============================================================================ */

double maxwell_parallel_plate_capacitance(double area, double separation, double epsilon)
{
    /* Ideal parallel-plate capacitance: C = eps*A/d [F]
     *
     * Neglects fringing fields at the edges ? assumes plate dimensions >> d.
     *
     * With fringing correction (Kirchhoff, 1877) for circular plates of radius R:
     *   C_fringe ~ C_ideal * (1 + (2d/(pi*R))*ln(16*pi*R/d))
     *
     * For microstrip and on-chip capacitors, fringing can be 10-30% of total C.
     */
    if (separation <= 0.0) return 1e15;
    return epsilon * area / separation;
}

double maxwell_fringing_correction_factor(double radius, double separation)
{
    /* Kirchhoff fringing correction for circular parallel plates:
     * C = C_ideal * (1 + (2*separation/(pi*radius))*ln(16*pi*radius/separation)) */
    if (radius <= 0.0 || separation <= 0.0) return 1.0;
    double ratio = separation / radius;
    return 1.0 + (2.0*ratio/3.14159265359) * log(16.0*3.14159265359/ratio);
}

/* ============================================================================
 * L6: Spherical Capacitor and Coaxial Capacitor
 * ============================================================================ */

double maxwell_spherical_capacitance(double r_inner, double r_outer, double epsilon)
{
    /* Spherical capacitor: C = 4*pi*eps * (r_inner*r_outer)/(r_outer - r_inner) [F]
     *
     * For r_outer >> r_inner (isolated sphere): C ~ 4*pi*eps*r_inner
     * Example: Earth (r ~ 6371 km) as an isolated sphere: C ~ 710 uF
     */
    if (r_outer <= r_inner) return 0.0;
    return 4.0 * 3.14159265358979323846 * epsilon *
           (r_inner * r_outer) / (r_outer - r_inner);
}

double maxwell_coaxial_capacitance(double r_inner, double r_outer, double length, double epsilon)
{
    /* Coaxial capacitor: C = 2*pi*eps*length / ln(r_outer/r_inner) [F]
     *
     * Standard coax: RG-58 (50 Ohm) has C ~ 100 pF/m, L ~ 250 nH/m */
    if (r_outer <= r_inner || length <= 0.0) return 0.0;
    return 2.0 * 3.14159265358979323846 * epsilon * length / log(r_outer / r_inner);
}

/* ============================================================================
 * L6: Inductance Calculations
 * ============================================================================ */

double maxwell_solenoid_inductance(double N_turns, double area, double length, double mu)
{
    /* Ideal solenoid: L = mu * N^2 * area / length [H]
     *
     * Long solenoid approximation (length >> radius).
     *
     * Nagaoka's coefficient (for finite length correction):
     *   L_actual = L_ideal * K_N where K_N depends on length/diameter ratio.
     */
    if (length <= 0.0) return 0.0;
    return mu * N_turns * N_turns * area / length;
}

double maxwell_toroid_inductance(double N_turns, double r_major, double r_minor, double mu)
{
    /* Toroidal inductor: L = mu*N^2*h*ln(r_outer/r_inner) / (2*pi)
     *
     * Toroids have negligible external magnetic field (self-shielding),
     * making them ideal for EMI-sensitive applications. */
    if (r_major <= 0.0 || r_minor <= 0.0 || r_minor >= r_major) return 0.0;
    double h = 2.0 * r_minor; /* approximate height */
    double r_outer = r_major + r_minor;
    double r_inner = r_major - r_minor;
    return mu * N_turns*N_turns * h * log(r_outer/r_inner) / (2.0*3.14159265359);
}

/* ============================================================================
 * L6: Resonant Cavity Analysis
 * ============================================================================ */

void maxwell_rectangular_cavity_resonance(double a, double b, double d,
    int m, int n, int p, maxwell_material_t fill,
    double *f_res, double *Q_factor)
{
    /* Rectangular cavity resonator (TE_mnp or TM_mnp):
     *
     * f_res = (c/(2*sqrt(eps_r*mu_r))) * sqrt((m/a)^2 + (n/b)^2 + (p/d)^2)
     *
     * The cavity is like a section of rectangular waveguide shorted at both ends.
     * The dominant mode is TE_101 (lowest resonant frequency for a > b and d < a).
     *
     * Applications:
     *   - Microwave filters and oscillators
     *   - Particle accelerators (RF cavities)
     *   - Microwave ovens (2.45 GHz, multimode cavity)
     *   - EMC reverberation chambers
     */
    if (a<=0.0 || b<=0.0 || d<=0.0) { *f_res=0.0; *Q_factor=0.0; return; }
    double c_med = 1.0 / sqrt(fill.mu * fill.epsilon);
    if (c_med <= 0.0) c_med = MAXWELL_C0;

    *f_res = (c_med/2.0) * sqrt((m/a)*(m/a) + (n/b)*(n/b) + (p/d)*(p/d));

    /* Approximate Q factor (lossless walls, dielectric loss only):
     * Q = 1/tan_delta
     * For copper walls: Q ~ (volume/surface_area) * (skin_depth/2)
     * Typical values: 10^3-10^4 for copper cavities at microwave frequencies */
    double tan_d = fill.loss_tangent;
    *Q_factor = (tan_d > 1e-15) ? 1.0/tan_d : 10000.0;
}

/* ============================================================================
 * L6: Rayleigh Scattering (Small Particle)
 * ============================================================================ */

double maxwell_rayleigh_scattering_cross_section(double radius, double lambda,
    double eps_r_particle, double eps_r_medium)
{
    /* Rayleigh scattering cross-section for a small sphere (r << lambda):
     *
     * sigma_s = (8*pi/3) * k^4 * r^6 * |(eps_r_p - eps_r_m)/(eps_r_p + 2*eps_r_m)|^2
     *
     * Key features:
     *   - Scattering ~ lambda^(-4) ? blue light scatters 16x more than red
     *     (explains why the sky is blue and sunsets are red)
     *   - Scattering ~ r^6 ? small particles scatter very weakly
     *
     * Rayleigh scattering applies when: 2*pi*r/lambda << 1 (particle much smaller than wavelength)
     *
     * Reference: Rayleigh (Lord), "On the light from the sky..." (1871)
     */
    if (lambda <= 0.0) return 0.0;
    double k = 2.0 * 3.14159265358979323846 / lambda;
    double eps_ratio = (eps_r_particle - eps_r_medium) / (eps_r_particle + 2.0*eps_r_medium);
    return (8.0*3.14159265359/3.0) * k*k*k*k * radius*radius*radius*radius*radius*radius
           * eps_ratio * eps_ratio;
}

/* ============================================================================
 * L6: Mie Scattering Regime Boundary
 * ============================================================================ */

double maxwell_mie_size_parameter(double radius, double lambda)
{
    /* Mie size parameter: x = 2*pi*r/lambda
     *
     * Regime classification:
     *   x << 1: Rayleigh scattering (simple analytic formula)
     *   x ~ 1:  Mie scattering (requires full Mie solution, numerical)
     *   x >> 1: Geometrical optics (ray tracing)
     *
     * For visible light (lambda ~ 500 nm):
     *   Air molecules (r ~ 0.1 nm): x ~ 0.001 (Rayleigh)
     *   Cloud droplets (r ~ 10 um): x ~ 125 (Geometrical optics)
     *   Aerosol particles (r ~ 0.5 um): x ~ 6 (Mie regime)
     */
    if (lambda <= 0.0) return 1e15;
    return 2.0 * 3.14159265358979323846 * radius / lambda;
}

/* ============================================================================
 * L6: Plane Wave Reflection from Multilayer (Quarter-Wave Transformer)
 * ============================================================================ */

double maxwell_quarter_wave_impedance(double z0, double zL)
{
    /* Quarter-wave transformer: Z_1 = sqrt(Z_0 * Z_L)
     *
     * A lambda/4 section of transmission line with characteristic impedance
     * Z_1 placed between Z_0 and Z_L provides perfect matching at the
     * design frequency.
     *
     * Bandwidth limitation: perfect match only at f_0. The fractional bandwidth
     * is approximately: BW ~ 4/pi * |(Z_L - Z_0)/sqrt(Z_L*Z_0)|
     *
     * Example: Match 50 Ohm to 100 Ohm -> Z_1 = sqrt(50*100) = 70.7 Ohm
     */
    return sqrt(z0 * zL);
}

/* ============================================================================
 * L7: Application ? Radar Cross Section (RCS) of Simple Targets
 * ============================================================================ */

double maxwell_rcs_sphere_optical(double radius)
{
    /* Radar Cross Section of a sphere in the optical regime (r >> lambda):
     *
     * RCS = pi * r^2 [m^2]
     *
     * This is the projected area ? surprisingly, the RCS of a large
     * perfectly conducting sphere is independent of wavelength in the
     * optical limit.
     *
     * Examples:
     *   Golf ball (r = 2.1 cm): RCS ~ 0.0014 m^2 = -28.6 dBsm
     *   Bowling ball (r = 10.8 cm): RCS ~ 0.037 m^2 = -14.3 dBsm
     *
     * Reference: Skolnik, Intro to Radar Systems (2001)
     */
    return 3.14159265358979323846 * radius * radius;
}

double maxwell_rcs_flat_plate(double area, double lambda)
{
    /* RCS of a flat plate at normal incidence:
     *
     * RCS = 4*pi*A^2 / lambda^2 [m^2]
     *
     * Flat plates have very large RCS (specular reflection).
     * This is why corner reflectors work (triple bounce).
     *
     * Example: 1 m^2 plate at 10 GHz (lambda = 3 cm):
     *   RCS = 4*pi*1/0.0009 ~ 14,000 m^2 = 41.5 dBsm
     */
    if (lambda <= 0.0) return 1e15;
    return 4.0 * 3.14159265358979323846 * area * area / (lambda * lambda);
}

/* ============================================================================
 * L7: Application ? Ionospheric Critical Frequency
 * ============================================================================ */

double maxwell_ionospheric_critical_frequency(double electron_density)
{
    /* Critical frequency for vertical incidence ionospheric reflection:
     *
     * f_c = 9 * sqrt(N_e) [Hz]
     *
     * where N_e is the electron density in m^(-3).
     *
     * Radio waves with f < f_c are reflected by the ionosphere
     * (enabling long-distance HF communication via skywave).
     *
     * Typical values:
     *   F2 layer daytime: N_e ~ 10^12 m^(-3) -> f_c ~ 9 MHz
     *   F2 layer nighttime: N_e ~ 10^11 m^(-3) -> f_c ~ 3 MHz
     *   E layer: N_e ~ 10^11 m^(-3) -> f_c ~ 3 MHz
     *
     * Maximum Usable Frequency (MUF) for oblique incidence:
     *   MUF = f_c / sin(elevation_angle) = f_c * sec(incidence_angle)
     */
    return 9.0 * sqrt(electron_density);
}

/* ============================================================================
 * L8: Goubau Line (Surface Wave Transmission Line)
 * ============================================================================ */

double maxwell_goubau_line_impedance(double conductor_radius, double coating_radius,
    double eps_r_coating, double frequency)
{
    /* Goubau line (single-conductor surface-wave transmission line):
     *
     * A single conductor with a dielectric coating launches a TM surface wave.
     * Used for low-loss transmission at microwave and mm-wave frequencies.
     *
     * Approximate impedance (thin coating, low frequency):
     *   Z_0 ~ (60/sqrt(eps_r)) * ln(1.08 * coating_radius / conductor_radius)
     *
     * The wave is bound to the surface ? field decays radially as
     * a modified Bessel function K_0(gamma*rho).
     *
     * Reference: Goubau, "Surface Waves and Their Application to
     * Transmission Lines," J. Applied Physics, 1950.
     */
    if (conductor_radius <= 0.0 || coating_radius <= conductor_radius) return 0.0;
    (void)frequency;
    return (60.0 / sqrt(eps_r_coating)) *
           log(1.08 * coating_radius / conductor_radius);
}
