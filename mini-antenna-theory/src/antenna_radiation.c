/**
 * antenna_radiation.c — Electromagnetic Radiation Computations
 *
 * Implements: vector potentials, Green's functions, far-field transforms,
 * Poynting vector, radiation integrals, current distributions, Friis equation.
 *
 * Knowledge: L2-L4, L6
 */

#include "antenna_radiation.h"
#include "antenna_math.h"
#include <stdlib.h>

/* ============================================================================
 * L3: Scalar Green's function for free space
 * G(R) = e^(-j*k*R) / (4*pi*R)
 * ============================================================================ */

double complex radiation_greens_scalar(double R, double k)
{
    if (R <= 0.0) return NAN + I*NAN;
    return cexp(-I * k * R) / (4.0 * M_PI * R);
}

/* ============================================================================
 * L3: Hertzian dipole vector potential and far-field
 * ============================================================================ */

double complex radiation_hertzian_dipole_A(double i0, double dl, double r,
                                            double k, double theta_rad)
{
    if (r <= 0.0) return NAN + I*NAN;
    /* A_z = (mu0 * I0 * dl / (4*pi)) * e^(-j*k*r) / r */
    /* Note: this gives only A_z component; full vector has only z component */
    double coeff = ANTENNA_MU0 * i0 * dl / (4.0 * M_PI);
    (void)theta_rad;  /* theta used only in far-field decomposition */
    return coeff * cexp(-I * k * r) / r;
}

void radiation_hertzian_dipole_farfield(double i0, double dl, double r,
                                         double k, double eta, double theta_rad,
                                         double complex *e_theta,
                                         double complex *h_phi)
{
    if (!e_theta || !h_phi || r <= 0.0) return;

    double sin_theta = sin(theta_rad);
    double complex phase_factor = cexp(-I * k * r);
    double coeff = (eta * k * i0 * dl) / (4.0 * M_PI * r);

    *e_theta = I * coeff * sin_theta * phase_factor;
    *h_phi = *e_theta / eta;
}

/* ============================================================================
 * L3: Radiated power via Poynting vector integration
 *
 * P_rad = 0.5 * Re{ ∫∫ (E_theta * conj(H_phi) - E_phi * conj(H_theta))
 *                    * r^2 * sin(theta) dtheta dphi }
 * ============================================================================ */

double radiation_power_compute(const double complex *e_theta,
                                const double complex *e_phi,
                                const double complex *h_theta,
                                const double complex *h_phi,
                                const double *theta, const double *phi,
                                size_t n_theta, size_t n_phi, double r)
{
    if (!e_theta || !e_phi || !h_theta || !h_phi || !theta || !phi
        || n_theta < 2 || n_phi < 2 || r <= 0.0)
        return -1.0;

    double d_theta = (theta[n_theta-1] - theta[0]) / (double)(n_theta - 1);
    double d_phi = (phi[n_phi-1] - phi[0]) / (double)(n_phi - 1);
    double p_rad = 0.0;

    for (size_t i = 0; i < n_theta; i++) {
        double sin_theta = sin(theta[i]);
        double w_theta = (i == 0 || i == n_theta-1) ? 0.5 : 1.0;
        for (size_t j = 0; j < n_phi; j++) {
            size_t idx = i * n_phi + j;
            /* Poynting vector radial component:
               S_r = 0.5 * Re{E_theta * H_phi* - E_phi * H_theta*} */
            double complex s_r = 0.5 * (e_theta[idx] * conj(h_phi[idx])
                                        - e_phi[idx] * conj(h_theta[idx]));
            double w_phi = (j == 0 || j == n_phi-1) ? 0.5 : 1.0;
            p_rad += creal(s_r) * r * r * sin_theta * w_theta * w_phi;
        }
    }
    return p_rad * d_theta * d_phi;
}

/* ============================================================================
 * L3: Radiation intensity U
 *
 * U(theta, phi) = r^2 * |S_avg| = r^2 * (1/(2*eta)) * (|E_theta|^2 + |E_phi|^2)
 * ============================================================================ */

double radiation_intensity(double complex e_theta, double complex e_phi,
                            double r, double eta)
{
    if (eta <= 0.0 || r <= 0.0) return -1.0;
    double e_sq = cabs(e_theta) * cabs(e_theta) + cabs(e_phi) * cabs(e_phi);
    return r * r * e_sq / (2.0 * eta);
}

/* ============================================================================
 * L3: Spherical Hankel function h_n^(2)(x) — outward traveling wave
 *
 * h_0^(2)(x) = j * e^{-jx} / x
 * h_1^(2)(x) = e^{-jx} * (1 - j/x) / x
 * h_2^(2)(x) = j * e^{-jx} * (1 - 3j/x - 3/x^2) / x
 * ============================================================================ */

double complex radiation_spherical_hankel_h2(int order, double x)
{
    if (x <= 0.0) return NAN + I*NAN;

    double complex e_mjx = cexp(-I * x);

    switch (order) {
    case 0:
        return I * e_mjx / x;
    case 1:
        return e_mjx * (1.0 - I / x) / x;
    case 2:
        return I * e_mjx * (1.0 - 3.0 * I / x - 3.0 / (x * x)) / x;
    default:
        return NAN + I*NAN;
    }
}

/* ============================================================================
 * L3: Associated Legendre polynomial P_n^m(x)
 *
 * Recurrence-based computation for n=0..4, m=0..n.
 *
 * P_0^0(x) = 1
 * P_1^0(x) = x
 * P_1^1(x) = -sqrt(1-x^2)
 * P_2^0(x) = (3x^2 - 1)/2
 * P_2^1(x) = -3x * sqrt(1-x^2)
 * P_2^2(x) = 3(1-x^2)
 *
 * For higher orders use recurrence:
 *   (n-m+1)*P_{n+1}^m = (2n+1)*x*P_n^m - (n+m)*P_{n-1}^m
 *   P_n^{m+1} = -2m*x/sqrt(1-x^2)*P_n^m - (n+m)*(n-m+1)*P_n^{m-1}
 * ============================================================================ */

double radiation_legendre_pnm(int n, int m, double x)
{
    if (m < 0 || m > n || n < 0) return NAN;
    if (x < -1.0 || x > 1.0) return NAN;

    /* Compute P_n^m via explicit low-order formulas */
    double sqrt_1mx2 = sqrt(1.0 - x * x);
    (void)fabs(x); /* mx = fabs(x) used for reference */

    /* For m=0: Legendre polynomials P_n(x) */
    if (m == 0) {
        switch (n) {
        case 0: return 1.0;
        case 1: return x;
        case 2: return 0.5 * (3.0 * x * x - 1.0);
        case 3: return 0.5 * (5.0 * x * x * x - 3.0 * x);
        case 4: return 0.125 * (35.0 * x * x * x * x - 30.0 * x * x + 3.0);
        case 5: return 0.125 * (63.0 * x * x * x * x * x - 70.0 * x * x * x + 15.0 * x);
        default:
            /* Recurrence for higher n, m=0 */
            {
                double pnm2 = 1.0;           /* P_0 */
                double pnm1 = x;              /* P_1 */
                double pn = 0.0;
                for (int k = 2; k <= n; k++) {
                    pn = ((2.0*k - 1.0) * x * pnm1 - (k - 1.0) * pnm2) / (double)k;
                    pnm2 = pnm1;
                    pnm1 = pn;
                }
                return pn;
            }
        }
    }

    /* For m > 0, use explicit forms for common cases */
    switch (n) {
    case 1:
        if (m == 1) return -sqrt_1mx2;
        break;
    case 2:
        if (m == 1) return -3.0 * x * sqrt_1mx2;
        if (m == 2) return 3.0 * (1.0 - x * x);
        break;
    case 3:
        if (m == 1) return -1.5 * (5.0 * x * x - 1.0) * sqrt_1mx2;
        if (m == 2) return 15.0 * x * (1.0 - x * x);
        if (m == 3) return -15.0 * pow(sqrt_1mx2, 3.0);
        break;
    case 4:
        if (m == 1) return -2.5 * (7.0 * x * x * x - 3.0 * x) * sqrt_1mx2;
        if (m == 2) return 7.5 * (7.0 * x * x - 1.0) * (1.0 - x * x);
        if (m == 3) return -105.0 * x * pow(sqrt_1mx2, 3.0);
        if (m == 4) return 105.0 * pow(1.0 - x * x, 2.0);
        break;
    default:
        /* Recurrence for general n,m */
        {
            /* Start from P_m^m and P_{m+1}^m, then recurse up */
            /* P_m^m(x) = (-1)^m * (2m-1)!! * (1-x^2)^{m/2} */
            double pmm = 1.0;
            double fact = 1.0;
            for (int i = 1; i <= m; i++) {
                pmm *= -(2.0 * i - 1.0) * sqrt_1mx2;
                fact *= (2.0 * i - 1.0);
            }

            if (n == m) return pmm;

            /* P_{m+1}^m = x * (2m+1) * P_m^m */
            double pnm1 = x * (2.0 * m + 1.0) * pmm;

            if (n == m + 1) return pnm1;

            /* Recurse: (l-m)*P_l^m = (2l-1)*x*P_{l-1}^m - (l+m-1)*P_{l-2}^m */
            double pn = 0.0;
            for (int l = m + 2; l <= n; l++) {
                pn = ((2.0*l - 1.0) * x * pnm1 - (l + m - 1.0) * pmm) / (double)(l - m);
                pmm = pnm1;
                pnm1 = pn;
            }
            return pn;
        }
    }
    return NAN;
}

/* ============================================================================
 * L4: Poynting vector and power density
 * ============================================================================ */

void radiation_poynting_vector(const cvec3_t *e, const cvec3_t *h,
                                cvec3_t *s_complex)
{
    if (!e || !h || !s_complex) return;

    /* S = 0.5 * E × H* */
    s_complex->x = 0.5 * (e->y * conj(h->z) - e->z * conj(h->y));
    s_complex->y = 0.5 * (e->z * conj(h->x) - e->x * conj(h->z));
    s_complex->z = 0.5 * (e->x * conj(h->y) - e->y * conj(h->x));
}

double radiation_power_density(const cvec3_t *e, const cvec3_t *h)
{
    if (!e || !h) return -1.0;
    cvec3_t s;
    radiation_poynting_vector(e, h, &s);
    return sqrt(creal(s.x) * creal(s.x) + creal(s.y) * creal(s.y)
                + creal(s.z) * creal(s.z));
}

double radiation_power_through_surface(const cvec3_t *e_samples,
                                        const cvec3_t *h_samples,
                                        const vec3_t *normals,
                                        const double *areas,
                                        size_t n)
{
    if (!e_samples || !h_samples || !normals || !areas || n == 0) return -1.0;

    double total_power = 0.0;
    for (size_t i = 0; i < n; i++) {
        cvec3_t s;
        radiation_poynting_vector(&e_samples[i], &h_samples[i], &s);
        /* Dot product: Re{S} · n */
        double flux = creal(s.x) * normals[i].x
                    + creal(s.y) * normals[i].y
                    + creal(s.z) * normals[i].z;
        total_power += flux * areas[i];
    }
    return total_power;
}

/* ============================================================================
 * L3: Near-field to Far-field Transformation (planar scanning)
 *
 * E_far(r) = j*k*cos(theta) * e^{-jkr} / (2*pi*r)
 *            * ∫∫ E_ap(x',y') * e^{j*k*(x'*u + y'*v)} dx' dy'
 *
 * where u = sin(theta)*cos(phi), v = sin(theta)*sin(phi)
 *
 * Implementation via direct summation (no FFT — this is the direct approach
 * for pedagogical clarity; production codes use 2D FFT).
 * ============================================================================ */

int radiation_nf_to_ff(const double complex *nearfield_ex,
                        const double complex *nearfield_ey,
                        size_t nx, size_t ny,
                        double dx, double dy,
                        double freq_hz,
                        const double *theta_rad, const double *phi_rad,
                        size_t n_angles,
                        double complex *ff_e_theta,
                        double complex *ff_e_phi)
{
    if (!nearfield_ex || !nearfield_ey || !theta_rad || !phi_rad
        || !ff_e_theta || !ff_e_phi || nx < 2 || ny < 2
        || n_angles == 0 || freq_hz <= 0.0)
        return -1;

    double lambda = ANTENNA_C0 / freq_hz;
    double k = 2.0 * M_PI / lambda;

    for (size_t a = 0; a < n_angles; a++) {
        double sin_theta = sin(theta_rad[a]);
        double cos_theta = cos(theta_rad[a]);
        double u = sin_theta * cos(phi_rad[a]);
        double v = sin_theta * sin(phi_rad[a]);

        double complex sum_x = 0.0 + 0.0*I;
        double complex sum_y = 0.0 + 0.0*I;

        for (size_t ix = 0; ix < nx; ix++) {
            double xp = ((double)ix - (double)(nx-1)/2.0) * dx;
            for (size_t iy = 0; iy < ny; iy++) {
                double yp = ((double)iy - (double)(ny-1)/2.0) * dy;
                size_t idx = ix * ny + iy;
                double phase = k * (xp * u + yp * v);
                double complex ejkr = cos(phase) + I * sin(phase);

                /* Trapezoidal weights */
                double wx = (ix == 0 || ix == nx-1) ? 0.5 : 1.0;
                double wy = (iy == 0 || iy == ny-1) ? 0.5 : 1.0;
                double w = wx * wy * dx * dy;

                sum_x += nearfield_ex[idx] * ejkr * w;
                sum_y += nearfield_ey[idx] * ejkr * w;
            }
        }

        /* Transform tangential aperture fields to far-field theta, phi components */
        double complex scale = I * k * cos_theta / (2.0 * M_PI);
        double cphi = cos(phi_rad[a]);
        double sphi = sin(phi_rad[a]);

        ff_e_theta[a] = scale * (sum_x * cphi + sum_y * sphi);
        ff_e_phi[a]   = scale * (-sum_x * sphi + sum_y * cphi);
    }

    return 0;
}

/* ============================================================================
 * L5: Current distributions on wire dipoles
 * ============================================================================ */

void radiation_dipole_current_sinusoidal(const double *z_positions, size_t n,
                                          double length_m, double i0, double k,
                                          double complex *current_out)
{
    if (!z_positions || !current_out || n == 0) return;

    double half_L = length_m / 2.0;

    for (size_t i = 0; i < n; i++) {
        double z_abs = fabs(z_positions[i]);
        if (z_abs >= half_L) {
            current_out[i] = 0.0;
        } else {
            double arg = k * (half_L - z_abs);
            current_out[i] = i0 * sin(arg) + 0.0*I;
        }
    }
}

void radiation_dipole_current_king(const double *z_positions, size_t n,
                                    double length_m, double wire_radius_m,
                                    double i0, double k,
                                    double complex *current_out)
{
    if (!z_positions || !current_out || n == 0 || wire_radius_m <= 0.0) return;

    double half_L = length_m / 2.0;
    /* King-Middleton second-order expansion parameter */
    double Psi = log(length_m / wire_radius_m) - 2.0;
    if (Psi < 1.0) Psi = 1.0;

    for (size_t i = 0; i < n; i++) {
        double z_abs = fabs(z_positions[i]);
        if (z_abs >= half_L) {
            current_out[i] = 0.0;
        } else {
            double arg = k * (half_L - z_abs);
            double sin_term = sin(arg);
            (void)sin_term; /* sin_term used as phase reference */

            /* King's improved distribution includes correction terms */
            double correction = 1.0;
            /* Phase velocity adjustment due to finite thickness */
            double k_eff = k * (1.0 + 1.0 / (Psi * log(k * wire_radius_m + 1e-15)));

            /* Improved current: I(z) = I0 * [sin(k*(L/2-|z|)) + j*alpha*cos(k*(L/2-|z|))] */
            double alpha = 0.02 / Psi;  /* Small quadrature component */
            double complex i_sin = i0 * sin(k_eff * (half_L - z_abs));
            double complex i_cos = i0 * alpha * cos(k_eff * (half_L - z_abs));

            current_out[i] = i_sin + I * i_cos * correction;
        }
    }
}

/* ============================================================================
 * L4: Friis Transmission Equation
 *
 * P_r = P_t * G_t * G_r * (lambda / (4*pi*R))^2
 * ============================================================================ */

double friis_received_power(double pt_watts, double gt_linear, double gr_linear,
                             double wavelength_m, double distance_m)
{
    if (distance_m <= 0.0 || wavelength_m <= 0.0
        || pt_watts < 0.0 || gt_linear < 0.0 || gr_linear < 0.0)
        return -1.0;

    double lambda_over_4piR = wavelength_m / (4.0 * M_PI * distance_m);
    return pt_watts * gt_linear * gr_linear
           * lambda_over_4piR * lambda_over_4piR;
}

double friis_path_loss_db(double distance_m, double wavelength_m)
{
    if (distance_m <= 0.0 || wavelength_m <= 0.0) return INFINITY;
    double fspl_linear = (4.0 * M_PI * distance_m) / wavelength_m;
    return 20.0 * log10(fspl_linear);
}

/* ============================================================================
 * L4: Radar Range Equation
 *
 * P_r = P_t * G_t * G_r * lambda^2 * sigma / ((4*pi)^3 * R^4)
 * ============================================================================ */

double radar_range_power(double pt_watts, double gt_linear, double gr_linear,
                          double wavelength_m, double rcs_m2, double distance_m)
{
    if (distance_m <= 0.0 || wavelength_m <= 0.0 || rcs_m2 < 0.0
        || pt_watts < 0.0 || gt_linear < 0.0 || gr_linear < 0.0)
        return -1.0;

    double lambda_sq = wavelength_m * wavelength_m;
    double denom = 64.0 * M_PI * M_PI * M_PI * pow(distance_m, 4.0);

    if (denom <= 0.0) return -1.0;
    return pt_watts * gt_linear * gr_linear * lambda_sq * rcs_m2 / denom;
}

double radar_max_range(double pt_watts, double gt_linear, double gr_linear,
                        double wavelength_m, double rcs_m2, double pmin_watts)
{
    if (pmin_watts <= 0.0 || pt_watts <= 0.0 || wavelength_m <= 0.0)
        return -1.0;

    double numerator = pt_watts * gt_linear * gr_linear
                       * wavelength_m * wavelength_m * rcs_m2;
    double denominator = 64.0 * M_PI * M_PI * M_PI * pmin_watts;

    if (numerator <= 0.0 || denominator <= 0.0) return -1.0;
    return pow(numerator / denominator, 0.25);
}
