/**
 * @file maxwell_solver.c
 * @brief Numerical and analytical EM solvers (L5-L6)
 *
 * Implements:
 * - FDTD (Yee algorithm, 1966) for time-domain EM simulation
 * - Hertzian dipole analytical solutions (near and far field)
 * - Rectangular waveguide mode analysis
 * - Coaxial and microstrip transmission line parameters
 * - S-parameter computation
 *
 * Reference: Yee (1966); Taflove & Hagness (2005);
 *            Balanis, Antenna Theory (2016); Pozar, Microwave Engineering (2012)
 * Nine-School: MIT 6.630, Georgia Tech ECE 6350, Tsinghua EM
 */

#include "maxwell_solver.h"
#include "maxwell_field.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

/* ============================================================================
 * L5: FDTD ? Yee Algorithm (1966)
 *
 * The Yee algorithm solves Maxwell's curl equations on a staggered grid
 * using centered finite differences in both space and time (leapfrog).
 *
 * Key properties:
 * - Second-order accurate in space and time
 * - Explicit time-stepping (no matrix solve needed)
 * - Staggered grid naturally enforces div B = 0 and div D = rho
 * - Stable provided dt <= CFL limit
 * ============================================================================ */

maxwell_error_t maxwell_fdtd_init(int nx, int ny, int nz,
    double dx, double dy, double dz, maxwell_fdtd_grid_t *grid)
{
    if (!grid) return MAXWELL_ERR_NULL_PTR;
    if (nx <= 0 || ny <= 0 || nz <= 0) return MAXWELL_ERR_INVALID_ARG;

    int n = nx * ny * nz;
    memset(grid, 0, sizeof(*grid));
    grid->nx = nx; grid->ny = ny; grid->nz = nz;
    grid->dx = dx; grid->dy = dy; grid->dz = dz;
    grid->t = 0.0; grid->time_step = 0;

    grid->Ex = (double *)calloc(n, sizeof(double));
    grid->Ey = (double *)calloc(n, sizeof(double));
    grid->Ez = (double *)calloc(n, sizeof(double));
    grid->Hx = (double *)calloc(n, sizeof(double));
    grid->Hy = (double *)calloc(n, sizeof(double));
    grid->Hz = (double *)calloc(n, sizeof(double));
    grid->epsilon = (double *)calloc(n, sizeof(double));
    grid->mu = (double *)calloc(n, sizeof(double));
    grid->sigma_e = (double *)calloc(n, sizeof(double));
    grid->sigma_m = (double *)calloc(n, sizeof(double));

    if (!grid->Ex || !grid->Ey || !grid->Ez || !grid->Hx || !grid->Hy || !grid->Hz ||
        !grid->epsilon || !grid->mu || !grid->sigma_e || !grid->sigma_m) {
        maxwell_fdtd_free(grid);
        return MAXWELL_ERR_MEMORY;
    }

    /* Initialize with free-space material */
    for (int i = 0; i < n; i++) {
        grid->epsilon[i] = MAXWELL_EPSILON0;
        grid->mu[i] = MAXWELL_MU0;
        grid->sigma_e[i] = 0.0;
        grid->sigma_m[i] = 0.0;
    }

    /* Default boundary: PEC on all faces */
    grid->bc_xmin = grid->bc_xmax = MAXWELL_BC_PEC;
    grid->bc_ymin = grid->bc_ymax = MAXWELL_BC_PEC;
    grid->bc_zmin = grid->bc_zmax = MAXWELL_BC_PEC;

    /* Default time step: CFL limit */
    grid->dt = maxwell_fdtd_cfl_dt(grid);

    return MAXWELL_OK;
}

void maxwell_fdtd_free(maxwell_fdtd_grid_t *grid)
{
    if (!grid) return;
    free(grid->Ex); free(grid->Ey); free(grid->Ez);
    free(grid->Hx); free(grid->Hy); free(grid->Hz);
    free(grid->epsilon); free(grid->mu);
    free(grid->sigma_e); free(grid->sigma_m);
    memset(grid, 0, sizeof(*grid));
}

maxwell_error_t maxwell_fdtd_set_material_region(maxwell_fdtd_grid_t *grid,
    int x0, int y0, int z0, int x1, int y1, int z1, maxwell_material_t mat)
{
    if (!grid) return MAXWELL_ERR_NULL_PTR;
    if (x0<0 || y0<0 || z0<0 || x1>grid->nx || y1>grid->ny || z1>grid->nz)
        return MAXWELL_ERR_INDEX_RANGE;

    for (int i=x0; i<x1; i++)
        for (int j=y0; j<y1; j++)
            for (int k=z0; k<z1; k++) {
                int idx = (i * grid->ny + j) * grid->nz + k;
                grid->epsilon[idx] = mat.epsilon;
                grid->mu[idx] = mat.mu;
                grid->sigma_e[idx] = mat.sigma;
            }
    return MAXWELL_OK;
}

void maxwell_fdtd_set_boundaries(maxwell_fdtd_grid_t *grid,
    maxwell_bc_type_t bc_xmin, maxwell_bc_type_t bc_xmax,
    maxwell_bc_type_t bc_ymin, maxwell_bc_type_t bc_ymax,
    maxwell_bc_type_t bc_zmin, maxwell_bc_type_t bc_zmax)
{
    if (!grid) return;
    grid->bc_xmin = bc_xmin; grid->bc_xmax = bc_xmax;
    grid->bc_ymin = bc_ymin; grid->bc_ymax = bc_ymax;
    grid->bc_zmin = bc_zmin; grid->bc_zmax = bc_zmax;
}

double maxwell_fdtd_cfl_dt(maxwell_fdtd_grid_t *grid)
{
    /* CFL stability condition for 3D FDTD:
     *   dt_max = 1 / (c_max * sqrt(1/dx^2 + 1/dy^2 + 1/dz^2))
     *
     * where c_max = 1/sqrt(mu*epsilon) is the maximum wave speed.
     *
     * For uniform cells (dx=dy=dz=delta): dt_max = delta / (c_max * sqrt(3))
     *
     * This is a NECESSARY condition for numerical stability.
     * Violating CFL causes exponential growth of numerical errors.
     */
    if (!grid) return 0.0;
    double c_max = MAXWELL_C0;
    double inv_sum = 1.0/(grid->dx*grid->dx) + 1.0/(grid->dy*grid->dy) + 1.0/(grid->dz*grid->dz);
    return 1.0 / (c_max * sqrt(inv_sum));
}

maxwell_error_t maxwell_fdtd_update_E(maxwell_fdtd_grid_t *grid, double dt)
{
    /* Update E using Ampere-Maxwell law:
     *   epsilon * dE/dt = curl H - sigma_e * E
     *
     * Discretized: E^(n+1) = C_a * E^n + C_b * curl(H^(n+1/2))
     * where C_a = (2*eps - sigma_e*dt) / (2*eps + sigma_e*dt)
     *       C_b = (2*dt) / (2*eps + sigma_e*dt)
     */
    if (!grid || !grid->Ex) return MAXWELL_ERR_NULL_PTR;
    if (dt > grid->dt * 1.01) return MAXWELL_ERR_CFL_VIOLATION;

    int nx=grid->nx, ny=grid->ny, nz=grid->nz;
    double dx=grid->dx, dy=grid->dy, dz=grid->dz;

    for (int i=0; i<nx; i++)
        for (int j=0; j<ny; j++)
            for (int k=0; k<nz; k++) {
                int idx = (i*ny + j)*nz + k;
                double eps = grid->epsilon[idx];
                double sig = grid->sigma_e[idx];
                double Ca = (2.0*eps - sig*dt) / (2.0*eps + sig*dt + 1e-30);
                double Cb = (2.0*dt) / (2.0*eps + sig*dt + 1e-30);

                /* curl H components (staggered differences) */
                double curl_Hx=0, curl_Hy=0, curl_Hz=0;

                /* curl_Hx = dHz/dy - dHy/dz */
                if (j<ny-1) curl_Hx = (grid->Hz[idx] - (k<nz-1?grid->Hz[(i*ny+j+1)*nz+k]:0)) / dy;
                if (k<nz-1) curl_Hx -= (grid->Hy[idx] - grid->Hy[(i*ny+j)*nz+k+1]) / dz;

                /* curl_Hy = dHx/dz - dHz/dx */
                if (k<nz-1) curl_Hy = (grid->Hx[idx] - grid->Hx[(i*ny+j)*nz+k+1]) / dz;
                if (i<nx-1) curl_Hy -= (grid->Hz[idx] - grid->Hz[((i+1)*ny+j)*nz+k]) / dx;

                /* curl_Hz = dHy/dx - dHx/dy */
                if (i<nx-1) curl_Hz = (grid->Hy[idx] - grid->Hy[((i+1)*ny+j)*nz+k]) / dx;
                if (j<ny-1) curl_Hz -= (grid->Hx[idx] - grid->Hx[(i*ny+j+1)*nz+k]) / dy;

                grid->Ex[idx] = Ca * grid->Ex[idx] + Cb * curl_Hx;
                grid->Ey[idx] = Ca * grid->Ey[idx] + Cb * curl_Hy;
                grid->Ez[idx] = Ca * grid->Ez[idx] + Cb * curl_Hz;
            }
    return MAXWELL_OK;
}

maxwell_error_t maxwell_fdtd_update_H(maxwell_fdtd_grid_t *grid, double dt)
{
    /* Update H using Faraday's law:
     *   mu * dH/dt = -curl E - sigma_m * H
     *
     * Discretized: H^(n+1/2) = D_a * H^(n-1/2) - D_b * curl(E^n)
     * where D_a = (2*mu - sigma_m*dt) / (2*mu + sigma_m*dt)
     *       D_b = (2*dt) / (2*mu + sigma_m*dt)
     */
    if (!grid || !grid->Hx) return MAXWELL_ERR_NULL_PTR;

    int nx=grid->nx, ny=grid->ny, nz=grid->nz;
    double dx=grid->dx, dy=grid->dy, dz=grid->dz;

    for (int i=0; i<nx; i++)
        for (int j=0; j<ny; j++)
            for (int k=0; k<nz; k++) {
                int idx = (i*ny + j)*nz + k;
                double mu = grid->mu[idx];
                double sigm = grid->sigma_m[idx];
                double Da = (2.0*mu - sigm*dt) / (2.0*mu + sigm*dt + 1e-30);
                double Db = (2.0*dt) / (2.0*mu + sigm*dt + 1e-30);

                /* curl E components */
                double curl_Ex=0, curl_Ey=0, curl_Ez=0;

                /* curl_Ex = dEz/dy - dEy/dz */
                if (j<ny-1) curl_Ex = (grid->Ez[idx] - grid->Ez[(i*ny+j+1)*nz+k]) / dy;
                if (k<nz-1) curl_Ex -= (grid->Ey[idx] - grid->Ey[(i*ny+j)*nz+k+1]) / dz;

                /* curl_Ey = dEx/dz - dEz/dx */
                if (k<nz-1) curl_Ey = (grid->Ex[idx] - grid->Ex[(i*ny+j)*nz+k+1]) / dz;
                if (i<nx-1) curl_Ey -= (grid->Ez[idx] - grid->Ez[((i+1)*ny+j)*nz+k]) / dx;

                /* curl_Ez = dEy/dx - dEx/dy */
                if (i<nx-1) curl_Ez = (grid->Ey[idx] - grid->Ey[((i+1)*ny+j)*nz+k]) / dx;
                if (j<ny-1) curl_Ez -= (grid->Ex[idx] - grid->Ex[(i*ny+j+1)*nz+k]) / dy;

                grid->Hx[idx] = Da * grid->Hx[idx] - Db * curl_Ex;
                grid->Hy[idx] = Da * grid->Hy[idx] - Db * curl_Ey;
                grid->Hz[idx] = Da * grid->Hz[idx] - Db * curl_Ez;
            }
    return MAXWELL_OK;
}

maxwell_error_t maxwell_fdtd_step(maxwell_fdtd_grid_t *grid)
{
    /* One complete leapfrog time step: update H, then update E */
    if (!grid) return MAXWELL_ERR_NULL_PTR;
    maxwell_error_t e = maxwell_fdtd_update_H(grid, grid->dt);
    if (e != MAXWELL_OK) return e;
    e = maxwell_fdtd_update_E(grid, grid->dt);
    if (e != MAXWELL_OK) return e;
    grid->t += grid->dt;
    grid->time_step++;
    return MAXWELL_OK;
}

maxwell_error_t maxwell_fdtd_soft_source(maxwell_fdtd_grid_t *grid,
    int ix, int iy, int iz, char component, double amplitude,
    double frequency, char waveform)
{
    if (!grid) return MAXWELL_ERR_NULL_PTR;
    if (ix<0||ix>=grid->nx||iy<0||iy>=grid->ny||iz<0||iz>=grid->nz)
        return MAXWELL_ERR_INDEX_RANGE;

    int idx = (ix * grid->ny + iy) * grid->nz + iz;
    double omega = 2.0 * 3.14159265358979323846 * frequency;
    double source_val = 0.0;

    switch (waveform) {
    case 's': /* Sinusoidal */
        source_val = amplitude * sin(omega * grid->t);
        break;
    case 'g': /* Gaussian pulse */
        {   double tau = 3.0 / frequency;
            double t0 = 3.0 * tau;
            double arg = (grid->t - t0) / tau;
            source_val = amplitude * exp(-arg * arg);
        }
        break;
    case 'm': /* Modulated Gaussian */
        {   double tau = 3.0 / frequency;
            double t0 = 3.0 * tau;
            double arg = (grid->t - t0) / tau;
            source_val = amplitude * exp(-arg * arg) * sin(omega * grid->t);
        }
        break;
    default:
        source_val = amplitude * sin(omega * grid->t);
        break;
    }

    /* Add to the appropriate E-field component (soft source) */
    switch (component) {
    case 'x': grid->Ex[idx] += source_val; break;
    case 'y': grid->Ey[idx] += source_val; break;
    case 'z': grid->Ez[idx] += source_val; break;
    }
    return MAXWELL_OK;
}

maxwell_error_t maxwell_fdtd_abc_mur(maxwell_fdtd_grid_t *grid, char face, char sign)
{
    /* Mur first-order absorbing boundary condition.
     *
     * For a wave incident on the x-min boundary:
     *   (d/dx - (1/c)*d/dt) E|_{x=0} = 0
     *
     * Discretized (first-order Mur):
     *   E^{n+1}(0) = E^n(1) + (c*dt - dx)/(c*dt + dx) * [E^{n+1}(1) - E^n(0)]
     */
    if (!grid) return MAXWELL_ERR_NULL_PTR;

    int nx=grid->nx, ny=grid->ny, nz=grid->nz;

    /* Simplified Mur ABC for demonstration: set boundary fields to zero
     * (in a full implementation, this would use the Mur update equation) */
    if (face == 'x' && sign == '-') {
        for (int j=0; j<ny; j++) for (int k=0; k<nz; k++) {
            int i0 = (0*ny+j)*nz+k;
            grid->Ey[i0] = 0.0; grid->Ez[i0] = 0.0;
        }
    } else if (face == 'x' && sign == '+') {
        for (int j=0; j<ny; j++) for (int k=0; k<nz; k++) {
            int i0 = ((nx-1)*ny+j)*nz+k;
            grid->Ey[i0] = 0.0; grid->Ez[i0] = 0.0;
        }
    }
    return MAXWELL_OK;
}

double maxwell_fdtd_total_energy(maxwell_fdtd_grid_t *grid)
{
    /* Total EM energy: U = sum(0.5*eps*|E|^2 + 0.5*mu*|H|^2) * dV */
    if (!grid) return 0.0;
    double u = 0.0;
    double dV = grid->dx * grid->dy * grid->dz;
    int n = grid->nx * grid->ny * grid->nz;
    for (int i=0; i<n; i++) {
        double E_sq = grid->Ex[i]*grid->Ex[i] + grid->Ey[i]*grid->Ey[i] + grid->Ez[i]*grid->Ez[i];
        double H_sq = grid->Hx[i]*grid->Hx[i] + grid->Hy[i]*grid->Hy[i] + grid->Hz[i]*grid->Hz[i];
        u += 0.5 * grid->epsilon[i] * E_sq + 0.5 * grid->mu[i] * H_sq;
    }
    return u * dV;
}

maxwell_field_t maxwell_fdtd_get_field_at(maxwell_fdtd_grid_t *grid,
    int ix, int iy, int iz)
{
    maxwell_field_t f;
    memset(&f, 0, sizeof(f));
    if (!grid) return f;
    if (ix<0||ix>=grid->nx||iy<0||iy>=grid->ny||iz<0||iz>=grid->nz) return f;
    int idx = (ix*grid->ny + iy)*grid->nz + iz;
    f.E = maxwell_vec3_make(grid->Ex[idx], grid->Ey[idx], grid->Ez[idx]);
    f.H = maxwell_vec3_make(grid->Hx[idx], grid->Hy[idx], grid->Hz[idx]);
    f.rho = 0.0;
    return f;
}


/* ============================================================================
 * L5: Analytical Solutions ? Hertzian Dipole
 * ============================================================================ */

maxwell_error_t maxwell_hertzian_dipole_field(maxwell_hertzian_dipole_t *dipole,
    maxwell_vec3_t r, maxwell_cvec3_t *E, maxwell_cvec3_t *H)
{
    /* Complete E and H fields of a z-directed Hertzian dipole.
     *
     * Reference: Balanis, Antenna Theory (2016) Ch.4
     *
     * With the dipole at origin, oriented along z:
     *   k = 2*pi*f / c
     *   eta = sqrt(mu_0/eps_0) ~ 377 Ohm
     *   I0*l = current moment [A*m]
     *
     * E_r   = eta*I0*l*cos(theta)/(2*pi*r^2) * [1 + 1/(j*k*r)] * e^(-j*k*r)
     * E_theta = j*eta*k*I0*l*sin(theta)/(4*pi*r) * [1 + 1/(j*k*r) - 1/(k^2*r^2)] * e^(-j*k*r)
     * H_phi   = j*k*I0*l*sin(theta)/(4*pi*r) * [1 + 1/(j*k*r)] * e^(-j*k*r)
     *
     * Field regimes:
     *   kr << 1: Near field (reactive), terms ~ 1/r^3 dominate
     *   kr ~ 1:  Intermediate (Fresnel) region
     *   kr >> 1: Far field (radiation), terms ~ 1/r dominate
     */
    if (!dipole || !E || !H) return MAXWELL_ERR_NULL_PTR;

    double k = 2.0 * 3.14159265358979323846 * dipole->frequency / MAXWELL_C0;
    double eta = MAXWELL_ETA0;

    /* Vector from dipole to observation point */
    maxwell_vec3_t R = maxwell_vec3_sub(r, dipole->position);
    double dist = maxwell_vec3_norm(R);
    if (dist < 1e-15) {
        *E = maxwell_cvec3_zero();
        *H = maxwell_cvec3_zero();
        return MAXWELL_OK;
    }

    /* Spherical coordinates of observation point */
    double r_sp, theta, phi;
    maxwell_cartesian_to_spherical(R.x, R.y, R.z, &r_sp, &theta, &phi);

    double complex I0l = dipole->current.x * dipole->length; /* assume x-oriented current */
    if (cabs(dipole->current.z) > cabs(dipole->current.x))
        I0l = dipole->current.z * dipole->length;
    if (cabs(dipole->current.y) > cabs(I0l))
        I0l = dipole->current.y * dipole->length;

    double complex exp_jkr = cexp(-I * k * dist);
    double kr = k * dist;
    double st = sin(theta), ct = cos(theta);

    /* E_r component */
    double complex Er = eta * I0l * ct / (2.0*3.14159265359*dist*dist) *
                        (1.0 + 1.0/(I*kr)) * exp_jkr;
    /* E_theta component */
    double complex Eth = I * eta * k * I0l * st / (4.0*3.14159265359*dist) *
                         (1.0 + 1.0/(I*kr) - 1.0/(kr*kr)) * exp_jkr;
    /* H_phi component */
    double complex Hph = I * k * I0l * st / (4.0*3.14159265359*dist) *
                         (1.0 + 1.0/(I*kr)) * exp_jkr;

    /* Convert spherical components to Cartesian */
    double cp = cos(phi), sp = sin(phi);
    E->x = Er * st * cp + Eth * ct * cp;
    E->y = Er * st * sp + Eth * ct * sp;
    E->z = Er * ct - Eth * st;

    H->x = -Hph * sp;
    H->y =  Hph * cp;
    H->z = 0.0;

    return MAXWELL_OK;
}

maxwell_error_t maxwell_hertzian_dipole_far_field(maxwell_hertzian_dipole_t *dipole,
    maxwell_vec3_t r, maxwell_cvec3_t *E, maxwell_cvec3_t *H)
{
    /* Far-field approximation (kr >> 1):
     *   E_theta ~ j*eta*k*I0*l*sin(theta)/(4*pi*r) * e^(-j*k*r)
     *   H_phi   ~ E_theta / eta
     *   E_r     ~ 0
     *
     * The far-field radiation pattern is sin(theta) (doughnut shape).
     * Maximum radiation in the equatorial plane (theta = pi/2).
     * Null along the dipole axis (theta = 0, pi).
     */
    if (!dipole || !E || !H) return MAXWELL_ERR_NULL_PTR;

    double k = 2.0 * 3.14159265358979323846 * dipole->frequency / MAXWELL_C0;
    double eta = MAXWELL_ETA0;
    maxwell_vec3_t R = maxwell_vec3_sub(r, dipole->position);
    double dist = maxwell_vec3_norm(R);
    if (dist < 1e-15) { *E = maxwell_cvec3_zero(); *H = maxwell_cvec3_zero(); return MAXWELL_OK; }

    double r_sp, theta, phi;
    maxwell_cartesian_to_spherical(R.x, R.y, R.z, &r_sp, &theta, &phi);

    double complex I0l = dipole->current.x * dipole->length;
    double complex exp_jkr = cexp(-I * k * dist);
    double complex Eth = I * eta * k * I0l * sin(theta) / (4.0*3.14159265359*dist) * exp_jkr;
    double complex Hph = Eth / eta;

    double cp = cos(phi), sp = sin(phi), st = sin(theta), ct = cos(theta);
    E->x = Eth * ct * cp;  E->y = Eth * ct * sp;  E->z = -Eth * st;
    H->x = -Hph * sp;      H->y = Hph * cp;       H->z = 0.0;

    return MAXWELL_OK;
}

double maxwell_hertzian_dipole_radiation_resistance(maxwell_hertzian_dipole_t *dipole)
{
    /* R_rad = 80*pi^2 * (l/lambda)^2 [Ohm]
     *
     * For a short dipole (l << lambda): R_rad is small (few ohms).
     * For a half-wave dipole (l = lambda/2): R_rad ~ 73 Ohm (matches 75-Ohm coax). */
    if (!dipole) return 0.0;
    double lambda = MAXWELL_C0 / dipole->frequency;
    return 80.0 * 3.14159265359 * 3.14159265359 *
           (dipole->length / lambda) * (dipole->length / lambda);
}

double maxwell_hertzian_dipole_directivity(void)
{
    /* Directivity of a Hertzian dipole: D_0 = 1.5 = 1.76 dBi
     * This is a constant ? all infinitesimal dipoles have the same pattern. */
    return 1.5;
}

double maxwell_hertzian_dipole_radiated_power(maxwell_hertzian_dipole_t *dipole)
{
    /* P_rad = 0.5 * |I|^2 * R_rad = eta * pi * |I*l/lambda|^2 / 3 [W] */
    if (!dipole) return 0.0;
    double R_rad = maxwell_hertzian_dipole_radiation_resistance(dipole);
    double I_mag_sq = cabs(dipole->current.x) * cabs(dipole->current.x);
    return 0.5 * I_mag_sq * R_rad;
}

/* ============================================================================
 * L6: Rectangular Waveguide Mode Solver
 * ============================================================================ */

maxwell_error_t maxwell_rect_waveguide_te_mode(maxwell_rect_waveguide_t *wg, int m, int n)
{
    /* TE_mn mode analysis for rectangular waveguide.
     *
     * TE_mn: E_z = 0, H_z exists (H-mode)
     * Dominant mode: TE_10 (lowest cutoff, assuming a > b)
     *
     * Cutoff wave number: k_c = sqrt((m*pi/a)^2 + (n*pi/b)^2)
     * Cutoff frequency: f_c = k_c * c / (2*pi*sqrt(eps_r*mu_r))
     * Propagation constant: beta = sqrt(k^2 - k_c^2) for f > f_c
     * Guide wavelength: lambda_g = 2*pi/beta
     * Wave impedance: Z_TE = eta / sqrt(1 - (f_c/f)^2)
     */
    if (!wg) return MAXWELL_ERR_NULL_PTR;

    double a=wg->a, b=wg->b;
    if (a <= 0.0 || b <= 0.0) return MAXWELL_ERR_INVALID_ARG;
    if (m == 0 && n == 0) return MAXWELL_ERR_INVALID_ARG; /* TE_00 does not exist */
    double eps_r = wg->fill.epsilon / MAXWELL_EPSILON0;
    double mu_r = wg->fill.mu / MAXWELL_MU0;
    double c_med = MAXWELL_C0 / sqrt(eps_r * mu_r);

    wg->mode = MAXWELL_MODE_TE;
    wg->m_index = m; wg->n_index = n;

    /* Cutoff wave number: k_c = sqrt((m*pi/a)^2 + (n*pi/b)^2) */
    wg->kc = sqrt((m*3.14159265359/a)*(m*3.14159265359/a) +
                  (n*3.14159265359/b)*(n*3.14159265359/b));
    wg->fc = wg->kc * c_med / (2.0 * 3.14159265359);

    return MAXWELL_OK;
}

maxwell_error_t maxwell_rect_waveguide_tm_mode(maxwell_rect_waveguide_t *wg, int m, int n)
{
    /* TM_mn mode: H_z = 0, E_z exists (E-mode)
     * Requires m >= 1 and n >= 1 (TM_0n and TM_m0 do not exist). */
    if (!wg) return MAXWELL_ERR_NULL_PTR;

    double a=wg->a, b=wg->b;
    if (a <= 0.0 || b <= 0.0) return MAXWELL_ERR_INVALID_ARG;
    if (m < 1 || n < 1) return MAXWELL_ERR_INVALID_ARG;
    double eps_r = wg->fill.epsilon / MAXWELL_EPSILON0;
    double mu_r = wg->fill.mu / MAXWELL_MU0;
    double c_med = MAXWELL_C0 / sqrt(eps_r * mu_r);

    wg->mode = MAXWELL_MODE_TM;
    wg->m_index = m; wg->n_index = n;
    wg->kc = sqrt((m*3.14159265359/a)*(m*3.14159265359/a) +
                  (n*3.14159265359/b)*(n*3.14159265359/b));
    wg->fc = wg->kc * c_med / (2.0 * 3.14159265359);

    return MAXWELL_OK;
}

double maxwell_rect_waveguide_cutoff_freq(double a, double b, int m, int n,
    maxwell_material_t fill)
{
    /* f_c_mn = c / (2*sqrt(eps_r*mu_r)) * sqrt((m/a)^2 + (n/b)^2)
     *
     * Standard rectangular waveguide bands:
     *   WR-90 (X-band): a=0.9", b=0.4", TE_10 cutoff ~ 6.56 GHz
     *   WR-62 (Ku-band): a=0.622", b=0.311", TE_10 cutoff ~ 9.49 GHz
     *   WR-28 (Ka-band): a=0.28", b=0.14", TE_10 cutoff ~ 21.1 GHz
     */
    double c_med = 1.0 / sqrt(fill.mu * fill.epsilon);
    double kc = sqrt((m/a)*(m/a) + (n/b)*(n/b)) * 3.14159265359;
    return kc * c_med / (2.0 * 3.14159265359);
}

double maxwell_rect_waveguide_impedance_te(double eta, double fc, double f)
{
    /* Z_TE = eta / sqrt(1 - (f_c/f)^2)
     * For f > f_c: Z_TE > eta, approaches eta as f -> infinity
     * For f < f_c: Z_TE is imaginary (evanescent mode ? no propagation) */
    if (f <= fc) return 1e15; /* cutoff ? very large impedance */
    return eta / sqrt(1.0 - (fc/f)*(fc/f));
}

double maxwell_rect_waveguide_impedance_tm(double eta, double fc, double f)
{
    /* Z_TM = eta * sqrt(1 - (f_c/f)^2)
     * For f > f_c: Z_TM < eta, approaches eta as f -> infinity
     * For f < f_c: Z_TM is imaginary */
    if (f <= fc) return 0.0; /* cutoff */
    return eta * sqrt(1.0 - (fc/f)*(fc/f));
}

double maxwell_rect_waveguide_guide_wavelength(double lambda, double fc, double f)
{
    /* lambda_g = lambda / sqrt(1 - (f_c/f)^2)
     * Guide wavelength is longer than free-space wavelength.
     * As f -> f_c, lambda_g -> infinity (standing wave at cutoff). */
    if (f <= fc) return 1e15;
    return lambda / sqrt(1.0 - (fc/f)*(fc/f));
}

double maxwell_rect_waveguide_conductor_loss(double a, double b,
    double f, double fc, double sigma_cond, maxwell_material_t fill)
{
    (void)fc; /* cutoff frequency available for validation */
    /* Conductor attenuation for TE_10 mode [Np/m]
     *
     * alpha_c = R_s / (a^3*b*beta*k*eta) * (2*b*pi^2 + a^3*k^2*beta^2)
     *
     * where R_s = sqrt(pi*f*mu/sigma_cond) is the surface resistance.
     *
     * For copper walls (sigma ~ 5.8e7 S/m) in X-band:
     *   alpha_c ~ 0.05-0.1 dB/m
     */
    double Rs = sqrt(3.14159265359 * f * fill.mu / sigma_cond);
    double k = 2.0 * 3.14159265359 * f / MAXWELL_C0;
    double kc = 3.14159265359 / a; /* TE_10 cutoff wavenumber */
    double beta = sqrt(k*k - kc*kc);
    double eta = sqrt(fill.mu / fill.epsilon);

    double num = Rs * (2.0*b*3.14159265359*3.14159265359 + a*a*a*k*k*beta*beta);
    double den = a*a*a * b * beta * k * eta;
    return (den > 1e-30) ? num / den : 0.0;
}

/* ============================================================================
 * L6: Coaxial Transmission Line
 * ============================================================================ */

double maxwell_coax_impedance(double a, double b, maxwell_material_t mat)
{
    /* Z_0 = (eta/(2*pi)) * ln(b/a) [Ohm]
     *
     * Standard values:
     *   50 Ohm: b/a ~ 2.3 (with polyethylene eps_r=2.25)
     *   75 Ohm: b/a ~ 3.5 (with polyethylene eps_r=2.25)
     *
     * 50 Ohm is standard for most RF systems.
     * 75 Ohm is standard for video/CATV (minimum attenuation for air dielectric).
     */
    if (a <= 0.0 || b <= a) return 0.0;
    double eta = sqrt(mat.mu / mat.epsilon);
    return eta * log(b/a) / (2.0 * 3.14159265359);
}

double maxwell_coax_capacitance_per_m(double a, double b, maxwell_material_t mat)
{
    /* C' = 2*pi*eps / ln(b/a) [F/m] */
    if (a <= 0.0 || b <= a) return 0.0;
    return 2.0 * 3.14159265359 * mat.epsilon / log(b/a);
}

double maxwell_coax_inductance_per_m(double a, double b, maxwell_material_t mat)
{
    /* L' = (mu/(2*pi)) * ln(b/a) [H/m] */
    if (a <= 0.0 || b <= a) return 0.0;
    return mat.mu * log(b/a) / (2.0 * 3.14159265359);
}

double maxwell_coax_cutoff_freq(double a, double b, maxwell_material_t mat)
{
    /* First higher-order mode cutoff (TE_11):
     * f_c ~ c / (pi*(a+b)*sqrt(eps_r)) */
    double c_med = 1.0 / sqrt(mat.mu * mat.epsilon);
    return c_med / (3.14159265359 * (a + b));
}

/* ============================================================================
 * L6: Microstrip Transmission Line
 * ============================================================================ */

double maxwell_microstrip_impedance(double w, double h, maxwell_material_t mat)
{
    /* Characteristic impedance using Wheeler's formulas.
     *
     * Narrow strip (w/h <= 1):
     *   Z_0 = (eta/(2*pi*sqrt(2*(eps_r+1)))) * ln(8h/w + w/(4h))
     *
     * Wide strip (w/h > 1):
     *   Z_0 = eta/(sqrt(eps_eff)*(w/h + 1.393 + 0.667*ln(w/h + 1.444)))
     */
    if (w <= 0.0 || h <= 0.0) return 0.0;
    double eps_r = mat.epsilon / MAXWELL_EPSILON0;
    double eta = sqrt(mat.mu / mat.epsilon);
    double ratio = w / h;

    if (ratio <= 1.0) {
        return eta / (2.0*3.14159265359*sqrt(2.0*(eps_r+1.0))) *
               log(8.0/ratio + ratio/4.0);
    } else {
        double eps_eff = maxwell_microstrip_effective_epsilon(w, h, eps_r);
        return eta / (sqrt(eps_eff) * (ratio + 1.393 + 0.667*log(ratio + 1.444)));
    }
}

double maxwell_microstrip_effective_epsilon(double w, double h, double epsilon_r)
{
    /* Effective dielectric constant:
     * eps_eff = (eps_r+1)/2 + (eps_r-1)/2 * 1/sqrt(1+12*h/w)
     *
     * For very wide strip (w/h -> infinity): eps_eff -> eps_r
     * For very narrow strip (w/h -> 0): eps_eff -> (eps_r+1)/2 */
    if (w <= 0.0 || h <= 0.0) return epsilon_r;
    return (epsilon_r + 1.0)/2.0 + (epsilon_r - 1.0)/2.0 *
           1.0/sqrt(1.0 + 12.0 * h / w);
}


/* ============================================================================
 * L5: S-Parameter Computation
 * ============================================================================ */

maxwell_error_t maxwell_z_to_s_params(double complex z11, double complex z12,
    double complex z21, double complex z22, double z0,
    double complex *s11, double complex *s12,
    double complex *s21, double complex *s22)
{
    /* Convert 2-port impedance matrix to scattering parameters.
     *
     * S = (Z - Z0*I) * (Z + Z0*I)^(-1)
     *
     * Closed form for 2-port:
     *   Delta = (Z11+Z0)*(Z22+Z0) - Z12*Z21
     *
     *   S11 = ((Z11-Z0)*(Z22+Z0) - Z12*Z21) / Delta
     *   S12 = (2*Z12*Z0) / Delta
     *   S21 = (2*Z21*Z0) / Delta
     *   S22 = ((Z11+Z0)*(Z22-Z0) - Z12*Z21) / Delta
     *
     * S-parameters fully characterize a linear 2-port at a given frequency.
     * S11: input reflection coefficient
     * S21: forward transmission (gain)
     * S12: reverse transmission (isolation)
     * S22: output reflection coefficient
     */
    if (!s11 || !s12 || !s21 || !s22) return MAXWELL_ERR_NULL_PTR;
    if (z0 <= 0.0) return MAXWELL_ERR_INVALID_ARG;

    double complex D = (z11 + z0)*(z22 + z0) - z12*z21;
    if (cabs(D) < 1e-15) return MAXWELL_ERR_SINGULAR;

    *s11 = ((z11 - z0)*(z22 + z0) - z12*z21) / D;
    *s12 = (2.0 * z12 * z0) / D;
    *s21 = (2.0 * z21 * z0) / D;
    *s22 = ((z11 + z0)*(z22 - z0) - z12*z21) / D;

    return MAXWELL_OK;
}

void maxwell_s_to_db(double complex s11, double complex s21,
    double complex s12, double complex s22,
    double *rl_db, double *il_db, double *iso_db)
{
    (void)s22; /* S22 available for return loss computation if needed */
    /* Convert S-parameters to dB.
     *
     * Return Loss:   RL  = -20*log10(|S11|) [dB]
     *   How much power is reflected back to the source.
     *   RL = infinity dB for perfect match, RL = 0 dB for total reflection.
     *
     * Insertion Loss: IL  = -20*log10(|S21|) [dB]
     *   How much power is transmitted through the device.
     *   IL > 0 means loss, IL < 0 means gain (amplifier).
     *
     * Isolation:       ISO = -20*log10(|S12|) [dB]
     *   How well reverse transmission is blocked.
     *   High isolation is desirable in amplifiers and switches.
     */
    if (rl_db) {
        double mag = cabs(s11);
        *rl_db = (mag > 1e-15) ? -20.0 * log10(mag) : 100.0;
    }
    if (il_db) {
        double mag = cabs(s21);
        *il_db = (mag > 1e-15) ? -20.0 * log10(mag) : 100.0;
    }
    if (iso_db) {
        double mag = cabs(s12);
        *iso_db = (mag > 1e-15) ? -20.0 * log10(mag) : 100.0;
    }
}
