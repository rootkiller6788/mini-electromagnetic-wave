#ifndef MAXWELL_SOLVER_H
#define MAXWELL_SOLVER_H
/**
 * @file maxwell_solver.h
 * @brief Numerical and analytical EM solvers (L5-L6: Algorithms & Canonical Problems)
 *
 * Implements finite-difference time-domain (FDTD) solver based on Yee's
 * 1966 algorithm, analytical solutions for canonical geometries, and
 * mode solvers for waveguide structures.
 *
 * Nine-School Mapping:
 *   MIT 6.630 ? FDTD, analytical methods
 *   Stanford EE359 ? numerical EM for wireless
 *   Georgia Tech ECE 6350 ? computational electromagnetics
 *   ETH 227-0455 ? numerical methods in EM
 *
 * Reference: Yee (1966) IEEE TAP; Taflove & Hagness, Computational ED (2005);
 *            Harrington, Time-Harmonic Electromagnetic Fields (1961)
 */

#include "maxwell_defs.h"
#include "maxwell_field.h"

#ifdef __cplusplus
extern "C" {
#endif

/* ============================================================================
 * L5: FDTD ? Yee Algorithm (1966)
 * ============================================================================ */

/**
 * @brief Initialize a 3D FDTD grid with the Yee cell layout
 *
 * Allocates memory for all 6 field component arrays and material parameters.
 * The Yee grid staggers E and H components by half a cell in each direction.
 *
 * @param nx,ny,nz  Number of Yee cells in each direction
 * @param dx,dy,dz  Cell size [m]
 * @param[out] grid  Allocated and initialized FDTD grid
 * @return MAXWELL_OK on success
 */
maxwell_error_t maxwell_fdtd_init(int nx, int ny, int nz,
    double dx, double dy, double dz, maxwell_fdtd_grid_t *grid);

/**
 * @brief Free all memory associated with an FDTD grid
 */
void maxwell_fdtd_free(maxwell_fdtd_grid_t *grid);

/**
 * @brief Set material parameters for an entire region of the FDTD grid
 *
 * Fills epsilon, mu, sigma_e, sigma_m arrays for the specified region.
 */
maxwell_error_t maxwell_fdtd_set_material_region(maxwell_fdtd_grid_t *grid,
    int x0, int y0, int z0, int x1, int y1, int z1,
    maxwell_material_t mat);

/**
 * @brief Set all boundary condition types
 */
void maxwell_fdtd_set_boundaries(maxwell_fdtd_grid_t *grid,
    maxwell_bc_type_t bc_xmin, maxwell_bc_type_t bc_xmax,
    maxwell_bc_type_t bc_ymin, maxwell_bc_type_t bc_ymax,
    maxwell_bc_type_t bc_zmin, maxwell_bc_type_t bc_zmax);

/**
 * @brief Compute the maximum stable time step size (CFL condition)
 *
 * dt_max ? 1 / (c??(1/dx? + 1/dy? + 1/dz?))
 *
 * For 3D with ?x = ?y = ?z = ?:
 *   dt_max = ? / (c??3)
 *
 * This is the Courant-Friedrichs-Lewy stability condition for the
 * explicit Yee FDTD scheme.
 */
double maxwell_fdtd_cfl_dt(maxwell_fdtd_grid_t *grid);

/**
 * @brief Advance the E field by one half time step
 *
 * Implements the discrete form of Amp?re-Maxwell law:
 *   ???E/?t = ??H - ?_e?E - J_source
 *
 * Updates all three E components using curl of H at previous half-step.
 *
 * @param grid  FDTD grid with current H field
 * @param dt    Time step [s]
 * @return MAXWELL_OK on success
 */
maxwell_error_t maxwell_fdtd_update_E(maxwell_fdtd_grid_t *grid, double dt);

/**
 * @brief Advance the H field by one half time step
 *
 * Implements the discrete form of Faraday's law:
 *   ???H/?t = -??E - ?_m?H
 *
 * Updates all three H components using curl of E at previous half-step.
 */
maxwell_error_t maxwell_fdtd_update_H(maxwell_fdtd_grid_t *grid, double dt);

/**
 * @brief Complete one full FDTD time step (E update + H update)
 */
maxwell_error_t maxwell_fdtd_step(maxwell_fdtd_grid_t *grid);

/**
 * @brief Add a soft source excitation at a point
 *
 * Soft source: E(i,j,k) += source_value (additive, not hard-set)
 * This allows waves to pass through the source point.
 *
 * @param grid  FDTD grid
 * @param ix,iy,iz  Source cell index
 * @param component  'x', 'y', or 'z' ? which E component to excite
 * @param amplitude  Source amplitude [V/m]
 * @param frequency  Source frequency [Hz]
 * @param waveform   's'=sinusoidal, 'g'=gaussian pulse, 'm'=modulated gaussian
 */
maxwell_error_t maxwell_fdtd_soft_source(maxwell_fdtd_grid_t *grid,
    int ix, int iy, int iz, char component, double amplitude,
    double frequency, char waveform);

/**
 * @brief Apply absorbing boundary conditions (first-order Mur ABC)
 *
 * Mur's first-order absorbing boundary condition on the specified face.
 *
 * @param grid  FDTD grid
 * @param face  'x'-/'x'+, 'y'-/'y'+, 'z'-/'z'+
 */
maxwell_error_t maxwell_fdtd_abc_mur(maxwell_fdtd_grid_t *grid, char face,
    char sign);

/**
 * @brief Compute total EM energy in the FDTD grid
 *
 * U = ? (? ?|E|? + ? ?|H|?) ? ?x?y?z
 */
double maxwell_fdtd_total_energy(maxwell_fdtd_grid_t *grid);

/**
 * @brief Extract field at a specific point from the FDTD grid
 */
maxwell_field_t maxwell_fdtd_get_field_at(maxwell_fdtd_grid_t *grid,
    int ix, int iy, int iz);

/* ============================================================================
 * L5: Analytical Solutions for Canonical Sources
 * ============================================================================ */

/**
 * @brief Compute E and H fields of a Hertzian dipole (infinitesimal)
 *
 * Complete fields in spherical coordinates (r, ?, ?) for a z-directed
 * Hertzian dipole of length l carrying current I at frequency f.
 *
 * Near-field terms (~1/r?, ~1/r?) dominate for kr ? 1.
 * Far-field terms (~1/r) dominate for kr ? 1.
 *
 * E_r   = ???I?l?cos?/(2?) ? (1/r? - j/(kr?)) ? e^{-jkr}
 * E_?   = j???k?I?l?sin?/(4?) ? (1/r + 1/(jkr?) - 1/(k?r?)) ? e^{-jkr}
 * H_?   = j?k?I?l?sin?/(4?) ? (1/r + 1/(jkr?)) ? e^{-jkr}
 *
 * Reference: Balanis, Antenna Theory (2016), Ch.4
 *
 * @param dipole  Dipole parameters
 * @param r       Observation point (Cartesian ? converted to spherical internally)
 * @param[out] E  Electric field phasor at r
 * @param[out] H  Magnetic field phasor at r
 */
maxwell_error_t maxwell_hertzian_dipole_field(maxwell_hertzian_dipole_t *dipole,
    maxwell_vec3_t r, maxwell_cvec3_t *E, maxwell_cvec3_t *H);

/**
 * @brief Compute far-field radiation pattern of a Hertzian dipole
 *
 * Far-field approximation (kr ? 1):
 *   E_? ? j???k?I?l?sin?/(4?r) ? e^{-jkr}
 *   H_? ? E_? / ??
 *   E_r ? 0
 *
 * Time-average power density: S_r = ?|E_?|?/?? = ???(kI?l?sin?/(4?r))?
 */
maxwell_error_t maxwell_hertzian_dipole_far_field(maxwell_hertzian_dipole_t *dipole,
    maxwell_vec3_t r, maxwell_cvec3_t *E, maxwell_cvec3_t *H);

/**
 * @brief Compute radiation resistance of a Hertzian dipole
 *
 * R_rad = 80?? (l/?)? [?]
 *
 * For a half-wave dipole (l = ?/2): R_rad ? 73 ?
 */
double maxwell_hertzian_dipole_radiation_resistance(maxwell_hertzian_dipole_t *dipole);

/**
 * @brief Compute directivity of a Hertzian dipole
 *
 * D? = 1.5 = 1.76 dBi (for any infinitesimal dipole)
 */
double maxwell_hertzian_dipole_directivity(void);

/**
 * @brief Compute total radiated power of a Hertzian dipole
 *
 * P_rad = ?|I|??R_rad = ?????|I?l/?|?/3 [W]
 */
double maxwell_hertzian_dipole_radiated_power(maxwell_hertzian_dipole_t *dipole);

/* ============================================================================
 * L6: Rectangular Waveguide Mode Solver
 * ============================================================================ */

/**
 * @brief Analyze TE_mn mode in a rectangular waveguide
 *
 * For TE_mn modes (E_z = 0):
 *   k_c = ?((m?/a)? + (n?/b)?)
 *   f_c = k_c?c / (2??(?_r??_r))
 *   ? = ?(k? - k_c?)  for f > f_c
 *
 * Mode indices: m = 0,1,2,... and n = 0,1,2,... (but not both zero for TE)
 * Dominant TE?? mode has the lowest cutoff frequency (assuming a > b).
 *
 * @param wg  Waveguide descriptor (a, b, fill must be set)
 * @param m,n  Mode indices
 * @return MAXWELL_OK on success
 */
maxwell_error_t maxwell_rect_waveguide_te_mode(maxwell_rect_waveguide_t *wg,
    int m, int n);

/**
 * @brief Analyze TM_mn mode in a rectangular waveguide
 *
 * For TM_mn modes (H_z = 0):
 * Same cutoff condition, but m ? 1 and n ? 1 (no TM_m0 or TM_0n modes).
 */
maxwell_error_t maxwell_rect_waveguide_tm_mode(maxwell_rect_waveguide_t *wg,
    int m, int n);

/**
 * @brief Compute cutoff frequency for rectangular waveguide TE/TM_mn
 *
 * f_c_mn = (c/(2?(?_r??_r))) ? ?((m/a)? + (n/b)?)
 */
double maxwell_rect_waveguide_cutoff_freq(double a, double b, int m, int n,
    maxwell_material_t fill);

/**
 * @brief Compute wave impedance for TE mode
 *
 * Z_TE = ? / ?(1 - (f_c/f)?)
 *
 * Note: Z_TE > ?; Z_TE ? ? as f ? f_c (waveguide becomes a short circuit at cutoff)
 */
double maxwell_rect_waveguide_impedance_te(double eta, double fc, double f);

/**
 * @brief Compute wave impedance for TM mode
 *
 * Z_TM = ? ? ?(1 - (f_c/f)?)
 *
 * Note: Z_TM < ?; Z_TM ? 0 as f ? f_c
 */
double maxwell_rect_waveguide_impedance_tm(double eta, double fc, double f);

/**
 * @brief Compute guide wavelength ?_g
 *
 * ?_g = ? / ?(1 - (f_c/f)?) > ?
 */
double maxwell_rect_waveguide_guide_wavelength(double lambda, double fc, double f);

/**
 * @brief Compute conductor attenuation for TE?? mode
 *
 * ?_c = (R_s/(a?b?k?)) ? (2b?? + a?k???) [Np/m]
 *
 * Where R_s = ?(?f?/?) is the surface resistance of the walls.
 */
double maxwell_rect_waveguide_conductor_loss(double a, double b,
    double f, double fc, double sigma_cond, maxwell_material_t fill);

/* ============================================================================
 * L6: Coaxial Transmission Line Solver
 * ============================================================================ */

/**
 * @brief Compute characteristic impedance of a coaxial line
 *
 * Z? = (?/(2?)) ? ln(b/a) = (60/??_r) ? ln(b/a) [?]
 *
 * @param a  Inner conductor radius [m]
 * @param b  Outer conductor radius [m]
 * @param mat  Dielectric fill material
 * @return Z? [?]
 */
double maxwell_coax_impedance(double a, double b, maxwell_material_t mat);

/**
 * @brief Compute capacitance per unit length of coaxial line
 *
 * C' = 2?? / ln(b/a) [F/m]
 */
double maxwell_coax_capacitance_per_m(double a, double b, maxwell_material_t mat);

/**
 * @brief Compute inductance per unit length of coaxial line
 *
 * L' = (?/(2?)) ? ln(b/a) [H/m]
 */
double maxwell_coax_inductance_per_m(double a, double b, maxwell_material_t mat);

/**
 * @brief Compute cutoff frequency for higher-order modes in coaxial line
 *
 * First higher-order mode (TE??): f_c ? c / (?(a+b)??_r)
 * Above this frequency, the TEM approximation breaks down.
 */
double maxwell_coax_cutoff_freq(double a, double b, maxwell_material_t mat);

/* ============================================================================
 * L6: Microstrip Transmission Line (Quasi-TEM)
 * ============================================================================ */

/**
 * @brief Compute characteristic impedance of a microstrip line
 *
 * Wheeler's formula (narrow strip, w/h < 1):
 *   Z? = (?/(2??2(?_r+1))) ? ln(8h/w + w/(4h))
 *
 * Wheeler's formula (wide strip, w/h > 1):
 *   Z? = ?/(??_eff ? (w/h + 1.393 + 0.667?ln(w/h + 1.444)))
 *
 * @param w  Strip width [m]
 * @param h  Substrate height [m]
 * @param mat  Substrate material
 * @return Z? [?]
 */
double maxwell_microstrip_impedance(double w, double h, maxwell_material_t mat);

/**
 * @brief Compute effective dielectric constant for microstrip
 *
 * ?_eff = (?_r+1)/2 + (?_r-1)/2 ? 1/?(1+12h/w)
 */
double maxwell_microstrip_effective_epsilon(double w, double h, double epsilon_r);

/* ============================================================================
 * L5: S-Parameter Computation (2-port network)
 * ============================================================================ */

/**
 * @brief Convert 2-port impedance matrix to S-parameters
 *
 * S = (Z - Z?I)(Z + Z?I)??
 *
 * For a 2-port:
 *   S?? = ((Z??-Z?)(Z??+Z?) - Z??Z??) / ?
 *   S?? = 2Z??Z? / ?
 *   S?? = 2Z??Z? / ?
 *   S?? = ((Z??+Z?)(Z??-Z?) - Z??Z??) / ?
 *
 * where ? = (Z??+Z?)(Z??+Z?) - Z??Z??
 */
maxwell_error_t maxwell_z_to_s_params(double complex z11, double complex z12,
    double complex z21, double complex z22, double z0,
    double complex *s11, double complex *s12,
    double complex *s21, double complex *s22);

/**
 * @brief Convert S-parameters to power ratios (dB)
 *
 * Return loss: RL = -20?log??|S??| [dB]
 * Insertion loss: IL = -20?log??|S??| [dB]
 * Isolation: ISO = -20?log??|S??| [dB]
 */
void maxwell_s_to_db(double complex s11, double complex s21,
    double complex s12, double complex s22,
    double *rl_db, double *il_db, double *iso_db);

#ifdef __cplusplus
}
#endif

#endif /* MAXWELL_SOLVER_H */
