/**
 * fem_postprocess.h - Field Postprocessing and S-Parameter Extraction
 *
 * Computes field values at arbitrary points, extracts S-parameters
 * from FEM solutions, and evaluates energy quantities and far-field
 * radiation patterns.
 *
 * Level: L6 (Canonical Problems) + L7 (Applications)
 *   - S-parameter extraction from waveguide port fields
 *   - Far-field computation via equivalence principle
 *   - Energy and quality factor (Q) computation
 *   - Error estimation via Zienkiewicz-Zhu recovery
 *
 * Reference: Jin, "FEM in EM", Ch.10 "Postprocessing"
 *            Balanis, "Antenna Theory", 4e, Ch.12
 *            Zienkiewicz & Zhu, "Superconvergent patch recovery",
 *              Int. J. Numer. Meth. Eng. 1992
 *
 * Course alignment:
 *   - MIT 6.630: S-parameter extraction
 *   - Stanford EE359: antenna post-processing
 *   - Georgia Tech ECE 6350: radar cross section computation
 */

#ifndef FEM_POSTPROCESS_H
#define FEM_POSTPROCESS_H

#include "fem_mesh.h"
#include "fem_assembly.h"

/* ---------- S-Parameter Structure ---------- */
/** Complex number representation for frequency-domain quantities. */
typedef struct {
    double re;
    double im;
} FemComplex;

/** S-parameter matrix for an N-port device.
 *  S[i][j] = wave exiting port i / wave incident on port j.
 */
typedef struct {
    int        n_ports;
    FemComplex **S;       /**< n_ports x n_ports, S[row][col] */
} FemSParams;

/** Allocate S-parameter matrix.
 *  @param n_ports  number of ports
 *  @return allocated S-param structure, or NULL
 */
FemSParams* fem_sparams_create(int n_ports);

/** Deallocate S-parameter matrix.
 *  @param S  structure to free
 */
void fem_sparams_destroy(FemSParams *S);

/**
 * Extract S-parameters from a 2-port waveguide FEM solution.
 *
 * For a waveguide junction, the transverse field at port p is:
 *   E_t(x,y) = (a_p + b_p) * e_p(x,y)
 *   H_t(x,y) = (a_p - b_p) * e_p(x,y) * Y_p
 * where e_p is the port mode pattern, Y_p is the wave admittance.
 *
 * S11 = b1/a1|a2=0, S21 = b2/a1|a2=0.
 *
 * @param S_matrix    output S-parameter matrix
 * @param mesh        FEM mesh
 * @param solution    FEM solution vector (nodal values)
 * @param port_faces1 face indices for port 1 (length n_faces1)
 * @param n_faces1    number of faces for port 1
 * @param port_faces2 face indices for port 2
 * @param n_faces2    number of faces for port 2
 * @param k0          free-space wavenumber
 * @return 0 on success
 *
 * Reference: Jin, FEM in EM, Sec 10.2 "S-Parameter Extraction"
 */
int fem_extract_sparams_2port(FemSParams *S_matrix,
                               const FemMesh *mesh,
                               const double *solution,
                               const int *port_faces1, int n_faces1,
                               const int *port_faces2, int n_faces2,
                               double k0);

/** Evaluate the FEM solution at an arbitrary point (x, y) within the domain.
 *  Finds the element containing the point and interpolates using shape functions.
 *
 *  @param mesh      FEM mesh
 *  @param solution  FEM solution vector (nodal values)
 *  @param x,y       evaluation point
 *  @param value     output interpolated value
 *  @return 0 on success, -1 if point is outside all elements
 */
int fem_evaluate_field(const FemMesh *mesh, const double *solution,
                        double x, double y, double *value);

/** Evaluate the gradient of the FEM solution at (x, y).
 *  @param mesh      FEM mesh
 *  @param solution  FEM solution vector
 *  @param x,y       evaluation point
 *  @param grad_x    output dE/dx
 *  @param grad_y    output dE/dy
 *  @return 0 on success, -1 if outside domain
 */
int fem_evaluate_gradient(const FemMesh *mesh, const double *solution,
                           double x, double y, double *grad_x, double *grad_y);

/**
 * Compute the total electric energy stored in the computational domain.
 *
 * For 2D TM_z scalar formulation (E_z component):
 *   W_e = (1/2) * ε0 * ∫_Ω ε_r * |E_z|² dΩ
 *
 * @param mesh      FEM mesh
 * @param solution  FEM solution vector
 * @param frequency frequency [Hz] (for ε0 calculation; use 1.0 for wavenumber domain)
 * @return total electric energy [J/m for 2D, J for 3D]
 */
double fem_compute_electric_energy(const FemMesh *mesh,
                                    const double *solution, double frequency);

/**
 * Compute the total magnetic energy:
 *   W_m = (1/2) * μ0 * ∫_Ω (1/μ_r) * |H|² dΩ
 *
 * For 2D TM_z: H_x = -(1/(j*ω*μ0)) * ∂E_z/∂y
 *               H_y =  (1/(j*ω*μ0)) * ∂E_z/∂x
 *
 * @param mesh      FEM mesh
 * @param solution  FEM solution vector
 * @param k0        free-space wavenumber
 * @return total magnetic energy
 */
double fem_compute_magnetic_energy(const FemMesh *mesh,
                                    const double *solution, double k0);

/**
 * Compute the quality factor Q from FEM eigenmode solution.
 *
 * For a lossy cavity:
 *   Q = ω0 * (W_e + W_m) / P_loss
 * where P_loss includes dielectric and conductor losses.
 *
 * For lossless cavities, the ratio can be estimated from bandwidth:
 *   Q = f0 / Δf
 *
 * @param mesh      FEM mesh
 * @param solution  eigenvector (field pattern)
 * @param f0        resonant frequency [Hz]
 * @param sigma     conductivity for loss calculation
 * @return quality factor
 *
 * Reference: Jackson, "Classical Electrodynamics", 3e, Sec 8.6
 */
double fem_compute_q_factor(const FemMesh *mesh, const double *solution,
                             double f0, double sigma);

/**
 * Compute the far-field radiation pattern from the near-field FEM solution
 * using the surface equivalence principle (Huygens' principle).
 *
 * Given the near-field E_z on a closed surface S surrounding the radiator,
 * the far-field at angle phi is:
 *   E_ff(phi) ∝ ∫_S [E_z * ∂G/∂n - G * ∂E_z/∂n] dS
 * where G = H_0^(2)(k0*R) / (4j) is the 2D Green's function.
 *
 * Far-field approximation for large R:
 *   E_ff(phi) ≈ sqrt(2/(π*k0*R)) * e^{-j*(k0*R - π/4)} * P(phi)
 * where P(phi) is the radiation pattern.
 *
 * @param mesh      FEM mesh
 * @param solution  near-field FEM solution
 * @param k0        free-space wavenumber
 * @param R         far-field observation radius
 * @param n_angles  number of observation angles
 * @param phi       array of observation angles [rad] (length n_angles)
 * @param E_ff_re   output: real part of far-field (length n_angles)
 * @param E_ff_im   output: imaginary part of far-field (length n_angles)
 *
 * Reference: Balanis, "Antenna Theory", 4e, Eq. 12-43
 *            Jin, FEM in EM, Sec 10.3 "Far-Field Computation"
 */
void fem_far_field_pattern_2d(const FemMesh *mesh, const double *solution,
                               double k0, double R,
                               int n_angles, const double *phi,
                               double *E_ff_re, double *E_ff_im);

/**
 * Compute the radar cross section (RCS) of a 2D scatterer.
 * For TM_z polarization on a PEC cylinder:
 *   σ_2D(phi) = lim_{ρ→∞} 2πρ * |E_z^s(ρ,φ)|² / |E_z^i|²
 * where E_z^s is the scattered field and E_z^i is the incident field.
 *
 * @param mesh        FEM mesh
 * @param solution    total field solution
 * @param k0          wavenumber
 * @param n_angles    number of observation angles
 * @param phi         observation angles [rad]
 * @param rcs         output RCS values [m] (length n_angles)
 */
void fem_compute_rcs_2d(const FemMesh *mesh, const double *solution,
                         double k0, int n_angles, const double *phi,
                         double *rcs);

/**
 * Zienkiewicz-Zhu error estimator for adaptive mesh refinement.
 *
 * The ZZ estimator computes the difference between the raw FEM gradient
 * and a recovered (smoothed) gradient at nodal points:
 *   η_e² = ∫_Ωe |∇u* - ∇u|² dΩ
 *
 * where ∇u* is the Superconvergent Patch Recovery (SPR) gradient.
 *
 * @param mesh       FEM mesh
 * @param solution   FEM solution vector
 * @param error_per_elem  output error indicator per element (length n_elem)
 *
 * Reference: Zienkiewicz & Zhu, IJNME 1992
 */
void fem_error_estimator_zz(const FemMesh *mesh, const double *solution,
                             double *error_per_elem);

#endif /* FEM_POSTPROCESS_H */