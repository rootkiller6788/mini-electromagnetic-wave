# mini-maxwell-equation

**Maxwell's Equations -- EM Field Theory, Wave Propagation, and Numerical Solvers**

Complete implementation of James Clerk Maxwell's electromagnetic theory.

---

## Module Status: COMPLETE

- **L1 Definitions**: Complete (18+ struct types, 10 enum types, 8 physical constants)
- **L2 Core Concepts**: Complete (vector calculus, constitutive relations, complex phasors)
- **L3 Math Structures**: Complete (3D vector algebra, discrete differential operators, coordinate transforms)
- **L4 Fundamental Laws**: Complete (4 Maxwell equations, Poynting theorem, Snell law, BCs, Friis equation)
- **L5 Algorithms/Methods**: Complete (FDTD Yee, plane waves, polarization analysis, S-params, Hertzian dipole)
- **L6 Canonical Problems**: Complete (plane waves, Fresnel, waveguide modes, coax/microstrip, cavities)
- **L7 Applications**: Complete (3+: link budget, ionospheric propagation, radar cross section)
- **L8 Advanced Topics**: Complete (5+: Debye/Lorentz/Drude dispersive models, Stix, Faraday rotation, GVD)
- **L9 Research Frontiers**: Partial (documented: computational EM, nanophotonics, 6G RIS)

**Line count**: include/ (~1580) + src/ (~2050) = **~3630 lines** (minimum 3000)

---

## Quick Start

    make          # Build library, tests, and all examples
    make test     # Run comprehensive test suite (40+ tests)
    make examples # Build all 3 examples
    ./build/ex1_plane_wave    # Plane wave propagation and polarization
    ./build/ex2_waveguide     # Rectangular waveguide mode analysis
    ./build/ex3_antenna       # Dipole radiation and link budget
    make clean    # Remove build artifacts

---

## Core Definitions (L1)

| Type | Description |
|------|-------------|
| maxwell_vec3_t | 3D real vector (x, y, z) |
| maxwell_cvec3_t | 3D complex vector (phasor) |
| maxwell_material_t | Isotropic material: epsilon, mu, sigma |
| maxwell_field_t | Complete EM field at a point (E, D, B, H, J, rho) |
| maxwell_plane_wave_t | Uniform plane wave descriptor |
| maxwell_fdtd_grid_t | 3D FDTD Yee grid |
| maxwell_rect_waveguide_t | Rectangular waveguide parameters |
| maxwell_fresnel_t | Fresnel reflection/transmission coefficients |
| maxwell_poynting_t | Poynting vector and energy densities |
| maxwell_hertzian_dipole_t | Hertzian dipole antenna parameters |
| maxwell_sparams_t | S-parameter matrix |
| maxwell_dispersive_mat_t | Dispersive material (Debye/Lorentz/Drude) |

## Core Theorems (L4)

| Theorem | Formula | Implementation |
|---------|---------|---------------|
| Gauss (Electric) | div D = rho | maxwell_divergence() |
| Gauss (Magnetic) | div B = 0 | maxwell_verify_div_curl_zero() |
| Faraday | curl E = -dB/dt | maxwell_curl(), maxwell_fdtd_update_H() |
| Ampere-Maxwell | curl H = J + dD/dt | maxwell_fdtd_update_E() |
| Poynting | du/dt + div S = -J.E | maxwell_poynting_instant() |
| Wave Equation | laplacian E = mu*eps*d^2E/dt^2 | maxwell_laplacian_vector() |
| Snell | n1*sin(theta_i) = n2*sin(theta_t) | maxwell_fresnel_coefficients() |
| Fresnel | Gamma = (eta2-eta1)/(eta2+eta1) | maxwell_normal_reflection_coefficient() |
| Friis | P_r = P_t*G_t*G_r*(lambda/(4*pi*R))^2 | maxwell_friis_received_power() |
| Coulomb | E = q/(4*pi*eps*r^2) * r_hat | maxwell_point_charge_E() |
| Biot-Savart | B = (mu*I/(2*pi*rho)) * phi_hat | maxwell_infinite_wire_B() |

## Core Algorithms (L5)

| Algorithm | Function | Description |
|-----------|----------|-------------|
| Yee FDTD | maxwell_fdtd_step() | 3D explicit time-domain EM solver (Yee 1966) |
| Plane Wave | maxwell_plane_wave_create() | Uniform plane wave in arbitrary medium |
| Polarization | maxwell_determine_polarization() | Linear/Circular/Elliptical detection |
| Fresnel | maxwell_fresnel_coefficients() | TE/TM reflection/transmission |
| S-Parameters | maxwell_z_to_s_params() | 2-port Z-to-S conversion |
| Hertzian Dipole | maxwell_hertzian_dipole_field() | Complete near+far field |
| Waveguide Mode | maxwell_rect_waveguide_te_mode() | TE_mn cutoff and propagation |
| Debye | maxwell_permittivity_debye() | Relaxation model |
| Drude | maxwell_permittivity_drude() | Free-electron model |
| Stix | maxwell_stix_parameters() | Magnetized plasma |

## Classic Problems (L6)

1. **Plane Wave Propagation** (ex1): Linear/circular polarization, power density, field calculation
2. **Rectangular Waveguide** (ex2): WR-90 mode analysis, cutoff frequencies, wave impedance
3. **Antenna Radiation** (ex3): Hertzian dipole pattern, Friis link budget, ionospheric propagation

## Nine-School Curriculum Mapping

| School | Course | Relevance |
|--------|--------|-----------|
| MIT | 6.630 EM Waves | Maxwell equations, plane waves, waveguides |
| Stanford | EE247 Optical | Complex permittivity, dispersive media |
| Berkeley | EE117 EM | Vector calculus, boundary value problems |
| Illinois | ECE 451 EM | General EM field theory |
| Michigan | EECS 411 Microwave | Waveguides, S-parameters, transmission lines |
| Georgia Tech | ECE 6350 EM | Computational EM, FDTD |
| TU Munich | High-Frequency Eng | Microwave engineering, antennas |
| ETH | 227-0455 EM | Precise numerical methods |
| Tsinghua | EM Fields | Comprehensive EM foundations |

## Key References

- Maxwell, "A Dynamical Theory of the Electromagnetic Field" (1865)
- Yee, "Numerical Solution of Initial Boundary Value Problems..." IEEE TAP (1966)
- Ulaby & Ravaioli, *Fundamentals of Applied Electromagnetics* (2015)
- Balanis, *Advanced Engineering Electromagnetics* (2012)
- Balanis, *Antenna Theory: Analysis and Design* (2016)
- Pozar, *Microwave Engineering* (2012)
- Jackson, *Classical Electrodynamics* (1999)
- Taflove & Hagness, *Computational Electrodynamics: FDTD* (2005)
