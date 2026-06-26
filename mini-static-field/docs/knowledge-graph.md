# Knowledge Graph — mini-static-field

## L1: Definitions

| # | Definition | C Type / Lean Structure | Status |
|---|-----------|------------------------|--------|
| 1.1 | Electric Field E [V/m] | `ElectricField` in field_types.h | Complete |
| 1.2 | Electric Flux Density D [C/m²] | `ElectricFluxDensity` in field_types.h | Complete |
| 1.3 | Magnetic Flux Density B [T] | `MagneticFluxDensity` in field_types.h | Complete |
| 1.4 | Magnetic Field Intensity H [A/m] | `MagneticFieldIntensity` in field_types.h | Complete |
| 1.5 | Electric Potential V [V] | `ElectricPotential` in field_types.h | Complete |
| 1.6 | Magnetic Vector Potential A [Wb/m] | `VectorPotential` in field_types.h | Complete |
| 1.7 | Point Charge q [C] | `PointCharge` in field_types.h, Lean | Complete |
| 1.8 | Charge Density ρ [C/m³] | `ChargeDistribution` in field_types.h | Complete |
| 1.9 | Surface Charge Density σ [C/m²] | `SurfaceCharge` in field_types.h | Complete |
| 1.10 | Line Charge Density λ [C/m] | `LineCharge` in field_types.h | Complete |
| 1.11 | Current Density J [A/m²] | `CurrentDistribution` in field_types.h | Complete |
| 1.12 | Current Element I·dℓ | `CurrentElement` in field_types.h | Complete |
| 1.13 | Electric Dipole Moment p [C·m] | `ElectricDipole` in field_types.h, Lean | Complete |
| 1.14 | Magnetic Dipole Moment m [A·m²] | `CircularLoop` magnetic_dipole_moment() | Complete |
| 1.15 | Permittivity ε [F/m] | EPSILON_0, epsilon_r in `DielectricMaterial` | Complete |
| 1.16 | Permeability μ [H/m] | MU_0, mu_r in `MagneticMaterial` | Complete |
| 1.17 | Capacitance C [F] | `Capacitor` in field_types.h | Complete |
| 1.18 | Inductance L [H] | `Inductor` in field_types.h | Complete |
| 1.19 | Polarization P, Magnetization M | `DielectricMaterial.chi_e`, `MagneticMaterial.chi_m` | Complete |
| 1.20 | Multipole Moments | `MultipoleMoments`, `MagneticMultipole` | Complete |
| 1.21 | 3D Vector Operations | Vec3, vec3_add/sub/dot/cross/unit | Complete |
| 1.22 | Coordinate Systems (Cart, Sph, Cyl) | `Vec3`, `SphVec3`, `CylVec3` with transforms | Complete |

## L2: Core Concepts

| # | Concept | Implementation | Status |
|---|---------|---------------|--------|
| 2.1 | Superposition Principle | `coulomb_field_multi()`, `coulomb_potential_multi()` | Complete |
| 2.2 | Method of Images (Plane) | `method_of_images_plane()` | Complete |
| 2.3 | Method of Images (Sphere) | `method_of_images_sphere()` | Complete |
| 2.4 | Boundary Conditions (Dirichlet) | `bvp_set_dirichlet_boundary()` | Complete |
| 2.5 | Field Lines / Equipotential Surfaces | `bvp_compute_electric_field()` | Complete |
| 2.6 | Uniqueness Theorem | `uniqueness_verify()` | Complete |
| 2.7 | Mean Value Theorem | `mean_value_theorem_check()` | Complete |
| 2.8 | Electrostatic Shielding | method_of_images (Faraday cage principle) | Complete |
| 2.9 | Magnetic Circuit Concept | Solenoid/toroid/coax inductance | Complete |
| 2.10 | Reciprocity Theorem | `reciprocity_theorem_check()` | Complete |
| 2.11 | Energy in Static Fields | `electrostatic_energy_*`, `magnetic_energy_*` | Complete |
| 2.12 | Force and Torque in Fields | `coulomb_force()`, dipole_torque/energy | Complete |

## L3: Mathematical Structures

| # | Structure | Implementation | Status |
|---|-----------|---------------|--------|
| 3.1 | Poisson's Equation ∇²V = -ρ/ε₀ | `bvp_solve_poisson_sor()` | Complete |
| 3.2 | Laplace's Equation ∇²V = 0 | `bvp_solve_sor()`, separation of variables | Complete |
| 3.3 | Green's Function G(r,r') | `green_function_3d_free()`, Dirichlet, Neumann | Complete |
| 3.4 | Separation of Variables (Cartesian) | `bvp_laplace_rectangular_2d()` | Complete |
| 3.5 | Separation of Variables (Cylindrical) | `bvp_laplace_cylindrical_symmetric()` | Complete |
| 3.6 | Separation of Variables (Spherical) | `bvp_laplace_spherical_symmetric()` | Complete |
| 3.7 | Multipole Expansion | `multipole_compute_electrostatic()`, `.potential/.field` | Complete |
| 3.8 | Legendre Polynomials P_ℓ(x) | `legendre_P()`, `legendre_P_assoc()` | Complete |
| 3.9 | Spherical Harmonics Y_{ℓm} | `spherical_harmonic_real()` | Complete |
| 3.10 | Bessel Functions J₀, J₁, Y₀ | `bessel_J0()`, `bessel_J1()`, `bessel_Y0()` | Complete |
| 3.11 | Gradient, Divergence, Curl | `scalar_field_gradient_2d()`, `vector_field_divergence_2d()` | Complete |
| 3.12 | Eigenfunction Expansion | `laplacian_eigenvalues_2d()`, `laplacian_eigenfunction_2d()` | Complete |
| 3.13 | Dirac Delta / Point Source | Point charge as delta source in Coulomb | Complete |
| 3.14 | Fourier Sine Series | `fourier_sine_coefficients()` | Complete |

## L4: Fundamental Laws

| # | Law | Formula | Verification | Status |
|---|-----|---------|-------------|--------|
| 4.1 | Coulomb's Law | F = k·q₁·q₂/r² | `coulomb_field_point()`, test_coulomb_law | Complete |
| 4.2 | Gauss's Law (Electric) | ∮ D·dS = Q_enc | `gauss_law_check_sphere()` | Complete |
| 4.3 | Gauss's Law (Magnetic) | ∮ B·dS = 0 | Stated in Lean, test_magnetic_dipole | Complete |
| 4.4 | Ampère's Law | ∮ H·dℓ = I_enc | `ampere_law_check_wire()` | Complete |
| 4.5 | Biot-Savart Law | dB = (μ₀/4π)·Idℓ×r̂/r² | `biot_savart_element/wire/loop()` | Complete |
| 4.6 | Lorentz Force | F = q(E + v×B) | `lorentz_force()` | Complete |
| 4.7 | Uniqueness Theorem | ∇²V=0 + BC → unique V | `uniqueness_verify()` | Complete |
| 4.8 | Reciprocity Theorem | ∫ρ₁V₂ = ∫ρ₂V₁ | `reciprocity_theorem_check()` | Complete |
| 4.9 | Mean Value Theorem | V(center) = avg(V on sphere) | `mean_value_theorem_check()` | Complete |
| 4.10 | Superposition Principle | E = ΣE_i | `coulomb_field_multi()` | Complete |

## L5: Algorithms / Methods

| # | Algorithm | Complexity | Implementation | Status |
|---|-----------|-----------|---------------|--------|
| 5.1 | Jacobi Iteration (FDM) | O(N²) per iter | `bvp_jacobi_step()` | Complete |
| 5.2 | Gauss-Seidel Iteration | O(N²) per iter | `bvp_gauss_seidel_step()` | Complete |
| 5.3 | Successive Over-Relaxation (SOR) | O(N²) per iter | `bvp_solve_sor()` | Complete |
| 5.4 | Finite Element Method (2D) | O(N²) assembly | `fem_element_stiffness()`, `fem_assemble_stiffness_csr()` | Complete |
| 5.5 | Method of Moments (MoM) | O(N³) solve | `mom_capacitance_solve()` | Complete |
| 5.6 | Conjugate Gradient | O(N²) per iter | `conjugate_gradient_solve()` | Complete |
| 5.7 | Method of Images | O(1) per point | `method_of_images_plane/sphere()` | Complete |
| 5.8 | Multipole Computation | O(N·ℓ²) | `multipole_compute_electrostatic()` | Complete |
| 5.9 | Multipole Translation (M2M) | O(ℓ²) | `multipole_translate()` | Complete |
| 5.10 | Direct N-body Summation | O(M·N) | `direct_nbody_field/potential()` | Complete |
| 5.11 | Green's Function Convolution | O(N²) | `green_convolution_3d()` | Complete |
| 5.12 | Richardson Error Estimation | O(N) | `error_estimate_richardson()` | Complete |

## L6: Canonical Problems

| # | Problem | Solution | Status |
|---|---------|----------|--------|
| 6.1 | Point Charge Field | `coulomb_field_point()` | Complete |
| 6.2 | Electric Dipole Field | `dipole_field/potential()` | Complete |
| 6.3 | Point Charge + Grounded Plane | `method_of_images_plane()` | Complete |
| 6.4 | Point Charge + Grounded Sphere | `method_of_images_sphere()` | Complete |
| 6.5 | Parallel-Plate Capacitor | `capacitance_parallel_plate*()` | Complete |
| 6.6 | Coaxial Capacitor | `capacitance_coaxial()` | Complete |
| 6.7 | Spherical Capacitor | `capacitance_spherical()` | Complete |
| 6.8 | Isolated Sphere Capacitance | `capacitance_isolated_sphere()` | Complete |
| 6.9 | Sphere in Uniform E-Field | `sphere_in_uniform_field_*()` | Complete |
| 6.10 | Dielectric Sphere in E-Field | `dielectric_sphere_field_factor()` | Complete |
| 6.11 | Infinite Straight Wire (B) | `biot_savart_wire()`, `H_infinite_wire()` | Complete |
| 6.12 | Circular Current Loop | `biot_savart_loop_axis/full()` | Complete |
| 6.13 | Ideal Solenoid | `B_solenoid_ideal()`, `inductance_solenoid()` | Complete |
| 6.14 | Toroidal Coil | `B_toroid()`, `inductance_toroid()` | Complete |
| 6.15 | Coaxial Cable Inductance | `inductance_coaxial_per_meter()` | Complete |
| 6.16 | Mutual Inductance (Coaxial Loops) | `mutual_inductance_coaxial_loops()` | Complete |
| 6.17 | Dipole-Dipole Interaction | `dipole_dipole_interaction_energy/force()` | Complete |

## L7: Applications

| # | Application | Implementation | Keywords | Status |
|---|-------------|---------------|----------|--------|
| 7.1 | Capacitor Design (IEC 61071) | capacitor_analysis.c example | HV insulation, supplier | Complete |
| 7.2 | Coaxial Cable Parameters (MIL-DTL-17) | coaxial_cable.c example | ISO, RF design | Complete |
| 7.3 | Electromagnet / Solenoid Design | solenoid_field.c example | Tesla, maglev, DC motor | Complete |
| 7.4 | Capacitance Extraction (MoM) | `mom_capacitance_solve()` | NASA, Boeing | Complete |

## L8: Advanced Topics

| # | Topic | Implementation | Keywords | Status |
|---|-------|---------------|----------|--------|
| 8.1 | Monte Carlo Capacitance | `monte_carlo_capacitance()` | Monte Carlo, stochastic | Complete |
| 8.2 | Adaptive Mesh Refinement | `adaptive_refine_2d()`, `error_estimate_richardson()` | adaptive, Lyapunov | Complete |
| 8.3 | Multipole Translation (FMM) | `multipole_translate()` | fast multipole, balanced tree | Complete |

## L9: Research Frontiers

| # | Topic | Status |
|---|-------|--------|
| 9.1 | Nano-scale Electrostatics | Partial (documented in Lean) |
| 9.2 | MEMS Electrostatic Actuators | Partial (documented) |
| 9.3 | Quantum Capacitance (Coulomb Blockade) | Partial (documented) |
