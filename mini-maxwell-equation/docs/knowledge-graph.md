# Knowledge Graph -- mini-maxwell-equation
## L1-L9 Knowledge Coverage Map

### L1: Definitions (Complete)
- maxwell_vec3_t: 3D real vector
- maxwell_cvec3_t: 3D complex phasor vector
- maxwell_material_t: Isotropic material (epsilon, mu, sigma)
- maxwell_dispersive_mat_t: Dispersive material (Debye, Lorentz, Drude)
- maxwell_field_t: Complete EM field state (E, D, B, H, J, rho)
- maxwell_field_phasor_t: Time-harmonic field phasors
- maxwell_plane_wave_t: Uniform plane wave descriptor
- maxwell_fdtd_grid_t: 3D FDTD Yee grid
- maxwell_rect_waveguide_t: Rectangular waveguide
- maxwell_fresnel_t: Fresnel coefficients
- maxwell_poynting_t: Poynting vector and energy
- maxwell_hertzian_dipole_t: Hertzian dipole antenna
- maxwell_sparams_t: S-parameter matrix
- maxwell_radiation_pattern_t: Far-field radiation pattern
- maxwell_reflection_t: Reflection/transmission result
- maxwell_static_solution_t: Static field solution
- maxwell_residual_t: Maxwell equation residuals
- 8 physical constants (c0, eps0, mu0, eta0, h, e, m_e, k_B)
- 10 enum types (coordinate system, field type, equation IDs, BC types, etc.)

### L2: Core Concepts (Complete)
- Real 3D vector arithmetic (add, sub, scale, dot, cross, norm, unit)
- Complex 3D vector operations (add, scale, dot, hdot, cross, norm)
- Angle computation between vectors
- Vector triple product (BAC-CAB rule)
- Scalar triple product (volume of parallelepiped)
- Discrete gradient operator on 3D grid
- Discrete divergence operator
- Discrete curl operator
- Discrete Laplacian (scalar and vector)
- Constitutive relations (D=eps*E, B=mu*H, J=sigma*E)
- Displacement current (J_d = j*w*eps*E)
- Wave impedance concept
- Material initialization and free space

### L3: Mathematical Structures (Complete)
- 3D flat array indexing for grid storage
- Central difference approximations (2nd order)
- Vector calculus identity verification (curl grad = 0, div curl = 0, curl-curl)
- Integral form approximations (Gauss flux, Stokes circulation)
- Coordinate transformations (Cartesian/Cylindrical/Spherical)
- Vector component transforms between coordinate bases
- Complex phasor representation for time-harmonic fields
- Hermitian inner product for complex vectors
- Field residual computation for Maxwell equation verification

### L4: Fundamental Laws (Complete)
- Gauss electric: div D = rho
- Gauss magnetic: div B = 0
- Faraday: curl E = -dB/dt
- Ampere-Maxwell: curl H = J + dD/dt
- Poynting theorem: du/dt + div S = -J.E
- Constitutive relations (D=eps*E, B=mu*H, J=sigma*E)
- Boundary conditions (tangential E/H, normal D/B)
- Snell law of refraction
- Coulomb law (point charge E field)
- Biot-Savart law (infinite wire B field)
- Wave equation derivation via curl-curl identity
- Complex propagation constant gamma = alpha + j*beta
- Loss tangent concept

### L5: Algorithms/Methods (Complete)
- Yee FDTD algorithm (3D, explicit, leapfrog time-stepping)
- CFL stability condition computation
- Soft source excitation (sinusoidal, gaussian, modulated gaussian)
- Mur absorbing boundary condition
- Plane wave creation from frequency, amplitude, direction
- Polarization state determination (linear/circular/elliptical)
- Axial ratio computation
- Polarization tilt angle
- Circular polarization generation (RHC/LHC)
- Polarization loss factor (PLF)
- Z-to-S parameter conversion (2-port)
- S-parameter to dB conversion
- Wave parameter computation (k, eta, v_p, v_g, lambda, n)
- Attenuation constant and skin depth
- Fresnel coefficient computation (TE/TM, normal/oblique)
- Brewster and critical angles
- Transmission line impedance (SC, OC)
- Reflection coefficient from load impedance

### L6: Canonical Problems (Complete)
- Uniform plane wave propagation (lossless and lossy)
- Plane wave field evaluation (time-harmonic and instantaneous)
- Fresnel reflection/transmission at dielectric interface
- Standing wave ratio (SWR)
- Rectangular waveguide TE/TM mode analysis
- Coaxial transmission line (Z0, C, L per unit length)
- Microstrip transmission line (Wheeler formula, effective epsilon)
- Hertzian dipole far-field radiation
- Resonant cavity analysis (rectangular)
- Parallel-plate and spherical capacitance
- Solenoid and toroid inductance
- Rayleigh scattering cross-section
- Mie size parameter regime classification
- Quarter-wave transformer

### L7: Applications (Complete)
- Friis transmission equation (free-space link budget)
- Free-space path loss (FSPL) computation
- Fraunhofer far-field distance
- Reactive near-field boundary
- Ionospheric critical frequency (foF2)
- Radar cross-section of simple targets (sphere, flat plate)
- Wireless communication link budget example (WiFi 2.4 GHz)

### L8: Advanced Topics (Complete)
- Debye relaxation model for polar dielectrics
- Lorentz oscillator model for bound electrons
- Drude free-electron model for metals
- Plasma frequency computation
- Group velocity dispersion (GVD)
- Stix parameters for magnetized cold plasma
- Faraday rotation in magnetized plasma
- Goubau surface-wave transmission line

### L9: Research Frontiers (Partial)
- Computational electromagnetics (FEM, MoM, BEM) -- documented
- Nanophotonics and plasmonics -- documented
- 6G RIS (Reconfigurable Intelligent Surfaces) -- documented
- Terahertz CMOS circuits -- documented
- Quantum electromagnetics -- documented
