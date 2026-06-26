# Knowledge Graph — mini-plane-wave

## L1: Definitions (Complete ✅)

| # | Concept | C struct/typedef | Lean definition | Location |
|---|---------|-----------------|-----------------|----------|
| 1 | Plane wave | - | - | plane_wave.h |
| 2 | Wave vector k | `WaveParams.k` | `WaveNumber` | plane_wave.h, .lean |
| 3 | Wave number | `compute_wave_number()` | `WaveNumber.beta, .alpha` | plane_wave.c, .lean |
| 4 | Wavelength λ | `WaveParams.wavelength` | `WaveParams.wavelength` | plane_wave.h, .lean |
| 5 | Frequency f, angular ω | `WaveParams.frequency, .omega` | `WaveParams.frequency` | plane_wave.h, .lean |
| 6 | Phase velocity v_p | `WaveParams.phase_velocity` | `WaveParams.phaseVelocity` | plane_wave.h, .lean |
| 7 | Group velocity v_g | `WaveParams.group_velocity` | - | plane_wave.h |
| 8 | Intrinsic impedance η | `WaveParams.eta` | `Impedance` | plane_wave.h, .lean |
| 9 | Poynting vector S | `PoyntingVector` | - | plane_wave.h |
|10 | Polarization type | `PolarizationType` enum | `Polarization` inductive | plane_wave.h, .lean |
|11 | Jones vector | `JonesVector` | `JonesVector` | plane_wave.h, .lean |
|12 | Stokes parameters | `StokesParams` | `StokesParams` | plane_wave.h, .lean |
|13 | Reflection coefficient Γ | `FresnelResult.r_te, .r_tm` | `fresnelNormalReflection` | fresnel.h, .lean |
|14 | Transmission coefficient T | `FresnelResult.t_te, .t_tm` | - | fresnel.h |
|15 | Brewster angle θ_B | `brewster_angle()` | `brewsterAngle` | fresnel.h, .lean |
|16 | Critical angle θ_c | `critical_angle()` | `criticalAngleSine` | fresnel.h, .lean |
|17 | Attenuation constant α | `WaveParams.attenuation` | `WaveNumber.alpha` | plane_wave.h, .lean |
|18 | Phase constant β | `WaveParams.phase_constant` | `WaveNumber.beta` | plane_wave.h, .lean |
|19 | Skin depth δ | `WaveParams.skin_depth` | `WaveParams.skinDepth` | plane_wave.h, .lean |
|20 | Loss tangent tanδ | `WaveParams.loss_tangent` | `MediumParams.tanDelta` | plane_wave.h, .lean |
|21 | VSWR | `compute_vswr()`, `swr_from_reflection()` | `swrFromGamma` | fresnel.c, .lean |
|22 | Dielectric layer | `DielectricLayer` | - | multilayer.h |
|23 | Multilayer stack | `MultilayerStack` | - | multilayer.h |
|24 | Boundary condition types | `BoundaryConditionType` enum | - | boundary.h |
|25 | Surface current J_s | `SurfaceQuantities.Js_x, .Js_y` | - | boundary.h |
|26 | Surface charge ρ_s | `SurfaceQuantities.rho_s` | - | boundary.h |

## L2: Core Concepts (Complete ✅)

| # | Concept | Implementation | Location |
|---|---------|---------------|----------|
| 1 | TEM wave mode | E/H field relationship | plane_wave.c |
| 2 | Phase vs group velocity | `compute_phase_velocity()`, `compute_group_velocity()` | plane_wave.c |
| 3 | Wave propagation in lossless media | α=0 case in `compute_wave_params()` | plane_wave.c |
| 4 | Wave propagation in lossy media | α>0 case, exponential decay | plane_wave.c, propagation.c |
| 5 | Good conductor approximation | `good_conductor_approx()` | propagation.c |
| 6 | Low-loss dielectric approximation | `low_loss_dielectric_approx()` | propagation.c |
| 7 | Normal incidence reflection | `fresnel_normal_incidence()` | fresnel.c |
| 8 | Oblique incidence | Full `FresnelResult` computation | fresnel.c |
| 9 | TE/TM polarization separation | `fresnel_r_te()`, `fresnel_r_tm()`, etc. | fresnel.c |
|10 | Total internal reflection | TIR branch in `fresnel_full_solution()` | fresnel.c |
|11 | Evanescent waves | `goos_hanchen_phase()`, `evanescentDecay` | fresnel.c, .lean |
|12 | Standing wave ratio | `compute_vswr()`, `standing_wave_pattern()` | propagation.c |
|13 | Polarization ellipse | `compute_polarization_ellipse()` | polarization.c |
|14 | Jones calculus | Full set of Jones matrix operators | polarization.c |
|15 | Poincaré sphere | `poincare_sphere_coords()`, `poincare_sphere_separation()` | polarization.c |
|16 | Transfer matrix method | `characteristic_matrix()`, cascade | multilayer.c |
|17 | Quarter-wave transformer | `design_quarter_wave_ar()` | multilayer.c |
|18 | Photonic bandgap | `bloch_wave_number()`, `photonic_bandgap_map()` | multilayer.c |
|19 | PEC/PMC boundaries | `bc_pec_apply()`, `bc_pmc_apply()` | boundary.c |
|20 | Impedance boundary condition | `bc_impedance_apply()` | boundary.c |

## L3: Mathematical Structures (Complete ✅)

| # | Structure | Implementation | Location |
|---|-----------|---------------|----------|
| 1 | Complex wave number | `double complex k` throughout | plane_wave.c |
| 2 | Complex permittivity | `compute_complex_permittivity()` | plane_wave.c |
| 3 | Complex permeability | `compute_complex_permeability()` | plane_wave.c |
| 4 | Helmholtz equation | Embedded in `compute_wave_number()` | plane_wave.c |
| 5 | Phasor representation | `eval_plane_wave_phasor()` | plane_wave.c |
| 6 | Time-domain ↔ phasor | `eval_plane_wave_time()` | plane_wave.c |
| 7 | 2×2 Complex matrix operations | `matrix_cascade_2x2()` | multilayer.c |
| 8 | Jones matrix algebra | All Jones operators | polarization.c |
| 9 | Stokes vector geometry | `jones_to_stokes()`, `stokes_to_jones()` | polarization.c |
|10 | FDTD Yee grid | `FDTD1D` struct, `fdtd1d_step()` | propagation.c |
|11 | Bloch theorem (periodic) | `bloch_wave_number()` | multilayer.c |
|12 | Complex amplitude algebra | `ComplexAmp` with add/mul/conj | plane_wave_formal.lean |

## L4: Fundamental Laws (Complete ✅)

| # | Law/Theorem | C Verification | Lean Formalization | Location |
|---|------------|---------------|-------------------|----------|
| 1 | Snell's law | `snells_law()`, test verification | `snells_law_ratio` | fresnel.c, .lean |
| 2 | Fresnel equations (TE) | `fresnel_r_te()`, tested at Brewster | - | fresnel.c |
| 3 | Fresnel equations (TM) | `fresnel_r_tm()`, tested at Brewster | - | fresnel.c |
| 4 | Brewster's law | `brewster_zero_tm_reflection` test | `brewster_zero_tm_reflection` | fresnel.c, .lean |
| 5 | Critical angle condition | `critical_angle()`, TIR detection | `critical_angle_property` | fresnel.c, .lean |
| 6 | Energy conservation | `R+T=1` assertion in 4+ tests | `energy_conservation_normal_incidence` | test_fresnel.c, .lean |
| 7 | Poynting theorem | `compute_average_poynting()` | - | plane_wave.c |
| 8 | Wave equation from Maxwell | Derivation in `compute_wave_params()` doc | - | plane_wave.c |
| 9 | Boundary conditions | `bc_dielectric_interface()`, verified | `pec_total_E_zero` | boundary.c, .lean |
|10 | Malus's law | `apply_linear_polarizer()` test | - | polarization.c |
|11 | Quarter-wave matching | `design_quarter_wave_ar()` test | `qwt_impedance_matching` | multilayer.c, .lean |
|12 | Bragg condition | `design_bragg_reflector()` test | `bragg_bandgap_centered` | multilayer.c, .lean |

## L5: Algorithms/Methods (Complete ✅)

| # | Algorithm | Implementation | Complexity | Location |
|---|-----------|---------------|------------|----------|
| 1 | Wave parameter computation | `compute_wave_params()` | O(1) | plane_wave.c |
| 2 | Fresnel full solution | `fresnel_full_solution()` | O(1) | fresnel.c |
| 3 | Goos-Hänchen phase | `goos_hanchen_phase()` | O(1) | fresnel.c |
| 4 | Jones ↔ Stokes conversion | `jones_to_stokes()`, `stokes_to_jones()` | O(1) | polarization.c |
| 5 | Polarization ellipse parameters | `compute_polarization_ellipse()` | O(1) | polarization.c |
| 6 | Jones matrix operators | `apply_retarder()`, `.polarizer()`, `.rotator()` | O(1) each | polarization.c |
| 7 | 1D FDTD (Yee algorithm) | `fdtd1d_init()`, `fdtd1d_step()` | O(Nz) per step | propagation.c |
| 8 | Standing wave pattern | `standing_wave_pattern()` | O(N) | propagation.c |
| 9 | Transfer matrix method | `multilayer_reflection_transmission()` | O(N layers) | multilayer.c |
|10 | Multilayer spectrum | `multilayer_spectrum()` | O(N × Nλ) | multilayer.c |
|11 | QW AR coating design | `design_quarter_wave_ar()` | O(1) | multilayer.c |
|12 | Bragg reflector design | `design_bragg_reflector()` | O(N periods) | multilayer.c |
|13 | Broadband AR design | `design_broadband_ar()` | O(1) | multilayer.c |
|14 | Bloch wave number | `bloch_wave_number()` | O(1) | multilayer.c |
|15 | Photonic bandgap map | `photonic_bandgap_map()` | O(Nλ) | multilayer.c |
|16 | BC verification | `bc_verify_continuity()` | O(1) | boundary.c |
|17 | Good conductor classification | `is_good_conductor()` | O(1) | propagation.c |
|18 | Low-loss dielectric classification | `is_low_loss_dielectric()` | O(1) | propagation.c |

## L6: Canonical Problems (Complete ✅)

| # | Problem | Implementation | Location |
|---|---------|---------------|----------|
| 1 | Normal incidence on dielectric | `fresnel_normal_incidence()`, tested | fresnel.c, tests |
| 2 | Normal incidence on conductor (PEC) | `bc_pec_apply()`, standing wave test | boundary.c, tests |
| 3 | Oblique incidence (TE + TM) | `fresnel_full_solution()`, angle sweep | fresnel.c, tests |
| 4 | Brewster window | `example_brewster.c` (full demo) | examples/ |
| 5 | Total internal reflection | `example_tir.c` (full demo) | examples/ |
| 6 | Anti-reflection coating | `design_quarter_wave_ar()`, `example_multilayer.c` | multilayer.c, examples/ |
| 7 | Multilayer dielectric stack | `multilayer_reflection_transmission()`, DBR demo | multilayer.c, examples/ |
| 8 | Plane wave FDTD propagation | `example_propagation.c` (full demo) | examples/ |
| 9 | Standing wave pattern | `standing_wave_pattern()`, demo | propagation.c, examples/ |
|10 | Polarization optics system | `example_polarization.c` (full demo) | examples/ |

## L7: Applications (Partial+ ✅ — 4 applications)

| # | Application | Implementation | Location |
|---|------------|---------------|----------|
| 1 | He-Ne laser Brewster window | `example_brewster.c` | examples/ |
| 2 | Camera lens AR coating | `example_multilayer.c` (V and W coatings) | examples/ |
| 3 | Fiber optic waveguiding (TIR) | `example_tir.c` (NA, penetration depth) | examples/ |
| 4 | Microwave/submarine VLF propagation | `example_propagation.c` (sea water) | examples/ |

## L8: Advanced Topics (Partial+ ✅ — 2 topics)

| # | Topic | Implementation | Location |
|---|-------|---------------|----------|
| 1 | Photonic bandgap structures (DBR) | `bloch_wave_number()`, `photonic_bandgap_map()`, `design_bragg_reflector()` | multilayer.c |
| 2 | Evanescent wave & Goos-Hänchen shift | `goos_hanchen_phase()`, TIR phase analysis | fresnel.c |

## L9: Research Frontiers (Partial ✅ — documented)

| # | Frontier | Status | Location |
|---|----------|--------|----------|
| 1 | Metasurface generalized Snell's law | Documented in Lean (`GeneralizedSnellsLaw`), not implemented | plane_wave_formal.lean |
| 2 | 6G RIS (Reconfigurable Intelligent Surface) | Referenced in metasurface docs | plane_wave_formal.lean |
