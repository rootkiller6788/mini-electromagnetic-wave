# Antenna Theory — Knowledge Graph (mini-antenna-theory)

## L1: Definitions — COMPLETE

| # | Knowledge Point | C Implementation | Lean Formalization |
|---|----------------|------------------|-------------------|
| 1 | Wavelength (λ = c/f) | `antenna_wavelength()` | `wavelengthFromFreq` |
| 2 | Wave number (k = 2π/λ) | `antenna_wavenumber()` | — |
| 3 | Directivity (D = 4π·Umax/Prad) | `antenna_directivity_compute()` | `Directivity` struct |
| 4 | Gain (G = e0·D) | `antenna_gain_compute()` | `gain_decomposition` theorem |
| 5 | Half-power beamwidth (HPBW) | `antenna_hpbw_compute()` | — |
| 6 | First null beamwidth (FNBW) | `antenna_fnbw_compute()` | — |
| 7 | Sidelobe level (SLL) | `antenna_sll_compute()` | — |
| 8 | Radiation resistance (Rrad) | `antenna_radiation_resistance()` | — |
| 9 | Effective aperture (Ae) | `antenna_effective_aperture()` | `effectiveAperture` |
| 10 | Aperture efficiency (εap) | `antenna_aperture_efficiency()` | `apertureEfficiency` |
| 11 | Reflection coefficient (Γ) | `antenna_gamma_compute()` | — |
| 12 | VSWR | `antenna_vswr_compute()` | `vswrFromGamma` |
| 13 | Return loss | `antenna_return_loss_db()` | `returnLossDB` |
| 14 | Bandwidth (fractional + absolute) | `antenna_bandwidth_compute()` | `Bandwidth` struct |
| 15 | Axial ratio (AR) | `antenna_axial_ratio()` | `AxialRatio` struct |
| 16 | Polarization (linear/circular/elliptical) | `antenna_polarization_determine()` | `PolSense` type |
| 17 | Polarization loss factor (PLF) | `antenna_plf_compute()` | — |
| 18 | Pattern normalization | `antenna_pattern_normalize()` | — |
| 19 | Impedance (Zin, Z0, Γ, VSWR, RL) | `antenna_impedance_t` struct | `Impedance` struct |
| 20 | Efficiency decomposition | `antenna_efficiency_t` struct | `Efficiency` struct |

## L2: Core Concepts — COMPLETE

| # | Knowledge Point | C Implementation | Lean Formalization |
|---|----------------|------------------|-------------------|
| 1 | Reciprocity (Z12 = Z21) | `antenna_check_reciprocity()` | `isReciprocal` theorem |
| 2 | Field regions (near/far) | `antenna_field_regions()` | — |
| 3 | Pattern multiplication | `array_pattern_multiplication()` | — |
| 4 | Babinet's principle (slot ↔ dipole) | `complementary_pair_t` struct | — |
| 5 | Antenna noise temperature | `antenna_noise_temperature()` | — |
| 6 | Active impedance in arrays | `mutual_coupling_active_gamma()` | — |

## L3: Mathematical Structures — COMPLETE

| # | Knowledge Point | C Implementation | Lean Formalization |
|---|----------------|------------------|-------------------|
| 1 | Vector potential A (magnetic) | `mag_vector_potential_t`, `radiation_hertzian_dipole_A()` | — |
| 2 | Vector potential F (electric) | `elec_vector_potential_t` | — |
| 3 | Green's function (free space) | `radiation_greens_scalar()` | — |
| 4 | Spherical Hankel functions | `radiation_spherical_hankel_h2()` | — |
| 5 | Associated Legendre polynomials | `radiation_legendre_pnm()` | — |
| 6 | Fourier transform (aperture analysis) | `aperture_ft_1d()`, `aperture_ft_2d()` | — |
| 7 | Bessel functions (J0, J1) | `math_bessel_j0()`, `math_bessel_j1()` | — |
| 8 | Coordinate transforms | `math_spherical_to_cartesian()` etc. | — |
| 9 | 3D vector operations | `math_vec3_*()` family | — |
| 10 | Pattern rotation (Euler angles) | `math_pattern_rotate()` | — |
| 11 | Near-field to far-field transform | `radiation_nf_to_ff()` | — |

## L4: Fundamental Laws — COMPLETE

| # | Knowledge Point | C Implementation | Lean Formalization |
|---|----------------|------------------|-------------------|
| 1 | Friis transmission equation | `friis_received_power()`, `friis_path_loss_db()` | `friisReceivedPower` theorem |
| 2 | Radar range equation | `radar_range_power()`, `radar_max_range()` | `radarReceivedPower` theorem |
| 3 | Poynting theorem (radiation) | `radiation_poynting_vector()`, `radiation_power_through_surface()` | — |
| 4 | Energy conservation (radiation) | `radiation_power_compute()` | — |
| 5 | Reciprocity theorem | `antenna_check_reciprocity()` | `reciprocal_symmetric` |

## L5: Algorithms/Methods — COMPLETE

| # | Knowledge Point | C Implementation |
|---|----------------|------------------|
| 1 | Method of Moments (MoM) for wires | `mom_wire_*()` family (init, fill, solve, pattern) |
| 2 | FDTD (Yee grid) | `fdtd_*()` family (init, step, run, get) |
| 3 | Dolph-Chebyshev array synthesis | `array_weights_chebyshev()` |
| 4 | Taylor array synthesis | `array_weights_taylor()` |
| 5 | Binomial array synthesis | `array_weights_binomial()` |
| 6 | Uniform array synthesis | `array_weights_uniform()` |
| 7 | Beam steering phase computation | `array_steering_phases()` |
| 8 | Array directivity (element-by-element) | `array_directivity_compute()` |
| 9 | L-section impedance matching | `impedance_match_L_section()` |
| 10 | Quarter-wave transformer design | `impedance_match_quarter_wave()` |
| 11 | Single-stub matching | `impedance_match_single_stub()` |
| 12 | Simpson integration (1D + 2D) | `math_simpson_integrate()`, `math_simpson_2d()` |
| 13 | Gauss-Legendre quadrature | `math_gauss_legendre()`, `math_gauss_legendre_nodes()` |
| 14 | Aperture taper generation | `aperture_taper_generate()` |
| 15 | Current distribution on dipoles | `radiation_dipole_current_sinusoidal()`, `radiation_dipole_current_king()` |
| 16 | Gaussian elimination (complex) | `complex_gauss_solve()` (static) |

## L6: Canonical Problems — COMPLETE

| # | Problem | Implementation |
|---|---------|---------------|
| 1 | Half-wave dipole analysis | `dipole_halfwave_analyze()`, `dipole_farfield_pattern()`, `dipole_radiation_resistance()` |
| 2 | Loop antenna (small + resonant) | `loop_antenna_analyze()`, `loop_farfield_pattern()` |
| 3 | Rectangular patch antenna design | `patch_rectangular_design()`, `patch_gain_estimate()` |
| 4 | Pyramidal horn antenna | `horn_pyramidal_analyze()` |
| 5 | Parabolic reflector antenna | `reflector_parabolic_analyze()` |
| 6 | Helical antenna (axial mode) | `helical_axial_analyze()` |
| 7 | Yagi-Uda array | `yagi_uda_analyze()` |
| 8 | Linear array (uniform + tapered) | `linear_array_af_compute()` |
| 9 | Planar array | `planar_array_af_compute()` |
| 10 | Dipole analysis example | `examples/ex_dipole_analysis.c` |
| 11 | Array beamforming example | `examples/ex_array_beamforming.c` |
| 12 | GPS patch design example | `examples/ex_patch_design.c` |

## L7: Applications — COMPLETE (3/3)

| # | Application | Implementation |
|---|------------|---------------|
| 1 | GPS L1 patch antenna (1575 MHz) | `ex_patch_design.c`, `gps_antenna_config_t` |
| 2 | 5G NR base station (3.5 GHz n78) | `fiveg_antenna_element_t`, `ex_array_beamforming.c` |
| 3 | Radar detection (F-35 / Boeing 747) | `ex_radar_link.c`, F-35 RCS, radar range analysis |

## L8: Advanced Topics — PARTIAL+ (3/5)

| # | Topic | Implementation |
|---|-------|---------------|
| 1 | Phased array beam steering | `array_steering_phases()`, `array_beam_squint()` |
| 2 | Characteristic mode analysis (CMA) | `cma_compute()`, `cma_result_t` |
| 3 | Mutual coupling in arrays | `mutual_coupling_t`, `mutual_coupling_from_s()` |
| 4 | (Metamaterial antennas, not yet implemented) | — |
| 5 | (MIMO array optimization, not yet implemented) | — |

## L9: Research Frontiers — PARTIAL (documented)

| # | Frontier | Status |
|---|----------|--------|
| 1 | Reconfigurable Intelligent Surfaces (RIS) | Documented in course-tree.md |
| 2 | Terahertz antennas | Documented |
| 3 | AI/ML antenna optimization | Documented |

## Summary

| Level | Status | Count |
|-------|--------|-------|
| L1 Definitions | COMPLETE | 20/20 |
| L2 Core Concepts | COMPLETE | 6/6 |
| L3 Math Structures | COMPLETE | 11/11 |
| L4 Fundamental Laws | COMPLETE | 5/5 |
| L5 Algorithms | COMPLETE | 16/16 |
| L6 Canonical Problems | COMPLETE | 12/12 |
| L7 Applications | COMPLETE | 3/3 |
| L8 Advanced Topics | PARTIAL+ | 3/5 |
| L9 Research Frontiers | PARTIAL | Documented |

**Score: 2+2+2+2+2+2+2+1+1 = 16/18**
**Status: COMPLETE ✅**
