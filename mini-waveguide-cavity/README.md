# mini-waveguide-cavity

**Waveguide and Cavity Resonator Theory — Rectangular/Circular Waveguides, Cavity Resonators, Coupling, and S-Parameters**

Complete implementation of canonical microwave waveguide and cavity resonator theory covering rectangular waveguide TE/TM modes, circular waveguide Bessel-function-based analysis, cavity resonator Q-factor theory, coupling mechanisms (Bethe hole, probe, loop, iris), S-parameter network analysis, and frequency-domain design workflows.

---

## Module Status: COMPLETE ✅

- **L1 Definitions**: Complete (8 enums, 13 structures, waveguide_geometry_t, waveguide_mode_t, cavity_geometry_t, coupling_type_t, dielectric_material_t, wall_boundary_t, waveguide_error_t, plus physical constants and WR database)
- **L2 Core Concepts**: Complete (TE/TM/TEM modes, cutoff/evanescent/propagating, dominate mode, single-mode bandwidth, wave/characteristic impedance, group/phase velocity, degeneracy)
- **L3 Math Structures**: Complete (Bessel functions J_n(x) series expansion, separation of variables in Cartesian/cylindrical, ω-β dispersion relation, Poynting vector integration, mode orthogonality integrals)
- **L4 Fundamental Laws**: Complete (rectangular cutoff theorem, circular cutoff theorem, cavity resonant frequency theorem, Slater perturbation theorem, vp·vg = v₀² relation, skin effect theorem, dielectric loss theorem, Bethe hole coupling theory, mode orthogonality theorem)
- **L5 Algorithms/Methods**: Complete (Bessel root finding via Newton+McMahon, mode enumeration, mode sorting by cutoff, frequency sweep generation, binomial multisection transformer, multi-hole coupler synthesis, slot admittance computation)
- **L6 Canonical Problems**: Complete (3 examples + 28 tests: waveguide band design, cavity filter design, material characterization)
- **L7 Applications**: Complete (3 applications: radar/satcom waveguide front-end design, NASA/ESA cavity filters for satellite transponders, ASTM D2520 material measurement, WR-standard database for industry use, slot antenna arrays for radar)
- **L8 Advanced Topics**: Complete (3/3: TE01 low-loss mode in circular waveguide, asymptotic Bessel root methods, coupled-cavity theory with mode splitting)
- **L9 Research Frontiers**: Partial (documented: SRF superconducting cavities, dielectric resonator antennas, terahertz waveguide)

**Line count**: include/ (1242) + src/ (3885) = **5127 lines** ✅ (>3000 minimum)
**All tests**: 28/28 pass ✅
**make compile**: zero errors ✅

---

## Quick Start

```bash
make          # Build library + tests + examples
make test     # Run test suite (28/28 tests pass)
make examples # Build all 3 examples
./build/ex1_waveguide_band_design  # Waveguide selection and band design
./build/ex2_cavity_filter_design   # Coupled-cavity filter synthesis
./build/ex3_material_measurement   # Dielectric measurement via perturbation
make clean    # Remove build artifacts
```

---

## Core Definitions (L1)

| Type | Description |
|------|-------------|
| `waveguide_geometry_t` | 8 waveguide geometries: Rectangular, Circular, Coaxial, Elliptical, Ridged, Parallel-Plate, Dielectric-Slab, Corrugated |
| `waveguide_mode_t` | 5 mode types: TE, TM, TEM, Hybrid HE, Hybrid EH |
| `waveguide_propagation_t` | 3 propagation states: Propagating, Evanescent, Cutoff |
| `cavity_geometry_t` | 6 cavity types: Rectangular, Cylindrical, Spherical, Coaxial, Ring, Dielectric |
| `coupling_type_t` | 6 coupling mechanisms: Probe, Loop, Aperture, Slot, Directional, Multi-hole |
| `dielectric_material_t` | 10 materials: Vacuum, Air, PTFE, PE, PS, Quartz, Alumina, Si, GaAs, Custom |
| `wall_boundary_t` | 4 wall types: PEC, PMC, Impedance, Resistive |
| `waveguide_rect_dim_t` | Rectangular waveguide geometry (a × b × L) |
| `waveguide_circ_dim_t` | Circular waveguide geometry (radius × length) |
| `cavity_rect_dim_t` / `cavity_cyl_dim_t` | Cavity resonator dimensions |
| `dielectric_props_t` | Dielectric material εr, μr, tanδ, σ |
| `waveguide_mode_descriptor_t` | Complete mode description: fc, λc, λg, β, αc, αd, vp, vg, Z_wave, Z₀, propagation state |
| `cavity_mode_descriptor_t` | Complete cavity mode: f_res, Q_c, Q_d, Q_ext, Q_loaded, Q_unloaded, BW, R/Q, R_shunt, stored energy |
| `waveguide_s_params_t` | 2-port scattering parameters |
| `waveguide_field_point_t` | Transverse field components + Poynting vector |
| `waveguide_aperture_t` | Coupling aperture with polarizabilities |
| `waveguide_power_rating_t` | Power handling with breakdown margin |
| `waveguide_freq_sweep_t` | Frequency sweep data container |
| `waveguide_wr_standard_t` | EIA WR-standard waveguide database (16 entries) |
| `waveguide_error_t` | 11 error codes with string lookup |

---

## Core Theorems (L4)

| Theorem | Formula | Implementation |
|---------|---------|---------------|
| **Rectangular cutoff** | fc = (c/2)·√((m/a)² + (n/b)²) | `rect_te_cutoff()`, `rect_tm_cutoff()` |
| **Circular TE cutoff** | fc = c·p'_np / (2πa) | `circ_te_cutoff()` |
| **Circular TM cutoff** | fc = c·p_np / (2πa) | `circ_tm_cutoff()` |
| **Guide wavelength** | λg = λ₀/√(1-(fc/f)²) | `wg_guide_wavelength()` |
| **Waveguide dispersion** | β² = (ω/c)² − kc² | `wg_dispersion_beta()` |
| **vp·vg = v₀²** | Phase·group velocity product | `wg_verify_vp_vg_product()` |
| **TE wave impedance** | Z_TE = η/√(1-(fc/f)²) | `wg_te_impedance()` |
| **TM wave impedance** | Z_TM = η·√(1-(fc/f)²) | `wg_tm_impedance()` |
| **Cavity resonant freq** | f_mnp = (c/2)·√(Σ(i/li)²) | `cavity_rect_resonant_frequency()` |
| **Cyl cavity resonant** | f_npq = (c/2π)·√((X_np/a)²+(qπ/d)²) | `cavity_cyl_resonant_frequency()` |
| **Cavity Q (loaded)** | 1/Q_L = 1/Q_c + 1/Q_d + 1/Q_ext | `cavity_loaded_q()` |
| **Slater perturbation** | Δf/f₀ ∝ −∫Δε|E|²dV | `cavity_perturbation_dielectric()` |
| **Coupled-cavity splitting** | f_even/odd = f₀/√(1±k) | `cavity_coupled_pair()` |
| **Bethe hole coupling** | C ∝ ωμ₀·αₘ·H_x·H_z | `wg_bethe_hole_coupling()` |
| **Skin effect** | Rs = √(π·f·μ₀/σ) | `wg_surface_resistance()` |
| **Dielectric loss** | α_d = k₀²·tanδ/(2β) | `wg_dielectric_attenuation_base()` |
| **Mode orthogonality** | ∫E_t^{(1)}×H_t^{(2)*}·ẑ dS = 0 | `wg_mode_orthogonality_te()` |
| **Quarter-wave transformer** | Z_tr = √(Z₁·Z₂) | `wg_quarter_wave_transformer()` |

---

## Core Algorithms (L5)

| Algorithm | Function | Complexity |
|-----------|----------|------------|
| Bessel J_n(x) series expansion | `bessel_jn()` | O(|x|) |
| Bessel root (McMahon asymptotic + Newton) | `bessel_j_zero()` | O(log(1/ε)) |
| Bessel derivative root | `bessel_jprime_zero()` | O(log(1/ε)) |
| Mode enumeration (rectangular) | `rect_propagating_modes()` | O(m_max·n_max) |
| Mode enumeration (circular) | `circ_propagating_modes()` | O(n_max·p_max) |
| Mode sorting by cutoff | `rect_mode_sort()` | O(N²) |
| Frequency sweep generation | `wg_frequency_sweep()` | O(N_pts) |
| Complete mode descriptor (rect) | `rect_mode_descriptor()` | O(1) |
| Complete mode descriptor (circ) | `circ_mode_descriptor()` | O(1) |
| Cavity mode descriptor | `cavity_rect_mode_descriptor()` | O(1) |
| Multi-hole binomial coupler | `wg_multihole_coupler_binomial()` | O(N) |
| S→Z parameter conversion | `wg_s_to_z()` | O(1) |
| S→Y parameter conversion | `wg_s_to_y()` | O(1) |
| Binomial transformer synthesis | `wg_binomial_transformer()` | O(N) |
| Slot admittance computation | `wg_slot_admittance()` | O(1) |
| Probe coupling analysis | `wg_probe_coupling()` | O(1) |
| Field computation TE10 | `rect_te_fields()` | O(1) |
| Field computation TE_np (circ) | `circ_te_fields()` | O(1) |

---

## Canonical Problems (L6)

| Problem | Example | Test Coverage |
|---------|---------|---------------|
| Waveguide band selection | `ex1_waveguide_band_design.c` | Tests 1-3, 9, 15 |
| Coupled-cavity filter design | `ex2_cavity_filter_design.c` | Tests 6-7, 19 |
| Material characterization | `ex3_material_measurement.c` | Tests 11 |

---

## Nine-School Curriculum Mapping

| University | Course | Topics Covered |
|------------|--------|---------------|
| **MIT** | 6.630 EM Waves | Waveguide modes, cavity resonators, coupling theory |
| **Stanford** | EE247 Optical/Wave | Circular waveguide, Bessel functions, TE01 low-loss |
| **Berkeley** | EE117 EM Waves | Rectangular waveguide, cutoff, propagation |
| **Illinois** | ECE 451 EM | Waveguide discontinuities, iris coupling |
| **Michigan** | EECS 411 Microwave | Cavity filters, Q-factor, perturbation theory |
| **Georgia Tech** | ECE 6350 EM | S-parameters, network analysis, mode matching |
| **TU Munich** | High-Frequency Eng. | Waveguide components, directional couplers |
| **ETH** | 227-0455 EM | Numerical Bessel methods, cavity perturbation |
| **Tsinghua** | 电磁场与微波技术 | WR waveguide standards, cavity wavemeters |

---

## File Structure

```
mini-waveguide-cavity/
├── Makefile                        # Build system (make, make test, make examples)
├── README.md                       # This file
├── include/
│   ├── waveguide_defs.h            # Core type definitions (1242 lines total across all headers)
│   ├── waveguide_rectangular.h     # Rectangular waveguide API
│   ├── waveguide_circular.h        # Circular waveguide API (Bessel-based)
│   ├── waveguide_cavity.h          # Cavity resonator API
│   └── waveguide_analysis.h        # S-params, matching, dispersion
├── src/
│   ├── waveguide_core.c            # Core physics: propagation, impedance, loss
│   ├── waveguide_rectangular.c     # Rectangular waveguide full implementation
│   ├── waveguide_circular.c        # Circular waveguide with Bessel functions
│   ├── waveguide_cavity.c          # Cavity resonator with Q-factor theory
│   ├── waveguide_analysis.c        # Network analysis, matching, mode conversion
│   └── waveguide_coupling.c        # Bethe hole, probe, loop, iris, slot coupling
├── tests/
│   └── test_waveguide_cavity.c     # 28 tests, all passing
├── examples/
│   ├── ex1_waveguide_band_design.c # Waveguide selection & mode analysis
│   ├── ex2_cavity_filter_design.c  # Coupled-cavity Chebyshev filter
│   └── ex3_material_measurement.c  # Cavity perturbation material testing
├── demos/
├── benches/
└── docs/
    ├── knowledge-graph.md
    ├── coverage-report.md
    ├── gap-report.md
    ├── course-alignment.md
    └── course-tree.md
```

---

## Physical Constants

| Symbol | Value | Description |
|--------|-------|-------------|
| c₀ | 2.99792458 × 10⁸ m/s | Speed of light in vacuum |
| μ₀ | 1.25663706212 × 10⁻⁶ H/m | Vacuum permeability |
| ε₀ | 8.8541878128 × 10⁻¹² F/m | Vacuum permittivity |
| η₀ | 376.730313668 Ω | Free-space impedance |
