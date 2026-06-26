# mini-plane-wave — Uniform Plane Wave Theory

**Module**: 7. mini-electromagnetic-wave / mini-plane-wave  
**Status**: **COMPLETE** ✅  
**Lines**: include/ + src/ = 3918 (≥ 3000 ✓)  

---

## Overview

Complete implementation of uniform plane wave theory in electromagnetics. Covers wave propagation in homogeneous media, reflection and transmission at planar interfaces (Fresnel equations), polarization optics (Jones/Stokes calculus), multilayer dielectric structures (transfer matrix method), and 1D FDTD time-domain simulation.

---

## Knowledge Coverage

| Level | Name | Status | Score | Items |
|-------|------|--------|-------|-------|
| **L1** | Definitions | Complete ✅ | 2/2 | 26 struct/enum definitions |
| **L2** | Core Concepts | Complete ✅ | 2/2 | 20 concepts with implementations |
| **L3** | Math Structures | Complete ✅ | 2/2 | 12 structures (complex k, Helmholtz, FDTD, Jones, TMM, Bloch) |
| **L4** | Fundamental Laws | Complete ✅ | 2/2 | 12 theorems (C verified + Lean formalized) |
| **L5** | Algorithms/Methods | Complete ✅ | 2/2 | 18 algorithms |
| **L6** | Canonical Problems | Complete ✅ | 2/2 | 10 problems in examples/ |
| **L7** | Applications | Complete ✅ | 2/2 | 4 applications (Brewster, AR coating, fiber, submarine) |
| **L8** | Advanced Topics | Partial+ ✅ | 1/2 | Photonic bandgap + Goos-Hänchen shift |
| **L9** | Research Frontiers | Partial ✅ | 1/2 | Metasurface generalized Snell's law (documented) |
| | **TOTAL** | | **16/18** | **≥ COMPLETE threshold** |

---

## Core Definitions (L1)

| Definition | Symbol | Location |
|-----------|--------|----------|
| Wave number | k = β − jα | `plane_wave.h:WaveParams.k` |
| Phase constant | β (rad/m) | `plane_wave.h:WaveParams.phase_constant` |
| Attenuation constant | α (Np/m) | `plane_wave.h:WaveParams.attenuation` |
| Intrinsic impedance | η = √(μ/ε) | `plane_wave.h:WaveParams.eta` |
| Wavelength | λ = 2π/β | `plane_wave.h:WaveParams.wavelength` |
| Skin depth | δ = 1/α | `plane_wave.h:WaveParams.skin_depth` |
| Loss tangent | tan δ = σ/(ωε) | `plane_wave.h:WaveParams.loss_tangent` |
| Poynting vector | S = E × H | `plane_wave.h:PoyntingVector` |
| Jones vector | J = [E_x, E_y]ᵀ | `plane_wave.h:JonesVector` |
| Stokes parameters | S₀, S₁, S₂, S₃ | `plane_wave.h:StokesParams` |
| Fresnel coefficients | r_TE, r_TM, t_TE, t_TM | `fresnel.h:FresnelResult` |
| Brewster angle | θ_B = arctan(n₂/n₁) | `fresnel.h:brewster_angle()` |
| Critical angle | θ_c = arcsin(n₂/n₁) | `fresnel.h:critical_angle()` |
| Standing wave ratio | SWR = (1+|Γ|)/(1−|Γ|) | `fresnel.h:swr_from_reflection()` |

---

## Core Theorems (L4)

### Snell's Law of Refraction
```
n₁·sin(θ_i) = n₂·sin(θ_t)
```
- C: `snells_law()` in `src/fresnel.c`
- Lean: `snells_law_ratio` in `src/plane_wave_formal.lean`

### Fresnel Equations (TE polarization)
```
r_TE = (η₂·cosθ_i − η₁·cosθ_t) / (η₂·cosθ_i + η₁·cosθ_t)
t_TE = 2·η₂·cosθ_i / (η₂·cosθ_i + η₁·cosθ_t)
```
- C: `fresnel_r_te()`, `fresnel_t_te()` in `src/fresnel.c`
- Verified: `test_fresnel.c` (Brewster zero, energy conservation)

### Fresnel Equations (TM polarization)
```
r_TM = (η₂·cosθ_t − η₁·cosθ_i) / (η₂·cosθ_t + η₁·cosθ_i)
t_TM = 2·η₂·cosθ_i / (η₂·cosθ_t + η₁·cosθ_i)
```

### Brewster's Law
```
θ_B = arctan(n₂/n₁)  →  r_TM(θ_B) = 0
```
- C: `brewster_angle()` + test verifying R_TM ≈ 0
- Lean: `brewster_zero_tm_reflection`

### Energy Conservation (lossless)
```
R + T = 1  where R = |r|², T = (η₁·cosθ_t/η₂·cosθ_i)·|t|²
```
- C: Verified in `test_fresnel.c::test_energy_conservation()`
- Lean: `energy_conservation_normal_incidence`

### Quarter-Wave Matching
```
n_coating = √(n_inc · n_sub),  d = λ₀/(4·n_coating)  →  R(λ₀) = 0
```
- C: `design_quarter_wave_ar()` tested at λ₀ and off-design
- Lean: `qwt_impedance_matching`

---

## Core Algorithms (L5)

| Algorithm | Description | Complexity | Location |
|-----------|-------------|------------|----------|
| Wave parameter computation | Full k, η, α, β, v_p, v_g, δ, tanδ from (ε, μ, σ, f) | O(1) | `plane_wave.c` |
| Fresnel full solution | All 8 coefficients (TE/TM, r/t, R/T) including TIR | O(1) | `fresnel.c` |
| Goos-Hänchen phase | TIR phase shift φ_TE, φ_TM | O(1) | `fresnel.c` |
| Jones ↔ Stokes conversion | Polarization state representation transform | O(1) | `polarization.c` |
| Polarization ellipse analysis | ψ, χ, AR from Jones vector | O(1) | `polarization.c` |
| Jones matrix operators | Polarizer, retarder (QWP, HWP), rotator | O(1) each | `polarization.c` |
| 1D FDTD (Yee algorithm) | Time-domain Maxwell solver with sources and ABC | O(Nz) per step | `propagation.c` |
| Standing wave pattern | |E(z)| from Γ and β | O(Nz) | `propagation.c` |
| Transfer matrix method | Multilayer R/T via characteristic matrix cascade | O(N layers) | `multilayer.c` |
| QW AR coating design | Single-layer zero-reflection at λ₀ | O(1) | `multilayer.c` |
| Bragg reflector design | (HL)^N DBR with stop-band analysis | O(N periods) | `multilayer.c` |
| Bloch wave number | cos(K·Λ) = (M₁₁+M₂₂)/2 for periodic stacks | O(1) | `multilayer.c` |
| Photonic bandgap map | Wavelength scan detecting passband/stopband | O(Nλ) | `multilayer.c` |

---

## Canonical Problems (L6)

1. **Normal incidence on dielectric** — 4% reflectance for bare glass → `test_fresnel.c`
2. **Normal incidence on PEC** — Standing wave, E=0 at surface → `test_boundary.c`
3. **Oblique incidence (TE+TM)** — Angle-dependent reflectance → `example_brewster.c`
4. **Brewster window** — TM zero-reflection in laser cavities → `example_brewster.c`
5. **Total internal reflection** — Fiber optic waveguiding → `example_tir.c`
6. **Anti-reflection coating** — Single and double layer designs → `example_multilayer.c`
7. **Bragg reflector** — High-reflectivity DBR mirror → `example_multilayer.c`
8. **Gaussian pulse FDTD** — Time-domain wave propagation → `example_propagation.c`
9. **Standing wave pattern** — VSWR measurement → `example_propagation.c`
10. **Polarization optics system** — Wave plates + polarizers → `example_polarization.c`

---

## Nine-School Curriculum Mapping

| School | Course | Key Topics |
|--------|--------|-----------|
| **MIT** | 6.630 EM Waves | Uniform plane waves, Fresnel, lossy media |
| **Stanford** | EE247 Optical | Jones calculus, thin films, polarization |
| **Berkeley** | EE117 EM | Wave propagation, boundary conditions |
| **Illinois** | ECE 451 EM | Plane waves in lossy/lossless media |
| **Michigan** | EECS 411 Microwave | SWR, impedance matching, transmission lines |
| **Georgia Tech** | ECE 6350 EM | Computational EM, FDTD |
| **TU Munich** | High-Frequency Eng. | Multilayer structures, Bragg reflectors |
| **ETH** | 227-0455 EM | EM waves in matter, optics, TIR |
| **清华** | 电磁场 | Plane waves, reflection/refraction, polarization |

---

## File Structure

```
mini-plane-wave/
├── Makefile                         # make test, make examples, make check
├── README.md                        # This file
├── include/
│   ├── plane_wave.h                 # Core wave parameters, Poynting, phasors (305 lines)
│   ├── polarization.h               # Jones/Stokes calculus, Poincaré sphere (251 lines)
│   ├── fresnel.h                    # Fresnel equations, Snell's law, SWR (276 lines)
│   ├── propagation.h                # Propagation, FDTD, standing waves (288 lines)
│   ├── multilayer.h                 # Transfer matrix method, coating design (242 lines)
│   └── boundary.h                   # EM boundary conditions (185 lines)
├── src/
│   ├── plane_wave.c                 # Core computation engine (363 lines)
│   ├── polarization.c               # Jones/Stokes implementation (467 lines)
│   ├── fresnel.c                    # Fresnel equations implementation (379 lines)
│   ├── propagation.c                # Propagation & 1D FDTD solver (409 lines)
│   ├── multilayer.c                 # TMM & coating design (481 lines)
│   ├── boundary.c                   # BC implementation (272 lines)
│   └── plane_wave_formal.lean       # Lean 4 formalization (~350 lines)
├── tests/
│   ├── test_plane_wave.c            # 16 tests: wave params, phasors, Poynting
│   ├── test_polarization.c          # 21 tests: classification, Jones, Stokes, operators
│   ├── test_fresnel.c               # 15 tests: Snell, Fresnel, Brewster, TIR, SWR
│   ├── test_propagation.c           # 17 tests: propagation, FDTD, standing waves
│   ├── test_multilayer.c            # 14 tests: TMM, AR coating, Bragg, bandgap
│   └── test_boundary.c              # 8 tests: PEC, PMC, dielectric, impedance BC
├── examples/
│   ├── example_brewster.c           # Brewster angle demo & laser window
│   ├── example_multilayer.c         # AR coating & Bragg reflector design
│   ├── example_tir.c                # TIR, evanescent waves, fiber optics
│   ├── example_polarization.c       # Jones calculus in action
│   └── example_propagation.c        # FDTD simulation, standing waves, VLF
└── docs/
    ├── knowledge-graph.md           # Full L1-L9 knowledge mapping
    ├── coverage-report.md           # Coverage assessment & scores
    ├── gap-report.md                # Gap analysis (none critical)
    ├── course-alignment.md          # Nine-school curriculum mapping
    └── course-tree.md               # Prerequisite dependency tree
```

---

## Build & Test

```bash
# Build and run all tests
make test

# Build all examples
make examples

# Run safety checks (filler detection, TODO scan)
make check

# Count lines
make lines

# Clean
make clean
```

---

## Key References

- Ulaby & Ravaioli, *Fundamentals of Applied Electromagnetics* (2015) §7-8
- Balanis, *Advanced Engineering Electromagnetics* (2012) §2, §4-5
- Hecht, *Optics* (2017) §4, §8
- Macleod, *Thin-Film Optical Filters* (2010) §2-4
- Taflove & Hagness, *Computational Electrodynamics: FDTD* (2005) §2-3
- Born & Wolf, *Principles of Optics* (1999) §1, §10
- Collett, *Polarized Light* (1993)
- Jackson, *Classical Electrodynamics* (1998) §7
- Yeh, *Optical Waves in Layered Media* (2005)

---

## Module Status: COMPLETE ✅

- **L1-L6**: Complete (all mandatory levels)
- **L7**: Complete (4 applications)
- **L8**: Partial (2/5 advanced topics: photonic bandgap, Goos-Hänchen)
- **L9**: Partial (metasurface documented, not implemented)
- **Lines**: 3918 (include/ + src/*.c) ≥ 3000 ✓
- **Filler scan**: 0 matches ✓
- **Lean**: No `sorry`, no `axiom` ✓
- **TODO/FIXME/stub**: 0 matches ✓
