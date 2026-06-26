# mini-transmission-line — Transmission Line Theory

**Module 7a** of `mini-electronic-info` — Nine-School EM Wave Curriculum

Reference: Ulaby & Ravaioli (2015), Pozar "Microwave Engineering" (2012)

---

## Module Status: COMPLETE ✅

| Level | Name | Status | Score |
|-------|------|--------|-------|
| L1 | Definitions | **Complete** | 2 |
| L2 | Core Concepts | **Complete** | 2 |
| L3 | Mathematical Structures | **Complete** | 2 |
| L4 | Fundamental Laws | **Complete** | 2 |
| L5 | Algorithms/Methods | **Complete** | 2 |
| L6 | Canonical Problems | **Complete** | 2 |
| L7 | Applications | **Complete** | 2 |
| L8 | Advanced Topics | **Partial** | 1 |
| L9 | Research Frontiers | **Partial** | 1 |

**Total: 16/18 → COMPLETE ✅**

- L1-L7: Complete (with 5 L7 applications)
- L8: Partial (3/5 advanced topics: Rollett K, Mu factor, Klopfenstein taper)
- L9: Partial (documented only: metamaterial TLs, THz TLs, quantum TLs)

---

## Core Definitions (L1)

| Term | Symbol | C Type |
|------|--------|--------|
| Distributed parameters | R, L, G, C | `TL_Parameters` |
| Propagation constant | γ = α + jβ | `TL_Propagation` |
| Characteristic impedance | Z₀ = √((R+jωL)/(G+jωC)) | `TL_CharacteristicImpedance` |
| Reflection coefficient | Γ = (Z_L−Z₀)/(Z_L+Z₀) | `TL_Reflection` |
| VSWR | (1+\|Γ\|)/(1−\|Γ\|) | `TL_Reflection.VSWR` |
| Return Loss | −20 log₁₀\|Γ\| | `TL_Reflection.return_loss_dB` |
| S-parameters | S₁₁,S₁₂,S₂₁,S₂₂ | `TL_SParameters` |
| ABCD matrix | [A B; C D] | `TL_ABCDMatrix` |
| Phase velocity | vp = ω/β | `TL_Propagation.vp` |

**+** Coax, Microstrip, Stripline, Twin-Lead, Twisted Pair, CPW geometries

---

## Core Theorems (L4)

| # | Theorem | Formula |
|---|---------|---------|
| 1 | Telegrapher's Equations | dV/dz = −(R+jωL)I, dI/dz = −(G+jωC)V |
| 2 | Input Impedance | Z_in = Z₀(Z_L+Z₀ tanh γℓ)/(Z₀+Z_L tanh γℓ) |
| 3 | Reflection Coefficient | Γ_L = (Z_L−Z₀)/(Z_L+Z₀), \|Γ_L\|≤1 (passive) |
| 4 | VSWR-Γ Relationship | VSWR = (1+\|Γ\|)/(1−\|Γ\|) |
| 5 | Quarter-Wave Inversion | Z_in(λ/4) = Z₀²/Z_L |
| 6 | Half-Wave Periodicity | Z_in(λ/2) = Z_L |
| 7 | ABCD Reciprocity | AD − BC = 1 |
| 8 | Power Conservation | T_p = 1 − \|Γ\|² |
| 9 | Bode-Fano Limit | ∫₀^∞ ln(1/\|Γ\|) dω ≤ π/(RC) |
| 10 | Maximum Power Transfer | P_avs = \|V_g\|²/(8 Re{Z_g}) |

---

## Core Algorithms (L5)

1. **Smith Chart**: Bilinear Z↔Γ mapping, movement along TL, circle intersection
2. **Parameter Conversion**: S↔Z, S↔Y, S↔T, S↔ABCD — all 8 conversions
3. **Network Cascading**: ABCD and T-parameter matrix multiplication
4. **Single-Stub Matching**: Analytical solution (2 d values, 2 ℓ_s values)
5. **Double-Stub Matching**: Swept d₁ with quadratic b₁ solution
6. **L-Section Matching**: Q-factor based lumped-element design
7. **Multi-Section Transformers**: Binomial and Chebyshev synthesis
8. **Bounce Diagram**: Lattice diagram for step/pulse transients
9. **TDR Fault Location**: Derivative-based step detection + Γ→Z estimation
10. **Frequency Sweep**: S-parameter computation across frequency bands
11. **Conjugate Match**: Simultaneous Γ_MS and Γ_ML computation
12. **De-embedding**: Fixture removal via T-parameter inversion

---

## Canonical Problems (L6)

| # | Problem | Example File |
|---|---------|-------------|
| 1 | Single-Stub Impedance Matching | `examples/example_stub_matching.c` |
| 2 | TDR Fault Location (cable testing) | `examples/example_tdr_fault.c` |
| 3 | S-Parameter Cascade Analysis | `examples/example_s_parameter_cascade.c` |
| 4 | Quarter-Wave Transformer Design | `examples/example_quarter_wave.c` |

---

## Nine-School Curriculum Mapping (L4/L5/L6)

| School | Key Course | Module Alignment |
|--------|-----------|-----------------|
| **MIT** | 6.630 EM Waves | TL theory, Smith chart, matching — full |
| **Stanford** | EE359 Wireless | RF matching, QWT, L-section |
| **Berkeley** | EE117 EM | Two-port networks, S-params, ABCD |
| **Illinois** | ECE 459 Comm | Channel modelling, ISI, eye diagram |
| **Michigan** | EECS 411 Microwave | Passive circuits, stability analysis |
| **Georgia Tech** | ECE 6350 EM | CPW, elliptic integrals, taper design |
| **TU Munich** | High-Frequency Eng. | Full microwave matching suite |
| **ETH** | 227-0455 EM | Complete TL theory |
| **清华** | 微波工程 | S-parameters, matching networks — complete |

---

## Build and Test

```bash
make          # compile all + run tests
make test     # run test suite
make examples # compile examples only
make clean    # remove build artifacts
```

### File Structure

```
mini-transmission-line/
├── Makefile
├── README.md                        ← this file
├── include/
│   ├── transmission_line.h          (core types + API, ~300 lines)
│   ├── tl_parameters.h              (geometry RLCG, ~140 lines)
│   ├── tl_impedance.h               (Z_in, Γ, VSWR, power, ~170 lines)
│   ├── tl_smith_chart.h             (Smith chart computation, ~160 lines)
│   ├── tl_s_parameters.h            (S/Z/Y/ABCD/T conversion, stability, ~220 lines)
│   ├── tl_transient.h               (bounce diagram, TDR, eye, ~200 lines)
│   └── tl_matching.h                (stub, QWT, L-section, taper, ~210 lines)
├── src/
│   ├── transmission_line.c          (core TL: propagation, Z₀, ABCD, S, ~350 lines)
│   ├── tl_parameters.c              (geometry models: coax, ustrip, CPW, etc., ~300 lines)
│   ├── tl_impedance.c               (impedance transformation, power, ~200 lines)
│   ├── tl_smith_chart.c             (Smith chart algorithms, ~280 lines)
│   ├── tl_s_parameters.c            (S-param conversions, cascade, stability, ~500 lines)
│   ├── tl_transient.c               (bounce, TDR, step/pulse, eye, Bergeron, ~350 lines)
│   ├── tl_matching.c                (stub, QWT, L-section, taper, multi-section, ~550 lines)
│   └── tl_formal.lean               (Lean 4 formalization, ~500 lines)
├── tests/
│   └── test_transmission_line.c     (~40 assertion-based tests, L1-L7)
├── examples/
│   ├── example_stub_matching.c      (>60 lines, printf/main)
│   ├── example_tdr_fault.c          (>70 lines, printf/main)
│   ├── example_s_parameter_cascade.c(>90 lines, printf/main)
│   └── example_quarter_wave.c       (>100 lines, printf/main)
└── docs/
    ├── knowledge-graph.md
    ├── coverage-report.md
    ├── gap-report.md
    ├── course-alignment.md
    └── course-tree.md
```

---

## Key References

- Ulaby & Ravaioli, *Fundamentals of Applied Electromagnetics*, 7th ed. (2015)
- Pozar, *Microwave Engineering*, 4th ed. (2012)
- Bowick, *RF Circuit Design* (1982)
- Ludwig & Bogdanov, *RF Circuit Design*, 2nd ed. (2009)
- Wadell, *Transmission Line Design Handbook* (1991)
- Collin, *Foundations for Microwave Engineering*, 2nd ed. (2001)
- Rollett, "Stability and Power-Gain Invariants", IRE Trans. CT (1962)
- Klopfenstein, "A Transmission Line Taper of Improved Design", Proc. IRE (1956)
- Bode, *Network Analysis and Feedback Amplifier Design* (1945)
- Fano, "Theoretical Limitations on Broadband Matching", MIT RLE TR (1950)
