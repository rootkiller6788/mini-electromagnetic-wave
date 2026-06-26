# Knowledge Graph — Transmission Line Theory

## L1: Definitions (Complete)
| # | Term | C Type/Enum | Lean Definition |
|---|------|-------------|-----------------|
| 1 | Distributed parameters (R,L,G,C) | `TL_Parameters` | `TLParams` |
| 2 | Propagation constant γ = α + jβ | `TL_Propagation` | `TLPropagation` |
| 3 | Characteristic impedance Z₀ | `TL_CharacteristicImpedance` | `TLCharImpedance` |
| 4 | Reflection coefficient Γ | `TL_Reflection` | — |
| 5 | VSWR | `TL_Reflection.VSWR` | `computeVSWR` |
| 6 | Return Loss / Mismatch Loss | `TL_Reflection` | `computeReturnLoss`, `computeMismatchLoss` |
| 7 | S-parameters (S11,S12,S21,S22) | `TL_SParameters` | `SParameters` |
| 8 | ABCD matrix | `TL_ABCDMatrix` | `ABCDMatrix` |
| 9 | Phase velocity / Wavelength | `TL_Propagation.vp/.lambda` | — |
| 10 | Coaxial cable RLCG | `TL_CoaxGeometry` | — |
| 11 | Microstrip line RLCG | `TL_MicrostripGeometry` | — |
| 12 | Stripline RLCG | `TL_StriplineGeometry` | — |
| 13 | Twin-lead / Twisted pair RLCG | `TL_TwinLeadGeometry`, `TL_TwistedPairGeometry` | — |
| 14 | Coplanar waveguide RLCG | `TL_CPWGeometry` | — |
| 15 | Stub types | `TL_StubType` enum | — |
| 16 | Matching types | `TL_MatchType` enum | — |
| 17 | TDR result | `TL_TDR_Result` | — |
| 18 | Eye diagram | `TL_EyeDiagram` | — |
| 19 | Frequency sweep | `TL_FreqSweep` | — |
| 20 | Taper profile | `TL_TaperProfile` | — |

## L2: Core Concepts (Complete)
| # | Concept | Implementation |
|---|---------|---------------|
| 1 | Wave propagation on TLs | `tl_propagation_compute()` |
| 2 | Lossy vs lossless lines | α=0 special case in propagation |
| 3 | Impedance transformation | `tl_input_impedance()` |
| 4 | Standing waves | `tl_voltage_magnitude_at()` |
| 5 | Quarter-wave transformer | `tl_Z_in_quarter_wave()` |
| 6 | Half-wave periodicity | `tl_Z_in_half_wave()` |
| 7 | Impedance matching concept | `tl_matching.h` full suite |
| 8 | Transient/bounce diagrams | `tl_bounce_diagram()` |
| 9 | Time-domain reflectometry | `tl_tdr_locate_fault()` |
| 10 | Frequency-dependent effects | `tl_skin_depth()`, `tl_ac_resistance()` |

## L3: Mathematical Structures (Complete)
| # | Structure | Implementation |
|---|-----------|---------------|
| 1 | Complex propagation constant | `double complex gamma` in `TL_Propagation` |
| 2 | Hyperbolic functions | `ccosh()`, `csinh()`, `ctanh()` for ABCD |
| 3 | Complex reflection/impedance | `tl_Gamma_load()`, `tl_Z_from_Gamma()` |
| 4 | Möbius transformation (Smith chart) | `smith_from_normalised_Z()` |
| 5 | Matrix multiplication (ABCD cascade) | `tl_abcd_cascade()`, `tl_T_cascade()` |
| 6 | Elliptic integrals (CPW) | `elliptic_K_ratio()` |
| 7 | Bilinear transform (S↔Z↔Y↔ABCD) | Full conversion matrix in `tl_s_parameters.c` |
| 8 | Telegrapher's matrix form | `TelegrapherMatrix` in Lean, `telegrapherApply` |

## L4: Fundamental Laws (Complete)
| # | Law/Theorem | C Verification | Lean Formal |
|---|-------------|---------------|-------------|
| 1 | Telegrapher's equations | `telegrapherApply()` | `TelegrapherMatrix` struct |
| 2 | Input impedance formula | `tl_Z_in_general()` | `inputImpedanceLossless` |
| 3 | Γ_L = (Z_L−Z₀)/(Z_L+Z₀) | `tl_Gamma_load()` | `gammaLoad` |
| 4 | |Γ| ≤ 1 for passive loads | `tl_reflection_compute()` | `gamma_zero_when_matched` theorem |
| 5 | VSWR = (1+|Γ|)/(1−|Γ|) | `tl_VSWR()` | `computeVSWR` + `vswr_one_when_perfect_match` |
| 6 | Z_in(λ/4) = Z₀²/Z_L | `tl_Z_in_quarter_wave()` | `quarterWaveImpedance` |
| 7 | Z_in(λ/2) = Z_L | `tl_Z_in_half_wave()` | `halfWaveImpedance` |
| 8 | AD−BC = 1 (reciprocity) | Verified in test | `abcdDeterminant` |
| 9 | Maximum power transfer | `tl_power_available()`, `tl_transducer_gain_direct()` | — |
| 10 | Bode-Fano criterion | `tl_bode_fano_limit_RC()` | — |
| 11 | Power conservation T_p=1−|Γ|² | `tl_power_transmitted_fraction()` | `powerTransmittedFraction` + Nat theorem |

## L5: Algorithms/Methods (Complete)
| # | Algorithm | Implementation |
|---|-----------|---------------|
| 1 | Smith chart impedance→Γ mapping | `smith_from_normalised_Z()` |
| 2 | Smith chart movement along TL | `smith_move_toward_generator()` |
| 3 | Smith chart intersection finding | `smith_intersect_vswr_r()` |
| 4 | S↔Z parameter conversion | `tl_S_to_Z()`, `tl_Z_to_S()` |
| 5 | S↔Y parameter conversion | `tl_S_to_Y()`, `tl_Y_to_S()` |
| 6 | S↔T parameter conversion | `tl_S_to_T()`, `tl_T_to_S()` |
| 7 | S↔ABCD parameter conversion | `tl_abcd_to_sparams()`, `tl_sparams_to_abcd()` |
| 8 | ABCD matrix cascade | `tl_abcd_cascade()` |
| 9 | T-parameter cascade | `tl_T_cascade_N()` |
| 10 | Single-stub matching algorithm | `tl_match_single_stub()` |
| 11 | Double-stub matching algorithm | `tl_match_double_stub()` |
| 12 | L-section matching algorithm | `tl_match_L_section()` |
| 13 | QWT design | `tl_match_quarter_wave()` |
| 14 | Binomial transformer synthesis | `tl_match_binomial_transformer()` |
| 15 | Chebyshev transformer | `tl_match_chebyshev_transformer()` |
| 16 | Bounce diagram algorithm | `tl_bounce_diagram()` |
| 17 | TDR fault location algorithm | `tl_tdr_locate_fault()` |
| 18 | Frequency sweep algorithm | `tl_freqsweep_run()` |
| 19 | De-embedding algorithm | `tl_deembed()` |
| 20 | Conjugate match computation | `tl_conjugate_match_source()` |

## L6: Canonical Problems (Complete)
| # | Problem | Example/Solution |
|---|---------|-----------------|
| 1 | Single-stub matching design | `examples/example_stub_matching.c` |
| 2 | TDR fault location | `examples/example_tdr_fault.c` |
| 3 | S-parameter cascade analysis | `examples/example_s_parameter_cascade.c` |
| 4 | Quarter-wave transformer design | `examples/example_quarter_wave.c` |
| 5 | Double-stub matching | `tl_match_double_stub()` + test |
| 6 | Broadband matching (multi-section) | `tl_match_binomial_transformer()`, Chebyshev |
| 7 | Eye diagram estimation | `tl_eye_diagram()` |
| 8 | Step response simulation | `tl_step_response()` |

## L7: Applications (Complete — 5 applications)
| # | Application | Implementation |
|---|-------------|---------------|
| 1 | RF matching network design | `tl_match_single_stub()`, `example_stub_matching.c` |
| 2 | PCB TDR testing (Boeing, NASA) | `tl_tdr_locate_fault()`, `example_tdr_fault.c` |
| 3 | Antenna feed network (GPS, WiFi) | `example_quarter_wave.c` |
| 4 | High-speed digital interconnect | `tl_eye_diagram()`, `tl_rise_time_degradation()` |
| 5 | 5G/WiFi cascaded RF chain analysis | `example_s_parameter_cascade.c` |

## L8: Advanced Topics (Partial — 3 topics)
| # | Topic | Implementation |
|---|-------|---------------|
| 1 | Rollett stability factor | `tl_rollett_stability_K()` |
| 2 | Mu stability factor | `tl_mu_stability()` |
| 3 | Klopfenstein taper | `tl_taper_klopfenstein()` |

## L9: Research Frontiers (Partial — documented)
| # | Topic | Status |
|---|-------|--------|
| 1 | Metamaterial transmission lines | Documented in course-tree.md |
| 2 | Terahertz TL modelling | Documented in course-tree.md |
| 3 | Quantum transmission lines | Documented in course-tree.md |
