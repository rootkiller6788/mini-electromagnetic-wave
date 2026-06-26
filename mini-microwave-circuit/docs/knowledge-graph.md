# Knowledge Graph — mini-microwave-circuit

## L1: Definitions (Complete)

| # | Definition | C Implementation |
|---|-----------|-----------------|
| 1 | S-parameters (scattering matrix) | s_matrix_t in microwave_common.h |
| 2 | VSWR (Voltage Standing Wave Ratio) | vswr_from_gamma_mag() in microwave_common.h |
| 3 | Return Loss | return_loss_db() in microwave_common.h |
| 4 | Insertion Loss | insertion_loss_db() in microwave_common.h |
| 5 | Reflection coefficient Gamma | gamma_from_impedance() in microwave_common.h |
| 6 | Rollett stability factor K | rollett_k_factor() in s_parameters.c |
| 7 | mu stability factor | mu_stability_factor() in s_parameters.c |
| 8 | Transducer gain GT | transducer_power_gain() in s_parameters.c |
| 9 | Available gain GA | available_power_gain() in s_parameters.c |
| 10 | Operating gain GP | operating_power_gain() in s_parameters.c |
| 11 | MAG / MSG | maximum_available_gain(), maximum_stable_gain() |
| 12 | Noise Figure (NF) | noise_figure_from_source() in rf_amplifier.c |
| 13 | Noise Temperature | noise_temperature_from_nf() in rf_amplifier.c |
| 14 | Coupling/Directivity/Isolation | coupler_analyze() in power_divider.c |
| 15 | Quality factor Q | series_quality_factor(), parallel_quality_factor() |
| 16 | Coupling coefficient beta | coupling_coefficient() in microwave_resonator.c |
| 17 | ABCD/chain matrix | abcd_matrix_t in microwave_common.h |
| 18 | Z/Y-matrix definitions | z_matrix_2port_t, y_matrix_2port_t |
| 19 | Effective permittivity | microstrip_effective_er() in microstrip_line.c |
| 20 | Characteristic impedance Z0 | microstrip_impedance() in microstrip_line.c |

## L2: Core Concepts (Complete)

| # | Concept | Implementation |
|---|---------|---------------|
| 1 | Impedance matching (conjugate match) | l_match_design(), quarter_wave_transformer_design() |
| 2 | Smith chart as conformal mapping | smith_z_to_gamma(), smith_gamma_to_z() |
| 3 | Transmission line transformation | tl_impedance_at_distance() |
| 4 | Stability circles | stability_circle_input(), stability_circle_output() |
| 5 | Gain circles | gain_circle_operating(), gain_circle_available() |
| 6 | Noise circles | noise_figure_circle() |
| 7 | Even-odd mode analysis | even_odd_superposition(), even_mode_reflection() |
| 8 | Quasi-TEM mode (microstrip) | microstrip_effective_er() |
| 9 | Conductor/dielectric loss | microstrip_conductor_loss(), microstrip_dielectric_loss() |
| 10 | Resonator types (series, parallel, lambda/2, lambda/4) | series_resonant_frequency(), half_wave_resonant_frequency() |
| 11 | Loaded Q and coupling | loaded_quality_factor(), coupling_coefficient() |
| 12 | Distributed filter theory | richards_transform(), stepped_impedance_lpf() |

## L3: Mathematical Structures (Complete)

| # | Structure | Implementation |
|---|-----------|---------------|
| 1 | Complex arithmetic for RF | complex_double, cmplx_*() in microwave_common.h |
| 2 | S to Z matrix conversion | s_to_z_2port(), z_to_s_2port() |
| 3 | S to Y matrix conversion | s_to_y_2port(), y_to_s_2port() |
| 4 | S to T (wave cascade) matrix | s_to_t_matrix(), t_to_s_matrix() |
| 5 | S to ABCD (chain) matrix | s_to_abcd(), abcd_to_s() |
| 6 | Z to Y matrix inversion | z_to_y(), y_to_z() in network_matrix.c |
| 7 | Z to ABCD conversion | z_to_abcd(), abcd_to_z() |
| 8 | Y to ABCD conversion | y_to_abcd(), abcd_to_y() |
| 9 | Z to H hybrid conversion | z_to_h(), h_to_z() |
| 10 | ABCD cascade multiplication | abcd_cascade() |
| 11 | Mobius (bilinear) transformation | smith_z_to_gamma(), smith_gamma_to_z() |
| 12 | Chebyshev polynomials T_N(x) | chebyshev_T() in microwave_filter.c |
| 13 | Elliptic integral K(k)/K(k') | elliptic_k_ratio() in microstrip_line.c |

## L4: Fundamental Laws (Complete)

| # | Theorem/Law | C Verification | Lean Statement |
|---|------------|---------------|----------------|
| 1 | Unitary S-matrix for lossless | s_is_lossless() | Theorem 5 |
| 2 | Reciprocity: S_ij = S_ji | s_is_reciprocal() | — |
| 3 | 3-port matched reciprocal lossless impossible | — | Theorem 6 |
| 4 | Friis noise cascade formula | friis_noise_cascade() | Theorem 7 |
| 5 | Maximum power transfer | l_match_design() | — |
| 6 | Bode-Fano criterion | bode_fano_limit_rc(), bode_fano_limit_rl() | Theorem 9 |
| 7 | Noise figure equation (Lange) | noise_figure_from_source() | — |
| 8 | Quarter-wave transformer formula | quarter_wave_transformer_design() | Theorem 4 |
| 9 | Passivity condition (Z-matrix) | z_is_passive() in network_matrix.c | — |
| 10 | Smith chart bound: |Gamma| <= 1 for passive | smith_z_to_gamma() | Theorem 1 |

## L5: Algorithms/Methods (Complete)

| # | Algorithm | Implementation |
|---|-----------|---------------|
| 1 | L-network matching synthesis | l_match_design() |
| 2 | Single-stub matching (shunt/series) | single_stub_match(), series_stub_match() |
| 3 | Double-stub matching | double_stub_match() |
| 4 | Binomial multi-section transformer | binomial_transformer() |
| 5 | Chebyshev multi-section transformer | chebyshev_transformer() |
| 6 | Butterworth LPF prototype | butterworth_lpf_prototype() |
| 7 | Chebyshev LPF prototype | chebyshev_lpf_prototype() |
| 8 | LP to BP/HP/BS transformation | lpf_to_bpf_scale(), lpf_to_hpf_scale(), lpf_to_bsf_scale() |
| 9 | Coupled-line bandpass filter | coupled_line_bandpass() |
| 10 | Stepped-impedance LPF | stepped_impedance_lpf() |
| 11 | Wilkinson divider design | wilkinson_divider_design() |
| 12 | Branch-line coupler design | branch_line_coupler_design() |
| 13 | Rat-race coupler design | rat_race_coupler_design() |
| 14 | S-parameter cascade (T-matrix) | s_cascade_2port() |
| 15 | Stability circle computation | stability_circle_input(), stability_circle_output() |
| 16 | Gain circle computation | gain_circle_operating(), gain_circle_available() |
| 17 | Noise figure circle | noise_figure_circle() |
| 18 | Simultaneous conjugate match | simultaneous_conjugate_match() |
| 19 | Coupling extraction from S21 | coupling_from_split_frequencies() |
| 20 | Microstrip W from Z0 (synthesis) | microstrip_width_for_z() |

## L6: Canonical Problems (Complete)

| # | Problem | Example |
|---|---------|---------|
| 1 | LNA design for minimum noise | examples/example_lna_design.c |
| 2 | Bandpass filter design at 2.4 GHz | examples/example_filter_design.c |
| 3 | PA output matching at 3.5 GHz | examples/example_matching.c |
| 4 | Amplifier stability analysis | tests/test_amplifier.c |
| 5 | Coupled-line filter synthesis | coupled_line_bandpass() in microwave_filter.c |

## L7: Applications (Partial+)

| # | Application | Evidence |
|---|------------|----------|
| 1 | WiFi 802.11 LNA (2.4 GHz ISM) | example_lna_design.c |
| 2 | 5G NR n78 PA matching (3.5 GHz) | example_matching.c |
| 3 | WiFi bandpass filter (2400-2483.5 MHz) | example_filter_design.c |
| 4 | Satellite communication Ku-band | Documented in microstrip dispersion model |

## L8: Advanced Topics (Partial+)

| # | Topic | Implementation |
|---|-------|---------------|
| 1 | Microstrip dispersion (Getsinger model) | microstrip_dispersion_er_eff() |
| 2 | Kuroda identities | kuroda_identity_1(), kuroda_identity_2() |
| 3 | Richards' transformation | richards_transform() |
| 4 | Klopfenstein optimum taper | klopfenstein_taper_lnz() |
| 5 | Load-pull analysis | load_pull_pout_dbm() |
| 6 | Higher-order mode cutoff | microstrip_max_frequency() |

## L9: Research Frontiers (Partial)

| # | Topic | Status |
|---|-------|--------|
| 1 | mmWave/THz CMOS circuits | Documented in course-tree.md |
| 2 | RIS (Reconfigurable Intelligent Surfaces) | Documented in gap-report.md |
| 3 | AI-assisted impedance matching | Documented in gap-report.md |
| 4 | Quantum-limited parametric amplifiers | Documented — no implementation |
