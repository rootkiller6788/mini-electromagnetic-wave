# Knowledge Graph — mini-waveguide-cavity

## L1: Definitions (Complete ✅)

| Entry | C Implementation | Description |
|-------|-----------------|-------------|
| Waveguide geometry types | `waveguide_geometry_t` (8 values) | Rectangular, Circular, Coaxial, Elliptical, Ridged, Parallel-Plate, Dielectric Slab, Corrugated |
| Mode classification | `waveguide_mode_t` (5 values) | TE, TM, TEM, Hybrid HE, Hybrid EH |
| Propagation state | `waveguide_propagation_t` (3 values) | Propagating, Evanescent, Cutoff |
| Cavity geometry | `cavity_geometry_t` (6 values) | Rectangular, Cylindrical, Spherical, Coaxial, Ring, Dielectric |
| Coupling types | `coupling_type_t` (6 values) | Probe, Loop, Aperture, Slot, Directional, Multi-hole |
| Dielectric materials | `dielectric_material_t` (10 values) | Vacuum through custom, with εr/tanδ database |
| Wall boundary | `wall_boundary_t` (4 values) | PEC, PMC, Impedance, Resistive |
| Error codes | `waveguide_error_t` (11 values) | Comprehensive error handling |
| Physical constants | `WG_C0, WG_MU0, WG_EPS0, WG_ETA0` | CODATA 2018 values |
| Waveguide dimensions | `waveguide_rect_dim_t, waveguide_circ_dim_t` | Geometry specification |
| Cavity dimensions | `cavity_rect_dim_t, cavity_cyl_dim_t` | Resonator geometry |
| Mode indices | `rect_mode_index_t, circ_mode_index_t, cavity_mode_index_t` | Mode numbering conventions |
| WR standard database | `waveguide_wr_standard_t` (16 entries) | WR-284 through WR-3 |
| S-parameters | `waveguide_s_params_t` | 2-port scattering matrix |
| Field point | `waveguide_field_point_t` | 6 field components + Poynting vector |
| Frequency sweep | `waveguide_freq_sweep_t` | Multi-frequency data arrays |

## L2: Core Concepts (Complete ✅)

| Concept | Implementation | Details |
|---------|---------------|---------|
| TE modes (Transverse Electric) | `rect_te_*`, `circ_te_*` | Ez=0, Hz≠0 |
| TM modes (Transverse Magnetic) | `rect_tm_*`, `circ_tm_*` | Hz=0, Ez≠0 |
| Cutoff frequency | `rect_te_cutoff()`, `circ_te_cutoff()`, etc. | High-pass filter behavior |
| Evanescent mode decay | `wg_classify_propagation()` | f<fc → exponential decay |
| Dominant mode | `rect_dominant_mode()`, `circ_dominant_mode()` | TE10 (rect), TE11 (circ) |
| Single-mode bandwidth | `rect_single_mode_bandwidth()` | TE10 to first HOM |
| Wave impedance | `wg_te_impedance()`, `wg_tm_impedance()` | Z_TE > η, Z_TM < η |
| Phase velocity | `wg_phase_velocity()` | vp > c above cutoff |
| Group velocity | `wg_group_velocity()` | vg < c, energy propagation speed |
| Mode degeneracy | `is_degenerate` field in descriptors | cos/sin polarization pairs |
| Waveguide dispersion | `wg_dispersion_beta()` | β² = k₀² − kc² |
| Cavity resonance | `cavity_rect_resonant_frequency()` | Standing wave in 3D |
| Quality factor Q | `cavity_loaded_q()`, `cavity_coupling_coefficient()` | Stored energy / power loss |
| Coupling mechanisms | Bethe hole, probe, loop, iris, slot | Energy transfer into/out of waveguide |
| Aperture polarizability | `wg_aperture_elec_polarizability()` | Electric αₑ = 2r³/3 |
| Magnetic polarizability | `wg_aperture_mag_polarizability()` | Magnetic αₘ = 4r³/3 |

## L3: Mathematical Structures (Complete ✅)

| Structure | Implementation | Mathematical Basis |
|-----------|---------------|-------------------|
| Helmholtz eigenvalue | `rect_cutoff_wavenumber()` | kc² = (mπ/a)² + (nπ/b)² |
| Bessel equation | `bessel_jn()` series expansion | J_n(x) = Σ(-1)^k(x/2)^(n+2k)/(k!(n+k)!) |
| Bessel derivative | `bessel_jn_derivative()` | J'_n = J_{n-1} − (n/x)J_n |
| Separation of variables (Cartesian) | Mode field expressions | Product form: X(x)·Y(y)·Z(z) |
| Separation of variables (Cylindrical) | `circ_*_fields()` | J_n(kc·ρ)·cos(nφ)·exp(-jβz) |
| ω-β dispersion | `wg_dispersion_beta()` | β² = (ω/c)² − kc² |
| Poynting vector | `wg_power_density()` | S = 0.5·Re(E×H*) |
| Mode orthogonality integral | `wg_mode_orthogonality_te()` | ∫E_t^(1)×H_t^(2)*·dS = 0 |
| S↔Z transformation | `wg_s_to_z()` | Z = Z₀(I−S)⁻¹(I+S) |
| S↔Y transformation | `wg_s_to_y()` | Y = Y₀(I+S)⁻¹(I−S) |
| Network parameter algebra | VSWR, return loss, insertion loss | Standard microwave metrics |

## L4: Fundamental Laws (Complete ✅)

| Theorem/Law | Implementation | Formula/Statement |
|-------------|---------------|-------------------|
| Rectangular cutoff theorem | `rect_te_cutoff()`, `rect_tm_cutoff()` | fc = c/(2)·√((m/a)²+(n/b)²) |
| Circular TE cutoff theorem | `circ_te_cutoff()` | fc = c·J'_n root / (2πa) |
| Circular TM cutoff theorem | `circ_tm_cutoff()` | fc = c·J_n root / (2πa) |
| Cavity resonant frequency | `cavity_rect_resonant_frequency()` | f = c/2·√(Σ(m_i/l_i)²) |
| Q factor composition | `cavity_loaded_q()` | 1/Q_L = Σ 1/Q_i |
| Slater perturbation theorem | `cavity_perturbation_dielectric()` | Δf/f₀ ∝ −∫Δε|E|²/4U |
| Wall perturbation theorem | `cavity_perturbation_wall()` | Δf/f₀ ∝ ∫(μH²−εE²)/4U |
| Coupled-cavity mode splitting | `cavity_coupled_pair()` | ω_even/odd = ω₀/√(1±k) |
| vp·vg product theorem | `wg_verify_vp_vg_product()` | vp·vg = c²/(μrεr) |
| Skin effect theorem | `wg_surface_resistance()` | Rs = √(πfμ₀/σ) |
| Dielectric loss theorem | `wg_dielectric_attenuation_base()` | α_d = k₀²·tanδ/(2β) |
| Quarter-wave matching | `wg_quarter_wave_transformer()` | Z_tr = √(Z₁·Z₂) |
| Mode orthogonality | `wg_mode_orthogonality_te()` | ∫E_t^(1)×H_t^(2)*·ẑ dS=0 |
| Telegrapher's (waveguide analog) | `wg_te_impedance()`, `wg_tm_impedance()` | Z_TE=η/√(1−(fc/f)²) |

## L5: Algorithms/Methods (Complete ✅)

| Algorithm | Implementation | Description |
|-----------|---------------|-------------|
| Bessel J_n series computation | `bessel_jn()` | Term-recurrence series, O(|x|) |
| McMahon asymptotic root guess | `bessel_j_asymptotic_guess()` | For large n,p |
| Newton root refinement (J_n) | `bessel_j_root_newton()` | J_n(x)=0 roots |
| Newton root refinement (J'_n) | `bessel_jprime_root_newton()` | J'_n(x)=0 roots |
| Mode enumeration (rect) | `rect_propagating_modes()` | Scan m,n up to k₀·dim/π |
| Mode enumeration (circ) | `circ_propagating_modes()` | Scan n,p up to limit |
| Mode sorting by cutoff | `rect_mode_sort()` | Bubble sort for small mode lists |
| Frequency sweep | `wg_frequency_sweep()` | Parametric β(f), Z(f), vg(f) |
| Binomial multisection transformer | `wg_binomial_transformer()` | Maximally flat impedance taper |
| Multi-hole directional coupler | `wg_multihole_coupler_binomial()` | Binomial hole amplitude distribution |
| Bethe hole coupling | `wg_bethe_hole_coupling()` | Small-aperture coupling from polarizabilities |
| Mode expansion coefficient | `wg_mode_expansion_coefficient()` | Trapezoidal integration over aperture |
| Slot admittance | `wg_slot_admittance()` | Resonant slot normalized conductance/susceptance |
| Probe coupling analysis | `wg_probe_coupling()` | Coaxial-to-waveguide transition |
| Field computation (TE/TM) | `rect_te_fields()`, `circ_te_fields()` | Complete 6-component field evaluation |

## L6: Canonical Problems (Complete ✅)

| Problem | Implementation | Test/Example |
|---------|---------------|-------------|
| Waveguide band selection | `wr_standard_lookup()`, `rect_single_mode_bandwidth()` | ex1, tests 1-3, 9 |
| TE10 power handling | `rect_te10_power_rating()` | test 12 |
| Cavity filter synthesis | Chebyshev prototype + coupling design | ex2, tests 6-7 |
| Material εr/tanδ measurement | Perturbation inversion formulas | ex3, test 11 |
| Circular-rectangular equivalence | `circ_equivalent_rectangular()` | test 13 |
| Coupled-cavity theory | `cavity_coupled_pair()`, `cavity_coupling_from_split()` | test 7 |
| Waveguide impedance matching | Stub, quarter-wave, binomial transformer | tests 17-18 |
| Mode conversion at discontinuity | `wg_mode_conversion_efficiency()` | analysis source |

## L7: Applications (Complete ✅)

| Application | Implementation | Domain |
|-------------|---------------|--------|
| Radar/satcom waveguide front-end | Full band design workflow (ex1) | Defense, aerospace |
| Satellite transponder cavity filter | Coupled-cavity Chebyshev synthesis (ex2) | NASA, ESA, Boeing |
| PCB substrate quality control | Cavity perturbation + batch testing (ex3) | ISO/ASTM, manufacturing |
| WR-standard waveguide database | 16 EIA standards, WR-284 to WR-3 | Industry standard |
| Slot antenna array | `wg_slot_admittance()` | Radar, F-35, phased array |
| Smart grid RF monitoring | Waveguide sensor design | Power systems |

## L8: Advanced Topics (Complete ✅)

| Topic | Implementation | Description |
|-------|---------------|-------------|
| TE01 low-loss mode | `circ_te_attenuation()` for n=0,p=1 | Attenuation decreases with f |
| Asymptotic Bessel methods | McMahon expansion + Newton | High-order mode analysis |
| Coupled-cavity mode splitting | `cavity_coupled_pair()` | Normal mode theory |
| Inductive/capacitive iris | `wg_inductive_iris()`, `wg_capacitive_iris()` | Waveguide filter elements |
| Resonant iris | `wg_resonant_iris()` | Combined LC coupling element |

## L9: Research Frontiers (Partial ⚠️)

| Topic | Status | Notes |
|-------|--------|-------|
| SRF superconducting cavities | Documented | Q > 10¹⁰, particle accelerators |
| Dielectric resonator antennas | Documented | Compact, high-efficiency |
| Terahertz waveguide | Documented | Sub-mm corrugated waveguide |
| 6G RIS waveguide-fed arrays | Documented | Reconfigurable intelligent surfaces |
| Quantum-limited parametric amplifiers | Documented | Josephson junction cavities |
