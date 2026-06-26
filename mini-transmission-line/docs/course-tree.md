# Course Tree — Transmission Line Theory

## Prerequisite Dependencies

```
mini-electronic-info/
│
├── 0. mini-signal-system-theory ─────┐
│   • Fourier/Laplace transforms      │
│   • Complex numbers                 │
│   • LTI system theory               │
│                                      │
├── 1. mini-circuit-analysis ─────────┤
│   • Kirchhoff's laws               │
│   • Impedance/admittance           │
│   • Two-port networks              │
│                                      │
├── 7. mini-electromagnetic-wave ─────┤
│   ├── mini-transmission-line ◄──────┘  (this module)
│   │   • Telegrapher's equations
│   │   • Propagation constant
│   │   • Smith chart
│   │   • Impedance matching
│   │   • S-parameters / ABCD
│   │   • TDR / transient analysis
│   │   • Stability analysis
│   │
↓   ↓ (feeds into)
│
├── 2. mini-analog-electronics
│   • RF amplifier matching (L8)
│   • Oscillator stability
│
├── 5. mini-communication-principle
│   • Channel modelling with ISI
│   • Eye diagrams for digital comm
│
├── 11. mini-wireless-mobile-comm
│   • Antenna feed networks
│   • RF front-end design
│
├── 13. mini-radar-remote-sensing
│   • TDR for target ranging
│   • Transmission line pulse forming
│
├── 18. mini-emc-signal-integrity
│   • PCB trace impedance
│   • Crosstalk modelling
│   • Signal integrity analysis
│
└── 19. mini-electronic-mfg-test
    • TDR for PCB testing
    • VNA measurements
```

## Internal Module Dependency Tree

```
TL_Parameters (L1)
    │
    ├── TL_Propagation (L1) —— tl_propagation_compute()
    │       │
    │       ├── TL_CharacteristicImpedance (L1)
    │       │       │
    │       │       └── TL_Reflection (L1) —— tl_reflection_compute()
    │       │               │
    │       │               ├── TL_Impedance (L4)
    │       │               │   ├── tl_input_impedance()
    │       │               │   ├── tl_Z_in_quarter_wave()
    │       │               │   └── tl_VSWR() / tl_return_loss()
    │       │               │
    │       │               └── TL_SmithChart (L5)
    │       │                   ├── smith_from_normalised_Z()
    │       │                   ├── smith_move_toward_generator()
    │       │                   └── smith_intersect_vswr_r()
    │       │
    │       └── TL_ABCDMatrix (L1) —— tl_abcd_compute()
    │               │
    │               ├── TL_SParameters (L1) —— tl_abcd_to_sparams()
    │               │   ├── tl_S_to_Z() / tl_Z_to_S()
    │               │   ├── tl_S_to_T() / tl_T_to_S()
    │               │   ├── tl_Gamma_in() / tl_Gamma_out()
    │               │   ├── tl_rollett_stability_K() (L8)
    │               │   └── tl_deembed()
    │               │
    │               └── TL_Cascade —— tl_abcd_cascade_N()
    │
    ├── TL_Matching (L5 / L6)
    │   ├── tl_match_quarter_wave()
    │   ├── tl_match_single_stub()
    │   ├── tl_match_double_stub()
    │   ├── tl_match_L_section()
    │   ├── tl_taper_exponential() / klopfenstein() (L8)
    │   └── tl_match_binomial/chebyshev_transformer()
    │
    └── TL_Transient (L6)
        ├── tl_bounce_diagram()
        ├── tl_tdr_locate_fault()
        ├── tl_step_response() / tl_pulse_response()
        ├── tl_eye_diagram()
        └── tl_lossy_transient_bergeron()

TL_Parameters_Geometry (L1)
    ├── tl_coax_compute()
    ├── tl_microstrip_compute()
    ├── tl_stripline_compute()
    ├── tl_twin_lead_compute()
    ├── tl_twisted_pair_compute()
    ├── tl_cpw_compute()
    └── tl_skin_depth() / tl_ac_resistance()
```

## Research Frontier L9 Topics

These topics are beyond the current implementation scope but are
identified as natural extensions:

1. **Metamaterial Transmission Lines (CRLH)**
   - Composite Right/Left-Handed TLs
   - Negative refractive index at microwave frequencies
   - Dispersion engineering for broadband/dual-band devices
   - Reference: Caloz & Itoh (2005)

2. **Terahertz Transmission Lines**
   - Plasmonic waveguides (SPP — Surface Plasmon Polariton)
   - Graphene-based interconnects for on-chip THz communication
   - High-frequency loss mechanisms (radiation, surface roughness)
   - Reference: Akyildiz & Jornet (2010)

3. **Quantum Transmission Lines**
   - Superconducting TLs for qubit interconnects
   - Josephson junction transmission lines
   - Quantum noise in TLs at millikelvin temperatures
   - Reference: Devoret (2013), Blais et al. (2004)
