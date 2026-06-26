# Course Tree — mini-microwave-circuit

## Prerequisites

```
Algebra/Trigonometry
    |
Complex Numbers ──────── Phasors
    |                        |
Transmission Line Theory ───┤
    |                        |
Network Theory (Z/Y params)  |
    |                        |
    └──── S-Parameters ─────┘
              |
    ┌─────────┼─────────┐
    |         |         |
Smith Chart  Matching  Filter Theory
    |         |         |
    └──── Amplifier Design ───┘
              |
    ┌─────────┼─────────┐
    |         |         |
  LNA       PA       Mixer Design
```

## Topic Dependency Graph

### Layer 0: Prerequisites
- Complex algebra
- Basic transmission line theory (Telegrapher's equations)
- Network analysis (Kirchhoff's laws)

### Layer 1: Core Microwave Fundamentals
- S-parameter definitions and properties
- Smith chart (bilinear transformation)
- Impedance matching fundamentals

### Layer 2: Passive Components
- Power dividers (Wilkinson) → depends on S-parameters + even-odd mode
- Directional couplers → depends on even-odd mode analysis
- Filters → depends on prototype + frequency transformation
- Resonators → depends on transmission line theory

### Layer 3: Active Circuits
- Stability analysis → depends on S-parameters
- Gain/noise circles → depends on S-parameters + Smith chart
- LNA design → depends on noise parameters + matching
- PA design → depends on load-pull + matching

### Layer 4: Planar Implementation
- Microstrip analysis → depends on quasi-TEM
- Coupled lines → depends on even-odd mode + microstrip
- EM simulation → depends on all above

## Future Research Directions (L9)
- mmWave/THz: beyond quasi-TEM, full-wave required
- RIS: active impedance surfaces, phase-gradient metasurfaces
- AI matching: reinforcement learning for broadband matching
- Quantum LNAs: Josephson parametric amplifiers, quantum noise limit
