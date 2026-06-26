# Course Tree — mini-waveguide-cavity

## Prerequisites

This module depends on knowledge from:

```
mini-waveguide-cavity
├── mini-maxwell-equation          ← Maxwell's equations, boundary conditions
├── mini-plane-wave                ← Wave propagation, impedance, Poynting vector
├── mini-transmission-line         ← Telegrapher's equations, S-parameters, matching
├── mini-static-field              ← Laplace/Poisson equation, separation of variables
├── mini-signal-basis              ← Fourier analysis, complex phasors
└── mini-filter-theory             ← Filter prototype synthesis (Chebyshev, Butterworth)
```

## Dependency Graph

```
Level 1: Maxwell Equations → Wave Equation → Helmholtz Equation
Level 2: Separation of Variables → Rectangular/Cylindrical Eigenfunctions
Level 3: Cutoff Conditions → Mode Classification → Propagation Parameters
Level 4: Cavity Boundary Conditions → Standing Waves → Resonant Frequencies
Level 5: Q-Factor Theory → Coupling Mechanisms → Filter Synthesis
Level 6: Network Analysis → S-Parameters → Matching Networks
```

## What This Module Teaches (Forward Dependencies)

This module is prerequisite for:

- `mini-microwave-circuit` — Waveguide components, circulators, isolators
- `mini-antenna-theory` — Aperture antennas, waveguide slot arrays, horn antennas
- `mini-em-simulation-fem` — Waveguide eigenmode solvers, cavity mode analysis
- `mini-radar-remote-sensing` — Waveguide front-ends for radar systems
- `mini-wireless-mobile-comm` — Waveguide filters for base stations
