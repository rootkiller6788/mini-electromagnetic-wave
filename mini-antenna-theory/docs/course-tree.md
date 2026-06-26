# Course Dependency Tree — mini-antenna-theory

## Prerequisites (what you need to know before antenna theory)

```
Mathematics
├── Vector calculus (grad, div, curl)
├── Complex numbers and phasors
├── Partial differential equations
├── Fourier transforms
└── Linear algebra (eigenvalue problems)

Electromagnetics
├── Maxwell's equations (mini-maxwell-equation)
├── Plane wave propagation (mini-plane-wave)
├── Transmission line theory (mini-transmission-line)
├── Waveguides and cavities (mini-waveguide-cavity)
└── Static field theory (mini-static-field)

Signal Processing (optional)
├── FFT for pattern computation
└── Filter design for matching networks
```

## Dependency Flow Within Antenna Theory

```
L1: Definitions (antenna_theory.h)
 ├─► L2: Core Concepts (reciprocity, field regions)
 │    ├─► L3: Math Structures (potentials, Green's function)
 │    │    ├─► L4: Fundamental Laws (Friis, radar, Poynting)
 │    │    │    └─► L7: Applications (GPS, 5G, radar)
 │    │    └─► L5: Algorithms (MoM, FDTD, array synthesis)
 │    │         ├─► L6: Canonical Problems (dipole, patch, etc.)
 │    │         └─► L8: Advanced Topics (CMA, mutual coupling)
 │    └─► L5: Impedance matching
 └─► L9: Research Frontiers (RIS, THz, AI)
```

## Knowledge Prerequisites by Layer

| To Learn | You Must Know |
|----------|--------------|
| Directivity/Gain | Radiation intensity, Poynting vector |
| VSWR/Return Loss | Transmission line theory, reflection coefficient |
| Array factor | Wave interference, complex exponentials |
| Chebyshev synthesis | Chebyshev polynomials, sidelobe control |
| Patch antenna design | Cavity model, fringing fields, microstrip lines |
| MoM for wires | Integral equations, Green's function, linear algebra |
| FDTD | Yee grid, CFL condition, absorbing boundary conditions |
| CMA | Eigenvalue problems, MoM impedance matrix |
| Radar range equation | Friis equation, RCS concept, noise figure |
