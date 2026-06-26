# Course Tree — mini-plane-wave

## Prerequisite Dependencies

```
mini-circuit-analysis (1.)
  └─ Complex impedance, transmission lines
      │
mini-electromagnetic-wave (7.)
  ├─ mini-plane-wave (7.this) ◄── YOU ARE HERE
  │   ├─ Prerequisites:
  │   │   ├─ Vector calculus (∇, curl, divergence)
  │   │   ├─ Maxwell's equations (integral/differential forms)
  │   │   ├─ Complex numbers & phasors
  │   │   ├─ Wave equation
  │   │   └─ Basic optics (refraction, reflection)
  │   │
  │   └─ Feeds into:
  │       ├─ Antenna theory (radiation from current distributions)
  │       ├─ Microwave engineering (waveguides, S-parameters)
  │       ├─ Fiber optics (modal analysis, dispersion)
  │       └─ Optical coating design (thin-film filters)
  │
  └─ mini-antenna/ (future)
      ├─ Prerequisites: mini-plane-wave (radiation integrals)
      └─ Feeds into: mini-radar-remote-sensing (13.)
```

## Internal Module Dependency Graph

```
plane_wave.h/.c  (foundation — wave parameters, fields, media)
  ├─► fresnel.h/.c       (reflection/transmission at interfaces)
  │     └─► multilayer.h/.c  (stacked interfaces, coatings)
  ├─► propagation.h/.c   (wave travel, FDTD, standing waves)
  ├─► polarization.h/.c  (Jones/Stokes, optical elements)
  └─► boundary.h/.c      (BC enforcement, surface quantities)
```

## Knowledge Tier Progression

```
Tier 0: Physics Foundation
  └─ Maxwell's equations → wave equation → Helmholtz equation
      │
Tier 1: Single Plane Wave (this module)
  ├─ Wave parameters (k, η, λ, v_p, v_g)
  ├─ Medium characterization (ε, μ, σ, tanδ)
  ├─ Polarization (Jones, Stokes, Poincaré)
  └─ Power flow (Poynting vector)
      │
Tier 2: Interface Problems
  ├─ Snell's law
  ├─ Fresnel equations (TE/TM)
  ├─ Special angles (Brewster, critical)
  ├─ Total internal reflection (Goos-Hänchen)
  └─ Boundary conditions (PEC, PMC, dielectric, impedance)
      │
Tier 3: Multilayer Structures
  ├─ Transfer matrix method
  ├─ Anti-reflection coatings (V, W)
  ├─ Bragg reflectors (DBR)
  └─ Photonic bandgaps (Bloch analysis)
      │
Tier 4: Numerical Methods
  └─ 1D FDTD (Yee algorithm, sources, ABC)
      │
Tier 5: Advanced (Partial)
  ├─ Evanescent wave physics
  ├─ Photonic bandgap engineering
  └─ Metasurface concepts (L9, documented)
```

## Research Frontiers (L9)

- **Metasurface generalized Snell's law**: Phase-gradient interfaces enable anomalous reflection/refraction beyond classical Snell's law. Key to metalenses and 6G RIS (Reconfigurable Intelligent Surfaces).
- **Topological photonics**: Robust edge states in photonic crystals, immune to disorder.
- **Non-reciprocal devices**: Breaking Lorentz reciprocity for isolators and circulators.
