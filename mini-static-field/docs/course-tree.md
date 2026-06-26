# Course Tree — mini-static-field

## Prerequisite Dependency Graph

```
Vector Calculus (div, grad, curl)
├── Coordinate Systems (Cartesian, Spherical, Cylindrical)
├── Differential Equations (ODE → PDE)
│   └── Partial Differential Equations (Poisson, Laplace)
├── Physics Foundations
│   ├── Mechanics (force, energy, work)
│   └── Charge and Current Concepts
│
└── mini-static-field (this module)
    ├── Electrostatics
    │   ├── Coulomb's Law
    │   ├── Gauss's Law
    │   ├── Electric Potential & Energy
    │   ├── Method of Images
    │   ├── Capacitance
    │   └── Boundary Value Problems
    │       ├── Finite Difference (FDM)
    │       ├── Finite Element (FEM)
    │       ├── Method of Moments (MoM)
    │       └── Separation of Variables
    │
    ├── Magnetostatics
    │   ├── Biot-Savart Law
    │   ├── Ampère's Law
    │   ├── Vector Potential
    │   ├── Inductance
    │   └── Magnetic Dipole
    │
    ├── Multipole Expansion
    │   ├── Legendre Polynomials
    │   ├── Spherical Harmonics
    │   └── Far-Field Approximation
    │
    └── Green's Functions
        ├── Free-Space Green's Function
        ├── Dirichlet Green's Functions
        └── Neumann Green's Functions
```

## Downstream Dependencies

Modules that depend on `mini-static-field`:
- `mini-maxwell-equation` — Full time-varying Maxwell's equations
- `mini-transmission-line` — TL parameters (L, C from static fields)
- `mini-antenna-theory` — Near-field antenna analysis uses static field concepts
- `mini-microwave-circuit` — Lumped element models
- `mini-em-simulation-fem` — FEM extends from static field solver
- `mini-plane-wave` — Wave propagation in media (static fields are the DC limit)
