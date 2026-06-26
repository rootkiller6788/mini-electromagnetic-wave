# Course Tree -- FEM for EM Simulation

## Prerequisites

```
mini-em-simulation-fem
├── mini-maxwell-equation (Maxwell's equations, wave equation, Helmholtz)
├── mini-static-field (electrostatics, magnetostatics basics)
├── mini-plane-wave (wave propagation, wavenumber, impedance)
└── mini-waveguide-cavity (modal analysis, boundary conditions)
```

## Dependency Graph

```
Vector Calculus (grad, div, curl)
    |
    |--> Maxwell's Equations (integral/differential form)
            |
            |--> Helmholtz Equation (frequency-domain wave equation)
                    |
                    |--> Weak Formulation
                            |
                            |--> Galerkin FEM Discretization <-- THIS MODULE
                                    |
                                    |--> Shape Function Design
                                    |--> Element Matrix Computation
                                    |--> Global Assembly (CSR sparse)
                                    |--> Boundary Condition Imposition
                                    |--> Linear System Solution
                                    +--> Postprocessing & S-parameters
```

## Downstream Consumers

```
mini-em-simulation-fem
    |
    |--> mini-microwave-circuit (filter design, S-matrix extraction)
    |--> mini-antenna-theory (radiation pattern, gain, RCS)
    |--> mini-emc-signal-integrity (shielding effectiveness, crosstalk)
    +--> mini-radar-remote-sensing (scattering, target RCS)
```

## Internal Module Structure

```
mini-em-simulation-fem/
|
|-- L1: fem_mesh.h/c          <-- Mesh topology data structures
|     |
|     |-- L2/L3: fem_element.h/c  <-- Shape functions, quadrature, Jacobian
|     |     |
|     |     |-- L5: fem_assembly.h/c  <-- Global matrix assembly
|     |     |     |
|     |     |     |-- L5: fem_boundary.h/c  <-- Boundary conditions
|     |     |     |
|     |     |     +-- L5: fem_solver.h/c  <-- Linear system solvers
|     |     |
|     |     +-- L6: examples/  <-- Helmholtz, cavity, waveguide
|     |
|     +-- L6: fem_postprocess.h/c  <-- S-params, far-field, RCS, ZZ error
|
|-- L4: fem_formal.lean  <-- Formal theorems
|
+-- L7-L9: docs/  <-- Knowledge documentation
```
