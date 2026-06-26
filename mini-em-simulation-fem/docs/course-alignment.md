# Course Alignment — FEM for EM Simulation

## Nine-School Curriculum Mapping

### MIT 6.630 — Electromagnetic Waves

| MIT Topic | Our Implementation | Coverage |
|-----------|-------------------|----------|
| Finite element discretization | em_mesh.h, em_element.h | ✓ |
| Edge elements for EM | em_shape_whitney_2d(), em_shape_whitney_curl_2d() | ✓ |
| Absorbing boundary conditions | em_boundary.h (1st/2nd-order ABC, PML) | ✓ |
| S-parameter extraction | em_extract_sparams_2port() | ✓ |
| Scattering analysis | ex_waveguide_2d.c | ✓ |
| Cavity resonators | ex_cavity_eigenmodes.c | ✓ |

### Stanford EE359 — Wireless Communications (EM aspects)

| Stanford Topic | Our Implementation | Coverage |
|----------------|-------------------|----------|
| Antenna far-field | em_far_field_pattern_2d() | ✓ |
| Radar cross section | em_compute_rcs_2d() | ✓ |

### ETH 227-0455 — Electromagnetic Fields and Waves

| ETH Topic | Our Implementation | Coverage |
|-----------|-------------------|----------|
| Whitney elements | Full Whitney 1-form implementation | ✓ |
| hp-FEM for Maxwell | Hierarchical basis type defined | Partial |
| Sparse linear solvers | CG, PCG, GMRES | ✓ |
| Eigenvalue problems | em_power_iteration() | ✓ |

### Berkeley EE117 — Electromagnetic Fields and Waves

| Berkeley Topic | Our Implementation | Coverage |
|----------------|-------------------|----------|
| Numerical methods for EM | Full FEM pipeline | ✓ |
| Waveguide analysis | ex_waveguide_2d.c | ✓ |

### Illinois ECE 451 — EM Waves

| Illinois Topic | Our Implementation | Coverage |
|----------------|-------------------|----------|
| FEM for wave problems | Helmholtz equation solver | ✓ |
| Mesh quality metrics | em_mesh_compute_quality() | ✓ |

### Michigan EECS 411 — Microwave Circuits

| Michigan Topic | Our Implementation | Coverage |
|----------------|-------------------|----------|
| Full-wave FEM | Assembly and solver pipeline | ✓ |
| Radiation conditions | em_bc_radiation_*_2d() | ✓ |
| Port excitation | em_rhs_point_source_2d() | ✓ |

### Georgia Tech ECE 6350 — Applied EM

| Georgia Tech Topic | Our Implementation | Coverage |
|--------------------|-------------------|----------|
| Sparse FEM for EM | CSR matrix assembly | ✓ |
| RCS computation | em_compute_rcs_2d() | ✓ |
| Error estimation | em_error_estimator_zz() | ✓ |

### TU Munich — High-Frequency Engineering

| TUM Topic | Our Implementation | Coverage |
|-----------|-------------------|----------|
| Scattering parameters | em_extract_sparams_2port() | ✓ |
| Absorbing boundaries | em_boundary.c | ✓ |

### Tsinghua — EM Fields and Waves

| Tsinghua Topic | Our Implementation | Coverage |
|----------------|-------------------|----------|
| FEM fundamentals | All mesh and element operations | ✓ |
| Waveguide eigenmodes | ex_cavity_eigenmodes.c | ✓ |

## Textbooks Mapped

| Textbook | Coverage |
|----------|----------|
| Jin, "FEM in Electromagnetics", 3e | Primary reference — all chapters covered |
| Zienkiewicz & Taylor, "FEM", 7e | Shape functions, assembly, error estimation |
| Monk, "FEM for Maxwell's Equations" | Whitney elements, de Rham complex |
| Saad, "Iterative Methods for Sparse Linear Systems", 2e | CG, GMRES, CSR format |
| Balanis, "Antenna Theory", 4e | Far-field, radiation patterns |
| Berenger, JCP 1994 | PML absorbing layer |