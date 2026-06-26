# Knowledge Graph — FEM for EM Simulation

## L1: Definitions

| # | Concept | C Implementation | Description |
|---|---------|-----------------|-------------|
| 1 | FemMesh | em_mesh.h typedef | Top-level mesh structure (nodes, edges, faces, elements, materials) |
| 2 | FemNode | em_mesh.h typedef | Spatial coordinate (x,y,z) |
| 3 | FemEdge | em_mesh.h typedef | 1D topological entity connecting two nodes |
| 4 | FemFace | em_mesh.h typedef | 2D boundary/interior face with normal |
| 5 | FemElement | em_mesh.h typedef | Finite element with type, connectivity, material props |
| 6 | FemMaterial | em_mesh.h typedef | Material parameters (epsilon_r, mu_r, sigma, tan_delta) |
| 7 | FemElementType | em_mesh.h enum | 16 element types (TRI3 to EDGE6) |
| 8 | FemBoundaryType | em_mesh.h enum | 9 BC types (PEC, PMC, ABC, PML, etc.) |
| 9 | FemBasisType | em_mesh.h enum | Scalar Lagrange, Vector Whitney, Hierarchical |
| 10 | FemSparseCSR | em_assembly.h typedef | Compressed Sparse Row matrix format |
| 11 | FemAssembly | em_assembly.h typedef | Global system (K, M, b, u) |
| 12 | FemSolverParams | em_solver.h typedef | Solver configuration |
| 13 | FemSParams | em_postprocess.h typedef | S-parameter matrix |
| 14 | FemComplex | em_postprocess.h typedef | Complex number representation |
| 15 | FemSolverType | em_solver.h enum | CG, GMRES, LU, Jacobi, GS |
| 16 | FemPrecondType | em_solver.h enum | None, Jacobi, SSOR, ILU0 |

## L2: Core Concepts

| # | Concept | Implementation | Reference |
|---|---------|----------------|-----------|
| 1 | Weak formulation of Helmholtz | em_elem_stiffness_helmholtz_2d() | Jin Ch.2 |
| 2 | Galerkin method | em_assemble_helmholtz_2d() | Hughes Ch.1 |
| 3 | Shape functions (Lagrange P1/P2) | em_shape_tri3_eval(), em_shape_tri6_eval() | Zienkiewicz Ch.4 |
| 4 | Whitney/Nedelec edge elements | em_shape_whitney_2d() | Bossavit (1998) |
| 5 | Mesh generation (structured) | em_mesh_generate_rect2d() | Jin Sec 2.3 |
| 6 | Mesh refinement (h-refinement) | em_mesh_refine_uniform() | Zienkiewicz Ch.15 |
| 7 | Dirichlet BC imposition | em_apply_dirichlet_bc() | Hughes Sec 3.7 |
| 8 | Neumann BC imposition | em_apply_neumann_bc_2d() | Jin Sec 3.4 |
| 9 | S-parameter extraction | em_extract_sparams_2port() | Jin Ch.10 |
| 10 | Radiation boundary condition | em_bc_radiation_1st_2d() | Bayliss-Turkel (1980) |

## L3: Mathematical Structures

| # | Structure | Implementation |
|---|-----------|----------------|
| 1 | Barycentric coordinates | em_shape_tri3_barycentric() |
| 2 | Gauss-Legendre quadrature | em_quadrature_gauss_legendre_1d() |
| 3 | Jacobian mapping (reference->physical) | em_jacobian_tri3(), em_jacobian_quad4() |
| 4 | Gradient transformation (J^{-T}) | em_grad_transform_2d() |
| 5 | CSR sparse matrix | FemSparseCSR, em_csr_*() |
| 6 | Partition of unity property | Verified in 	est_element.c |
| 7 | Discrete de Rham complex | em_formal.lean (DeRhamDegree) |
| 8 | Whitney curl computation | em_shape_whitney_curl_2d() |
| 9 | Energy inner products | em_compute_electric_energy() |

## L4: Fundamental Laws

| # | Theorem/Law | Code/Proof |
|---|-------------|------------|
| 1 | Cea's Lemma (best approximation) | em_formal.lean theorem cea_lemma_optimality |
| 2 | Discrete Poynting theorem | em_formal.lean theorem discrete_poynting_theorem |
| 3 | Partition of unity for shape functions | em_formal.lean theorem partition_of_unity |
| 4 | Lagrange Kronecker delta property | em_formal.lean theorem lagrange_kronecker_delta |
| 5 | S-parameter reciprocity | em_formal.lean theorem s_parameter_reciprocity |
| 6 | FEM consistency (order O(h^p)) | em_formal.lean theorem em_consistency_order |
| 7 | Babuska-Brezzi inf-sup condition | em_formal.lean structure InfSupCondition |
| 8 | Whitney eliminates spurious modes | em_formal.lean theorem whitney_eliminates_spurious_modes |
| 9 | Discrete de Rham commutativity | em_formal.lean theorem discrete_de_rham_commute_* |
| 10 | Helmholtz equation weak form positivity | Verified in 	est_element.c stiffness test |

## L5: Algorithms/Methods

| # | Algorithm | Implementation |
|---|-----------|----------------|
| 1 | Element stiffness assembly | em_elem_stiffness_helmholtz_2d() |
| 2 | Element mass matrix | em_elem_mass_matrix_2d() |
| 3 | Global matrix assembly (scatter-add) | em_assemble_helmholtz_2d() |
| 4 | Conjugate Gradient (CG) | em_cg_solve() |
| 5 | Preconditioned CG (Jacobi) | em_pcg_jacobi_solve() |
| 6 | GMRES(m) with Arnoldi | em_gmres_solve() |
| 7 | Power iteration (eigenvalue) | em_power_iteration() |
| 8 | 1st-order radiation ABC | em_bc_radiation_1st_2d() |
| 9 | 2nd-order radiation ABC | em_bc_radiation_2nd_2d() |
| 10 | PML stretching | em_pml_stretch_factor() |
| 11 | Zienkiewicz-Zhu error estimator | em_error_estimator_zz() |
| 12 | Far-field computation | em_far_field_pattern_2d() |
| 13 | RCS computation | em_compute_rcs_2d() |
| 14 | Uniform mesh refinement | em_mesh_refine_uniform() |
| 15 | Field evaluation (point interpolation) | em_evaluate_field() |

## L6: Canonical Problems

| # | Problem | Example |
|---|---------|---------|
| 1 | 2D Helmholtz with Dirichlet BCs | ex_helmholtz_2d.c |
| 2 | Cavity eigenmode analysis | ex_cavity_eigenmodes.c |
| 3 | Waveguide scattering with dielectric obstacle | ex_waveguide_2d.c |
| 4 | 1D Poisson (unit test) | 	est_solver.c (test_cg_poisson) |
| 5 | Non-symmetric matrix (GMRES) | 	est_solver.c (test_gmres) |

## L7: Applications

| # | Application | Reference |
|---|-------------|-----------|
| 1 | Microwave filter design (S-parameter extraction) | em_extract_sparams_2port() |
| 2 | Antenna radiation pattern computation | em_far_field_pattern_2d() |
| 3 | EMC shielding effectiveness (energy/Q) | em_compute_q_factor() |
| 4 | Radar cross section (RCS) | em_compute_rcs_2d() |

## L8: Advanced Topics

| # | Topic | Implementation |
|---|-------|----------------|
| 1 | Whitney edge elements (H(curl) conforming) | em_shape_whitney_2d() |
| 2 | PML absorbing boundary | em_pml_stretch_factor(), em_pml_sigma_opt() |
| 3 | Adaptive mesh refinement (ZZ estimator) | em_error_estimator_zz() |
| 4 | Hierarchical and p-version elements | FemBasisType.FEM_BASIS_HIERARCHICAL (structure defined) |
| 5 | Higher-order elements (TRI6, QUAD8, HEX20) | em_shape_tri6_eval() |

## L9: Research Frontiers

| # | Topic | Notes |
|---|-------|-------|
| 1 | 6G RIS metasurface FEM modeling | Documented in course-alignment.md |
| 2 | Quantum EM simulation | Documented as future direction |
| 3 | AI-accelerated FEM (ML-based preconditioners) | Documented |