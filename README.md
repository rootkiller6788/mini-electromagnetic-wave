# Mini Electromagnetic Wave

A collection of **from-scratch, zero-dependency C implementations** of university-level electromagnetic wave theory and microwave engineering. Each module maps to MIT (and other top-tier university) courses, bridging theory and practice by translating textbook equations into runnable C code.

## Sub-Modules

| Sub-Module | Topics | Key Courses |
|------------|--------|-------------|
| [mini-antenna-theory](mini-antenna-theory/) | Antenna arrays, beamforming, impedance matching, MoM/FDTD methods, dipole/patch/horn/reflector types | MIT 6.630, Stanford EE359, Berkeley EE117 |
| [mini-em-simulation-fem](mini-em-simulation-fem/) | Finite element mesh & assembly, shape functions, ABC/PML boundaries, sparse solvers, S-parameter extraction | MIT 6.630, Stanford EE256, Georgia Tech ECE 6350 |
| [mini-maxwell-equation](mini-maxwell-equation/) | Maxwell's equations, vector calculus & fields, EM sources & boundary conditions, Poynting theorem, wave solutions | MIT 6.630, Berkeley EE117, Illinois ECE 451 |
| [mini-microwave-circuit](mini-microwave-circuit/) | Matching networks, microstrip/stripline/CPW analysis, filter design, power dividers/couplers, S-parameters, Smith chart | MIT 6.630, UMich EECS 411, Stanford EE359 |
| [mini-plane-wave](mini-plane-wave/) | Boundary conditions at interfaces, Fresnel equations, multilayer TMM, polarization (Jones & Stokes), wave propagation | MIT 6.630, Stanford EE247, Berkeley EE117 |
| [mini-static-field](mini-static-field/) | Boundary value problems, electrostatics, magnetostatics, Green's functions, multipole expansion, numerical methods | MIT 6.630, Illinois ECE 451, Berkeley EE117 |
| [mini-transmission-line](mini-transmission-line/) | Impedance transformation & matching, distributed parameters, S-parameters, Smith chart, time-domain TDR | MIT 6.630, UMich EECS 411, Stanford EE359 |
| [mini-waveguide-cavity](mini-waveguide-cavity/) | Rectangular & circular waveguides, cavity resonators, dispersion diagrams, mode analysis, quality factor | MIT 6.630, Stanford EE247, Berkeley EE117 |

## Design Philosophy

- **Zero external dependencies** — pure C (C99/C11), only `libc` and `libm`
- **Self-contained modules** — each directory has its own `Makefile`, `include/`, `src/`, `examples/`, `demos/`, `tests/`
- **Theory-to-code mapping** — every module includes `docs/` with course-alignment notes
- **Practical demos** — antenna pattern computation, FEM field solvers, Smith chart visualization, waveguide mode analysis

## Building

Each module is standalone. Navigate to a module directory and run:

```bash
cd mini-antenna-theory
make all    # build everything
make test   # run tests
```

Requires **GCC** and **GNU Make**.

## Project Structure

```
mini-electromagnetic-wave/
├── mini-antenna-theory/           # Antenna arrays, beamforming, impedance, MoM/FDTD, canonical types
├── mini-em-simulation-fem/        # FEM mesh, shape functions, absorbing BCs, sparse solvers
├── mini-maxwell-equation/         # Maxwell's equations, vector calculus, sources & boundaries
├── mini-microwave-circuit/        # Matching networks, microstrip, filters, S-parameters, Smith chart
├── mini-plane-wave/               # Fresnel equations, multilayer TMM, polarization formalism
├── mini-static-field/             # Electrostatics, magnetostatics, Green's functions, multipoles
├── mini-transmission-line/        # TL parameters, impedance matching, S-parameters, time-domain TDR
└── mini-waveguide-cavity/         # Rectangular & circular waveguides, cavity resonators
```

## License

MIT
