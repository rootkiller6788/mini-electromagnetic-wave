# Course Alignment -- mini-maxwell-equation
## Nine-School Curriculum Mapping
### MIT -- 6.630 Electromagnetic Waves (Kong)
- Maxwell equations in differential form: maxwell_divergence(), maxwell_curl()
- Uniform plane waves: maxwell_plane_wave_create()
- Reflection and transmission: maxwell_fresnel_coefficients()
- Waveguides and resonators: maxwell_rect_waveguide_te_mode()
- Antenna radiation: maxwell_hertzian_dipole_field()
### Stanford -- EE247 Optical
- Complex permittivity: maxwell_complex_impedance()
- Dispersive media: maxwell_permittivity_lorentz(), maxwell_permittivity_drude()
- Group velocity dispersion: maxwell_gvd_parameter()
### Berkeley -- EE117 Electromagnetic Fields
- Vector calculus for EM: maxwell_gradient(), maxwell_divergence(), maxwell_curl()
- Boundary value problems: maxwell_bc_tangential_E(), maxwell_bc_normal_D()
- Poynting theorem: maxwell_poynting_instant()
### Illinois -- ECE 451 EM
- General EM field theory: All maxwell_field.h/c
- Wave propagation: All maxwell_wave.h/c
### Michigan -- EECS 411 Microwave
- Transmission lines: maxwell_coax_impedance(), maxwell_microstrip_impedance()
- S-parameters: maxwell_z_to_s_params(), maxwell_s_to_db()
- Waveguides: maxwell_rect_waveguide_te_mode()
### Georgia Tech -- ECE 6350 Computational EM
- FDTD method: maxwell_fdtd_step(), maxwell_fdtd_update_E/H()
- CFL condition: maxwell_fdtd_cfl_dt()
### TU Munich -- High-Frequency Engineering
- Microwave circuits: S-parameter computation
- Antenna fundamentals: Hertzian dipole analysis
### ETH -- 227-0455 EM
- Numerical EM methods: FDTD implementation
- Precise field computation: Discrete differential operators
### Tsinghua -- Electromagnetic Fields
- Static fields: maxwell_point_charge_E(), maxwell_infinite_wire_B()
- Time-varying fields: maxwell_plane_wave_create(), FDTD
- EM energy and power: Poynting vector and energy density functions
## Textbook Mapping
- Ulaby & Ravaioli (2015): Ch.3-10 covered
- Balanis (2012): Ch.2-8 covered
- Pozar (2012): Ch.1-4 covered
- Jackson (1999): Ch.5-9 partially covered
- Taflove & Hagness (2005): Ch.2-6 covered
