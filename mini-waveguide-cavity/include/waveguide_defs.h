/**
 * waveguide_defs.h — Core Definitions for Waveguide and Cavity Resonator Theory
 *
 * References:
 *   - Ulaby & Ravaioli, "Fundamentals of Applied Electromagnetics" (2015), Ch. 8-9
 *   - Pozar, "Microwave Engineering" (2012), Ch. 3, 6
 *   - Collin, "Foundations for Microwave Engineering" (2001), Ch. 3-5
 *   - Balanis, "Advanced Engineering Electromagnetics" (2012), Ch. 8
 *
 * Knowledge Coverage:
 *   L1 (Definitions): All struct typedefs, enums, physical constants
 *   L2 (Core Concepts): Mode types, impedance definitions, coupling types
 *
 * MIT 6.630 EM Waves · Stanford EE247 · Berkeley EE117 · Illinois ECE 451
 */

#ifndef WAVEGUIDE_DEFS_H
#define WAVEGUIDE_DEFS_H

#include <stddef.h>
#include <stdint.h>
#include <math.h>

/* ── Physical Constants (CODATA 2018) ────────────────────────────────────── */

#define WG_C0            2.99792458e8    /**< Speed of light in vacuum [m/s] */
#define WG_MU0           1.25663706212e-6 /**< Vacuum permeability [H/m] */
#define WG_EPS0          8.8541878128e-12 /**< Vacuum permittivity [F/m] */
#define WG_ETA0          376.730313668    /**< Free-space impedance [Ω] */
#define WG_PI            3.14159265358979323846

/* ── Waveguide Geometry Types ────────────────────────────────────────────── */

/** Waveguide cross-section geometry */
typedef enum {
    WG_GEO_RECTANGULAR = 0,   /**< Rectangular waveguide (a × b) */
    WG_GEO_CIRCULAR    = 1,   /**< Circular waveguide (radius r) */
    WG_GEO_COAXIAL     = 2,   /**< Coaxial transmission line */
    WG_GEO_ELLIPTICAL  = 3,   /**< Elliptical waveguide */
    WG_GEO_RIDGED      = 4,   /**< Ridged waveguide (single/double) */
    WG_GEO_PARALLEL_PLATE = 5,/**< Parallel-plate waveguide */
    WG_GEO_DIELECTRIC_SLAB = 6,/**< Dielectric slab waveguide */
    WG_GEO_CORRUGATED  = 7,   /**< Corrugated waveguide */
    WG_GEO_COUNT       = 8
} waveguide_geometry_t;

/** Waveguide mode classification */
typedef enum {
    WG_MODE_TE    = 0,  /**< Transverse Electric (H-wave): Ez = 0, Hz ≠ 0 */
    WG_MODE_TM    = 1,  /**< Transverse Magnetic (E-wave): Hz = 0, Ez ≠ 0 */
    WG_MODE_TEM   = 2,  /**< Transverse ElectroMagnetic: Ez = Hz = 0 */
    WG_MODE_HYBRID_HE = 3, /**< Hybrid HE mode (dominant Ez) */
    WG_MODE_HYBRID_EH = 4, /**< Hybrid EH mode (dominant Hz) */
    WG_MODE_COUNT = 5
} waveguide_mode_t;

/** Propagation state of a mode */
typedef enum {
    WG_PROP_PROPAGATING = 0, /**< f > fc: mode propagates (γ = jβ) */
    WG_PROP_EVANESCENT  = 1, /**< f < fc: mode decays (γ = α, real) */
    WG_PROP_CUTOFF      = 2, /**< f = fc: transition point */
    WG_PROP_COUNT       = 3
} waveguide_propagation_t;

/** Cavity resonator geometry */
typedef enum {
    WG_CAV_RECTANGULAR = 0,  /**< Rectangular cavity (a × b × d) */
    WG_CAV_CYLINDRICAL = 1,  /**< Cylindrical cavity (radius r, height d) */
    WG_CAV_SPHERICAL   = 2,  /**< Spherical cavity resonator */
    WG_CAV_COAXIAL     = 3,  /**< Coaxial cavity */
    WG_CAV_RING        = 4,  /**< Ring resonator */
    WG_CAV_DIELECTRIC  = 5,  /**< Dielectric resonator (DR) */
    WG_CAV_COUNT       = 6
} cavity_geometry_t;

/** Coupling mechanism types */
typedef enum {
    WG_COUP_PROBE      = 0,  /**< Electric probe (coaxial-to-waveguide) */
    WG_COUP_LOOP       = 1,  /**< Magnetic loop coupling */
    WG_COUP_APERTURE   = 2,  /**< Aperture/iris coupling (Bethe hole) */
    WG_COUP_SLOT       = 3,  /**< Slot coupling on broad/narrow wall */
    WG_COUP_DIRECTIONAL = 4, /**< Directional coupler */
    WG_COUP_HOLE       = 5,  /**< Multi-hole coupler (binomial/Chebyshev) */
    WG_COUP_COUNT      = 6
} coupling_type_t;

/** Dielectric material type */
typedef enum {
    WG_DIEL_VACUUM     = 0,
    WG_DIEL_AIR        = 1,
    WG_DIEL_PTFE       = 2,  /**< Teflon: εr≈2.1, tanδ≈0.0003 */
    WG_DIEL_POLYETHYLENE = 3,/**< PE: εr≈2.25, tanδ≈0.0004 */
    WG_DIEL_POLYSTYRENE= 4,  /**< PS: εr≈2.56, tanδ≈0.0005 */
    WG_DIEL_QUARTZ     = 5,  /**< Fused quartz: εr≈3.78 */
    WG_DIEL_ALUMINA    = 6,  /**< Al2O3: εr≈9.8, tanδ≈0.0004 */
    WG_DIEL_SILICON    = 7,  /**< Si: εr≈11.9 */
    WG_DIEL_GALLIUM_ARSENIDE = 8, /**< GaAs: εr≈12.9 */
    WG_DIEL_CUSTOM     = 9,
    WG_DIEL_COUNT      = 10
} dielectric_material_t;

/** Boundary condition types for waveguide walls */
typedef enum {
    WG_WALL_PEC       = 0,   /**< Perfect Electric Conductor */
    WG_WALL_PMC       = 1,   /**< Perfect Magnetic Conductor */
    WG_WALL_IMPEDANCE = 2,   /**< Finite surface impedance Zs */
    WG_WALL_RESISTIVE = 3,   /**< Lossy conductor (finite σ) */
    WG_WALL_COUNT     = 4
} wall_boundary_t;

/* ── Waveguide Dimension Structure ────────────────────────────────────────── */

/**
 * Rectangular waveguide dimensions.
 * Standard bands: WR-284 (S), WR-187 (C), WR-90 (X), WR-42 (K), WR-28 (Ka), WR-10 (W)
 */
typedef struct {
    double a;  /**< Broad wall width [m] */
    double b;  /**< Narrow wall height [m], typically b ≈ a/2 */
    double l;  /**< Length of waveguide section [m] */
} waveguide_rect_dim_t;

/** Circular waveguide dimensions */
typedef struct {
    double radius;         /**< Inner radius [m] */
    double length;         /**< Length of section [m] */
} waveguide_circ_dim_t;

/** Cavity resonator dimensions — rectangular */
typedef struct {
    double a;  /**< Broad wall width [m] */
    double b;  /**< Narrow wall height [m] */
    double d;  /**< Cavity length (waveguide axis) [m] */
} cavity_rect_dim_t;

/** Cavity resonator dimensions — cylindrical */
typedef struct {
    double radius;  /**< Inner radius [m] */
    double height;  /**< Cavity height [m] */
} cavity_cyl_dim_t;

/* ── Dielectric Properties ────────────────────────────────────────────────── */

/** Material electromagnetic properties */
typedef struct {
    double eps_r;      /**< Relative permittivity (dielectric constant) */
    double mu_r;       /**< Relative permeability */
    double tan_delta;  /**< Loss tangent at reference frequency */
    double sigma;      /**< Electrical conductivity [S/m] */
    double f_ref;      /**< Reference frequency for tan_delta [Hz] */
    dielectric_material_t material;
} dielectric_props_t;

/* ── Mode Index Structures ────────────────────────────────────────────────── */

/**
 * Rectangular waveguide mode indices.
 * TE_mn: m,n ≥ 0, not both zero
 * TM_mn: m,n ≥ 1
 */
typedef struct {
    int m;  /**< Mode index along broad wall (x-direction) */
    int n;  /**< Mode index along narrow wall (y-direction) */
} rect_mode_index_t;

/**
 * Circular waveguide mode indices.
 * TE_np: n ≥ 0, p ≥ 1  (n = 0 for symmetric modes)
 * TM_np: n ≥ 0, p ≥ 1
 * HE/EH_np: n ≥ 1, p ≥ 1
 */
typedef struct {
    int n;  /**< Azimuthal index (Bessel order) */
    int p;  /**< Radial index (root number) */
} circ_mode_index_t;

/** Cavity mode indices — rectangular TE/TM_mnp or TE/TM_npq */
typedef struct {
    int m;  /**< Index along broad wall (x) */
    int n;  /**< Index along narrow wall (y) */
    int p;  /**< Index along resonant axis (z) */
} cavity_mode_index_t;

/* ── Mode Descriptor ──────────────────────────────────────────────────────── */

/** Complete mode descriptor for waveguide analysis */
typedef struct {
    waveguide_geometry_t geometry;
    waveguide_mode_t      mode_type;
    rect_mode_index_t     rect_idx;   /**< Valid when geometry == WG_GEO_RECTANGULAR */
    circ_mode_index_t     circ_idx;   /**< Valid when geometry == WG_GEO_CIRCULAR */
    double                fc;         /**< Cutoff frequency [Hz] */
    double                lambda_c;   /**< Cutoff wavelength [m] */
    double                lambda_g;   /**< Guide wavelength at operating freq [m] */
    double                kc;         /**< Cutoff wavenumber [rad/m] */
    double                beta;       /**< Propagation constant [rad/m] (β = 2π/λg) */
    double                alpha_c;    /**< Conductor attenuation [Np/m] */
    double                alpha_d;    /**< Dielectric attenuation [Np/m] */
    double                vp;         /**< Phase velocity [m/s] */
    double                vg;         /**< Group velocity [m/s] */
    double                z_wave;     /**< Wave impedance [Ω] (Z_TE or Z_TM) */
    double                z0;         /**< Characteristic impedance [Ω] */
    waveguide_propagation_t prop_state;
    const char            *name;      /**< Human-readable mode name */
    int                   is_degenerate; /**< Whether mode is degenerate */
} waveguide_mode_descriptor_t;

/* ── Cavity Mode Descriptor ───────────────────────────────────────────────── */

/** Cavity resonator mode descriptor */
typedef struct {
    cavity_geometry_t geometry;
    waveguide_mode_t  mode_type;  /**< TE or TM (TEM not possible in simple cavities) */
    cavity_mode_index_t idx;       /**< Mode indices m,n,p */
    double            f_res;      /**< Resonant frequency [Hz] */
    double            lambda_res; /**< Resonant wavelength [m] */
    double            Q_c;        /**< Conductor quality factor (Q due to wall loss) */
    double            Q_d;        /**< Dielectric quality factor (Q due to fill loss) */
    double            Q_ext;      /**< External quality factor (Q due to coupling) */
    double            Q_loaded;   /**< Loaded quality factor: 1/Q_L = 1/Q_c + 1/Q_d + 1/Q_ext */
    double            Q_unloaded; /**< Unloaded Q: 1/Q_u = 1/Q_c + 1/Q_d */
    double            bandwidth;  /**< 3-dB bandwidth: BW = f_res / Q_loaded [Hz] */
    double            stored_E;   /**< Time-averaged stored electric energy [J] */
    double            stored_H;   /**< Time-averaged stored magnetic energy [J] */
    double            P_loss;     /**< Power loss in walls [W] */
    double            P_loss_diel;/**< Power loss in dielectric [W] */
    double            R_shunt;    /**< Shunt impedance [Ω] */
    double            R_over_Q;   /**< R/Q figure of merit [Ω] */
    const char       *name;       /**< Human-readable mode name */
} cavity_mode_descriptor_t;

/* ── Waveguide Component Structures ───────────────────────────────────────── */

/** Scattering parameters for a 2-port waveguide component */
typedef struct {
    double S11_re, S11_im;  /**< Reflection coefficient at port 1 */
    double S12_re, S12_im;  /**< Reverse transmission */
    double S21_re, S21_im;  /**< Forward transmission */
    double S22_re, S22_im;  /**< Reflection coefficient at port 2 */
    double frequency;        /**< Frequency of measurement [Hz] */
} waveguide_s_params_t;

/** Waveguide junction/discontinuity description */
typedef struct {
    waveguide_geometry_t geom_in;
    waveguide_geometry_t geom_out;
    double step_ratio;         /**< Dimension ratio for impedance step */
    double refl_coeff;         /**< Reflection coefficient magnitude */
    double trans_coeff;        /**< Transmission coefficient magnitude */
    double equiv_capacitance;  /**< Equivalent shunt capacitance [F] */
    double equiv_inductance;   /**< Equivalent shunt inductance [H] */
} waveguide_junction_t;

/* ── Coupling Structure ──────────────────────────────────────────────────── */

/** Coupling aperture/hole description (Bethe hole theory) */
typedef struct {
    double radius;          /**< Hole radius for circular aperture [m] */
    double polarizability_e;/**< Electric polarizability [m³] */
    double polarizability_m;/**< Magnetic polarizability [m³] */
    double position_x;      /**< Position on broad wall (from center) [m] */
    double position_z;      /**< Position along waveguide axis [m] */
    double coupling_db;     /**< Coupling factor [dB] */
    double directivity_db;  /**< Directivity [dB] */
} waveguide_aperture_t;

/* ── Field Distribution at a Point ────────────────────────────────────────── */

/** Transverse electric field components at a point */
typedef struct {
    double Ex_re, Ex_im;    /**< x-component [V/m] */
    double Ey_re, Ey_im;    /**< y-component [V/m] */
    double Hx_re, Hx_im;    /**< x-component [A/m] */
    double Hy_re, Hy_im;    /**< y-component [A/m] */
    double Ez_re, Ez_im;    /**< z-component [V/m] */
    double Hz_re, Hz_im;    /**< z-component [A/m] */
    double poynting_z;      /**< z-directed Poynting vector [W/m²] */
} waveguide_field_point_t;

/* ── Frequency Sweep Result ───────────────────────────────────────────────── */

/** Frequency-dependent analysis result */
typedef struct {
    int    n_points;
    double *frequency;       /**< Array of frequencies [Hz] */
    double *beta;            /**< Propagation constant [rad/m] */
    double *alpha;           /**< Attenuation constant [Np/m] */
    double *z_wave;          /**< Wave impedance [Ω] */
    double *v_g;             /**< Group velocity [m/s] */
    double *lambda_g;        /**< Guide wavelength [m] */
} waveguide_freq_sweep_t;

/* ── Power Handling ───────────────────────────────────────────────────────── */

/** Waveguide power handling capability */
typedef struct {
    double P_max;            /**< Maximum CW power [W] (TE10, matched load) */
    double E_max;            /**< Peak electric field at P_max [V/m] */
    double E_breakdown;      /**< Breakdown field strength of fill gas [V/m] */
    double safety_margin;    /**< Safety margin ratio: P_max / P_operating */
    double P_operating;      /**< Operating power level [W] */
} waveguide_power_rating_t;

/* ── Error Codes ──────────────────────────────────────────────────────────── */

typedef enum {
    WG_OK                = 0,
    WG_ERR_NULL_PTR      = -1,
    WG_ERR_INVALID_DIM   = -2,   /**< Negative or zero dimensions */
    WG_ERR_INVALID_MODE  = -3,   /**< Invalid mode indices */
    WG_ERR_INVALID_FREQ  = -4,   /**< Frequency out of valid range */
    WG_ERR_BELOW_CUTOFF  = -5,   /**< Operation below cutoff frequency */
    WG_ERR_NOT_TEM       = -6,   /**< TEM not supported in this geometry */
    WG_ERR_CONVERGENCE   = -7,   /**< Root-finding did not converge */
    WG_ERR_INVALID_MATERIAL = -8,
    WG_ERR_ALLOC         = -9,
    WG_ERR_DOMAIN        = -10,  /**< Mathematical domain error */
    WG_ERR_COUNT
} waveguide_error_t;

/** Error code to string */
const char* waveguide_error_string(int err);

#endif /* WAVEGUIDE_DEFS_H */
