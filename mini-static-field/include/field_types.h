/**
 * @file    field_types.h
 * @brief   Core type definitions for static electromagnetic field analysis
 *
 * @details Defines the fundamental data structures for electrostatics and
 *          magnetostatics: coordinate systems, field vectors, source types,
 *          material properties, and boundary geometries.
 *
 * Knowledge Mapping:
 *   L1 - Definitions:
 *     - Electric field E [V/m]
 *     - Electric flux density D [C/m²]
 *     - Magnetic flux density B [T]
 *     - Magnetic field intensity H [A/m]
 *     - Electric potential V (scalar) [V]
 *     - Magnetic vector potential A [Wb/m]
 *     - Charge density ρ [C/m³], σ [C/m²], λ [C/m]
 *     - Current density J [A/m²]
 *     - Permittivity ε [F/m], Permeability μ [H/m]
 *     - Polarization P, Magnetization M
 *     - Capacitance C [F], Inductance L [H]
 *   L3 - Mathematical Structures:
 *     - Vector fields in Cartesian, cylindrical, spherical coordinates
 *     - Gradient, divergence, curl operators in 3 coordinate systems
 *     - Dirac delta representation for point sources
 *     - Green's function integral kernels
 *
 * Reference: Ulaby & Ravaioli, "Fundamentals of Applied Electromagnetics" (2015), Ch.3-5
 *            Balanis, "Advanced Engineering Electromagnetics" (2012), Ch.1-3
 */

#ifndef FIELD_TYPES_H
#define FIELD_TYPES_H

#include <stddef.h>
#include <stdint.h>
#include <math.h>

/* Windows/MSVC compatibility — ensure M_PI is defined */
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ─── Physical Constants ──────────────────────────────────────────────────── */

/** Vacuum permittivity ε₀ [F/m] — CODATA 2022 */
#define EPSILON_0  8.8541878128e-12

/** Vacuum permeability μ₀ [H/m] — exact definition (SI 2019) */
#define MU_0       1.25663706212e-6  /* 4π × 10⁻⁷ */

/** Speed of light c = 1/√(ε₀μ₀) [m/s] */
#define SPEED_OF_LIGHT 299792458.0

/** Coulomb constant k = 1/(4πε₀) [N·m²/C²] */
#define COULOMB_K  8.9875517923e9

/* ─── L1: 3D Vector Types ────────────────────────────────────────────────── */

/**
 * @brief 3D Cartesian vector (x, y, z)
 *        Basis vectors: x̂, ŷ, ẑ
 */
typedef struct {
    double x, y, z;
} Vec3;

/**
 * @brief Spherical coordinate vector (r, θ, φ)
 *        r ≥ 0, 0 ≤ θ ≤ π, 0 ≤ φ < 2π
 */
typedef struct {
    double r;        /**< Radial distance */
    double theta;    /**< Polar angle from +z axis [rad] */
    double phi;      /**< Azimuthal angle from +x axis [rad] */
} SphVec3;

/**
 * @brief Cylindrical coordinate vector (ρ, φ, z)
 *        ρ ≥ 0, 0 ≤ φ < 2π
 */
typedef struct {
    double rho;      /**< Radial distance from z-axis */
    double phi;      /**< Azimuthal angle from +x axis [rad] */
    double z;        /**< Height along z-axis */
} CylVec3;

/* ─── L1: Field Types ────────────────────────────────────────────────────── */

/**
 * @brief Electric field intensity E [V/m]
 *        Force per unit charge: F = q·E
 */
typedef struct {
    Vec3 vector;            /**< E-field components [V/m] */
    double magnitude;       /**< |E| = sqrt(Ex² + Ey² + Ez²) */
    Vec3 unit_direction;    /**< Direction of E: E/|E| */
} ElectricField;

/**
 * @brief Electric flux density D [C/m²]
 *        In vacuum: D = ε₀·E
 *        In dielectric: D = ε₀·E + P = ε₀·ε_r·E
 */
typedef struct {
    Vec3 vector;            /**< D-field components [C/m²] */
    double magnitude;       /**< |D| */
} ElectricFluxDensity;

/**
 * @brief Magnetic flux density B [T] (also called magnetic induction)
 *        Lorentz force: F = q(v × B)
 */
typedef struct {
    Vec3 vector;            /**< B-field components [T = N/(A·m)] */
    double magnitude;       /**< |B| */
} MagneticFluxDensity;

/**
 * @brief Magnetic field intensity H [A/m]
 *        In vacuum: B = μ₀·H
 *        In magnetic material: B = μ₀·(H + M) = μ₀·μ_r·H
 */
typedef struct {
    Vec3 vector;            /**< H-field components [A/m] */
    double magnitude;       /**< |H| */
} MagneticFieldIntensity;

/**
 * @brief Electric scalar potential V [V]
 *        E = -∇V  (for static fields)
 */
typedef struct {
    double value;           /**< Potential at a point [V] */
    Vec3 position;          /**< Evaluation point */
} ElectricPotential;

/**
 * @brief Magnetic vector potential A [Wb/m = T·m]
 *        B = ∇ × A
 *        ∇·A = 0  (Coulomb gauge for static fields)
 */
typedef struct {
    Vec3 vector;            /**< Vector potential components [Wb/m] */
    double magnitude;       /**< |A| */
} VectorPotential;

/* ─── L1: Source Types ───────────────────────────────────────────────────── */

/**
 * @brief Point charge source for Coulomb potential calculation.
 *        Produces: E(r) = (q / 4πε₀) · (r - r')/|r - r'|³
 *                  V(r) = q / (4πε₀|r - r'|)
 */
typedef struct {
    Vec3 position;          /**< Location of the point charge [m] */
    double charge;          /**< Charge value q [C] */
} PointCharge;

/**
 * @brief Continuous charge distribution with density ρ(r) [C/m³]
 *        For numerical work, the distribution is sampled on a discrete grid.
 */
typedef struct {
    size_t nx, ny, nz;      /**< Grid dimensions */
    double dx, dy, dz;      /**< Grid spacing [m] */
    double *rho;             /**< Charge density array, length nx*ny*nz [C/m³] */
    Vec3 origin;            /**< Grid origin coordinates [m] */
} ChargeDistribution;

/**
 * @brief Surface charge distribution σ [C/m²] on a planar surface.
 */
typedef struct {
    Vec3 origin;            /**< A point on the surface */
    Vec3 normal;            /**< Unit normal vector */
    double width, height;   /**< Surface dimensions [m] */
    size_t nw, nh;          /**< Discretization grid */
    double *sigma;          /**< Surface charge density, length nw*nh [C/m²] */
} SurfaceCharge;

/**
 * @brief Line charge density λ [C/m] along a curve segment.
 */
typedef struct {
    Vec3 start;             /**< Start point of line [m] */
    Vec3 end;               /**< End point of line [m] */
    double lambda;          /**< Linear charge density [C/m] (uniform) */
} LineCharge;

/**
 * @brief Electric dipole moment p = q·d [C·m]
 *        Two equal and opposite charges ±q separated by distance d.
 */
typedef struct {
    Vec3 position;          /**< Dipole center position [m] */
    Vec3 moment;            /**< Dipole moment vector p = q·d [C·m] */
    double charge;          /**< Magnitude of each charge [C] */
    double separation;      /**< Separation distance d [m] */
} ElectricDipole;

/**
 * @brief Current element I·dl [A·m] for Biot-Savart law.
 *        dB = (μ₀/4π) · (I·dl × r̂)/r²
 */
typedef struct {
    Vec3 position;          /**< Location of current element [m] */
    Vec3 direction;         /**< Unit direction of current flow */
    double length;          /**< Element length dl [m] */
    double current;         /**< Current I [A] */
} CurrentElement;

/**
 * @brief Steady volume current density J(r) [A/m²]
 *        I = ∫_S J·dS  through a surface S
 */
typedef struct {
    size_t nx, ny, nz;      /**< Grid dimensions */
    double dx, dy, dz;      /**< Grid spacing [m] */
    Vec3 *J;                /**< Current density vector field, length nx*ny*nz */
    Vec3 origin;            /**< Grid origin coordinates [m] */
} CurrentDistribution;

/**
 * @brief Circular current loop — source of magnetic dipole field.
 *        m = I·A·n̂  (magnetic dipole moment)
 */
typedef struct {
    Vec3 center;            /**< Center of loop [m] */
    Vec3 normal;            /**< Unit normal (right-hand rule) */
    double radius;          /**< Loop radius [m] */
    double current;         /**< Current I [A] */
} CircularLoop;

/* ─── L1: Material Properties ────────────────────────────────────────────── */

/**
 * @brief Dielectric material properties.
 *
 *        Relative permittivity ε_r defines:
 *        D = ε₀·ε_r·E  (linear, isotropic)
 *        ε = ε₀·ε_r (absolute permittivity)
 *
 *        Electric susceptibility χ_e = ε_r - 1
 *        Polarization vector: P = ε₀·χ_e·E
 */
typedef struct {
    double epsilon_r;       /**< Relative permittivity (dielectric constant) */
    double epsilon;         /**< Absolute permittivity ε = ε₀·ε_r [F/m] */
    double chi_e;           /**< Electric susceptibility */
    double breakdown_strength; /**< Dielectric strength [V/m] */
    char name[64];          /**< Material name */
} DielectricMaterial;

/**
 * @brief Magnetic material properties.
 *
 *        Relative permeability μ_r defines:
 *        B = μ₀·μ_r·H  (linear, isotropic)
 *        μ = μ₀·μ_r (absolute permeability)
 *
 *        Magnetic susceptibility χ_m = μ_r - 1
 *        Magnetization vector: M = χ_m·H
 *
 *        Types: diamagnetic (μ_r < 1), paramagnetic (μ_r > 1),
 *               ferromagnetic (μ_r ≫ 1, nonlinear, hysteretic)
 */
typedef struct {
    double mu_r;            /**< Relative permeability */
    double mu;              /**< Absolute permeability μ = μ₀·μ_r [H/m] */
    double chi_m;           /**< Magnetic susceptibility */
    double saturation_Bs;   /**< Saturation flux density [T] (for ferromagnets) */
    double coercivity_Hc;   /**< Coercivity [A/m] (for hard magnets) */
    char name[64];          /**< Material name */
} MagneticMaterial;

/**
 * @brief Conductor properties for static field problems.
 */
typedef struct {
    double conductivity;    /**< Electrical conductivity σ [S/m] */
    double resistivity;     /**< Electrical resistivity ρ = 1/σ [Ω·m] */
    char name[64];
} ConductorMaterial;

/* ─── L1: Boundary/Geometry Types ────────────────────────────────────────── */

/**
 * @brief Infinite plane boundary for method of images.
 */
typedef struct {
    Vec3 point;             /**< A point on the plane */
    Vec3 normal;            /**< Unit normal */
    int is_grounded;        /**< 1 if V = 0 on plane (Dirichlet) */
    int is_floating;        /**< 1 if D·n̂ = 0 on plane (Neumann) */
    double potential;       /**< Fixed potential if applicable [V] */
} BoundaryPlane;

/**
 * @brief Spherical boundary (e.g., grounded conducting sphere).
 */
typedef struct {
    Vec3 center;            /**< Sphere center [m] */
    double radius;          /**< Sphere radius [m] */
    double potential;       /**< Surface potential if Dirichlet [V] */
    int is_grounded;        /**< 1 if V = 0 on sphere */
} BoundarySphere;

/**
 * @brief Cylindrical boundary (e.g., coaxial shield).
 */
typedef struct {
    Vec3 center;            /**< Axis point [m] */
    Vec3 axis;              /**< Unit axis direction */
    double radius;          /**< Cylinder radius [m] */
    double potential;       /**< Surface potential [V] */
} BoundaryCylinder;

/* ─── L1: Capacitor and Inductor Models ──────────────────────────────────── */

/**
 * @brief Capacitor model for electrostatic energy storage.
 *
 *        C = Q/V  [Farads]
 *        Energy stored: W_e = ½·C·V² = ½·Q·V = ½·Q²/C  [Joules]
 *
 *        For a parallel-plate capacitor:
 *        C = ε₀·ε_r·A/d  where A = area, d = separation
 */
typedef struct {
    double capacitance;     /**< Capacitance C [F] */
    double area;            /**< Plate area A [m²] */
    double separation;      /**< Plate separation d [m] */
    double voltage_rating;  /**< Maximum voltage [V] */
    double energy_stored;   /**< W_e = ½·C·V² [J] */
    DielectricMaterial dielectric; /**< Dielectric between plates */
} Capacitor;

/**
 * @brief Inductor model for magnetostatic energy storage.
 *
 *        L = Φ/I  [Henries]
 *        Energy stored: W_m = ½·L·I²  [Joules]
 *
 *        For a long solenoid: L = μ₀·μ_r·N²·A/l
 */
typedef struct {
    double inductance;      /**< Inductance L [H] */
    double turns;           /**< Number of turns N */
    double cross_area;      /**< Cross-sectional area A [m²] */
    double length;          /**< Coil length l [m] */
    double current_rating;  /**< Maximum current [A] */
    double energy_stored;   /**< W_m = ½·L·I² [J] */
    MagneticMaterial core;  /**< Core material */
} Inductor;

/* ─── L1: Multipole Expansion Types ──────────────────────────────────────── */

/**
 * @brief Electrostatic multipole moments.
 *
 *        Monopole (L=0): total charge Q = ∫ ρ dV
 *        Dipole (L=1):    p = ∫ r·ρ dV
 *        Quadrupole (L=2): Q_ij = ∫ (3r_i·r_j - r²·δ_ij)·ρ dV
 *
 *        Far-field potential:
 *        V(r) = (1/4πε₀) [Q/r + p·r̂/r² + ½ΣQ_ij·r̂_i·r̂_j/r³ + ...]
 */
typedef struct {
    double monopole;        /**< Total charge Q [C] */
    Vec3 dipole;            /**< Dipole moment p [C·m] */
    double quadrupole[3][3];/**< Quadrupole tensor Q_ij [C·m²] */
    double octupole[3][3][3]; /**< Octupole tensor (optional) */
    int order;              /**< Highest order computed */
} MultipoleMoments;

/**
 * @brief Magnetostatic multipole moments.
 *
 *        Magnetic monopoles do not exist (∇·B = 0), so the leading
 *        term is the magnetic dipole: m = ½ ∫ r × J dV  [A·m²]
 */
typedef struct {
    Vec3 dipole;            /**< Magnetic dipole moment m [A·m²] */
    double quadrupole[3][3];/**< Magnetic quadrupole tensor */
    int order;              /**< Highest order computed */
} MagneticMultipole;

/* ─── Vector Field Grid Types (L3 Math Structures) ──────────────────────── */

/**
 * @brief Scalar field on a 2D grid (e.g., potential V(x,y)).
 *        Used for finite difference solutions of Laplace/Poisson equations.
 */
typedef struct {
    size_t nx, ny;          /**< Grid points in x and y */
    double dx, dy;          /**< Grid spacing [m] */
    double *values;         /**< Field values, row-major: values[i + j*nx] */
    Vec3 origin;            /**< Grid origin (x_min, y_min, 0) */
} ScalarField2D;

/**
 * @brief Vector field on a 2D grid (e.g., E(x,y)).
 */
typedef struct {
    size_t nx, ny;          /**< Grid points in x and y */
    double dx, dy;          /**< Grid spacing [m] */
    Vec3 *vectors;          /**< Vector at each grid point, length nx*ny */
    Vec3 origin;            /**< Grid origin */
} VectorField2D;

/**
 * @brief Scalar field on a 3D grid.
 */
typedef struct {
    size_t nx, ny, nz;      /**< Grid dimensions */
    double dx, dy, dz;      /**< Grid spacing [m] */
    double *values;         /**< Field values, length nx*ny*nz */
    Vec3 origin;            /**< Grid origin */
} ScalarField3D;

/* ─── L3: Coordinate Transformations ─────────────────────────────────────── */

/**
 * @brief Convert Cartesian to spherical coordinates.
 *        r = √(x² + y² + z²)
 *        θ = arccos(z/r),  φ = atan2(y, x)
 */
SphVec3  cartesian_to_spherical(Vec3 v);

/**
 * @brief Convert spherical to Cartesian coordinates.
 *        x = r·sin(θ)·cos(φ)
 *        y = r·sin(θ)·sin(φ)
 *        z = r·cos(θ)
 */
Vec3     spherical_to_cartesian(SphVec3 v);

/**
 * @brief Convert Cartesian to cylindrical coordinates.
 *        ρ = √(x² + y²),  φ = atan2(y, x),  z = z
 */
CylVec3  cartesian_to_cylindrical(Vec3 v);

/**
 * @brief Convert cylindrical to Cartesian coordinates.
 *        x = ρ·cos(φ),  y = ρ·sin(φ),  z = z
 */
Vec3     cylindrical_to_cartesian(CylVec3 v);

/* ─── L3: Vector Calculus Operations ─────────────────────────────────────── */

/** @brief Vector addition: c = a + b */
Vec3  vec3_add(Vec3 a, Vec3 b);

/** @brief Vector subtraction: c = a - b */
Vec3  vec3_sub(Vec3 a, Vec3 b);

/** @brief Scalar multiplication: c = s * v */
Vec3  vec3_scale(Vec3 v, double s);

/** @brief Dot product: a·b = a_x·b_x + a_y·b_y + a_z·b_z */
double vec3_dot(Vec3 a, Vec3 b);

/** @brief Cross product: a × b */
Vec3  vec3_cross(Vec3 a, Vec3 b);

/** @brief Vector magnitude: |v| = √(v_x² + v_y² + v_z²) */
double vec3_magnitude(Vec3 v);

/** @brief Unit vector: v̂ = v/|v|. Returns zero vector if |v| = 0. */
Vec3  vec3_unit(Vec3 v);

/** @brief Distance between two points: |a - b| */
double vec3_distance(Vec3 a, Vec3 b);

/** @brief Vector from a to b: r = b - a */
Vec3  vec3_from_to(Vec3 from, Vec3 to);

/**
 * @brief Compute gradient of a scalar field ∇f on a 2D grid.
 *        Uses central differences: ∂f/∂x, ∂f/∂y at each interior point.
 *
 * @param field  Input scalar field
 * @param grad   Output vector field (must be pre-allocated, same grid dimensions)
 */
void   scalar_field_gradient_2d(const ScalarField2D *field, VectorField2D *grad);

/**
 * @brief Compute divergence of a vector field ∇·F on a 2D grid.
 *        div F = ∂F_x/∂x + ∂F_y/∂y
 */
void   vector_field_divergence_2d(const VectorField2D *field, ScalarField2D *divergence);

/**
 * @brief Compute Laplacian of a scalar field ∇²f on a 2D grid.
 *        ∇²f = ∂²f/∂x² + ∂²f/∂y² (5-point stencil)
 */
void   scalar_field_laplacian_2d(const ScalarField2D *field, ScalarField2D *laplacian);

/* ─── Memory Management ───────────────────────────────────────────────────── */

void   scalar_field2d_alloc(ScalarField2D *field, size_t nx, size_t ny);
void   scalar_field2d_free(ScalarField2D *field);
void   vector_field2d_alloc(VectorField2D *field, size_t nx, size_t ny);
void   vector_field2d_free(VectorField2D *field);
void   scalar_field3d_alloc(ScalarField3D *field, size_t nx, size_t ny, size_t nz);
void   scalar_field3d_free(ScalarField3D *field);

#endif /* FIELD_TYPES_H */
