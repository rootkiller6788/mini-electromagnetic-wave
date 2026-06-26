/**
 * @file tl_smith_chart.h
 * @brief Smith Chart — Graphical Impedance/Admittance Mapping
 *
 * Reference: P.H. Smith, "Transmission Line Calculator" (1939)
 *            Pozar §2.5
 *
 * Knowledge: L1 — Smith chart definitions, constant-R/G circles
 *             L2 — Smith chart as design tool
 *             L3 — Möbius transformation, bilinear mapping
 *             L5 — Computational Smith chart algorithms
 *
 * The Smith chart is the mapping Γ ↦ (r + jx) via:
 *
 *   Γ = (z − 1) / (z + 1)    where  z = r + jx = Z/Z₀
 *
 * • Constant-r circles: centre at (r/(r+1), 0), radius = 1/(r+1)
 * • Constant-x arcs:    centre at (1, 1/x),    radius = 1/|x|
 *
 * This header provides both the geometric description and numerical
 * algorithms for impedance matching using the Smith chart.
 */

#ifndef TL_SMITH_CHART_H
#define TL_SMITH_CHART_H

#include "transmission_line.h"
#include <stddef.h>

/* ---- Smith Chart Point -------------------------------------------------- */

/**
 * A point on the Smith chart in normalised coordinates.
 *
 * Normalised impedance:  z = r + jx = Z / Z₀
 * Normalised admittance: y = g + jb = Y * Z₀
 * Reflection coefficient: Γ = u + jv
 */
typedef struct {
    double r;        /* normalised resistance: Re{Z}/Z₀     */
    double x;        /* normalised reactance:  Im{Z}/Z₀     */
    double g;        /* normalised conductance: Re{Y}·Z₀    */
    double b;        /* normalised susceptance: Im{Y}·Z₀    */
    double u;        /* Re{Γ}                               */
    double v;        /* Im{Γ}                               */
    double mag_Gamma;/* |Γ|                                 */
    double VSWR;     /* (1+|Γ|)/(1−|Γ|)                     */
} SmithPoint;

/* ---- Smith Chart Geometry ----------------------------------------------- */

/**
 * A constant-resistance circle on the Smith chart.
 *
 * Centre:  (r/(r+1), 0)
 * Radius:   1/(r+1)
 *
 * r = 0  → circle of radius 1 centred at (0,0) (boundary)
 * r = 1  → circle of radius 0.5 centred at (0.5, 0)
 * r = ∞  → point at (1, 0)
 */
typedef struct {
    double r;             /* resistance value                      */
    double centre_u;      /* u-coordinate of centre                */
    double centre_v;      /* v-coordinate of centre (= 0)          */
    double radius;        /* circle radius                         */
} SmithConstR_Circle;

/**
 * A constant-reactance arc on the Smith chart.
 *
 * Centre:  (1, 1/x)
 * Radius:   1/|x|
 *
 * x > 0 → arcs in upper half-plane (inductive)
 * x < 0 → arcs in lower half-plane (capacitive)
 * x = 0 → the real axis
 */
typedef struct {
    double x;             /* reactance value                       */
    double centre_u;      /* u-coordinate of centre (= 1)          */
    double centre_v;      /* v-coordinate of centre                */
    double radius;        /* arc radius                            */
} SmithConstX_Arc;

/**
 * A constant-|Γ| circle (concentric with chart centre).
 *
 * Centre: (0, 0),  Radius: |Γ|
 *
 * These are the loci of constant VSWR.  Moving along one of these
 * circles corresponds to moving along a lossless TL.
 */
typedef struct {
    double mag_Gamma;
    double VSWR;
    double radius;
} SmithConstVSWR_Circle;

/* ---- Smith Chart Core API ----------------------------------------------- */

/**
 * Compute Smith chart point from normalised impedance z = r + jx.
 *
 *   Γ = (z − 1) / (z + 1)
 *
 * Handles edge cases: z = 0 → Γ = −1,  z = ∞ → Γ = +1
 */
SmithPoint smith_from_normalised_Z(double r, double x);

/**
 * Compute normalised impedance from Smith chart point.
 *
 *   z = (1 + Γ) / (1 − Γ)
 */
void smith_to_normalised_Z(const SmithPoint *pt, double *r, double *x);

/**
 * Compute Smith chart point from normalised admittance y = g + jb.
 *
 *   Γ = (1 − y) / (1 + y)    (impedance chart)
 *   Γ' = −Γ                   (admittance chart — 180° rotation)
 *
 * For the admittance Smith chart, simply rotate Γ by 180°.
 */
SmithPoint smith_from_normalised_Y(double g, double b);

/**
 * Move along a lossless transmission line on the Smith chart.
 *
 * Starting from point z_L at load, moving distance d toward the
 * generator corresponds to rotating CLOCKWISE by 2βd around the
 * constant-|Γ| circle.
 *
 *   Γ(d) = Γ_L * exp(−j 2β d)
 *
 * @param z_load_r   Normalised load resistance
 * @param z_load_x   Normalised load reactance
 * @param dist_wavelength  d/λ (fraction of wavelength, positive = toward gen)
 * @return New SmithPoint after rotation
 */
SmithPoint smith_move_toward_generator(double z_load_r, double z_load_x,
                                       double dist_wavelength);

/**
 * Move toward load (counter-clockwise rotation).
 */
SmithPoint smith_move_toward_load(double z_load_r, double z_load_x,
                                  double dist_wavelength);

/**
 * Compute the impedance transformation after a series reactance.
 *
 * Adding a series inductance or capacitance moves along a
 * constant-resistance circle.  The distance moved equals the
 * normalised reactance added.
 */
SmithPoint smith_add_series_reactance(const SmithPoint *from, double x_added);

/**
 * Compute the impedance transformation after a shunt susceptance.
 *
 * Adding a shunt element moves along a constant-conductance circle
 * on the admittance chart.
 */
SmithPoint smith_add_shunt_susceptance(const SmithPoint *from, double b_added);

/**
 * Construct a constant-resistance circle.
 */
SmithConstR_Circle smith_const_r_circle(double r);

/**
 * Construct a constant-reactance arc.
 */
SmithConstX_Arc smith_const_x_arc(double x);

/**
 * Construct a constant-VSWR circle from |Γ|.
 */
SmithConstVSWR_Circle smith_const_vswr_circle(double Gamma_mag);

/**
 * Find the intersection points of a constant-r circle and a constant-x arc.
 *
 * There can be 0, 1, or 2 intersections.  Returns the number found.
 *
 * Complexity: O(1)
 */
int smith_intersect_r_x(double r, double x, SmithPoint *pts, int max_pts);

/**
 * Find the intersection of a constant-VSWR circle and a constant-r circle.
 *
 * This is the key step in single-stub matching: find where the
 * rotated load impedance intersects the r=1 circle.
 *
 * Returns number of intersections found.
 */
int smith_intersect_vswr_r(double VSWR, double r, SmithPoint *pts, int max_pts);

/**
 * Compute the admittance point corresponding to an impedance point.
 *
 * On the Smith chart, this is a 180° rotation (through origin).
 *
 *   y = 1/z   corresponds to  Γ_y = −Γ_z
 */
SmithPoint smith_impedance_to_admittance(const SmithPoint *z_pt);

/**
 * Given a Smith chart point, compute the distance from load
 * (in wavelengths) to reach that point along a lossless line.
 *
 * This is the angle of Γ relative to Γ_L, divided by 4π.
 */
double smith_distance_to_point_wavelength(const SmithPoint *load,
                                          const SmithPoint *target);

#endif /* TL_SMITH_CHART_H */
