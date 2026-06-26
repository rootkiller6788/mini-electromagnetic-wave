/**
 * @file tl_smith_chart.c
 * @brief Computational Smith Chart — Impedance/Admittance Mapping
 *
 * Implements the bilinear transformation between impedance/admittance
 * and reflection coefficient, constant-r/constant-x/constant-VSWR
 * circle geometry, intersection finding, and movement along TLs.
 *
 * The Smith chart is the Möbius transformation:
 *   Γ = (z − 1) / (z + 1),  z = r + jx
 *
 * Reference: P.H. Smith, "Transmission Line Calculator", Electronics (1939)
 *            Pozar "Microwave Engineering" §2.5
 */

#include "tl_smith_chart.h"
#include <math.h>
#include <complex.h>
#include <string.h>
#include <stdlib.h>

#define PI      3.14159265358979323846
#define DBL_EPS 1e-15

static double rad2deg(double r) { return r * 180.0 / PI; }
static double deg2rad(double d) { return d * PI / 180.0; }

/* ---- Smith Chart Point from Normalised Impedance ----------------------- */

SmithPoint smith_from_normalised_Z(double r, double x)
{
    SmithPoint sp;
    memset(&sp, 0, sizeof(sp));

    sp.r = r;
    sp.x = x;

    /* Γ = (z−1)/(z+1) = ((r−1)+jx)/((r+1)+jx) */
    double den = (r + 1.0) * (r + 1.0) + x * x;

    if (den < DBL_EPS) {
        /* z ≈ ∞ → Γ = 1 */
        sp.u = 1.0;
        sp.v = 0.0;
        sp.mag_Gamma = 1.0;
    } else {
        sp.u = (r * r - 1.0 + x * x) / den;
        sp.v = 2.0 * x / den;
        sp.mag_Gamma = sqrt(sp.u * sp.u + sp.v * sp.v);
    }

    sp.VSWR = (sp.mag_Gamma < 1.0)
              ? (1.0 + sp.mag_Gamma) / (1.0 - sp.mag_Gamma)
              : INFINITY;

    /* Normalised admittance: y = 1/z = g + jb
       g = r / (r² + x²),  b = −x / (r² + x²) */
    double mag_sq = r * r + x * x;
    if (mag_sq > DBL_EPS) {
        sp.g = r / mag_sq;
        sp.b = -x / mag_sq;
    } else {
        /* z = 0 → y = ∞ */
        sp.g = INFINITY;
        sp.b = 0.0;
    }

    return sp;
}

void smith_to_normalised_Z(const SmithPoint *pt, double *r, double *x)
{
    if (!pt) return;

    /* z = (1+Γ)/(1−Γ) */
    double den_u = (1.0 - pt->u) * (1.0 - pt->u) + pt->v * pt->v;

    if (den_u < DBL_EPS) {
        /* Γ ≈ 1 → z = ∞ */
        *r = INFINITY;
        *x = 0.0;
        return;
    }

    *r = (1.0 - pt->u * pt->u - pt->v * pt->v) / den_u;
    *x = 2.0 * pt->v / den_u;
}

SmithPoint smith_from_normalised_Y(double g, double b)
{
    /* y = g + jb corresponds to Γ_y = −Γ_z where z = 1/y = r + jx */
    double mag_sq = g * g + b * b;
    double r, x;

    if (mag_sq > DBL_EPS) {
        r = g / mag_sq;
        x = -b / mag_sq;
    } else {
        r = INFINITY;
        x = 0.0;
    }

    SmithPoint sp_z = smith_from_normalised_Z(r, x);

    /* Γ_y = −Γ_z = rotation by 180° */
    sp_z.u = -sp_z.u;
    sp_z.v = -sp_z.v;

    /* recompute g, b */
    sp_z.g = g;
    sp_z.b = b;

    return sp_z;
}

/* ---- Movement Along a TL ----------------------------------------------- */

SmithPoint smith_move_toward_generator(double z_load_r, double z_load_x,
                                       double dist_wavelength)
{
    SmithPoint sp = smith_from_normalised_Z(z_load_r, z_load_x);

    /* Γ(d) = Γ_L * exp(−j 2β d) = Γ_L * exp(−j 4π * d/λ) */
    double angle = -4.0 * PI * dist_wavelength;
    double cos_a = cos(angle);
    double sin_a = sin(angle);

    /* (u + jv) * (cos_a + j sin_a) */
    double u_new = sp.u * cos_a - sp.v * sin_a;
    double v_new = sp.u * sin_a + sp.v * cos_a;

    /* Convert back to normalised impedance */
    double r_new, x_new;
    {
        double den_u = (1.0 - u_new) * (1.0 - u_new) + v_new * v_new;
        if (den_u < DBL_EPS) {
            r_new = INFINITY;
            x_new = 0.0;
        } else {
            r_new = (1.0 - u_new * u_new - v_new * v_new) / den_u;
            x_new = 2.0 * v_new / den_u;
        }
    }

    return smith_from_normalised_Z(r_new, x_new);
}

SmithPoint smith_move_toward_load(double z_load_r, double z_load_x,
                                  double dist_wavelength)
{
    return smith_move_toward_generator(z_load_r, z_load_x, -dist_wavelength);
}

/* ---- Adding Reactance/Susceptance -------------------------------------- */

SmithPoint smith_add_series_reactance(const SmithPoint *from, double x_added)
{
    if (!from) {
        SmithPoint sp;
        memset(&sp, 0, sizeof(sp));
        return sp;
    }

    /* Adding series reactance: z_new = r + j(x + x_added) */
    return smith_from_normalised_Z(from->r, from->x + x_added);
}

SmithPoint smith_add_shunt_susceptance(const SmithPoint *from, double b_added)
{
    if (!from) {
        SmithPoint sp;
        memset(&sp, 0, sizeof(sp));
        return sp;
    }

    /* Adding shunt susceptance: y_new = g + j(b + b_added), then
       convert back to impedance */
    double g_new = from->g;
    double b_new = from->b + b_added;

    /* z = 1/y */
    double mag_sq = g_new * g_new + b_new * b_new;
    double r, x;

    if (mag_sq > DBL_EPS) {
        r = g_new / mag_sq;
        x = -b_new / mag_sq;
    } else {
        r = INFINITY;
        x = 0.0;
    }

    return smith_from_normalised_Z(r, x);
}

/* ---- Circle Geometry --------------------------------------------------- */

SmithConstR_Circle smith_const_r_circle(double r)
{
    SmithConstR_Circle c;
    if (r < 0.0) r = 0.0;

    c.r        = r;
    c.centre_u = r / (r + 1.0);
    c.centre_v = 0.0;
    c.radius   = 1.0 / (r + 1.0);

    return c;
}

SmithConstX_Arc smith_const_x_arc(double x)
{
    SmithConstX_Arc a;
    a.x        = x;
    a.centre_u = 1.0;
    a.radius   = 1.0 / fabs(x);

    if (fabs(x) < DBL_EPS) {
        a.centre_v = INFINITY;  /* real axis — degenerate (infinite radius) */
    } else {
        a.centre_v = 1.0 / x;
    }

    return a;
}

SmithConstVSWR_Circle smith_const_vswr_circle(double Gamma_mag)
{
    SmithConstVSWR_Circle c;
    c.mag_Gamma = Gamma_mag;
    c.VSWR      = (Gamma_mag < 1.0)
                  ? (1.0 + Gamma_mag) / (1.0 - Gamma_mag)
                  : INFINITY;
    c.radius    = Gamma_mag;
    return c;
}

/* ---- Circle Intersections ---------------------------------------------- */

int smith_intersect_r_x(double r, double x, SmithPoint *pts, int max_pts)
{
    if (!pts || max_pts < 1) return 0;

    /* Analytic solution: there are at most 2 intersections of a
       constant-r circle and a constant-x arc. Actually, for any given
       r and x, there is exactly ONE point on the Smith chart with
       those coordinates.  Simply compute it. */

    if (max_pts >= 1) {
        pts[0] = smith_from_normalised_Z(r, x);
        return 1;
    }
    return 0;
}

int smith_intersect_vswr_r(double VSWR, double r, SmithPoint *pts, int max_pts)
{
    if (!pts || max_pts < 2) return 0;

    /* We need to find the intersection of:
       Circle1 (constant-|Γ|):  u² + v² = |Γ|²
       Circle2 (constant-r):    (u − r/(r+1))² + v² = (1/(r+1))²

       where |Γ| = (VSWR−1)/(VSWR+1)
    */

    double Gamma_mag = (VSWR - 1.0) / (VSWR + 1.0);
    double R_sq = Gamma_mag * Gamma_mag;

    double cr = r / (r + 1.0);
    double Rr_sq = 1.0 / ((r + 1.0) * (r + 1.0));

    /* Subtract the two circle equations:
       u² + v² = R_sq
       (u − cr)² + v² = Rr_sq
       −−−−−−−−−−−−−−−−
       u² − (u² − 2 cr u + cr²) = R_sq − Rr_sq
       2 cr u − cr² = R_sq − Rr_sq
       u = (R_sq − Rr_sq + cr²) / (2 cr)
    */

    double u_int, disc;

    if (fabs(cr) < DBL_EPS) {
        /* r = 0: centre at (0,0), radius 1.  Intersection:
           u = (R_sq − 1) / 0 → degenerate.  For r=0, the circle
           is the entire SM chart boundary.  Intersection is at
           u = Gamma_mag */
        u_int = Gamma_mag;
    } else {
        u_int = (R_sq - Rr_sq + cr * cr) / (2.0 * cr);
    }

    /* Now find v from u² + v² = R_sq */
    disc = R_sq - u_int * u_int;
    int count = 0;

    if (disc > DBL_EPS) {
        double v_val = sqrt(disc);
        /* First solution: +v */
        if (count < max_pts) {
            double r_out, x_out;
            double den = (1.0 - u_int) * (1.0 - u_int) + v_val * v_val;
            if (den > DBL_EPS) {
                r_out = (1.0 - u_int * u_int - v_val * v_val) / den;
                x_out = 2.0 * v_val / den;
                pts[count] = smith_from_normalised_Z(r_out, x_out);
                count++;
            }
        }
        /* Second solution: −v */
        if (count < max_pts) {
            double r_out, x_out;
            double den = (1.0 - u_int) * (1.0 - u_int) + v_val * v_val;
            if (den > DBL_EPS) {
                r_out = (1.0 - u_int * u_int - v_val * v_val) / den;
                x_out = -2.0 * v_val / den;
                pts[count] = smith_from_normalised_Z(r_out, x_out);
                count++;
            }
        }
    } else if (disc > -DBL_EPS) {
        /* Tangent: one solution on the real axis (v = 0) */
        if (count < max_pts) {
            double r_out, x_out;
            double den = (1.0 - u_int) * (1.0 - u_int);
            if (den > DBL_EPS) {
                r_out = (1.0 - u_int * u_int) / den;
                x_out = 0.0;
                pts[count] = smith_from_normalised_Z(r_out, x_out);
                count++;
            }
        }
    }
    /* disc < 0: no intersection */

    return count;
}

/* ---- Impedance / Admittance Conversion on Smith Chart ------------------ */

SmithPoint smith_impedance_to_admittance(const SmithPoint *z_pt)
{
    if (!z_pt) {
        SmithPoint sp;
        memset(&sp, 0, sizeof(sp));
        return sp;
    }

    /* Γ_y = −Γ_z = −(u + jv) */
    return smith_from_normalised_Y(z_pt->g, z_pt->b);
}

double smith_distance_to_point_wavelength(const SmithPoint *load,
                                          const SmithPoint *target)
{
    if (!load || !target) return 0.0;

    /* Angle of Γ: moving toward generator corresponds to
       NEGATIVE phase rotation (clockwise):
       Γ(d) = Γ_L * exp(−j 4π d/λ)

       So: d/λ = (phase(Γ_L) − phase(Γ(d))) / (4π)
    */

    double angle_load   = atan2(load->v, load->u);
    double angle_target = atan2(target->v, target->u);

    double delta = angle_load - angle_target;

    /* Normalise to [0, 0.5) wavelengths */
    double d_wavelength = delta / (4.0 * PI);
    while (d_wavelength < 0.0) d_wavelength += 0.5;
    d_wavelength = fmod(d_wavelength, 0.5);

    return d_wavelength;
}
