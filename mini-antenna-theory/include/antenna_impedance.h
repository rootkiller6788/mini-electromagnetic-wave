/**
 * antenna_impedance.h — Antenna Impedance, Matching, and Feed Networks
 *
 * Reference: Balanis (2016) Ch.8-9, Pozar "Microwave Engineering" (4th Ed)
 *
 * Knowledge Coverage:
 *   L1 - Input impedance, mutual impedance, self impedance
 *   L5 - Impedance matching networks (L-section, stub, quarter-wave transformer)
 *   L6 - Feed network design for arrays
 */

#ifndef ANTENNA_IMPEDANCE_H
#define ANTENNA_IMPEDANCE_H

#include "antenna_theory.h"

#ifdef __cplusplus
extern "C" {
#endif

/* L1: Self and mutual impedance */
typedef struct {
    size_t n_ports;
    double complex *self_z;       /* Self impedances Z_ii (size n_ports) */
    double complex *mutual_z;     /* Mutual impedances Z_ij, i!=j, size n_ports*(n_ports-1)/2 */
} impedance_matrix_t;

/* L5: Matching network types */
typedef enum {
    MATCH_NONE,
    MATCH_L_SECTION,
    MATCH_SINGLE_STUB,
    MATCH_DOUBLE_STUB,
    MATCH_QUARTER_WAVE,
    MATCH_TAPERED_LINE,
    MATCH_PI_NETWORK,
    MATCH_T_NETWORK
} matching_type_t;

/* L5: L-section matching network (two lumped elements) */
typedef struct {
    double complex z_load;
    double complex z_source;
    double frequency_hz;
    /* Computed values */
    int config_type;          /* 0: series-L shunt-C, 1: series-C shunt-L,
                                 2: shunt-C series-L, 3: shunt-L series-C */
    double series_l_h;        /* Series inductance (H) or 0 */
    double series_c_f;        /* Series capacitance (F) or 0 */
    double shunt_l_h;         /* Shunt inductance (H) or 0 */
    double shunt_c_f;         /* Shunt capacitance (F) or 0 */
} matching_l_section_t;

/* L5: Quarter-wave transformer */
typedef struct {
    double complex z_load;
    double complex z_input;
    double frequency_hz;
    double z0_quarter;        /* Required characteristic impedance */
    double length_m;          /* lambda/4 at center frequency */
    double bw_fractional;     /* Fractional bandwidth */
} matching_quarter_wave_t;

/* L5: Single-stub matching */
typedef struct {
    double complex z_load;
    double z0;
    double frequency_hz;
    int stub_type;            /* 0: short-circuited, 1: open-circuited */
    int stub_config;          /* 0: series stub, 1: shunt stub */
    double d1_m;              /* Distance from load to stub (m) */
    double stub_length_m;     /* Stub length (m) */
} matching_stub_t;

/* API */
int impedance_match_L_section(double complex z_load, double complex z_source,
                               double frequency_hz,
                               matching_l_section_t *result);

int impedance_match_quarter_wave(double complex z_load, double complex z_input,
                                  double frequency_hz,
                                  matching_quarter_wave_t *result);

int impedance_match_single_stub(double complex z_load, double z0,
                                 double frequency_hz,
                                 matching_stub_t *solutions, int *num_solutions);

double impedance_vswr_from_gamma(double gamma_mag);
double impedance_gamma_mag_from_vswr(double vswr);
double complex impedance_parallel(double complex z1, double complex z2);
double complex impedance_series(double complex z1, double complex z2);
double complex impedance_normalize(double complex z, double z0);
double complex impedance_denormalize(double complex z_norm, double z0);
void impedance_smith_chart_rx(double complex z, double z0,
                               double *resistance_circle_center,
                               double *resistance_circle_radius,
                               double *reactance_arc_center,
                               double *reactance_arc_radius);
double complex impedance_transmission_line(double complex z_load, double z0,
                                            double complex gamma, double length_m);
double complex impedance_open_stub(double z0, double length_m,
                                    double complex gamma);
double complex impedance_short_stub(double z0, double length_m,
                                     double complex gamma);

#ifdef __cplusplus
}
#endif
#endif /* ANTENNA_IMPEDANCE_H */
