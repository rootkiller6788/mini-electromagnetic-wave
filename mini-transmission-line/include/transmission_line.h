/**
 * @file transmission_line.h
 * @brief Transmission Line Theory — Core Definitions and Types
 *
 * Reference: Ulaby & Ravaioli, "Fundamentals of Applied Electromagnetics" (2015)
 *            Pozar, "Microwave Engineering" (2012)
 *
 * This module covers the fundamental physical and electrical parameters
 * of transmission lines (TLs), the Telegrapher's equations, and wave
 * propagation concepts.  All types are defined in self-contained structs
 * so the user can reason about a TL at the data-structure level.
 *
 * Level Coverage:
 *   L1 — Definitions:   Z0, gamma, RLCG, phase velocity, electrical length
 *   L2 — Core Concepts:  wave propagation, lossy vs lossless, dispersion
 *   L3 — Math:           complex propagation, hyperbolic operations
 *   L4 — Fundamental:    Telegrapher's equations, input-impedance formula
 */

#ifndef TRANSMISSION_LINE_H
#define TRANSMISSION_LINE_H

#include <math.h>
#include <complex.h>
#include <stddef.h>

/* Distributed parameters R,L,G,C per unit length */
typedef struct {
    double R;
    double L;
    double G;
    double C;
    double freq;
} TL_Parameters;

/* Propagation constant gamma = alpha + j*beta */
typedef struct {
    double complex gamma;
    double alpha;
    double beta;
    double vp;
    double lambda;
} TL_Propagation;

/* Characteristic impedance Z0 */
typedef struct {
    double complex Z0;
    double Z0_mag;
    double Z0_phase_deg;
} TL_CharacteristicImpedance;

/* Reflection coefficient, VSWR, return loss */
typedef struct {
    double complex Gamma;
    double complex Gamma_load;
    double Gamma_mag;
    double Gamma_phase_deg;
    double VSWR;
    double return_loss_dB;
    double mismatch_loss_dB;
} TL_Reflection;

/* S-parameters for two-port network */
typedef struct {
    double complex S11;
    double complex S12;
    double complex S21;
    double complex S22;
    double freq;
} TL_SParameters;

/* ABCD (chain) matrix */
typedef struct {
    double complex A;
    double complex B;
    double complex C;
    double complex D;
} TL_ABCDMatrix;

/* Complete transmission line model */
typedef struct {
    TL_Parameters             params;
    TL_Propagation            prop;
    TL_CharacteristicImpedance Z0;
    TL_Reflection             refl;
    TL_SParameters            S;
    TL_ABCDMatrix             ABCD;
    double                    length;
    double complex            Z_load;
    double complex            Z_source;
} TransmissionLine;

/* Stub types */
typedef enum {
    TL_STUB_SHORT_CIRCUIT = 0,
    TL_STUB_OPEN_CIRCUIT  = 1,
    TL_STUB_SERIES        = 2,
    TL_STUB_SHUNT         = 3
} TL_StubType;

/* Matching network types */
typedef enum {
    TL_MATCH_SINGLE_STUB  = 0,
    TL_MATCH_DOUBLE_STUB  = 1,
    TL_MATCH_QWT          = 2,
    TL_MATCH_L_SECTION    = 3,
    TL_MATCH_TAPERED      = 4
} TL_MatchType;

/* Matching solution */
typedef struct {
    double    stub_length1;
    double    stub_length2;
    double    line_length;
    double    stub_Z0;
    double    line_Z0;
    TL_MatchType match_type;
    int       num_solutions;
} TL_MatchSolution;

/* TDR result */
typedef struct {
    double    distance;
    double    delay_ps;
    double    Gamma_fault;
    double    Z_fault;
    int       fault_type;
} TL_TDR_Result;

/* Transient state snapshot */
typedef struct {
    double complex *V;     /* voltage samples */
    double complex *curr;  /* current samples (I conflicts with <complex.h>) */
    size_t   num_samples;
    double   time_ns;
} TL_TransientState;

/* Frequency sweep result */
typedef struct {
    double  *freq_Hz;
    double  *S11_mag_dB;
    double  *S21_mag_dB;
    double  *VSWR;
    double  *Z_in_real;
    double  *Z_in_imag;
    size_t   num_points;
} TL_FreqSweep;

/* ---- Core API ---- */

TL_Parameters   tl_params_default(const char *type, const double geom[]);
TL_Propagation  tl_propagation_compute(const TL_Parameters *p);
TL_CharacteristicImpedance tl_Z0_compute(const TL_Parameters *p);
TransmissionLine tl_create(const TL_Parameters *p, double length,
                           double complex Z_load, double complex Z_src);
TL_Reflection   tl_reflection_compute(double complex Z_load, double complex Z0);
double complex  tl_input_impedance(const TransmissionLine *tl, double d);
double complex  tl_voltage_at(const TransmissionLine *tl, double z, double complex V0_plus);
double complex  tl_current_at(const TransmissionLine *tl, double z, double complex V0_plus);
TL_ABCDMatrix   tl_abcd_compute(const TransmissionLine *tl);
TL_ABCDMatrix   tl_abcd_cascade(const TL_ABCDMatrix *left, const TL_ABCDMatrix *right);
TL_SParameters  tl_abcd_to_sparams(const TL_ABCDMatrix *abcd, double Z0_ref);
TL_ABCDMatrix   tl_sparams_to_abcd(const TL_SParameters *S, double Z0_ref);
void            tl_sparams_compute(const TransmissionLine *tl, double Z0_ref, TL_SParameters *S);

#endif /* TRANSMISSION_LINE_H */
