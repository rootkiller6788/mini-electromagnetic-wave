/**
 * @file tl_transient.h
 * @brief Time-Domain Transmission Line Analysis (Bounce Diagrams, TDR)
 *
 * Reference: Ulaby & Ravaioli §2.11-2.12
 *            D. M. Pozar §2.6
 *            "Time Domain Reflectometry", Hewlett-Packard App Note 1304-2
 *
 * Knowledge: L1 — bounce diagram, TDR, rise-time, time delay
 *             L2 — transient response, multiple reflections
 *             L3 — lattice diagram, finite-difference time-domain
 *             L4 — reflection/transmission at discontinuities
 *             L5 — bounce diagram algorithm, TDR fault location
 *             L6 — TDR fault location problem, digital interconnect
 *             L7 — PCB TDR, high-speed digital design (Application)
 */

#ifndef TL_TRANSIENT_H
#define TL_TRANSIENT_H

#include "transmission_line.h"
#include <stddef.h>

/* ---- Bounce Diagram --------------------------------------------------- */

/**
 * A single bounce event in the bounce diagram.
 *
 * Records one wavefront arrival at either the source or load end.
 */
typedef struct {
    double   time_ns;          /* arrival time [ns]           */
    double   total_voltage;    /* cumulative voltage          */
    double   total_current;    /* cumulative current          */
    double   incident_V;       /* this wave's incident amplitude */
    double   reflected_V;      /* this wave's reflected amplitude */
    int      end_flag;         /* 0 = at load, 1 = at source  */
    int      bounce_number;    /* which bounce this is         */
} TL_BounceEvent;

/**
 * Complete bounce diagram for a TL with step input.
 *
 * Contains all bounce events up to a given time or bounce count.
 */
typedef struct {
    TL_BounceEvent *events;    /* array of bounce events       */
    size_t          num_events;
    size_t          capacity;
    double          source_V;  /* step voltage amplitude [V]   */
    double          source_Rs; /* source resistance [Ω]        */
} TL_BounceDiagram;

/**
 * Build the bounce diagram for a lossless TL with a step input.
 *
 * Algorithm (lattice diagram method):
 *   1. Initial wave: V⁺(0) = V_s * Z₀ / (R_s + Z₀)
 *   2. Wave travels to load in time t_d
 *   3. At load: Γ_L * V⁺ reflected, V_load updates
 *   4. Reflected wave travels to source in time t_d
 *   5. At source: Γ_s * reflected wave re-reflected
 *   6. Repeat until max_time or max_bounces reached
 *
 * Complexity: O(N_bounces)
 *
 * Reference: Ulaby §2.11, Bounce Diagram method
 */
void tl_bounce_diagram(double Z0, double Rs, double RL,
                       double t_delay_ns, double Vs,
                       double max_time_ns, int max_bounces,
                       TL_BounceDiagram *bd);

/**
 * Initialise a bounce diagram structure with given capacity.
 */
void tl_bounce_diagram_init(TL_BounceDiagram *bd, size_t capacity);

/**
 * Free bounce diagram memory.
 */
void tl_bounce_diagram_free(TL_BounceDiagram *bd);

/**
 * Get the steady-state voltage at the load (after all bounces settle).
 *
 *   V_L(∞) = V_s * R_L / (R_s + R_L)
 *
 * This must equal the DC analysis result — a consistency check.
 */
double tl_steady_state_load_voltage(double Vs, double Rs, double RL);

/* ---- Time-Domain Reflectometry (TDR) ---------------------------------- */

/**
 * TDR: locate a fault along a transmission line.
 *
 * Given a TDR trace (voltage vs time measured at the near end),
 * identify the distance to the first significant impedance
 * discontinuity.
 *
 *   distance = v_p * t_roundtrip / 2
 *
 * where v_p is the phase velocity and t_roundtrip is the
 * time between the incident step and the reflected pulse.
 *
 * Complexity: O(N_trace) — one pass through the voltage trace
 */
TL_TDR_Result tl_tdr_locate_fault(const double *time_ns,
                                  const double *voltage,
                                  size_t N,
                                  double vp_m_per_s,
                                  double Z0);

/**
 * Estimate the fault impedance from the reflection coefficient.
 *
 *   Γ = V_reflected / V_incident
 *   Z_fault = Z₀ * (1 + Γ) / (1 − Γ)
 *
 * For TDR with a step of amplitude V_step:
 *   V_incident = V_step * Z₀ / (R_s + Z₀)
 *   V_final = V(∞)   (steady state after all reflections)
 *
 *   Γ = (V_final − V_incident) / V_incident
 */
double tl_tdr_fault_impedance(double V_final, double V_incident, double Z0);

/**
 * TDR signature classification:
 *
 *   Γ > 0  → Z_fault > Z₀  (inductive or high-Z fault, open → Γ = +1)
 *   Γ < 0  → Z_fault < Z₀  (capacitive or low-Z fault, short → Γ = −1)
 *   Γ ≈ 0  → no fault (matched)
 *
 * Returns: +1 = open, −1 = short, 0 = matched, −2 = other positive Γ,
 *          +2 = other negative Γ
 */
int tl_tdr_classify_fault(double Gamma_fault, double tolerance);

/* ---- Transient Wave Propagation --------------------------------------- */

/**
 * Step response at the load: voltage vs time.
 *
 * For a lossless line of length ℓ with source V_s, R_s and load R_L:
 *
 *   t = 0:     incident wave launched: V⁺ = V_s Z₀/(R_s+Z₀)
 *   t = t_d:   wave reaches load;  V_L = V⁺(1+Γ_L)
 *   t = 2t_d:  reflected wave reaches source; new V⁺ launched
 *   ...
 *
 * Complexity: O(num_steps * max_reflections)
 */
void tl_step_response(double Z0, double Rs, double RL,
                      double t_delay_ns, double Vs,
                      double t_max_ns, size_t num_timesteps,
                      double *time_out, double *V_load_out,
                      double *V_source_out);

/**
 * Pulse response: similar to step response but for a finite-duration pulse.
 *
 * This models digital signalling where a pulse of width t_pw is launched.
 *
 * Complexity: O(num_timesteps * max_reflections)
 */
void tl_pulse_response(double Z0, double Rs, double RL,
                       double t_delay_ns, double Vs,
                       double t_pw_ns, double t_max_ns,
                       size_t num_timesteps,
                       double *time_out, double *V_load_out);

/* ---- Lossy Transient (finite-difference time-domain) ------------------ */

/**
 * Lossy TL transient simulation using the method of characteristics.
 *
 * Models the TL as a series of N lumped segments using the
 * Bergeron method (method of characteristics with loss compensation).
 *
 * This allows computing the voltage/current distribution along
 * a lossy TL at each time step.
 *
 * Complexity: O(N_sections * N_timesteps)
 *
 * Reference: Dommel (1969), "Digital Computer Solution of
 *            Electromagnetic Transients", IEEE Trans. PAS
 */
void tl_lossy_transient_bergeron(const TransmissionLine *tl,
                                 size_t N_sections,
                                 double Vs, double Rs, double RL,
                                 double t_max_ns, size_t N_timesteps,
                                 double **V_matrix,
                                 double **I_matrix);

/* ---- Digital Signal Integrity ----------------------------------------- */

/**
 * Compute the eye diagram opening for a digital signal on a TL.
 *
 * Eye height: minimum difference between logic '1' and '0' levels,
 *            considering ISI (inter-symbol interference) from
 *            multiple reflections and dispersion.
 *
 * Complexity: O(N_bits * N_samples_per_bit)
 *
 * L7 Application: High-speed digital PCB design
 */
typedef struct {
    double eye_height_V;     /* vertical eye opening [V]           */
    double eye_width_ps;     /* horizontal eye opening [ps]        */
    double jitter_ps;        /* peak-to-peak jitter [ps]           */
    double noise_margin_V;   /* noise margin at decision point [V] */
} TL_EyeDiagram;

/**
 * Compute eye diagram metrics for a PRBS (pseudo-random bit sequence)
 * transmitted over the TL.
 *
 * @param tl          Transmission line model
 * @param bitrate_Gbps Data rate [Gbps]
 * @param V_high      Logic '1' voltage [V]
 * @param V_low       Logic '0' voltage [V]
 * @param rise_time_ps 20%-80% rise time [ps]
 * @param num_bits    Number of bits to simulate
 * @param Rs          Source resistance [Ω]
 * @param RL          Load resistance [Ω]
 */
TL_EyeDiagram tl_eye_diagram(const TransmissionLine *tl,
                             double bitrate_Gbps,
                             double V_high, double V_low,
                             double rise_time_ps,
                             size_t num_bits,
                             double Rs, double RL);

/**
 * Rise-time degradation over a TL:
 *
 *   t_rise_total ≈ sqrt(t_rise_src² + t_rise_dispersion² + t_rise_loss²)
 *
 * Dispersion-induced rise time (lossless, quasi-TEM):
 *   t_rise_disp ≈ (Δε_eff) * length / c
 *
 * Loss-induced rise time (skin effect):
 *   t_rise_loss ∝ α(f) * length
 */
double tl_rise_time_degradation(double t_rise_src_ps,
                                double length_m, double vp_m_per_s,
                                double alpha_at_freq, double freq_GHz);

#endif /* TL_TRANSIENT_H */
