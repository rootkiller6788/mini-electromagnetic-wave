/**
 * @file tl_transient.c
 * @brief Time-Domain Transmission Line Analysis (Bounce Diagrams, TDR)
 *
 * Implements bounce diagram construction, time-domain reflectometry
 * (TDR) fault location and impedance estimation, step and pulse
 * response simulation, lossy transient simulation using Bergeron's
 * method, and digital signal integrity (eye diagram) analysis.
 *
 * Reference: Ulaby & Ravaioli §2.11-2.12
 *            Dommel (1969), IEEE Trans. PAS — Bergeron method
 *            HP App Note 1304-2 — TDR fundamentals
 */

#include "tl_transient.h"
#include <math.h>
#include <complex.h>
#include <stdlib.h>
#include <string.h>

#define PI      3.14159265358979323846
#define DBL_EPS 1e-15

/* ---- Bounce Diagram ---------------------------------------------------- */

void tl_bounce_diagram_init(TL_BounceDiagram *bd, size_t capacity)
{
    if (!bd) return;
    bd->events = (TL_BounceEvent *)malloc(capacity * sizeof(TL_BounceEvent));
    bd->num_events = 0;
    bd->capacity = capacity;
    bd->source_V = 0.0;
    bd->source_Rs = 50.0;
}

void tl_bounce_diagram_free(TL_BounceDiagram *bd)
{
    if (!bd) return;
    free(bd->events);
    bd->events = NULL;
    bd->num_events = 0;
    bd->capacity = 0;
}

void tl_bounce_diagram(double Z0, double Rs, double RL,
                       double t_delay_ns, double Vs,
                       double max_time_ns, int max_bounces,
                       TL_BounceDiagram *bd)
{
    if (!bd || bd->capacity == 0) return;

    /* Reflection coefficients */
    double Gamma_L = (RL - Z0) / (RL + Z0);
    double Gamma_S = (Rs - Z0) / (Rs + Z0);

    /* Initial wave launched from source */
    double V_initial = Vs * Z0 / (Rs + Z0);
    double V_load_total = 0.0;
    double V_src_total  = V_initial;  /* at t=0+, the source sees V_initial */

    bd->num_events = 0;
    bd->source_V   = Vs;
    bd->source_Rs  = Rs;

    int bounce = 0;

    /* Add initial incident step */
    if (bd->num_events < bd->capacity) {
        TL_BounceEvent *ev = &bd->events[bd->num_events++];
        ev->time_ns       = 0.0;
        ev->total_voltage  = V_src_total;
        ev->total_current  = V_initial / Z0;
        ev->incident_V     = V_initial;
        ev->reflected_V    = 0.0;
        ev->end_flag       = 1;  /* at source */
        ev->bounce_number  = 0;
    }

    double V_forward = V_initial;  /* current forward-traveling wave */
    double t = 0.0;

    while (t < max_time_ns && bounce < max_bounces) {
        /* Travel to load */
        t += t_delay_ns;
        if (t > max_time_ns) break;
        bounce++;

        /* At load: V_incident = V_forward, V_reflected = Gamma_L * V_forward */
        double V_inc_load = V_forward;
        double V_ref_load = Gamma_L * V_inc_load;
        V_load_total += (V_inc_load + V_ref_load);

        if (bd->num_events < bd->capacity) {
            TL_BounceEvent *ev = &bd->events[bd->num_events++];
            ev->time_ns       = t;
            ev->total_voltage  = V_load_total;
            ev->total_current  = (V_inc_load - V_ref_load) / Z0;
            ev->incident_V     = V_inc_load;
            ev->reflected_V    = V_ref_load;
            ev->end_flag       = 0;  /* at load */
            ev->bounce_number  = bounce;
        }

        V_forward = V_ref_load;  /* reflected wave now travels to source */

        if (bounce >= max_bounces) break;

        /* Travel to source */
        t += t_delay_ns;
        if (t > max_time_ns) break;
        bounce++;

        /* At source: V_incident = V_forward, V_reflected = Gamma_S * V_forward */
        double V_inc_src = V_forward;
        double V_ref_src = Gamma_S * V_inc_src;
        V_src_total += (V_inc_src + V_ref_src);

        if (bd->num_events < bd->capacity) {
            TL_BounceEvent *ev = &bd->events[bd->num_events++];
            ev->time_ns       = t;
            ev->total_voltage  = V_src_total;
            ev->total_current  = (V_inc_src - V_ref_src) / Z0;
            ev->incident_V     = V_inc_src;
            ev->reflected_V    = V_ref_src;
            ev->end_flag       = 1;  /* at source */
            ev->bounce_number  = bounce;
        }

        V_forward = V_ref_src;  /* re-reflected wave travels to load */
    }
}

double tl_steady_state_load_voltage(double Vs, double Rs, double RL)
{
    /* DC voltage divider */
    return Vs * RL / (Rs + RL);
}

/* ---- TDR Fault Location ------------------------------------------------ */

TL_TDR_Result tl_tdr_locate_fault(const double *time_ns,
                                  const double *voltage,
                                  size_t N,
                                  double vp_m_per_s,
                                  double Z0)
{
    TL_TDR_Result result;
    memset(&result, 0, sizeof(result));

    if (!time_ns || !voltage || N < 2) return result;

    /* Find the step transition: the time when voltage rises */
    /* Look for the point of maximum derivative (slope) */
    double max_slope = 0.0;
    size_t step_idx = 0;

    for (size_t i = 1; i < N; i++) {
        double dt = time_ns[i] - time_ns[i - 1];
        if (dt < DBL_EPS) continue;
        double slope = fabs(voltage[i] - voltage[i - 1]) / dt;
        if (slope > max_slope) {
            max_slope = slope;
            step_idx = i;
        }
    }

    double V0 = voltage[step_idx];
    double V_final = voltage[N - 1];
    double t_incident = time_ns[step_idx];

    /* Find the reflection: look for the next significant slope after step */
    double reflect_time = 0.0;
    double reflect_V = 0.0;
    size_t reflect_idx = step_idx;

    /* Search after the step settles for a change > 5% of V0 */
    double threshold = 0.05 * fabs(V0);
    if (threshold < DBL_EPS) threshold = 0.01;

    for (size_t i = step_idx + 5; i < N; i++) {
        double delta = fabs(voltage[i] - V0);
        if (delta > threshold) {
            reflect_idx = i;
            reflect_V = voltage[i];
            reflect_time = time_ns[i];
            break;
        }
    }

    /* Round-trip delay */
    double t_roundtrip = reflect_time - t_incident;
    if (t_roundtrip < 0.0) t_roundtrip = 0.0;

    /* Distance to fault: d = vp * t_roundtrip / 2 */
    result.distance = vp_m_per_s * (t_roundtrip * 1e-9) / 2.0;
    result.delay_ps = t_roundtrip * 1000.0;  /* ns → ps */

    /* Estimate fault impedance from reflection */
    double V_incident = V0;
    double V_reflected = reflect_V - V_incident;
    result.Gamma_fault = V_reflected / V_incident;
    result.Z_fault = Z0 * (1.0 + result.Gamma_fault) / (1.0 - result.Gamma_fault);
    result.fault_type = tl_tdr_classify_fault(result.Gamma_fault, 0.05);

    return result;
}

double tl_tdr_fault_impedance(double V_final, double V_incident, double Z0)
{
    /* Γ = (V_final − V_incident) / V_incident */
    if (fabs(V_incident) < DBL_EPS) return INFINITY;
    double Gamma = (V_final - V_incident) / V_incident;

    if (fabs(1.0 - Gamma) < DBL_EPS) return INFINITY;
    return Z0 * (1.0 + Gamma) / (1.0 - Gamma);
}

int tl_tdr_classify_fault(double Gamma_fault, double tolerance)
{
    if (fabs(Gamma_fault) < tolerance) return 0;          /* matched */
    if (Gamma_fault > 1.0 - tolerance) return 1;          /* open */
    if (Gamma_fault < -(1.0 - tolerance)) return -1;      /* short */
    if (Gamma_fault > 0.0) return 2;                      /* positive Gamma (high-Z) */
    return -2;                                             /* negative Gamma (low-Z) */
}

/* ---- Step Response ----------------------------------------------------- */

void tl_step_response(double Z0, double Rs, double RL,
                      double t_delay_ns, double Vs,
                      double t_max_ns, size_t num_timesteps,
                      double *time_out, double *V_load_out,
                      double *V_source_out)
{
    if (!time_out || !V_load_out || !V_source_out || num_timesteps == 0) return;

    double Gamma_L = (RL - Z0) / (RL + Z0);
    double Gamma_S = (Rs - Z0) / (Rs + Z0);

    double V_forward = Vs * Z0 / (Rs + Z0);  /* initial forward wave */

    double dt = t_max_ns / (double)(num_timesteps - 1);

    for (size_t i = 0; i < num_timesteps; i++) {
        double t = (double)i * dt;
        time_out[i] = t;

        /* Count number of bounces that have occurred by time t */
        V_load_out[i] = 0.0;
        V_source_out[i] = Vs;  /* default if Rs = 0 */

        /* Build up response by summing contributions */
        double V_inc = V_forward;
        double V_total_load = 0.0;
        double V_total_src  = 0.0;
        int k = 0;

        while (1) {
            /* k-th arrival at load */
            double t_load = (2.0 * k + 1.0) * t_delay_ns;
            if (k == 0) {
                /* initial: V_at_source at t=0+ = V_forward * (1 + Gamma_S?)
                   Actually the first wave from source, seen at load at t_delay */
            }

            if (t_load > t) break;

            double V_at_load = V_inc * (1.0 + Gamma_L);
            V_total_load += V_at_load;

            /* Next forward wave after load reflection */
            double V_refl = V_inc * Gamma_L;
            /* Travel to source */
            double t_src = t_load + t_delay_ns;

            if (t_src <= t) {
                double V_at_src = V_refl * (1.0 + Gamma_S);
                V_total_src += V_at_src;
                V_inc = V_refl * Gamma_S;
            } else {
                V_inc = V_refl;
            }

            k++;
            /* Break if magnitude decays significantly */
            if (k > 50) break;
            if (fabs(V_inc) < 1e-9 * fabs(V_forward)) break;
        }

        V_load_out[i] = V_total_load;

        /* Source voltage: for matched source (Rs = Z0), V_src = Vs/2 at t=0+ */
        if (i == 0) {
            V_source_out[i] = V_forward;  /* initial step at source */
        } else {
            V_source_out[i] = V_forward + V_total_src;
        }
    }
}

/* ---- Pulse Response ---------------------------------------------------- */

void tl_pulse_response(double Z0, double Rs, double RL,
                       double t_delay_ns, double Vs,
                       double t_pw_ns, double t_max_ns,
                       size_t num_timesteps,
                       double *time_out, double *V_load_out)
{
    if (!time_out || !V_load_out || num_timesteps == 0) return;

    double Gamma_L = (RL - Z0) / (RL + Z0);
    double Gamma_S = (Rs - Z0) / (Rs + Z0);
    double V_forward = Vs * Z0 / (Rs + Z0);

    double dt = t_max_ns / (double)(num_timesteps - 1);

    for (size_t i = 0; i < num_timesteps; i++) {
        double t = (double)i * dt;
        time_out[i] = t;

        /* Same as step response but the pulse ends at t_pw */
        double V_total = 0.0;
        double V_inc = V_forward;
        int k = 0;

        while (1) {
            /* Arrival at load: t_load = t_pw_start + (2k+1)*t_delay_ns */
            double t_load_pw = (2.0 * k + 1.0) * t_delay_ns;
            double t_load_trail = t_pw_ns + (2.0 * k + 1.0) * t_delay_ns;

            if (t <= t_load_pw) break;

            /* Forward wave contribution */
            if (t > t_load_pw && t < t_load_trail) {
                /* Rising edge has passed, trailing edge not yet */
                V_total += V_inc * (1.0 + Gamma_L);
            } else if (t >= t_load_trail && k == 0) {
                /* Trailing edge has passed */
                V_total += V_inc * (1.0 + Gamma_L) + (-V_forward) * (1.0 + Gamma_L);
            } else if (t >= t_load_trail) {
                /* Multi-reflected trailing edge */
                V_total += V_inc * (1.0 + Gamma_L);
            }

            double V_refl = V_inc * Gamma_L;

            /* Check source bounce */
            double t_src = t_load_pw + t_delay_ns;
            if (t > t_src) {
                V_inc = V_refl * Gamma_S;
            } else {
                V_inc = V_refl;
            }

            k++;
            if (k > 50) break;
            if (fabs(V_inc) < 1e-9 * fabs(V_forward)) break;
        }

        V_load_out[i] = V_total;
    }
}

/* ---- Bergeron (Method of Characteristics) ------------------------------ */

void tl_lossy_transient_bergeron(const TransmissionLine *tl,
                                 size_t N_sections,
                                 double Vs, double Rs, double RL,
                                 double t_max_ns, size_t N_timesteps,
                                 double **V_matrix,
                                 double **I_matrix)
{
    if (!tl || N_sections == 0 || N_timesteps == 0) return;
    if (!V_matrix || !I_matrix) return;

    double dx = tl->length / (double)N_sections;
    double vp = tl->prop.vp;
    double dt = dx / vp;

    double R_per_section = tl->params.R * dx;
    double L_per_section = tl->params.L * dx;
    double G_per_section = tl->params.G * dx;
    double C_per_section = tl->params.C * dx;

    double Zc = sqrt(L_per_section / C_per_section);

    /* Resistance compensation factor */
    double Ra = R_per_section / 4.0;  /* quarter of section R */
    double Rb = G_per_section * Zc * Zc / 4.0;

    /* Equivalent impedance including losses */
    double Z_eq = Zc + Ra + Rb;
    double h = Zc + Ra - Rb;

    /* Allocate history current sources */
    double *I_hist = (double *)calloc(N_sections + 2, sizeof(double));

    for (size_t n = 0; n < N_timesteps; n++) {
        /* Update boundary conditions */
        /* Source end: node 0 */
        double V0_old = V_matrix[n > 0 ? n-1 : 0][0];
        double I0_old = I_matrix[n > 0 ? n-1 : 0][0];
        double Is = (Vs - V0_old) / Rs;

        /* Load end: node N_sections */
        double VN_old = V_matrix[n > 0 ? n-1 : 0][N_sections];
        double IL = VN_old / RL;

        /* Interior nodes: travelling wave solution */
        for (size_t k = 0; k <= N_sections; k++) {
            /* Forward and backward travelling waves */
            if (k > 0 && k < N_sections) {
                /* Bergeron equivalent: V_k = Z_eq * (I_hist_fwd + I_hist_bwd) +
                   history terms */
                double V_inc = (n > 0) ? V_matrix[n-1][k-1] : 0.0;
                double I_inc = (n > 0) ? I_matrix[n-1][k-1] : 0.0;
                double V_refl = (n > 0 && k < N_sections) ? V_matrix[n-1][k+1] : 0.0;
                double I_refl = (n > 0 && k < N_sections) ? I_matrix[n-1][k+1] : 0.0;

                double I_hist_k = I_inc + I_refl;
                I_hist[k] = I_hist_k;

                V_matrix[n][k] = Z_eq * I_hist_k / 2.0;
                I_matrix[n][k] = I_hist_k / 2.0;
            }
        }

        /* Source boundary */
        V_matrix[n][0] = (Vs * Z_eq + h * V_matrix[n][1]) / (Rs + Z_eq);
        I_matrix[n][0] = (Vs - V_matrix[n][0]) / Rs;

        /* Load boundary */
        V_matrix[n][N_sections] = V_matrix[n][N_sections - 1] *
                                  (RL / (RL + Z_eq));
        I_matrix[n][N_sections] = V_matrix[n][N_sections] / RL;
    }

    free(I_hist);
}

/* ---- Eye Diagram ------------------------------------------------------- */

TL_EyeDiagram tl_eye_diagram(const TransmissionLine *tl,
                             double bitrate_Gbps,
                             double V_high, double V_low,
                             double rise_time_ps,
                             size_t num_bits,
                             double Rs, double RL)
{
    TL_EyeDiagram eye;
    memset(&eye, 0, sizeof(eye));

    if (!tl || bitrate_Gbps <= 0.0 || num_bits == 0) return eye;

    double bit_period_ps = 1000.0 / bitrate_Gbps;  /* ps */

    /* Simple estimate based on reflection coefficient */
    double V_step = V_high - V_low;
    double V_incident = V_step * tl->Z0.Z0_mag / (Rs + tl->Z0.Z0_mag);
    double Gamma_L = (RL - tl->Z0.Z0_mag) / (RL + tl->Z0.Z0_mag);

    /* Reflections cause ISI — estimate eye closure */
    double V_reflected = V_incident * fabs(Gamma_L);
    double V_ripple = V_reflected;

    /* Eye height reduced by reflections */
    eye.eye_height_V = V_step - 2.0 * V_ripple;
    if (eye.eye_height_V < 0.0) eye.eye_height_V = 0.0;

    /* Horizontal eye opening: reduced by jitter from ISI
       and rise-time degradation */
    double t_rise_total = rise_time_ps + 2.0 * tl->length / tl->prop.vp * 1e12;
    eye.eye_width_ps = bit_period_ps - 2.0 * t_rise_total;
    if (eye.eye_width_ps < 0.0) eye.eye_width_ps = 0.0;

    /* Jitter: peak-to-peak ISI jitter */
    eye.jitter_ps = 2.0 * tl->length / tl->prop.vp * 1e12 * fabs(Gamma_L);

    /* Noise margin */
    eye.noise_margin_V = eye.eye_height_V / 2.0;

    return eye;
}

double tl_rise_time_degradation(double t_rise_src_ps,
                                double length_m, double vp_m_per_s,
                                double alpha_at_freq, double freq_GHz)
{
    /* Dispersion-induced rise time */
    double t_delay = length_m / vp_m_per_s * 1e12;  /* ps */
    double t_rise_dispersion = 0.0;  /* negligible for TEM */

    /* Loss-induced rise time degradation (skin effect model) */
    double t_rise_loss = alpha_at_freq * length_m * freq_GHz * 1e6;  /* approximate */

    return sqrt(t_rise_src_ps * t_rise_src_ps +
                t_rise_dispersion * t_rise_dispersion +
                t_rise_loss * t_rise_loss);
}
