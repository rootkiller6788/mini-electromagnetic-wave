/**
 * @file example_tdr_fault.c
 * @brief L6 Example: Time-Domain Reflectometry (TDR) Fault Location
 *
 * Simulates a TDR measurement on a transmission line with a fault
 * (open, short, or impedance discontinuity). Demonstrates step response
 * computation, fault distance estimation, and impedance estimation.
 *
 * Knowledge: L6 — TDR fault location canonical problem
 *            L7 — PCB and cable testing (Application — Boeing, NASA)
 *
 * Reference: HP App Note 1304-2, Ulaby §2.12
 */

#include "transmission_line.h"
#include "tl_transient.h"
#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

int main(void)
{
    printf("┌──────────────────────────────────────────────────┐\n");
    printf("│  TDR Fault Location — Transmission Line Testing   │\n");
    printf("│  Reference: HP AN-1304-2, Ulaby §2.12            │\n");
    printf("└──────────────────────────────────────────────────┘\n\n");

    /* ------------------------------------------------------------------ */
    /* Setup: 50 Ω coax cable of length 5m with an open fault at 3.2m     */
    /* ------------------------------------------------------------------ */
    double Z0       = 50.0;               /* cable impedance [Ω]          */
    double Rs       = 50.0;               /* source resistance [Ω]        */
    double Vs       = 2.0;                /* TDR step amplitude [V]       */
    double vp       = 2.0e8;              /* phase velocity [m/s] (PE)    */
    double length   = 5.0;                /* cable length [m]             */
    double fault_d  = 3.2;                /* actual fault distance [m]    */
    double fZ       = 1e6;                /* fault impedance (open ≈ ∞)  */
    double t_delay  = length / vp * 1e9;  /* one-way delay [ns]           */

    printf("Cable Parameters:\n");
    printf("  Z₀ = %.1f Ω, vp = %.2e m/s\n", Z0, vp);
    printf("  Cable length  = %.1f m\n", length);
    printf("  One-way delay = %.2f ns\n", t_delay);
    printf("  Fault at      = %.1f m (%s)\n\n",
           fault_d, (fZ > 1e5) ? "OPEN" : (fZ < 0.1) ? "SHORT" : "DISCONTINUITY");

    /* ------------------------------------------------------------------ */
    /* Compute TDR trace using step response                              */
    /* ------------------------------------------------------------------ */
    size_t N = 500;
    double *time_ns  = (double *)malloc(N * sizeof(double));
    double *V_load   = (double *)malloc(N * sizeof(double));
    double *V_src    = (double *)malloc(N * sizeof(double));

    /* The TDR sees the reflection at the source end (where we measure).
       We simulate with RL = Z_fault (the fault impedance), treating the
       cable as terminated in the fault impedance. */
    double t_fault = fault_d / vp * 1e9;  /* one-way delay to fault [ns] */
    double total_time = 30.0;             /* simulation window [ns]       */

    tl_step_response(Z0, Rs, fZ, t_fault, Vs, total_time, N,
                     time_ns, V_src, V_load);

    /* For TDR, the voltage at the source shows the incident step + reflection */
    printf("TDR Trace (voltage at source):\n");
    printf("  Time (ns)  |  V_source (V)\n");
    printf("  -----------+--------------\n");

    for (size_t i = 0; i < N; i += N / 30) {
        printf("  %9.3f  |  %10.4f\n", time_ns[i], V_src[i]);
    }
    printf("\n");

    /* ------------------------------------------------------------------ */
    /* Locate the fault from the TDR trace                                */
    /* ------------------------------------------------------------------ */
    TL_TDR_Result result = tl_tdr_locate_fault(time_ns, V_src, N, vp, Z0);

    printf("TDR Analysis Results:\n");
    printf("  Estimated fault distance: %.2f m\n", result.distance);
    printf("  Round-trip delay:        %.1f ps\n", result.delay_ps);
    printf("  Reflection coefficient:  %.4f\n", result.Gamma_fault);
    printf("  Estimated fault Z:      %.1f Ω\n", result.Z_fault);

    const char *fault_names[] = {"MATCHED", "OPEN", "SHORT",
                                  "HIGH-Z", "LOW-Z", "UNKNOWN"};
    int fi = result.fault_type + 2;
    if (fi < 0 || fi > 5) fi = 5;
    printf("  Fault type:              %s\n", fault_names[fi]);

    /* Error analysis */
    double error_m = result.distance - fault_d;
    printf("\n  Distance error: %.3f m (%.1f%%)\n", error_m,
           100.0 * fabs(error_m) / fault_d);

    /* ------------------------------------------------------------------ */
    /* Show bounce diagram for visualisation                              */
    /* ------------------------------------------------------------------ */
    printf("\nBounce Diagram (first 10 events at source):\n");
    printf("  Bounce |  Time (ns) | V_source (V) | Description\n");
    printf("  -------+------------+--------------+-------------\n");

    TL_BounceDiagram bd;
    tl_bounce_diagram_init(&bd, 50);
    tl_bounce_diagram(Z0, Rs, fZ, t_fault, Vs, total_time, 20, &bd);

    for (size_t i = 0; i < bd.num_events && i < 12; i++) {
        printf("  %5zu  | %10.3f | %12.4f | %s at %s\n",
               bd.events[i].bounce_number,
               bd.events[i].time_ns,
               bd.events[i].total_voltage,
               (bd.events[i].bounce_number == 0) ? "INITIAL" :
               (bd.events[i].reflected_V > 0 ? "REFL+" : "REFL-"),
               bd.events[i].end_flag ? "SOURCE" : "LOAD");
    }

    tl_bounce_diagram_free(&bd);
    free(time_ns); free(V_load); free(V_src);

    printf("\n─── End of TDR Fault Location Example ───\n");
    return 0;
}
