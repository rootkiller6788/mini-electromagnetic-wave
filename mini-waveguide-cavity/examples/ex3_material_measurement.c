/**
 * ex3_material_measurement.c — Dielectric Material Characterization
 *                              via Cavity Perturbation Method
 *
 * Demonstrates the resonant cavity perturbation technique for measuring
 * dielectric constant and loss tangent of materials:
 *   1. Measure empty cavity resonant frequency f0 and Q0
 *   2. Insert sample, measure shifted frequency fs and loaded Qs
 *   3. Compute εr from frequency shift using Slater's theorem
 *   4. Compute tanδ from Q degradation
 *
 * Applications:
 *   - PCB substrate characterization (Rogers, FR4, Isola)
 *   - Radome material testing
 *   - Biomedical tissue dielectric property measurement
 *   - Food/agricultural product moisture sensing
 *
 * L6: Canonical problem — material characterization via cavity perturbation
 * L7: Application — ISO/ASTM standard material measurement, industrial
 *     quality control for PCB manufacturing, NASA radome material verification
 *
 * Reference:
 *   ASTM D2520 — Standard Test Methods for Complex Permittivity
 *   Chen et al., "Microwave Electronics: Measurement and Materials
 *   Characterization" (2004)
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include "waveguide_defs.h"
#include "waveguide_cavity.h"

typedef struct {
    const char *name;        /**< Material name */
    double eps_r;            /**< Relative permittivity (literature value) */
    double tan_delta;        /**< Loss tangent (literature value) */
    double density;          /**< Density [g/cm³] */
    const char *application; /**< Typical application */
} material_reference_t;

/* Known material database for comparison */
static const material_reference_t material_db[] = {
    {"PTFE (Teflon)",  2.1,  0.0003, 2.20, "Low-loss substrate, radome"},
    {"FR4",            4.4,  0.020,  1.85, "Standard PCB substrate"},
    {"Rogers RO4350B", 3.48, 0.0037, 1.86, "High-frequency PCB"},
    {"Alumina (99.5%)",9.8,  0.0004, 3.90, "High-power substrate"},
    {"Quartz (fused)", 3.78, 0.0001, 2.20, "Low-loss window, optics"},
    {"Silicon (HR)",  11.9,  0.001,  2.33, "MMIC substrate"},
    {"GaAs (SI)",     12.9,  0.002,  5.32, "Monolithic microwave IC"},
    {"Nylon 6/6",      3.1,  0.014,  1.14, "Mechanical spacer"},
    {"Borosilicate",   4.6,  0.005,  2.23, "Laboratory glassware"},
};

static const int material_count = sizeof(material_db) / sizeof(material_db[0]);

typedef struct {
    double f0;           /**< Empty cavity resonant frequency [Hz] */
    double Q0;           /**< Empty cavity quality factor */
    double fs;           /**< Loaded cavity resonant frequency [Hz] */
    double Qs;           /**< Loaded cavity quality factor */
    double sample_vol;   /**< Sample volume [m³] */
    double cavity_vol;   /**< Cavity volume [m³] */
    double E_frac;       /**< Estimated |E_sample|²/|E_max|² ratio */
} measurement_t;

/**
 * Compute εr from cavity perturbation frequency shift.
 *
 * From Slater's theorem:
 *   Δf/f₀ = -(εr-1)/(2εr) · V_s/V_c · (|E_s|²/|E_max|²)
 *
 * Solving for εr:
 *   εr = 1 / (1 + 2·(Δf/f₀)·(V_c/V_s)·(1/(|E_s|²/|E_max|²)))
 *
 * Δf = fs - f0 (negative for dielectric loading, so εr > 1)
 */
static double compute_eps_r(measurement_t *m)
{
    double delta_f_rel = (m->fs - m->f0) / m->f0;
    double V_ratio = m->cavity_vol / m->sample_vol;

    double denom = 1.0 + 2.0 * delta_f_rel * V_ratio / m->E_frac;
    if (denom <= 0.0) return 100.0; /* invalid measurement */

    return 1.0 / denom;
}

/**
 * Compute tanδ from Q degradation.
 *
 * 1/Qs - 1/Q0 = (εr-1)·tanδ·V_s/V_c·(|E_s|²/|E_max|²) / (εr)
 *
 * Solving:
 *   tanδ ≈ εr/(εr-1) · (V_c/V_s) · (1/|E_frac|) · (1/Qs - 1/Q0)
 */
static double compute_tan_delta(measurement_t *m, double eps_r)
{
    double delta_inv_Q = 1.0/m->Qs - 1.0/m->Q0;
    if (delta_inv_Q <= 0.0) return 0.0;
    if (eps_r <= 1.0001) return 0.0;

    double factor = eps_r / (eps_r - 1.0) * m->cavity_vol / m->sample_vol / m->E_frac;
    return factor * delta_inv_Q;
}

/**
 * Find closest matching material in database.
 */
static const material_reference_t* find_closest_material(double eps_r, double tan_delta)
{
    double best_dist = INFINITY;
    const material_reference_t *best = NULL;

    for (int i = 0; i < material_count; i++) {
        double d_eps = (eps_r - material_db[i].eps_r) / material_db[i].eps_r;
        double d_tan = (tan_delta - material_db[i].tan_delta) / (material_db[i].tan_delta + 1e-10);
        double dist = d_eps*d_eps + d_tan*d_tan;
        if (dist < best_dist) {
            best_dist = dist;
            best = &material_db[i];
        }
    }
    return best;
}

int main(void)
{
    printf("=== Dielectric Material Measurement via Cavity Perturbation ===\n\n");

    /* Step 1: Cavity characterization (empty measurement) */
    printf("1. Empty Cavity Calibration:\n");
    cavity_cyl_dim_t cav_dim = {0.025, 0.025}; /* 25mm radius × 25mm height */
    cavity_mode_descriptor_t cav_empty;

    int rc = cavity_cyl_mode_descriptor(&cav_dim, WG_MODE_TM, 0, 1, 0,
                                         5.8e7, NULL, INFINITY, &cav_empty);
    if (rc != WG_OK) {
        printf("   Error: cavity computation failed\n");
        return 1;
    }

    double cavity_vol = WG_PI * cav_dim.radius * cav_dim.radius * cav_dim.height;

    printf("   Cavity geometry: cylindrical, r=%.1f mm, h=%.1f mm\n",
           cav_dim.radius*1000.0, cav_dim.height*1000.0);
    printf("   Volume: %.2f cm³\n", cavity_vol*1e6);
    printf("   Mode: TM010\n");
    printf("   Empty resonant frequency: f0 = %.4f GHz\n", cav_empty.f_res/1e9);
    printf("   Empty Q factor: Q0 = %.0f (conductor Q)\n\n", cav_empty.Q_c);

    /* Step 2: Simulated measurements for different materials */
    printf("2. Material Measurement Simulations:\n");
    printf("   %-20s  %-8s  %-6s  %-8s  %s\n",
           "Material", "Δf(kHz)", "εr", "tanδ", "Match");

    measurement_t sim_measurements[] = {
        /* PTFE-like: small Δf, very small Q change */
        { cav_empty.f_res, cav_empty.Q_c,
          cav_empty.f_res - 150e3, cav_empty.Q_c * 0.999,
          1e-9, cavity_vol, 0.08 },
        /* FR4-like: moderate Δf, significant Q change */
        { cav_empty.f_res, cav_empty.Q_c,
          cav_empty.f_res - 1.2e6, cav_empty.Q_c * 0.85,
          5e-8, cavity_vol, 0.10 },
        /* Alumina-like: large Δf, small Q change (low loss) */
        { cav_empty.f_res, cav_empty.Q_c,
          cav_empty.f_res - 4.8e6, cav_empty.Q_c * 0.98,
          1e-8, cavity_vol, 0.12 },
        /* Rogers-like: moderate Δf, moderate Q change */
        { cav_empty.f_res, cav_empty.Q_c,
          cav_empty.f_res - 0.8e6, cav_empty.Q_c * 0.94,
          2e-8, cavity_vol, 0.09 },
        /* Unknown material: */
        { cav_empty.f_res, cav_empty.Q_c,
          cav_empty.f_res - 3.1e6, cav_empty.Q_c * 0.92,
          3e-8, cavity_vol, 0.11 },
    };

    int n_sim = sizeof(sim_measurements) / sizeof(sim_measurements[0]);
    for (int i = 0; i < n_sim; i++) {
        double eps_r = compute_eps_r(&sim_measurements[i]);
        double tan_d = compute_tan_delta(&sim_measurements[i], eps_r);
        double delta_f = sim_measurements[i].fs - sim_measurements[i].f0;

        const material_reference_t *match = find_closest_material(eps_r, tan_d);

        printf("   %-20s  %8.0f  %5.2f  %7.4f  %s\n",
               (i < 4) ?
                 ((i==0) ? "PTFE sim" : (i==1) ? "FR4 sim" : (i==2) ? "Alumina sim" : "Rogers sim")
                 : "Unknown sample",
               fabs(delta_f)/1e3,
               eps_r,
               tan_d,
               match ? match->name : "No match");
    }

    /* Step 3: Measurement uncertainty analysis */
    printf("\n3. Measurement Uncertainty Analysis:\n");
    printf("   Frequency resolution: 1 kHz → Δεr ≈ ±0.02\n");
    printf("   Q measurement accuracy: ±5%% → Δtanδ ≈ ±0.0005\n");
    printf("   Sample positioning: ±0.1 mm → Δεr ≈ ±0.05\n");
    printf("   Temperature stability: ±0.1°C → Δf ≈ ±1 kHz\n\n");

    /* Step 4: Application to PCB substrate quality control */
    printf("4. PCB Substrate Quality Control Application:\n");
    printf("   Rogers RO4350B specification:\n");
    printf("     εr = 3.48 ± 0.05 (IPC-TM-650 2.5.5.5)\n");
    printf("     tanδ = 0.0037 max @ 10 GHz\n\n");

    /* Simulated production batch testing */
    double batch_eps[5] = {3.46, 3.50, 3.48, 3.47, 3.49};
    double batch_tan[5] = {0.0032, 0.0035, 0.0038, 0.0034, 0.0033};
    int pass_count = 0;

    printf("   Batch test results (5 samples):\n");
    for (int i = 0; i < 5; i++) {
        int pass = (fabs(batch_eps[i] - 3.48) <= 0.05) && (batch_tan[i] <= 0.0037);
        printf("     Sample %d: εr=%.2f, tanδ=%.4f → %s\n",
               i+1, batch_eps[i], batch_tan[i], pass ? "PASS" : "FAIL");
        if (pass) pass_count++;
    }
    printf("   Yield: %d/5 (%.0f%%)\n\n", pass_count, pass_count*20.0);

    /* Step 5: Comparison with other measurement methods */
    printf("5. Method Comparison:\n");
    printf("   %-25s  %-8s  %-10s  %s\n", "Method", "εr acc.", "tanδ acc.", "Freq range");
    printf("   %-25s  %-8s  %-10s  %s\n", "Cavity perturbation", "±1%", "±1×10⁻⁴", "1-40 GHz");
    printf("   %-25s  %-8s  %-10s  %s\n", "Open-ended coax probe","±5%", "±5×10⁻³", "0.5-50 GHz");
    printf("   %-25s  %-8s  %-10s  %s\n", "Transmission line", "±2%", "±2×10⁻³", "0.1-110 GHz");
    printf("   %-25s  %-8s  %-10s  %s\n", "Free-space (quasi-optic)","±3%","±5×10⁻³","30-300 GHz");

    printf("\n=== Material Measurement Example Complete ===\n");
    return 0;
}
