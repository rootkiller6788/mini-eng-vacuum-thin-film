/**
 * @file example_mfp_vacuum.c
 * @brief End-to-End Example: MFP at various vacuum levels and its implications
 *
 * This example demonstrates:
 *   - MFP calculation at different vacuum pressures
 *   - Knudsen number for a typical vacuum chamber (L = 0.3 m)
 *   - Flow regime transitions
 *   - Implications for thin film deposition
 *
 * Reference: O'Hanlon (2003), Ohring (2002)
 */

#include <stdio.h>
#include <math.h>
#include "kinetic_theory.h"
#include "mean_free_path.h"
#include "vacuum_regimes.h"

int main(void)
{
    printf("\n");
    printf("╔══════════════════════════════════════════════════════════════╗\n");
    printf("║  Mean Free Path vs. Vacuum Level — Engineering Analysis      ║\n");
    printf("║  Gas: N₂ at 300K | Chamber: L = 0.3 m                        ║\n");
    printf("╚══════════════════════════════════════════════════════════════╝\n\n");

    /* Pressure points from atmosphere to UHV */
    double pressures[] = {
        101325.0,   /* 1 atm */
        1000.0,     /* rough vacuum */
        100.0,      /* low/medium boundary */
        1.0,        /* medium vacuum */
        0.01,       /* high vacuum */
        1.0e-4,     /* high vacuum */
        1.0e-6,     /* UHV boundary */
        1.0e-8,     /* UHV */
        1.0e-10     /* XHV */
    };
    const char *labels[] = {
        "1 atm       ",
        "1000 Pa     ",
        "100 Pa      ",
        "1 Pa        ",
        "10^-2 Pa    ",
        "10^-4 Pa    ",
        "10^-6 Pa    ",
        "10^-8 Pa    ",
        "10^-10 Pa   "
    };
    int n = sizeof(pressures) / sizeof(pressures[0]);

    printf("%-14s %-15s %-14s %-8s %-20s %-22s\n",
           "Pressure", "Pressure(Torr)", "MFP(m)", "Kn", "Flow Regime", "Vacuum Level");
    printf("-------------- --------------- -------------- -------- "
           "-------------------- ----------------------\n");

    for (int i = 0; i < n; i++) {
        double p = pressures[i];
        double mfp = mfp_from_pressure(p, 300.0, KINETIC_D_N2);
        double kn = knudsen_number(mfp, 0.3);
        FlowRegime regime = knudsen_regime_classify(kn);
        VacuumLevel vl = vacuum_level_classify(p);

        printf("%-14s %-15.3e %-14.4e %-8.4f %-20s %-22s\n",
               labels[i],
               pa_to_torr(p),
               mfp,
               kn,
               flow_regime_name(regime),
               vacuum_level_name(vl));
    }

    printf("\n══════════════════════════════════════════════════════════════\n");
    printf("Engineering Implications:\n");
    printf("──────────────────────────────────────────────────────────────\n");
    printf("  • At 1 Pa: MFP ≈ 6.8 mm — suitable for close-source PVD\n");
    printf("    (throw distance ~0.1 m, ~15%% scattering loss)\n\n");
    printf("  • At 10^-2 Pa: MFP ≈ 0.7 m — good for sputtering\n");
    printf("    (throw distance ~0.3 m, ~35%% scattering loss)\n\n");
    printf("  • At 10^-4 Pa: MFP ≈ 68 m — excellent for evaporation\n");
    printf("    (throw distance ~0.5 m, <1%% scattering loss)\n\n");
    printf("  • At 10^-6 Pa: MFP > 1 km — ultra-clean deposition\n");
    printf("    (ballistic transport, line-of-sight dominated)\n");
    printf("══════════════════════════════════════════════════════════════\n\n");

    /* Critical pressure analysis for sputtering */
    printf("\n╔══════════════════════════════════════════════════════════════╗\n");
    printf("║  Critical Pressure for Target MFP                           ║\n");
    printf("╚══════════════════════════════════════════════════════════════╝\n\n");

    double throw_distances[] = {0.1, 0.2, 0.3, 0.5, 1.0};
    double safety_factor = 5.0;  /* λ ≥ 5 × throw for <2% scattering */

    printf("Throw(m)  λ_req(m)  p_max(Pa)  p_max(Torr)\n");
    printf("--------  --------  ---------  -----------\n");

    for (int i = 0; i < 5; i++) {
        double L = throw_distances[i];
        double lam_req = safety_factor * L;
        double p_max = critical_pressure_for_mfp(lam_req, 300.0, KINETIC_D_N2);
        printf("%8.2f  %8.2f  %9.3e  %11.3e\n", L, lam_req, p_max, pa_to_torr(p_max));
    }

    printf("\nConclusion: For 0.3 m throw with <5%% scattering,\n");
    printf("            operate below %6.3e Pa (%6.3e Torr)\n",
           critical_pressure_for_mfp(0.3*5.0, 300.0, KINETIC_D_N2),
           pa_to_torr(critical_pressure_for_mfp(0.3*5.0, 300.0, KINETIC_D_N2)));

    /* Compute and print the MFP at a specific semiconductor process pressure */
    double process_p = 0.5; /* 0.5 Pa — typical sputter pressure */
    double process_mfp = mfp_from_pressure(process_p, 300.0, KINETIC_D_AR);
    double arrival_frac = exp(-0.1 / process_mfp);
    printf("\nExample: Ar sputtering at 0.5 Pa, source-substrate 0.1 m:\n");
    printf("  MFP = %.4f m, Arrival fraction = %.2f%%\n\n",
           process_mfp, arrival_frac * 100.0);

    return 0;
}
