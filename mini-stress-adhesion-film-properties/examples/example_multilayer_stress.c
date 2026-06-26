/**
 * @file example_multilayer_stress.c
 * @brief Example: Multilayer thermal stress in Cu/Ta/SiO2/Si BEOL stack
 *
 * Demonstrates multilayer thermal stress analysis for a back-end-of-line
 * (BEOL) semiconductor interconnect stack. Computes neutral plane position,
 * curvature evolution, and per-layer stress distribution.
 */

#include "thermal_stress.h"
#include <stdio.h>
#include <math.h>

int main(void)
{
    printf("=== Multilayer Thermal Stress: BEOL Interconnect ===\n\n");

    /* Stack (bottom to top):
     *   Si substrate:  500 um, CTE=2.5e-6, E/(1-nu)=181 GPa
     *   SiO2 IMD:      500 nm, CTE=0.5e-6, E/(1-nu)=84 GPa
     *   Ta barrier:     25 nm, CTE=6.5e-6, E/(1-nu)=282 GPa
     *   Cu interconnect: 500 nm, CTE=17e-6, E/(1-nu)=197 GPa
     *   SiN cap:       100 nm, CTE=3.0e-6, E/(1-nu)=400 GPa
     */

    MultilayerThermal ml;
    multilayer_init(&ml, 4, 2.5e-6, 181e9, 500e-6);

    multilayer_add_layer(&ml, 500e-9, 0.5e-6, 84e9);   /* SiO2 */
    multilayer_add_layer(&ml, 25e-9,  6.5e-6, 282e9);  /* Ta */
    multilayer_add_layer(&ml, 500e-9, 17.0e-6, 197e9); /* Cu */
    multilayer_add_layer(&ml, 100e-9, 3.0e-6, 400e9);  /* SiN */

    printf("Layers added: %zu, total film thickness: %.3f um\n\n",
           ml.n_layers, ml.total_thickness * 1e6);

    /* Compute neutral plane */
    multilayer_neutral_plane(&ml);
    printf("Neutral plane z_n: %.3f um from bottom\n",
           ml.neutral_plane * 1e6);

    /* Thermal stress: cool from 350 C (deposition) to 25 C */
    double delta_T = 350.0 - 25.0;  /* negative: cooling */
    multilayer_curvature_thermal(&ml, delta_T);

    printf("\n--- Cooling from 350 C to 25 C (Delta T = %.0f K) ---\n", delta_T);
    printf("Resulting curvature: %.3f m^-1\n\n", ml.curvature);

    /* Per-layer stress report */
    printf("Layer         t[nm]   CTE[e-6/K]   M[GPa]   Stress[MPa]\n");
    printf("-----------   ------  ----------  --------  ------------\n");
    const char *names[] = {"SiO2 IMD", "Ta barrier", "Cu line", "SiN cap"};
    for (size_t i = 0; i < ml.n_layers; i++) {
        printf("%-13s %6.0f  %10.1f  %8.0f  %+12.1f\n",
               names[i],
               ml.thickness[i] * 1e9,
               ml.cte[i] * 1e6,
               ml.modulus[i] / 1e9,
               ml.residual_stress[i] / 1e6);
    }

    /* Cu stress analysis */
    printf("\n--- Cu Interconnect Stress ---\n");
    double cu_stress = ml.residual_stress[2];
    printf("Cu stress: %.1f MPa\n", cu_stress / 1e6);
    if (cu_stress > 300e6) {
        printf("WARNING: Cu stress exceeds typical yield (350 MPa).\n");
        printf("  Risk of void formation during electromigration.\n");
    }

    /* Stress distribution through thickness */
    double z_points[] = {0.0, 200e-9, 500e-9, 600e-9, 700e-9};
    double stress_at_z[5];
    multilayer_stress_distribution(&ml, z_points, 5, stress_at_z);

    printf("\n--- Stress Profile ---\n");
    for (int i = 0; i < 5; i++) {
        printf("z = %6.0f nm: %+8.1f MPa\n",
               z_points[i] * 1e9, stress_at_z[i] / 1e6);
    }

    multilayer_free(&ml);
    return 0;
}
