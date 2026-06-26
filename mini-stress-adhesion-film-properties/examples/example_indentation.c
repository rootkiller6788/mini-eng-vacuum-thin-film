/**
 * @file example_indentation.c
 * @brief Example: Nanoindentation analysis for DLC coating
 *
 * Demonstrates the Oliver-Pharr nanoindentation analysis for a
 * diamond-like carbon (DLC) protective coating on steel.
 * Computes hardness H, reduced modulus E_r, and extracts film-only
 * properties after substrate correction.
 */

#include "film_properties.h"
#include <stdio.h>
#include <math.h>

int main(void)
{
    printf("=== Nanoindentation Example: DLC on Steel ===\n\n");

    /* Reference: DLC properties from literature */
    printf("Reference bulk DLC: H = 30 GPa, E = 200 GPa, nu = 0.20\n");
    printf("Indenter: Diamond Berkovich (E_i = 1141 GPa, nu_i = 0.07)\n\n");

    /* Simulated indentation data */
    IndentationData data;
    double disp[] = {0.0, 50e-9, 100e-9, 150e-9, 200e-9};
    double load[] = {0.0, 1.5e-3, 6.0e-3, 13.5e-3, 24.0e-3};
    data.displacement = disp;
    data.load = load;
    data.n_points = 5;
    data.max_load = 24.0e-3;
    data.max_displacement = 200e-9;
    data.residual_depth = 120e-9;
    data.contact_stiffness = 400e3;  /* S = dP/dh at unload [N/m] */
    data.loading_rate = 1.0e-3;
    data.is_continuous_stiffness = 0;

    /* Perform Oliver-Pharr analysis */
    OliverPharrResult result;
    int ret = oliver_pharr_analysis(&data, 1141e9, 0.07,
                                     INDENTER_BERKOVICH, &result);
    if (ret != 0) {
        printf("Analysis failed!\n");
        return 1;
    }

    printf("--- Oliver-Pharr Results ---\n");
    printf("Contact depth h_c:      %.1f nm\n", result.contact_depth * 1e9);
    printf("Contact area A_c:       %.3e m^2\n", result.contact_area);
    printf("Hardness H:             %.1f GPa\n", result.hardness / 1e9);
    printf("Reduced modulus E_r:    %.1f GPa\n", result.reduced_modulus / 1e9);
    printf("Specimen modulus E:     %.1f GPa\n", result.specimen_modulus / 1e9);
    printf("Elastic recovery (W_e/W_total): %.3f\n",
           result.elastic_recovery_ratio);
    printf("H/E_r ratio:            %.4f (wear resistance)\n\n",
           result.hardness_to_modulus);

    /* Extract film-only properties (substrate correction) */
    FilmOnlyProperties film_only;
    ret = film_only_properties(&result, 1.0e-6, result.contact_depth,
                                210e9, 4.0e9, &film_only);
    if (ret != 0) {
        printf("Substrate correction failed!\n");
        return 1;
    }

    printf("--- Film-Only Properties ---\n");
    printf("Film hardness H_f:      %.1f GPa\n", film_only.film_hardness / 1e9);
    printf("Film modulus E_f:       %.1f GPa\n", film_only.film_modulus / 1e9);
    printf("Est. yield strength:    %.1f GPa (Tabor: H/3)\n",
           film_only.film_yield_strength / 1e9);
    printf("h_c/t_f ratio:          %.3f (%.0f%% penetration)\n",
           film_only.hardness_depth_ratio,
           film_only.hardness_depth_ratio * 100);

    /* Interpret results */
    printf("\n--- Interpretation ---\n");
    if (result.hardness_to_modulus > 0.1) {
        printf("H/E_r = %.3f > 0.1: Excellent wear resistance\n",
               result.hardness_to_modulus);
    }
    if (result.elastic_recovery_ratio > 0.6) {
        printf("Elastic recovery %.1f%%: Highly elastic (DLC-like)\n",
               result.elastic_recovery_ratio * 100);
    }
    if (film_only.hardness_depth_ratio < 0.1) {
        printf("Low penetration: negligible substrate influence\n");
    } else {
        printf("Moderate penetration: substrate correction applied\n");
    }

    return 0;
}
