/**
 * @file example_wafer_curvature.c
 * @brief Example: Wafer curvature stress measurement for Al/Si thin film
 *
 * Demonstrates the complete Stoney analysis workflow:
 *   1. Measure wafer curvature before and after deposition
 *   2. Compute film stress via classical and generalized Stoney
 *   3. Estimate wafer bow for process tolerance checking
 *   4. Compare with expected thermal mismatch stress
 */

#include "thin_film_stress.h"
#include "thermal_stress.h"
#include <stdio.h>
#include <math.h>

int main(void)
{
    printf("=== Wafer Curvature Stress Example ===\n");
    printf("Scenario: 1 um Al film sputtered on 200 mm Si(100) wafer at 300 C\n\n");

    /* Define materials */
    FilmMaterial al = {
        70.0e9,   /* Young's modulus [Pa] */
        0.33,     /* Poisson ratio */
        104.5e9,  /* biaxial modulus */
        26.3e9,   /* shear modulus */
        1.2e9,    /* hardness */
        150.0e6,  /* yield strength */
        23.0e-6,  /* CTE [1/K] */
        2.7,      /* density as thickness proxy */
        900.0     /* specific heat */
    };
    FilmMaterial si = {
        130.0e9, 0.28, 181.0e9, 50.8e9,
        10.0e9, 2000e6, 2.5e-6, 525e-6, 700.0
    };

    /* Define thin film */
    ThinFilm film = {1.0e-6, 0.0, 0.0, 0.0, al};

    /* Define substrate */
    Substrate sub = {0.0, 0.0, 0.0, 0.0, si};
    sub.material = si;

    /* Simulate curvature measurement: 200 mm wafer, 50 um bow */
    double wafer_diam = 0.200;
    double bow_before = 0.0;       /* flat before deposition */
    double bow_after  = 50.0e-6;   /* 50 um bow after deposition */

    double curv_before, curv_after;
    wafer_bow_to_curvature(bow_before, wafer_diam, &curv_before);
    wafer_bow_to_curvature(bow_after,  wafer_diam, &curv_after);
    sub.curvature_initial = curv_before;
    sub.curvature_final   = curv_after;

    printf("Curvature before: %.3e m^-1\n", curv_before);
    printf("Curvature after:  %.3e m^-1\n", curv_after);
    printf("Curvature change: %.3e m^-1\n\n", curv_after - curv_before);

    /* Compute stress via Stoney */
    double sigma_classical;
    stoney_stress(&film, &sub, &sigma_classical);
    printf("Classical Stoney stress: %.1f MPa\n", sigma_classical / 1e6);

    double sigma_generalized, cf;
    stoney_generalized(&film, &sub, &sigma_generalized, &cf);
    printf("Generalized Stoney:      %.1f MPa (correction factor = %.4f)\n",
           sigma_generalized / 1e6, cf);

    /* Expected thermal stress */
    ThermalStressResult thermal;
    thermal_mismatch_stress(&film, &sub, 573.0, 298.0, &thermal);
    printf("Expected thermal stress: %.1f MPa\n", thermal.sigma_thermal / 1e6);
    printf("CTE mismatch: %.1e /K, Delta T: %.0f K\n\n",
           thermal.cte_mismatch, thermal.delta_T);

    /* Process tolerance: is bow acceptable for lithography? */
    double bow_tolerance = 10e-6;  /* 10 um typical DUV DOF */
    printf("Wafer bow: %.1f um (tolerance: %.1f um for lithography)\n",
           bow_after * 1e6, bow_tolerance * 1e6);
    printf("Status: %s\n",
           bow_after <= bow_tolerance ? "ACCEPTABLE" : "EXCESSIVE - reduce stress");

    /* Intrinsic stress = measured - thermal */
    printf("\nIntrinsic stress: %.1f MPa\n",
           (sigma_classical - thermal.sigma_thermal) / 1e6);

    return 0;
}
