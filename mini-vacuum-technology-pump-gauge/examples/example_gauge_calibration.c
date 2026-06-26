/**
 * example_gauge_calibration.c
 * ===========================
 * Example: Vacuum gauge calibration, gas correction, and cross-comparison.
 *
 * Demonstrates L6 problem solving: practical gauge usage in a vacuum system
 * with multiple gauges covering different pressure ranges.
 *
 * Scenario: A vacuum system has three gauges:
 *   1. Convection Pirani (wide range, gas-dependent)
 *   2. Capacitance manometer (reference standard, gas-independent)
 *   3. Bayard-Alpert ion gauge (UHV, gas-dependent)
 *
 * We calibrate the Pirani against the capacitance manometer,
 * then use the B-A gauge for UHV measurements with gas correction.
 *
 * Reference: O'Hanlon (2003) Chapter 2, Chapter 5
 */

#include "vacuum_types.h"
#include "vacuum_gauge.h"
#include "vacuum_gas_flow.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("=== Vacuum Gauge Calibration & Gas Correction ===\n\n");

    /* Initialize three gauges covering different ranges */
    GaugeSpec pirani, cdg, ba_gauge;

    gauge_spec_init_convection_pirani(&pirani);
    gauge_spec_init_capacitance_manometer(&cdg, 1333.0);  /* 10 Torr FS */
    gauge_spec_init_bayard_alpert(&ba_gauge);

    printf("Gauge Specifications:\n");
    printf("  %-30s Range: %.0e - %.0e Pa, Gas-dep: %s\n",
           gauge_type_name(pirani.type),
           pirani.p_min_Pa, pirani.p_max_Pa,
           pirani.gas_dependent ? "YES" : "NO");
    printf("  %-30s Range: %.0e - %.0e Pa, Gas-dep: %s\n",
           gauge_type_name(cdg.type),
           cdg.p_min_Pa, cdg.p_max_Pa,
           cdg.gas_dependent ? "YES" : "NO");
    printf("  %-30s Range: %.0e - %.0e Pa, Gas-dep: %s\n",
           gauge_type_name(ba_gauge.type),
           ba_gauge.p_min_Pa, ba_gauge.p_max_Pa,
           ba_gauge.gas_dependent ? "YES" : "NO");

    /* ================================================================
     * Part 1: Two-point calibration of Pirani against CDG reference
     * ================================================================ */
    printf("\n--- Part 1: Pirani Calibration Against CDG Reference ---\n");

    /* Simulated calibration points: CDG is the reference standard */
    double p_ref1 = 100.0;     /* CDG reads 100 Pa */
    double p_pirani1 = 85.0;   /* Pirani reads 85 Pa (off by 15%) */
    double p_ref2 = 10.0;      /* CDG reads 10 Pa */
    double p_pirani2 = 9.2;    /* Pirani reads 9.2 Pa */

    double slope, offset;
    gauge_calibrate_two_point(p_ref1, p_pirani1, p_ref2, p_pirani2,
                               &slope, &offset);

    printf("Calibration points:\n");
    printf("  Point 1: CDG=%.1f Pa, Pirani=%.1f Pa\n", p_ref1, p_pirani1);
    printf("  Point 2: CDG=%.1f Pa, Pirani=%.1f Pa\n", p_ref2, p_pirani2);
    printf("Calibration: P_corrected = %.4f * P_reading + %.4f\n",
           slope, offset);

    /* Verify calibration */
    printf("\nCalibration verification:\n");
    double test_readings[] = {85.0, 47.0, 9.2};
    double test_true[]      = {100.0, 55.0, 10.0};
    for (int i = 0; i < 3; i++) {
        double corrected = gauge_apply_calibration(test_readings[i],
                                                    slope, offset);
        printf("  Reading: %.1f Pa -> Corrected: %.2f Pa (True: %.2f Pa, "
               "Error: %.1f%%)\n",
               test_readings[i], corrected, test_true[i],
               fabs(corrected - test_true[i]) / test_true[i] * 100.0);
    }

    /* ================================================================
     * Part 2: Multi-point calibration with linear regression
     * ================================================================ */
    printf("\n--- Part 2: Multi-Point Calibration (Linear Regression) ---\n");

    double ref[]   = {500.0, 200.0, 100.0, 50.0, 20.0, 10.0, 5.0, 1.0};
    double read[]  = {480.0, 185.0, 95.0, 48.0, 19.5, 10.3, 5.1, 1.05};
    int n = 8;

    double intercept, slope2;
    double r2 = gauge_calibrate_linear_regression(n, ref, read,
                                                   &intercept, &slope2);

    printf("Calibration points: %d\n", n);
    printf("Fitted model: P_true = %.4f + %.4f * P_reading\n",
           intercept, slope2);
    printf("R-squared: %.6f\n", r2);

    printf("\nPoint-by-point analysis:\n");
    printf("  %-12s %-12s %-12s %-10s\n",
           "Reading", "True", "Predicted", "Error%");
    for (int i = 0; i < n; i++) {
        double pred = intercept + slope2 * read[i];
        double err = (pred - ref[i]) / ref[i] * 100.0;
        printf("  %-12.2f %-12.2f %-12.2f %+-9.1f%%\n",
               read[i], ref[i], pred, err);
    }

    /* ================================================================
     * Part 3: Gas species correction for ion gauge
     * ================================================================ */
    printf("\n--- Part 3: Gas Species Correction (Ion Gauge) ---\n");

    /* B-A gauge reads N2-equivalent pressure */
    printf("Bayard-Alpert gauge reads N2-equivalent pressure.\n");
    printf("For other gases, apply sensitivity correction.\n\n");

    GasSpecies test_gases[] = {GAS_N2, GAS_AR, GAS_HE, GAS_H2, GAS_XE};
    int n_gases = 5;
    double n2_reading = 1.0e-6;  /* Gauge reads 1e-6 Pa N2-equivalent */

    printf("If B-A gauge reads %.1e Pa (N2 equivalent):\n\n", n2_reading);
    printf("  %-20s %-15s %-15s\n", "Gas Species", "Sensitivity", "True Pressure");
    printf("  %-20s %-15s %-15s\n", "-----------", "-----------", "-------------");

    for (int i = 0; i < n_gases; i++) {
        GasProperties props;
        gas_properties_get(test_gases[i], &props);
        double sens = props.gauge_sensitivity_factor;
        double p_true = gauge_correct_for_gas(n2_reading, sens);
        (void)gauge_partial_pressure(n2_reading, 1.0, sens);

        printf("  %-20s %-15.2f %-15.2e Pa\n",
               gas_species_name(test_gases[i]), sens, p_true);
    }

    /* ================================================================
     * Part 4: Cross-comparison at different pressures
     * ================================================================ */
    printf("\n--- Part 4: Multi-Gauge Cross-Comparison ---\n");

    double pressures[] = {1e5, 1e3, 10.0, 0.1, 1e-3, 1e-6};
    int np = 6;

    printf("  %-15s %-20s %-20s %-20s\n",
           "Pressure", "Convection Pirani", "Capacitance Mano", "B-A Ion Gauge");
    printf("  %-15s %-20s %-20s %-20s\n",
           "--------", "----------------", "----------------", "-------------");

    for (int i = 0; i < np; i++) {
        double p = pressures[i];
        bool pirani_ok = (p >= pirani.p_min_Pa && p <= pirani.p_max_Pa);
        bool cdg_ok = (p >= cdg.p_min_Pa && p <= cdg.p_max_Pa);
        bool ba_ok = (p >= ba_gauge.p_min_Pa && p <= ba_gauge.p_max_Pa);

        printf("  %-15.0e %-20s %-20s %-20s\n",
               p,
               pirani_ok ? "IN RANGE" : "out of range",
               cdg_ok ? "IN RANGE" : "out of range",
               ba_ok ? "IN RANGE" : "out of range");
    }

    /* ================================================================
     * Part 5: Leak rate measurement demonstration
     * ================================================================ */
    printf("\n--- Part 5: Leak Rate Measurement ---\n");

    double V_chamber = 0.05;       /* 50 L chamber */
    double dp_dt = 1.0e-3;         /* Pressure rise: 1e-3 Pa/s */
    double Q_leak = gauge_leak_rate_from_rise(V_chamber, dp_dt);

    printf("Chamber volume: %.0f L\n", V_chamber * 1000.0);
    printf("Pressure rise rate: %.1e Pa/s\n", dp_dt);
    printf("Leak rate: %.2e Pa*m^3/s\n", Q_leak);
    printf("Leak rate: %.2e mbar*L/s\n",
           Q_leak * VACUUM_PA_TO_MBAR * 1000.0);

    /* Compare to acceptable leak rates */
    printf("\nLeak rate classification:\n");
    if (Q_leak < 1e-8)
        printf("  < 1e-8 Pa*m^3/s: Extremely tight (UHV systems)\n");
    else if (Q_leak < 1e-6)
        printf("  < 1e-6 Pa*m^3/s: Tight (HV systems)\n");
    else if (Q_leak < 1e-4)
        printf("  < 1e-4 Pa*m^3/s: Acceptable (medium vacuum)\n");
    else
        printf("  > 1e-4 Pa*m^3/s: Significant leak — locate and repair!\n");

    /* Outgassing measurement */
    printf("\n--- Part 6: Outgassing Rate Estimation ---\n");

    double p_initial = 1e-6;
    double p_final = 5e-5;
    double delta_t = 60.0;  /* 60 seconds after isolation */
    double Q_outgas = gauge_outgassing_rate(V_chamber, p_initial,
                                             p_final, delta_t);

    printf("After %.0f seconds of isolation:\n", delta_t);
    printf("  Pressure rise: %.1e -> %.1e Pa\n", p_initial, p_final);
    printf("  Outgassing rate: %.2e Pa*m^3/s\n", Q_outgas);
    printf("  Specific rate: %.2e Pa*m^3/(s*m^2) "
           "(assuming 0.8 m^2 surface)\n", Q_outgas / 0.8);

    /* ================================================================
     * Part 7: RGA spectrum interpretation example
     * ================================================================ */
    printf("\n--- Part 7: RGA Spectrum Analysis ---\n");

    /* Simulated RGA scan of vacuum chamber after pump-down */
    double masses[] = {2.0, 4.0, 17.0, 18.0, 28.0, 32.0, 40.0, 44.0};
    double peaks[]  = {0.5, 0.1, 2.3, 9.8, 8.5, 1.2, 0.3, 0.7};
    int n_peaks = 8;

    printf("RGA scan of vacuum chamber (after 2h pump-down):\n");
    printf("  %-8s %-10s %-20s\n", "Mass", "Intensity", "Likely Species");
    printf("  %-8s %-10s %-20s\n", "----", "--------", "--------------");

    for (int i = 0; i < n_peaks; i++) {
        const char *likely;
        if (fabs(masses[i] - 2.0) < 0.3) likely = "H2+";
        else if (fabs(masses[i] - 4.0) < 0.3) likely = "He+";
        else if (fabs(masses[i] - 17.0) < 0.3) likely = "OH+ (H2O fragment)";
        else if (fabs(masses[i] - 18.0) < 0.3) likely = "H2O+ (water)";
        else if (fabs(masses[i] - 28.0) < 0.3) likely = "N2+/CO+";
        else if (fabs(masses[i] - 32.0) < 0.3) likely = "O2+";
        else if (fabs(masses[i] - 40.0) < 0.3) likely = "Ar+";
        else if (fabs(masses[i] - 44.0) < 0.3) likely = "CO2+";
        else likely = "Unknown";

        printf("  %-8.0f %-10.3f %-20s\n", masses[i], peaks[i], likely);
    }

    GasSpecies dominant;
    gauge_interpret_rga_spectrum(masses, peaks, n_peaks, &dominant);
    printf("\nDominant residual gas: %s\n", gas_species_name(dominant));

    if (dominant == GAS_H2O) {
        printf("  => Chamber still outgassing water. Continue pumping or bake.\n");
    } else if (dominant == GAS_N2) {
        printf("  => Air leak suspected. Check seals and valves.\n");
    }

    printf("\n=== Gauge Analysis Complete ===\n");
    return 0;
}