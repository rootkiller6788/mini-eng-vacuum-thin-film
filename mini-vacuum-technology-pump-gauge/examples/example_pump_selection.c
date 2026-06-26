/**
 * example_pump_selection.c
 * ========================
 * Example: Selecting optimal vacuum pump combination for different applications.
 *
 * Demonstrates L6 problem solving: matching pump technologies to requirements.
 * Covers three real-world scenarios:
 *   1. Semiconductor RIE etcher (clean, medium vacuum)
 *   2. Metallurgical furnace (dirty, low vacuum)
 *   3. Surface science UHV system (clean, ultra-high vacuum)
 *
 * Reference: O'Hanlon (2003) Chapters 6-11
 */

#include "vacuum_types.h"
#include "vacuum_pump.h"
#include "vacuum_system.h"
#include "vacuum_gauge.h"
#include <stdio.h>

static void print_pump_info(const char *label, const PumpSpec *spec) {
    printf("  %s: %s\n", label, pump_type_name(spec->type));
    printf("    Speed: %.3f m^3/s (%.1f L/s)\n",
           spec->pumping_speed_m3s, spec->pumping_speed_m3s * 1000.0);
    printf("    Ultimate: %.1e Pa\n", spec->ultimate_pressure_Pa);
    printf("    Dry: %s\n", pump_is_dry(spec->type) ? "Yes" : "No (oil-sealed)");
    printf("    Power: %.0f W\n", spec->power_consumption_W);
    printf("    Mass: %.0f kg\n", spec->mass_kg);
}

static void analyze_application(const char *name,
                                 double target_pressure_Pa,
                                 double required_speed_m3s,
                                 bool clean_required,
                                 double budget_factor) {
    printf("\n========================================\n");
    printf("Application: %s\n", name);
    printf("========================================\n");
    printf("Requirements:\n");
    printf("  Target pressure: %.1e Pa\n", target_pressure_Pa);
    printf("  Required speed: %.3f m^3/s (%.0f L/s)\n",
           required_speed_m3s, required_speed_m3s * 1000.0);
    printf("  Clean (oil-free): %s\n", clean_required ? "Required" : "Not required");
    printf("  Budget: %s\n", budget_factor >= 1.5 ? "Premium" :
           budget_factor >= 1.0 ? "Standard" : "Budget");

    PumpSpec primary, roughing;
    int rc = pump_select_system(target_pressure_Pa, required_speed_m3s,
                                 clean_required, budget_factor,
                                 &primary, &roughing);
    if (rc != 0) {
        printf("  ERROR: No feasible pump combination found!\n");
        return;
    }

    printf("\nSelected Configuration:\n");
    print_pump_info("Primary (High Vacuum)", &primary);
    print_pump_info("Roughing/Backing", &roughing);

    /* System integration analysis */
    double S_backing = pump_calc_backing_speed(
        primary.pumping_speed_m3s, 1.0, 30.0);
    printf("\nSystem Integration:\n");
    printf("  Required backing speed: %.4f m^3/s (%.1f L/s)\n",
           S_backing, S_backing * 1000.0);
    printf("  Roughing pump adequacy: %s\n",
           roughing.pumping_speed_m3s >= S_backing ? "ADEQUATE" : "UNDERSIZED");

    /* Gauge recommendations */
    GaugeType g_high = gauge_recommend_for_pressure(target_pressure_Pa);
    GaugeType g_mid  = gauge_recommend_for_pressure(target_pressure_Pa * 1000.0);
    GaugeType g_low  = gauge_recommend_for_pressure(1.0e5);

    printf("\nRecommended Gauges:\n");
    printf("  High vacuum: %s (%.1e Pa)\n",
           gauge_type_name(g_high), target_pressure_Pa);
    printf("  Medium vacuum: %s (~%.1e Pa)\n",
           gauge_type_name(g_mid), target_pressure_Pa * 1000.0);
    printf("  Atmosphere: %s\n", gauge_type_name(g_low));

    /* Cost estimation */
    VacuumSystemConfig cfg;
    cfg.roughing_pump = roughing;
    cfg.high_vacuum_pump = primary;
    cfg.chamber.volume_m3 = 0.1;
    cfg.chamber.surface_area_m2 = 1.5;
    cfg.n_gauges = 0;
    cfg.gauges = NULL;

    double capital, annual, tco;
    vacuum_estimate_cost(&cfg, &capital, &annual, &tco);
    printf("\nCost Estimate:\n");
    printf("  Capital: $%.0f\n", capital);
    printf("  Annual operating: $%.0f/yr\n", annual);
    printf("  5-year TCO: $%.0f\n", tco);
}

int main(void) {
    printf("=== Vacuum Pump Selection Guide ===\n");

    /* Scenario 1: Semiconductor RIE etcher */
    analyze_application(
        "Semiconductor RIE (Reactive Ion Etcher)",
        1.0e-4,    /* Target: 1e-4 Pa base pressure */
        0.3,        /* 300 L/s required */
        true,       /* Must be oil-free (no hydrocarbons on wafers) */
        1.5         /* Premium budget (semiconductor industry) */
    );

    /* Scenario 2: Metallurgical vacuum furnace */
    analyze_application(
        "Metallurgical Vacuum Furnace (Titanium casting)",
        1.0e-1,    /* Target: 0.1 Pa */
        0.02,       /* 20 L/s */
        false,      /* Oil contamination acceptable */
        0.8         /* Budget constrained */
    );

    /* Scenario 3: Surface science UHV STM */
    analyze_application(
        "Surface Science UHV STM (Scanning Tunneling Microscope)",
        1.0e-9,    /* Target: 1e-9 Pa UHV */
        0.05,       /* 50 L/s (small chamber) */
        true,       /* Must be ultra-clean */
        2.0         /* Premium — research budget */
    );

    /* Scenario 4: Large vacuum coating system */
    analyze_application(
        "Large Vacuum Coating System (Architectural glass)",
        1.0e-3,    /* Target: 1e-3 Pa */
        1.0,        /* 1000 L/s */
        false,      /* Some oil acceptable */
        1.0         /* Standard budget */
    );

    /* Scenario 5: Space simulation chamber */
    analyze_application(
        "Space Simulation Chamber (Satellite testing)",
        1.0e-6,    /* Target: 1e-6 Pa */
        5.0,        /* 5000 L/s (large chamber) */
        true,       /* Clean (cryo pumping) */
        5.0         /* Very high budget */
    );

    printf("\n=== Selection Guide Complete ===\n");
    return 0;
}