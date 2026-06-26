/**
 * example_vacuum_chamber_pumpdown.c
 * =================================
 * Example: Complete pump-down of a vacuum chamber from atmosphere to high vacuum.
 *
 * Demonstrates L6 problem solving for vacuum system design and operation.
 * Models a typical laboratory vacuum system: rotary vane roughing pump
 * + turbomolecular high vacuum pump.
 *
 * Scenario: A 50L stainless steel vacuum chamber needs to reach 1e-6 Pa
 * for thin film deposition. Calculate pump-down time considering
 * surface outgassing and finite conductance.
 *
 * Reference: O'Hanlon (2003) Chapter 3-4
 */

#include "vacuum_types.h"
#include "vacuum_pump.h"
#include "vacuum_gauge.h"
#include "vacuum_system.h"
#include "vacuum_gas_flow.h"
#include <stdio.h>
#include <math.h>

int main(void) {
    printf("=== Vacuum Chamber Pump-Down Analysis ===\n\n");

    /* Chamber specifications */
    double V = 0.05;          /* 50 L = 0.05 m^3 */
    double A = 0.8;           /* Internal surface area ~0.8 m^2 */
    double p_atm = 101325.0;  /* Start at atmospheric pressure */
    double p_crossover = 10.0; /* Switch from roughing to HV at 10 Pa */
    double p_target = 1.0e-6; /* Target: high vacuum for deposition */

    printf("Chamber: %.0f L, surface area: %.1f m^2\n", V*1000.0, A);
    printf("Target pressure: %.1e Pa\n\n", p_target);

    /* Pump specifications */
    /* Rotary vane pump: 5 L/s = 0.005 m^3/s */
    PumpSpec roughing;
    pump_spec_init_rotary_vane(&roughing, 0.005);
    printf("Roughing pump: %s\n", pump_type_name(roughing.type));
    printf("  Nominal speed: %.1f L/s\n", roughing.pumping_speed_m3s * 1000.0);
    printf("  Ultimate pressure: %.1e Pa\n", roughing.ultimate_pressure_Pa);

    /* Turbomolecular pump: 300 L/s = 0.3 m^3/s */
    PumpSpec hv;
    pump_spec_init_turbomolecular(&hv, 0.3);
    printf("\nHigh vacuum pump: %s\n", pump_type_name(hv.type));
    printf("  Nominal speed: %.0f L/s\n", hv.pumping_speed_m3s * 1000.0);
    printf("  Ultimate pressure: %.1e Pa\n", hv.ultimate_pressure_Pa);
    printf("  Rotational speed: %.0f RPM\n", hv.rotational_speed_rpm);

    /* Conductance calculations */
    /* Roughing line: DN25, 2m length */
    double d_rough = 0.025;   /* 25 mm ID */
    double L_rough = 2.0;     /* 2 m */
    GasProperties n2_props;
    gas_properties_get(GAS_N2, &n2_props);

    /* In viscous flow at high pressure */
    double C_rough_viscous = vacuum_conductance_tube_viscous(
        d_rough, L_rough, 50000.0, 1.85e-5);
    printf("\nRoughing line (DN25, 2m):\n");
    printf("  Viscous conductance at 50 kPa: %.3f m^3/s (%.0f L/s)\n",
           C_rough_viscous, C_rough_viscous * 1000.0);

    double S_eff_roughing = pump_effective_speed(
        roughing.pumping_speed_m3s, C_rough_viscous);
    printf("  Effective roughing speed: %.4f m^3/s (%.1f L/s)\n",
           S_eff_roughing, S_eff_roughing * 1000.0);

    /* High vacuum line: DN100, 0.3m */
    double d_hv = 0.100;      /* 100 mm ID */
    double L_hv = 0.3;        /* 0.3 m */
    double C_hv_molecular = vacuum_conductance_tube_molecular(
        d_hv, L_hv, VACUUM_ROOM_TEMPERATURE, n2_props.molecular_mass_kg);
    printf("\nHigh vacuum line (DN100, 0.3m):\n");
    printf("  Molecular conductance: %.3f m^3/s (%.0f L/s)\n",
           C_hv_molecular, C_hv_molecular * 1000.0);

    double S_eff_hv = pump_effective_speed(hv.pumping_speed_m3s, C_hv_molecular);
    printf("  Effective HV speed: %.3f m^3/s (%.0f L/s)\n",
           S_eff_hv, S_eff_hv * 1000.0);

    /* Outgassing estimation */
    /* Unbaked stainless steel after 1h: ~1e-7 Pa*m^3/(s*m^2) */
    double q_specific = 1.0e-7;
    double Q_outgas = vacuum_outgassing_rate(A, q_specific);
    printf("\nOutgassing load: %.2e Pa*m^3/s\n", Q_outgas);

    double p_ultimate = vacuum_ultimate_pressure(Q_outgas, S_eff_hv);
    printf("Ultimate pressure (outgassing limited): %.1e Pa\n", p_ultimate);

    /* Pump-down time calculation */
    printf("\n=== Pump-Down Time Calculation ===\n");

    /* Phase 1: Roughing (atmosphere -> crossover) */
    double t_phase1, t_phase2;
    double t_total = pump_down_time_two_stage(
        V, S_eff_roughing, S_eff_hv,
        p_atm, p_crossover, p_target,
        Q_outgas, &t_phase1, &t_phase2);

    printf("\nPhase 1 (Roughing: %.0f Pa -> %.0f Pa):\n", p_atm, p_crossover);
    printf("  Time: %.1f s (%.1f min)\n", t_phase1, t_phase1 / 60.0);

    printf("\nPhase 2 (High Vacuum: %.0f Pa -> %.1e Pa):\n",
           p_crossover, p_target);
    printf("  Time: %.1f s (%.1f min, %.1f h)\n",
           t_phase2, t_phase2 / 60.0, t_phase2 / 3600.0);

    printf("\nTotal pump-down time: %.1f s (%.1f min, %.1f h)\n",
           t_total, t_total / 60.0, t_total / 3600.0);

    /* Pressure evolution at key times */
    printf("\n=== Pressure Profile ===\n");
    VacuumChamber chamber;
    chamber.volume_m3 = V;
    chamber.temperature_K = VACUUM_ROOM_TEMPERATURE;
    chamber.gas_load_Pam3s = Q_outgas;

    double times[] = {1.0, 5.0, 10.0, 30.0, 60.0, 120.0, 300.0, 600.0,
                      1800.0, 3600.0, 7200.0};
    int n_times = sizeof(times) / sizeof(times[0]);

    for (int i = 0; i < n_times; i++) {
        double t = times[i];
        double S = (t <= t_phase1) ? S_eff_roughing : S_eff_hv;
        double p0 = p_atm;
        /* Approximate pressure evolution */
        double tau = V / S;
        double p_ss = Q_outgas / S;
        double p = p_ss + (p0 - p_ss) * exp(-t / tau);
        if (t > t_phase1) {
            p = p_ss + (p_crossover - p_ss) * exp(-(t - t_phase1) * S_eff_hv / V);
        }

        VacuumRegime regime = vacuum_classify_regime(p);
        if (t < 120.0 || i == n_times - 1) {
            printf("  t=%6.0f s  p=%.2e Pa  (%s)\n", t, p,
                   vacuum_regime_name(regime));
        }
    }

    /* System performance metrics */
    printf("\n=== System Performance ===\n");
    double eta = vacuum_system_efficiency(S_eff_hv, hv.pumping_speed_m3s);
    printf("  Efficiency (S_eff/S_nom): %.1f%%\n", eta * 100.0);

    double energy = vacuum_annual_energy(roughing.power_consumption_W,
                                          hv.power_consumption_W, 0.5);
    printf("  Estimated annual energy: %.0f kWh\n", energy);

    printf("\n=== Analysis Complete ===\n");
    return 0;
}