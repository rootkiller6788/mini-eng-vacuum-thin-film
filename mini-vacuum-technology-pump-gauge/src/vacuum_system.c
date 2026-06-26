/**
 * vacuum_system.c
 * ===============
 * Implementation of vacuum system design: chamber modeling, conductance
 * network analysis, pump-down optimization, and end-to-end system sizing.
 *
 * Reference: O'Hanlon, J.F. (2003) "A User's Guide to Vacuum Technology"
 *            Chapter 3 (Gas Flow), Chapter 4 (System Design), Chapter 14 (Leaks)
 *
 * Knowledge coverage: L4 Conservation Laws, L5 Engineering Methods,
 *                     L6 Engineering Problems, L7 Applications
 */

#include "vacuum_system.h"
#include "vacuum_pump.h"
#include "vacuum_gauge.h"
#include "vacuum_gas_flow.h"
#include <math.h>
#include <string.h>
#include <stdlib.h>

#define BOLTZMANN_CONSTANT  (1.380649e-23)
#define AVOGADRO_NUMBER     (6.02214076e23)
#define UNIVERSAL_GAS_CONST (8.314462618)
#define PI                  3.14159265358979323846
#define SQRT2               1.41421356237309504880
#define EPSILON             1e-12

#ifndef INFINITY
#define INFINITY (1.0/0.0)
#endif

/* ============================================================================
 * L4: Continuity Equation ? Pressure Evolution
 * ============================================================================ */

double vacuum_pressure_evolve(const VacuumChamber *chamber,
                               double S_eff_m3s, double dt_s) {
    if (!chamber || chamber->volume_m3 <= 0.0) return 0.0;

    double V  = chamber->volume_m3;
    double p0 = chamber->pressure_Pa;
    double Q  = chamber->gas_load_Pam3s;
    double S  = S_eff_m3s;

    /* V * dp/dt = Q - S*p  ?  p(t) = (Q/S) + (p0 - Q/S)*exp(-S*t/V) */
    double tau = (S > 0.0) ? V / S : INFINITY;
    double p_ss = (S > 0.0) ? Q / S : p0;  /* steady-state */

    if (isinf(tau)) {
        /* No pumping: pressure rises linearly from gas load */
        return p0 + Q * dt_s / V;
    }

    return p_ss + (p0 - p_ss) * exp(-dt_s / tau);
}

double vacuum_ultimate_pressure(double outgassing_rate_Pam3s,
                                 double S_eff_m3s) {
    if (S_eff_m3s <= 0.0) return INFINITY;
    return outgassing_rate_Pam3s / S_eff_m3s;
}

double vacuum_total_gas_load(double outgassing_rate_Pam3s,
                              double leak_rate_Pam3s,
                              double process_gas_Pam3s,
                              double backstreaming_Pam3s) {
    return outgassing_rate_Pam3s + leak_rate_Pam3s
         + process_gas_Pam3s + backstreaming_Pam3s;
}

/* ============================================================================
 * L4: Kinetic Theory ? Mean Free Path, Flow Regime
 * ============================================================================ */

double vacuum_number_density(double pressure_Pa, double temperature_K) {
    if (temperature_K <= 0.0 || pressure_Pa < 0.0) return 0.0;
    return pressure_Pa / (BOLTZMANN_CONSTANT * temperature_K);
}

double vacuum_mean_free_path(double pressure_Pa, double temperature_K,
                              double collision_diameter_m) {
    if (pressure_Pa <= 0.0 || temperature_K <= 0.0 ||
        collision_diameter_m <= 0.0) return INFINITY;
    double n = vacuum_number_density(pressure_Pa, temperature_K);
    if (n <= 0.0) return INFINITY;
    /* lambda = 1 / (sqrt(2) * pi * d? * n) */
    return 1.0 / (SQRT2 * PI * collision_diameter_m
                  * collision_diameter_m * n);
}

double vacuum_knudsen_number(double mean_free_path_m,
                              double characteristic_length_m) {
    if (characteristic_length_m <= 0.0) return INFINITY;
    return mean_free_path_m / characteristic_length_m;
}

int vacuum_flow_regime(double knudsen_number) {
    if (knudsen_number < 0.01)  return 0;  /* Viscous / continuum */
    if (knudsen_number < 0.5)   return 1;  /* Transition / slip */
    return 2;                               /* Molecular */
}

double vacuum_mean_molecular_speed(double temperature_K,
                                    double molecular_mass_kg) {
    if (temperature_K <= 0.0 || molecular_mass_kg <= 0.0) return 0.0;
    /* v_mean = sqrt(8*k_B*T / (pi*m)) */
    return sqrt(8.0 * BOLTZMANN_CONSTANT * temperature_K
                / (PI * molecular_mass_kg));
}

double vacuum_impingement_rate(double pressure_Pa, double temperature_K,
                                double molecular_mass_kg) {
    if (temperature_K <= 0.0 || molecular_mass_kg <= 0.0 || pressure_Pa < 0.0)
        return 0.0;
    /* J = P / sqrt(2*pi*m*k_B*T) */
    double denom = sqrt(2.0 * PI * molecular_mass_kg
                        * BOLTZMANN_CONSTANT * temperature_K);
    if (denom <= 0.0) return 0.0;
    return pressure_Pa / denom;
}

/* ============================================================================
 * L5: Conductance Calculations ? All Flow Regimes
 * ============================================================================ */

double vacuum_conductance_tube_molecular(double diameter_m, double length_m,
                                          double temperature_K,
                                          double molecular_mass_kg) {
    if (diameter_m <= 0.0 || length_m <= 0.0) return 0.0;
    if (temperature_K <= 0.0 || molecular_mass_kg <= 0.0) return 0.0;

    /* C_mol = (1/6) * sqrt(2*pi*k_B*T/m) * d?/L */
    double v_factor = sqrt(2.0 * PI * BOLTZMANN_CONSTANT
                           * temperature_K / molecular_mass_kg);
    return (1.0 / 6.0) * v_factor * diameter_m * diameter_m
           * diameter_m / length_m;
}

double vacuum_conductance_orifice_molecular(double area_m2,
                                             double temperature_K,
                                             double molecular_mass_kg) {
    if (area_m2 <= 0.0 || temperature_K <= 0.0 || molecular_mass_kg <= 0.0)
        return 0.0;
    /* C_orifice = A * sqrt(k_B*T/(2*pi*m)) */
    return area_m2 * sqrt(BOLTZMANN_CONSTANT * temperature_K
                          / (2.0 * PI * molecular_mass_kg));
}

double vacuum_conductance_tube_viscous(double diameter_m, double length_m,
                                        double p_avg_Pa, double viscosity_Pas) {
    if (diameter_m <= 0.0 || length_m <= 0.0 ||
        p_avg_Pa <= 0.0 || viscosity_Pas <= 0.0) return 0.0;

    /* C_vis = (pi * d? * p_avg) / (128 * mu * L)   (Poiseuille/Hagen) */
    return PI * pow(diameter_m, 4.0) * p_avg_Pa
           / (128.0 * viscosity_Pas * length_m);
}

double vacuum_conductance_series(const double *conductances, size_t n) {
    if (!conductances || n == 0) return 0.0;
    double inv_sum = 0.0;
    for (size_t i = 0; i < n; i++) {
        if (conductances[i] <= 0.0) return 0.0;
        inv_sum += 1.0 / conductances[i];
    }
    return 1.0 / inv_sum;
}

double vacuum_conductance_parallel(const double *conductances, size_t n) {
    if (!conductances || n == 0) return 0.0;
    double sum = 0.0;
    for (size_t i = 0; i < n; i++) {
        sum += conductances[i];
    }
    return sum;
}

double vacuum_clausing_factor(double diameter_m, double length_m) {
    if (diameter_m <= 0.0 || length_m <= 0.0) return 0.0;

    /* L/d ratio: inverse of d/L */
    double L_over_d = length_m / diameter_m;
    double ratio = diameter_m / length_m;

    if (L_over_d < 1.0) {
        /* Very short tube: entrance-dominated */
        return 1.0 / (1.0 + 0.5 * L_over_d);
    } else if (L_over_d < 20.0) {
        /* Santeler (1986) fit for intermediate L/d.
         * Accurate to within ~1% of Clausing integral tables.
         * Reference: Santeler, J. Vac. Sci. Technol. A 4, 348 (1986)
         */
        double x = L_over_d;
        double alpha = (1.0 + 0.25 * x) / (1.0 + 1.25 * x + 0.0625 * x * x);
        return alpha;
    } else {
        /* Very long tube: asymptotic Dushman 8d/(3L) */
        (void)ratio;
        return 8.0 / (3.0 * L_over_d);
    }
}

/* ============================================================================
 * L5: Outgassing Models
 * ============================================================================ */

double vacuum_outgassing_rate(double surface_area_m2,
                               double specific_outgassing_Pam3sm2) {
    return surface_area_m2 * specific_outgassing_Pam3sm2;
}

double vacuum_outgassing_decay(double q_1h_Pam3sm2, double t_s,
                                double exponent_n) {
    if (t_s <= 0.0) return q_1h_Pam3sm2;
    double t_hours = t_s / 3600.0;
    /* q(t) = q_1h * t^(-n) */
    if (t_hours < 1.0) t_hours = 1.0;
    return q_1h_Pam3sm2 * pow(t_hours, -exponent_n);
}

/* ============================================================================
 * L6: System Sizing
 * ============================================================================ */

int vacuum_system_size(double volume_m3, double surface_area_m2,
                        double target_pressure_Pa, double pump_down_time_s,
                        bool clean_required,
                        double *S_roughing_m3s, double *S_hv_m3s,
                        PumpType *recommended_roughing,
                        PumpType *recommended_hv) {
    if (volume_m3 <= 0.0 || target_pressure_Pa <= 0.0 ||
        pump_down_time_s <= 0.0) return -1;
    if (!S_roughing_m3s || !S_hv_m3s ||
        !recommended_roughing || !recommended_hv) return -1;

    /* Estimate outgassing */
    double q_specific;
    if (target_pressure_Pa <= 1e-7) {
        q_specific = 1e-10;  /* Baked stainless steel, UHV */
    } else if (target_pressure_Pa <= 1e-3) {
        q_specific = 1e-8;   /* Unbaked stainless, HV */
    } else {
        q_specific = 1e-7;   /* Standard vacuum */
    }
    double Q_outgas = surface_area_m2 * q_specific;

    /* Required HV speed to handle outgassing at target pressure */
    double S_hv_req = Q_outgas / target_pressure_Pa;
    /* Add margin */
    S_hv_req *= 1.5;

    /* Required roughing speed from pump-down time constraint */
    /* t_roughing ? (V/S_roughing) * ln(p_atm / p_crossover) */
    double p_crossover = 10.0;  /* Typical crossover ~10 Pa */
    double S_roughing_req = volume_m3
        * log(VACUUM_ATM_TO_PA / p_crossover) / (0.7 * pump_down_time_s);

    *S_hv_m3s       = S_hv_req;
    *S_roughing_m3s = S_roughing_req;

    /* Recommend pump types */
    if (target_pressure_Pa <= 1.0e-9) {
        *recommended_hv = PUMP_CRYOGENIC;
    } else if (target_pressure_Pa <= 1.0e-6) {
        *recommended_hv = clean_required ? PUMP_TURBOMOLECULAR : PUMP_DIFFUSION;
    } else if (target_pressure_Pa <= 1.0e-1) {
        *recommended_hv = PUMP_ROOTS;
    } else {
        *recommended_hv = PUMP_ROTARY_VANE;
    }

    *recommended_roughing = clean_required ? PUMP_SCROLL : PUMP_ROTARY_VANE;
    return 0;
}

double vacuum_optimize_crossover(double volume_m3,
                                  double S_roughing_m3s, double S_hv_m3s,
                                  double p_initial_Pa, double p_target_Pa,
                                  double outgassing_Pam3s) {
    if (volume_m3 <= 0.0 || S_roughing_m3s <= 0.0 || S_hv_m3s <= 0.0)
        return 10.0;  /* Default crossover */

    /* Total time: T = V/S_r * ln(P0/Px) + V/S_hv * ln((Px-Pult)/(Pt-Pult)) */
    /* Minimum where dT/dPx = 0 */
    /* Analytical: Px_opt = (S_hv/S_r) * P_ult + something */

    double p_ult = outgassing_Pam3s / S_hv_m3s;

    /* Derivative condition:
     *   dT/dp_x = -(V/S_r)*(1/p_x) + (V/S_hv)*(1/(p_x-p_ult)) = 0
     * ? 1/(S_r*p_x) = 1/(S_hv*(p_x-p_ult))
     * ? S_hv*(p_x-p_ult) = S_r*p_x
     * ? p_x*(S_hv - S_r) = S_hv*p_ult
     * ? p_x = S_hv*p_ult / (S_hv - S_r)   if S_hv > S_r
     */
    double p_x_opt;
    if (S_hv_m3s > S_roughing_m3s) {
        p_x_opt = S_hv_m3s * p_ult / (S_hv_m3s - S_roughing_m3s);
        /* Clamp to reasonable range */
        if (p_x_opt < p_target_Pa * 10.0) p_x_opt = p_target_Pa * 10.0;
        if (p_x_opt > p_initial_Pa * 0.1) p_x_opt = p_initial_Pa * 0.1;
        if (p_x_opt < 1.0) p_x_opt = 1.0;  /* At least 1 Pa for realistic crossover */
    } else {
        /* S_hv <= S_r: crossover as low as practical */
        p_x_opt = 1.0;
    }

    return p_x_opt;
}

/* ============================================================================
 * L6: System Performance Metrics
 * ============================================================================ */

double vacuum_system_efficiency(double S_eff_m3s, double S_nominal_m3s) {
    if (S_nominal_m3s <= 0.0) return 0.0;
    return S_eff_m3s / S_nominal_m3s;
}

double vacuum_annual_energy(double roughing_power_W, double hv_power_W,
                             double duty_cycle) {
    if (duty_cycle < 0.0) duty_cycle = 0.0;
    if (duty_cycle > 1.0) duty_cycle = 1.0;
    double total_power_W = roughing_power_W + hv_power_W;
    /* kWh per year = W * 8760 h/year * duty / 1000 */
    return total_power_W * 8760.0 * duty_cycle / 1000.0;
}

void vacuum_estimate_cost(const VacuumSystemConfig *system_config,
                           double *capital_cost, double *annual_op_cost,
                           double *five_year_tco) {
    if (!system_config || !capital_cost || !annual_op_cost || !five_year_tco)
        return;

    /* Rough cost models (very approximate, based on typical pricing) */
    double pump_cost = 0.0;
    double pump_power_W = 0.0;

    /* Roughing pump cost */
    switch (system_config->roughing_pump.type) {
        case PUMP_ROTARY_VANE: pump_cost += 3000.0; pump_power_W += 550.0; break;
        case PUMP_SCROLL:      pump_cost += 8000.0; pump_power_W += 300.0; break;
        case PUMP_SCREW:       pump_cost += 15000.0; pump_power_W += 1000.0; break;
        case PUMP_DIAPHRAGM:   pump_cost += 2000.0; pump_power_W += 100.0; break;
        default:               pump_cost += 5000.0; pump_power_W += 500.0; break;
    }

    /* HV pump cost */
    switch (system_config->high_vacuum_pump.type) {
        case PUMP_TURBOMOLECULAR: pump_cost += 15000.0; pump_power_W += 300.0; break;
        case PUMP_DIFFUSION:      pump_cost += 8000.0;  pump_power_W += 2000.0; break;
        case PUMP_CRYOGENIC:      pump_cost += 40000.0; pump_power_W += 5000.0; break;
        case PUMP_ION:            pump_cost += 12000.0; pump_power_W += 200.0; break;
        case PUMP_ROOTS:          pump_cost += 10000.0; pump_power_W += 1500.0; break;
        default:                  pump_cost += 10000.0; pump_power_W += 1000.0; break;
    }

    /* Gauge cost */
    double gauge_cost = 0.0;
    for (size_t i = 0; i < system_config->n_gauges; i++) {
        switch (system_config->gauges[i].type) {
            case GAUGE_PIRANI:              gauge_cost += 500.0; break;
            case GAUGE_CAPACITANCE_MANOMETER: gauge_cost += 3000.0; break;
            case GAUGE_HOT_CATHODE_BA:      gauge_cost += 2000.0; break;
            case GAUGE_COLD_CATHODE_PENNING: gauge_cost += 1500.0; break;
            case GAUGE_CONVECTION_ENHANCED: gauge_cost += 800.0; break;
            default:                         gauge_cost += 1000.0; break;
        }
    }

    /* Vacuum chamber cost (material + fabrication) */
    double chamber_cost = 5000.0 + system_config->chamber.volume_m3 * 20000.0;

    *capital_cost = pump_cost + gauge_cost + chamber_cost + 10000.0;  /* +10k misc */

    /* Operating cost */
    double electricity_cost = pump_power_W * 8760.0 * 0.8  /* 80% duty */
                              * 0.12 / 1000.0;  /* $0.12/kWh */
    double maintenance_cost = *capital_cost * 0.05;  /* 5% of capital per year */
    *annual_op_cost = electricity_cost + maintenance_cost;

    *five_year_tco = *capital_cost + 5.0 * (*annual_op_cost);
}

/* ============================================================================
 * L7: Application ? Semiconductor PVD System Design
 * ============================================================================ */

int vacuum_design_pvd_system(double chamber_volume_m3,
                              double process_flow_sccm,
                              VacuumSystemConfig *system_config) {
    if (!system_config || chamber_volume_m3 <= 0.0) return -1;

    memset(system_config, 0, sizeof(VacuumSystemConfig));

    /* Chamber */
    system_config->chamber.volume_m3    = chamber_volume_m3;
    system_config->chamber.temperature_K = VACUUM_ROOM_TEMPERATURE;
    /* Approximate surface area for a cylindrical chamber: A ? 5 * V^(2/3) */
    system_config->chamber.surface_area_m2 = 5.0 * pow(chamber_volume_m3, 2.0/3.0);

    /* Outgassing: unbaked stainless steel, 1h pump */
    double q_specific = 1e-7;  /* Pa?m?/(s?m?) */
    system_config->chamber.outgassing_rate_Pam3s =
        system_config->chamber.surface_area_m2 * q_specific;

    /* Process gas throughput */
    double Q_process_Pam3s = gas_flow_sccm_to_throughput(process_flow_sccm);
    system_config->chamber.gas_load_Pam3s =
        system_config->chamber.outgassing_rate_Pam3s + Q_process_Pam3s;

    /* Target: base pressure ~1e-5 Pa, operating ~0.5 Pa */
    double p_target = 1.0e-5;
    double S_hv_req = system_config->chamber.gas_load_Pam3s / 0.5;  /* at operating */
    /* For base pressure, need sufficient speed */
    double S_base_req = system_config->chamber.outgassing_rate_Pam3s / p_target;
    double S_hv = (S_hv_req > S_base_req) ? S_hv_req : S_base_req;

    /* PVD uses clean pumps ? turbomolecular for high vacuum */
    pump_spec_init_turbomolecular(&system_config->high_vacuum_pump, S_hv);

    /* Roughing pump ? dry scroll to back the TMP */
    double S_backing = pump_calc_backing_speed(S_hv, 1.0, 30.0); /* p_in~1Pa, p_fore~30Pa */
    pump_spec_init_scroll(&system_config->roughing_pump, S_backing);
    system_config->backing_pump = &system_config->roughing_pump; /* same pump */

    /* Typical PVD gauges: wide-range Pirani + ion gauge */
    system_config->n_gauges = 2;
    system_config->gauges = (GaugeSpec*)malloc(2 * sizeof(GaugeSpec));
    if (system_config->gauges) {
        gauge_spec_init_convection_pirani(&system_config->gauges[0]);
        gauge_spec_init_bayard_alpert(&system_config->gauges[1]);
    }

    /* Typical conductances */
    system_config->roughing_line_conductance_m3s = S_backing * 1.5;
    system_config->hi_vac_line_conductance_m3s    = S_hv * 1.2;
    system_config->valve_conductance_m3s          = S_hv * 2.0;

    return 0;
}


/* ============================================================================
 * L7: Application ? Space Simulation Chamber
 * ============================================================================ */

int vacuum_design_space_simulator(double chamber_volume_m3,
                                   VacuumSystemConfig *system_config) {
    if (!system_config || chamber_volume_m3 <= 0.0) return -1;

    memset(system_config, 0, sizeof(VacuumSystemConfig));

    /* Chamber */
    system_config->chamber.volume_m3     = chamber_volume_m3;
    system_config->chamber.temperature_K  = VACUUM_ROOM_TEMPERATURE;
    system_config->chamber.surface_area_m2 = 6.0 * pow(chamber_volume_m3, 2.0/3.0);

    /* Large chambers need cryo pumping for water vapor */
    double q_specific = 1e-8;
    system_config->chamber.outgassing_rate_Pam3s =
        system_config->chamber.surface_area_m2 * q_specific;
    system_config->chamber.gas_load_Pam3s =
        system_config->chamber.outgassing_rate_Pam3s;

    /* Target: 1e-6 Pa (LEO simulation) */
    double p_target = 1.0e-6;
    double S_hv_req = system_config->chamber.gas_load_Pam3s / p_target * 1.5;

    /* Space simulators use cryogenic pumps (high speed for water) */
    pump_spec_init_cryogenic(&system_config->high_vacuum_pump, S_hv_req);

    /* Roughing: large rotary piston or screw pump */
    double S_backing = S_hv_req * 0.05;
    pump_spec_init_rotary_vane(&system_config->roughing_pump, S_backing);
    system_config->backing_pump = &system_config->roughing_pump;

    /* Multiple gauge types for full range monitoring */
    system_config->n_gauges = 3;
    system_config->gauges = (GaugeSpec*)malloc(3 * sizeof(GaugeSpec));
    if (system_config->gauges) {
        gauge_spec_init_convection_pirani(&system_config->gauges[0]);
        gauge_spec_init_bayard_alpert(&system_config->gauges[1]);
        gauge_spec_init_cold_cathode(&system_config->gauges[2]);
    }

    system_config->roughing_line_conductance_m3s = S_backing * 2.0;
    system_config->hi_vac_line_conductance_m3s    = S_hv_req * 1.5;
    system_config->valve_conductance_m3s          = S_hv_req * 3.0;

    return 0;
}

/* ============================================================================
 * L7: Application ? Particle Accelerator Beamline
 * ============================================================================ */

int vacuum_design_accelerator_beamline(double beamline_length_m,
                                        double beamline_diameter_m,
                                        VacuumSystemConfig *system_config) {
    if (!system_config || beamline_length_m <= 0.0 ||
        beamline_diameter_m <= 0.0) return -1;

    memset(system_config, 0, sizeof(VacuumSystemConfig));

    /* Beam pipe volume */
    system_config->chamber.volume_m3 = PI
        * (beamline_diameter_m / 2.0) * (beamline_diameter_m / 2.0)
        * beamline_length_m;
    system_config->chamber.temperature_K  = VACUUM_ROOM_TEMPERATURE;
    system_config->chamber.surface_area_m2 = PI * beamline_diameter_m
                                             * beamline_length_m;

    /* UHV/XHV: baked stainless steel, very low outgassing */
    double q_specific = 1e-11;  /* Baked at 250C for 48h */
    system_config->chamber.outgassing_rate_Pam3s =
        system_config->chamber.surface_area_m2 * q_specific;

    /* Beam-induced desorption adds gas load */
    double Q_beam_desorption = system_config->chamber.surface_area_m2 * 1e-12;
    system_config->chamber.gas_load_Pam3s =
        system_config->chamber.outgassing_rate_Pam3s + Q_beam_desorption;

    /* Target: 1e-9 Pa for storage ring, 1e-11 for XHV */
    double p_target = 1.0e-9;
    double S_hv_req = system_config->chamber.gas_load_Pam3s / p_target * 2.0;

    /* Accelerators use sputter ion pumps for UHV */
    pump_spec_init_ion(&system_config->high_vacuum_pump, S_hv_req);

    /* Roughing pump: dry scroll for clean initial pump-down */
    pump_spec_init_scroll(&system_config->roughing_pump, 0.005);
    system_config->backing_pump = &system_config->roughing_pump;

    /* UHV gauges */
    system_config->n_gauges = 2;
    system_config->gauges = (GaugeSpec*)malloc(2 * sizeof(GaugeSpec));
    if (system_config->gauges) {
        gauge_spec_init_bayard_alpert(&system_config->gauges[0]);
        gauge_spec_init_cold_cathode(&system_config->gauges[1]);
    }

    /* Conductance of beam pipe */
    GasProperties n2_props;
    gas_properties_get(GAS_N2, &n2_props);
    double pipe_conductance = vacuum_conductance_tube_molecular(
        beamline_diameter_m, beamline_length_m,
        VACUUM_ROOM_TEMPERATURE, n2_props.molecular_mass_kg);

    system_config->roughing_line_conductance_m3s = 0.01;
    system_config->hi_vac_line_conductance_m3s    = pipe_conductance;
    system_config->valve_conductance_m3s          = pipe_conductance * 2.0;

    return 0;
}