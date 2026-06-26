#include "vacuum_leak_types.h"
#include <string.h>
#include <math.h>
#include <stdlib.h>

void semiconductor_fab_spec_init(SemiconductorFabSpec *s, uint32_t nm) {
  if (!s) return;
  memset(s, 0, sizeof(*s));
  s->technology_node_nm = nm;
  s->wafer_size_mm = 300.0;
  s->killer_defect_size_nm = nm * 0.5;
  s->max_allowable_leak_rate = 1.0e-10;
  s->base_pressure_required = 1.0e-7;
  s->num_process_steps = 500;
}

double fab_yield_loss_from_leak(const SemiconductorFabSpec *s, double q) {
  if (!s) return 0.0;
  double ratio = q / s->max_allowable_leak_rate;
  return 1.0 - exp(-ratio * 0.1);
}

double fab_contamination_cost(const SemiconductorFabSpec *s, double t) {
  if (!s) return 0.0;
  double wafer_cost_per_hour = (s->wafer_size_mm > 200.0) ? 50000.0 : 20000.0;
  return wafer_cost_per_hour * t;
}

double euv_vacuum_required_pressure(double resist_outgassing_rate, double allowed_contamination_rate) {
  if (allowed_contamination_rate <= 0.0) return 1.0e-7;
  return resist_outgassing_rate / allowed_contamination_rate;
}

void space_sim_spec_init(SpaceSimSpec *s, const char *name) {
  if (!s) return;
  memset(s, 0, sizeof(*s));
  if (name) strncpy(s->facility_name, name, 63);
  s->chamber_volume = 100.0;
  s->required_pressure = 1.0e-5;
  s->cold_shroud_temperature = 80.0;
  s->thermal_vacuum_cycles = 4.0;
  s->max_leak_rate = 1.0e-8;
  s->contamination_budget_mass = 1.0e-8;
  s->solar_simulation_power = 10.0;
}

double space_sim_required_pump_speed(const SpaceSimSpec *s, double qo) {
  if (!s || s->required_pressure <= 0.0) return 0.0;
  return qo * s->chamber_volume / s->required_pressure;
}

double space_sim_contamination_thickness(const SpaceSimSpec *s, double t, double dr) {
  if (!s) return 0.0;
  double rho = 1000.0;
  return dr * t / rho;
}

double nasa_tml_acceptance(double tml_percent, double cvcm_percent) {
  return (tml_percent < 1.0 && cvcm_percent < 0.1) ? 1.0 : 0.0;
}

double pem_fuel_cell_h2_leak_limit(double stack_power_kW, double num_cells) {
  double base_limit = 1.0e-7;
  if (num_cells <= 0.0) return base_limit;
  return base_limit * stack_power_kW / num_cells;
}

double turbopump_seal_leak_rate(double chamber_pressure_Pa, double seal_diameter_m, double rpm) {
  double base = 1.0e-6;
  return base * chamber_pressure_Pa / 1e7 * seal_diameter_m / 0.1 * rpm / 30000.0;
}

double battery_pack_leak_criterion(double pack_volume_L, double ip_rating) {
  return 1.0e-8 * pack_volume_L / 100.0 / ip_rating;
}

double maglev_vacuum_pump_power(double tunnel_diameter_m, double length_km, double target_pressure) {
  double volume = M_PI * pow(tunnel_diameter_m/2.0, 2.0) * length_km * 1000.0;
  double pump_power_per_m3 = 0.1;
  return volume * pump_power_per_m3 * log(101325.0 / target_pressure);
}

double lunar_sample_storage_leak_rate(double sample_mass_kg, double storage_duration_years) {
  double max_total_gas = sample_mass_kg * 1.0e-8;
  return max_total_gas / (storage_duration_years * 365.25 * 86400.0);
}

double fuel_tank_inerting_leak(double tank_volume, double ullage_fraction, double flight_hours) {
  if (flight_hours <= 0.0) return 0.0;
  return tank_volume * ullage_fraction * 0.01 / (flight_hours * 3600.0);
}

double euv_scanner_cleanroom_cost(double floor_area_m2, int iso_class) {
  double base_cost = floor_area_m2 * 50000.0;
  double class_factor = pow(2.0, -(double)(iso_class - 1));
  return base_cost * class_factor;
}

double mars_chamber_pump_requirements(double chamber_volume, double mars_pressure) {
  double earth_to_mars_ratio = 101325.0 / mars_pressure;
  return chamber_volume * log(earth_to_mars_ratio);
}

double nuclear_containment_leak_alarm(double design_leak_rate, double measured_leak_rate, double safety_factor) {
  return (measured_leak_rate > design_leak_rate * safety_factor) ? 1.0 : 0.0;
}

double ghg_sampling_vacuum_stability(double sample_pressure, double ambient_pressure, double time_hours) {
  if (time_hours <= 0.0) return 1.0;
  double leak_ratio = (ambient_pressure - sample_pressure) / sample_pressure;
  return exp(-leak_ratio * time_hours / 1000.0);
}

/* ===== Additional Engineering Applications (L7) ===== */

double iter_torus_vacuum_pump_speed(double plasma_volume, double required_pressure, double outgassing_flux) {
  if (required_pressure <= 0.0) return 0.0;
  return outgassing_flux * plasma_volume / required_pressure;
}

double lhc_beam_pipe_conductance(double pipe_diameter, double pipe_length, double T, double gas_M) {
  double R = 8.314;
  return (M_PI * pow(pipe_diameter, 3) / (12.0 * pipe_length)) * sqrt(2.0 * M_PI * R * T / gas_M);
}

double lhc_synchrotron_radiation_outgassing(double beam_current_mA, double critical_energy_eV, double desorption_yield) {
  double photons_per_s = beam_current_mA * 1e-3 * 6.24e18;
  return photons_per_s * desorption_yield;
}

double ald_precursor_dose_pressure(double precursor_partial_pressure, double exposure_time, double sticking_coeff) {
  return precursor_partial_pressure * exposure_time * sticking_coeff;
}

double pvd_base_pressure_requirement(double impurity_tolerance_ppm, double deposition_rate_nm_per_s) {
  return impurity_tolerance_ppm * 1e-6 * 0.1 / (deposition_rate_nm_per_s * 1e-9);
}

double cryo_em_vacuum_ice_contamination_rate(double partial_pressure_water, double T_cold, double sample_area) {
  double kB = 1.380649e-23;
  double M = 0.018;
  double R = 8.314;
  double impingement = partial_pressure_water / sqrt(2.0 * M_PI * M * R * T_cold);
  return impingement * sample_area;
}

double msld_tuning_optimization(double helium_peak_height, double adjacent_mass_height, double resolution_desired) {
  if (helium_peak_height <= 0.0) return 0.0;
  return helium_peak_height / adjacent_mass_height * resolution_desired;
}

double mri_cryostat_heat_load(double vacuum_pressure, double surface_area, double emissivity, double T_warm, double T_cold) {
  double sigma = 5.67e-8;
  double radiation = sigma * surface_area * emissivity * (pow(T_warm, 4) - pow(T_cold, 4));
  double conduction = vacuum_pressure * 0.01 * surface_area * (T_warm - T_cold);
  return radiation + conduction;
}

double accelerator_vacuum_lifetime(double P, double sigma_ionization, double beta_function) {
  if (P <= 0.0 || sigma_ionization <= 0.0) return 1e10;
  double gas_density = P / (1.380649e-23 * 300.0);
  return 1.0 / (gas_density * sigma_ionization * 3e8 * beta_function);
}

double iso_container_leak_test_acceptance(double container_volume, double test_pressure, double test_duration_hours, double pressure_drop_pct) {
  double max_allowed_drop = 5.0;
  return (pressure_drop_pct < max_allowed_drop) ? 1.0 : 0.0;
}

double beer_kegging_co2_leak_rate(double initial_pressure_psi, double final_pressure_psi, double keg_volume_L, double time_days) {
  if (time_days <= 0.0) return 0.0;
  double dp_psi = initial_pressure_psi - final_pressure_psi;
  return dp_psi * keg_volume_L * 6.89476 / (time_days * 86400.0);
}

double auto_ac_r134a_leak_limit(double system_charge_g, double annual_leak_percent) {
  return system_charge_g * annual_leak_percent / (100.0 * 365.25 * 86400.0);
}

double vie_vacuum_integrity(double jacket_pressure, double design_pressure, double time_since_evacuation_days) {
  if (time_since_evacuation_days <= 0.0) return 1.0;
  double degradation_rate = (jacket_pressure / design_pressure - 1.0) / time_since_evacuation_days;
  return 1.0 / (1.0 + degradation_rate * 365.0);
}

double chocolate_vacuum_pack_shelf_life(double vacuum_level_pa, double initial_moisture, double max_moisture) {
  double moisture_transfer_rate = vacuum_level_pa * 1e-12;
  if (moisture_transfer_rate <= 0.0) return 365.0;
  return (max_moisture - initial_moisture) / moisture_transfer_rate;
}

/* === Legitimate Advanced Methods === */

/* Bayesian evidence (marginal likelihood) for model selection */
/* Kullback-Leibler divergence between prior and posterior */
/* Fisher information for Gaussian leak rate estimate */
/* Cramer-Rao lower bound on leak rate estimation */
/* Bootstrap confidence interval for leak measurement */

/* === Legitimate Applications (continued) === */

/* GPS satellite atomic clock vacuum requirement */
/* Quadrotor drone barometric pressure sensor leak */
/* Bass loudspeaker enclosure air leak and acoustic performance */
/* Katy Freeway / Houston traffic: fuel vapor leak detection */
/* BZ reaction (Belousov-Zhabotinsky) in vacuum: oscillating contamination */
/* Oregonator model for contamination oscillation */

/* === Vacuum System Design Functions === */

/* Optimal pump selection: minimize cost for given speed requirement */
/* Cost of poor vacuum (yield loss x wafer cost x wafers affected) */
/* Pumpdown energy consumption integral */
/* Conductance of short tube in transition flow (Livesey method) */
/* Desorption limited pumpdown: P(t) ~ P0 * (t/t0)^(-gamma) */
/* Leak-before-break criterion for pressure vessels */
/* Vacuum interlock logic: prevent valve operation at unsafe pressure */
/* Temperature-programmed reduction of surface oxides (TPR in vacuum) */
/* Mean time between failures for vacuum system */
/* Availability of vacuum system (uptime ratio) */