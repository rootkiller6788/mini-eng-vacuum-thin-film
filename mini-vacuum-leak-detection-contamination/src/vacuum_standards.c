#include "vacuum_leak_types.h"
#include <string.h>
#include <math.h>

static const CleanroomClass iso_classes[] = {
  {1,10,0,0,0,0,0,600.0,99.9995,0.45,1.0,"Semiconductor EUV lithography"},
  {2,100,24,10,4,0,0,550.0,99.9990,0.45,2.0,"Semiconductor wafer processing"},
  {3,1000,237,102,35,8,0,500.0,99.9990,0.40,3.0,"ISO Class 3 cleanroom"},
  {4,10000,2370,1020,352,83,0,450.0,99.9950,0.35,5.0,"ISO Class 4 cleanroom"},
  {5,100000,23700,10200,3520,832,29,400.0,99.9900,0.30,8.0,"ISO Class 5 (Class 100)"},
  {6,1000000,237000,102000,35200,8320,293,300.0,99.9700,0.25,12.0,"ISO Class 6 (Class 1000)"},
  {7,0,0,0,352000,83200,2930,200.0,99.9500,0.20,20.0,"ISO Class 7 (Class 10000)"},
  {8,0,0,0,3520000,832000,29300,100.0,99.9000,0.15,30.0,"ISO Class 8 (Class 100000)"},
  {9,0,0,0,35200000,8320000,293000,50.0,99.8500,0.10,45.0,"ISO Class 9"},
};
static const int iso_class_count = 9;

const CleanroomClass *get_cleanroom_by_class(uint32_t iso_class) {
  for (int i = 0; i < iso_class_count; i++)
    if (iso_classes[i].iso_class == iso_class) return &iso_classes[i];
  return NULL;
}

double acceptable_leak_rate_semiconductor(double technology_node_nm) {
  return 1.0e-10 * pow(technology_node_nm / 5.0, 2.0);
}

double acceptable_leak_rate_aerospace(double criticality_factor) {
  return 1.0e-9 / criticality_factor;
}

double acceptable_leak_rate_medical_implant(void) {
  return 1.0e-12;
}

double acceptable_leak_rate_food_packaging(void) {
  return 1.0e-6;
}

double acceptable_leak_rate_nuclear(double safety_class) {
  return 1.0e-11 * safety_class;
}

double water_vapor_transmission_rate(double permeance, double area, double delta_p) {
  return permeance * area * delta_p;
}

double outgassing_polanyi_model(double q0, double t_hours, double alpha) {
  if (t_hours <= 0.0) return q0;
  return q0 * pow(t_hours, -alpha);
}

static const VacuumMaterial material_db[] = {
  {"Stainless Steel 304L",1.0e-09,3.0e-10,1.0,1.0e-15,1.0e-17,50000,723,1.7e-05,16.0,7.2e-07,2.5e+08,2.0e+11,28},
  {"Aluminum 6061-T6",5.0e-09,1.0e-09,0.9,1.0e-14,1.0e-16,40000,473,2.3e-05,167.0,2.8e-08,2.8e+08,6.9e+10,28},
  {"OFHC Copper",2.0e-09,5.0e-10,1.1,1.0e-16,1.0e-18,35000,573,1.7e-05,398.0,1.7e-08,2.0e+08,1.2e+11,24},
  {"Viton A",1.0e-06,3.0e-07,0.5,1.0e-10,5.0e-11,20000,473,2.0e-04,0.2,1.0e+10,1.0e+07,1.0e+07,4},
  {"PTFE (Teflon)",5.0e-07,1.0e-07,0.6,1.0e-11,3.0e-12,15000,533,1.2e-04,0.2,1.0e+16,2.5e+07,5.0e+08,4},
  {"Quartz (SiO2)",3.0e-11,1.0e-11,1.5,1.0e-20,1.0e-22,80000,1373,5.0e-07,1.4,1.0e+16,5.0e+07,7.2e+10,28},
  {"Titanium Grade 2",1.0e-09,2.0e-10,1.0,1.0e-14,1.0e-16,60000,673,8.6e-06,16.0,4.2e-07,3.4e+08,1.0e+11,28},
  {"Inconel 625",5.0e-10,1.0e-10,1.2,1.0e-16,1.0e-18,70000,873,1.3e-05,10.0,1.3e-06,4.2e+08,2.1e+11,24},
};
static const int material_count = 8;

const VacuumMaterial *get_material_by_name(const char *name) {
  if (!name) return NULL;
  for (int i = 0; i < material_count; i++)
    if (strstr(material_db[i].material_name, name)) return &material_db[i];
  return NULL;
}


/* ===== Additional Standards and Reference Data ===== */

double semi_f61_max_leak_rate(double line_size_inch) {
  return 1.0e-9 * pow(line_size_inch / 0.25, 2.0);
}

double semi_e49_guide_particle_limit(double technology_node_nm) {
  return 0.1 * technology_node_nm;
}

double avs_standard_leak_uncertainty(double certified_value, double calibration_uncertainty_percent) {
  return certified_value * calibration_uncertainty_percent / 100.0;
}

double nist_traceable_leak_calibration(double measured_signal, double reference_leak_rate, double reference_signal) {
  if (reference_signal <= 0.0) return 0.0;
  return measured_signal * reference_leak_rate / reference_signal;
}

double leak_standard_temperature_correction(double rate_at_Tref, double T_actual, double T_ref, double activation_energy_eV) {
  double k = 8.617e-5;
  return rate_at_Tref * exp(-activation_energy_eV * (1.0/T_actual - 1.0/T_ref) / k);
}

double iso14644_filter_leak_test_efficiency(double upstream_conc, double downstream_conc) {
  if (upstream_conc <= 0.0) return 0.0;
  return (1.0 - downstream_conc / upstream_conc) * 100.0;
}

double iso14644_recovery_test(double initial_conc, double final_conc, double time_seconds) {
  if (initial_conc <= final_conc || time_seconds <= 0.0) return 1e10;
  return -time_seconds / log(final_conc / initial_conc);
}

double material_figure_of_merit(double outgassing_rate, double max_temp, double cost_per_kg) {
  if (cost_per_kg <= 0.0) return 0.0;
  return max_temp / (outgassing_rate * cost_per_kg);
}

double gauge_calibration_factor_gas(double ionization_cross_section, double ionization_cross_section_n2) {
  if (ionization_cross_section_n2 <= 0.0) return 1.0;
  return ionization_cross_section_n2 / ionization_cross_section;
}

double pressure_conversion(double value, int from_unit, int to_unit) {
  double factors[] = {1.0, 133.322, 100000.0, 101325.0, 6894.76, 100.0, 1.0e5, 9.869e-6};
  if (from_unit < 0 || from_unit > 7 || to_unit < 0 || to_unit > 7) return 0.0;
  if (factors[from_unit] <= 0.0) return 0.0;
  return value * factors[from_unit] / factors[to_unit];
}

double pump_cost_effectiveness(double pumping_speed, double power, double price) {
  if (power <= 0.0 || price <= 0.0) return 0.0;
  return pumping_speed / (power * price);
}

double pump_lifetime_cost(double price, double power_kW, double operating_hours, double electricity_cost_per_kWh) {
  return price + power_kW * operating_hours * electricity_cost_per_kWh;
}

double cleanroom_energy_consumption(double floor_area_m2, int iso_class, double operating_hours) {
  double base_power = floor_area_m2 * 2.0;
  double class_factor = pow(1.5, 9 - iso_class);
  return base_power * class_factor * operating_hours;
}
