#include "vacuum_leak_types.h"
#include <string.h>
#include <math.h>

double particle_deposition_velocity_gravity(double d_m, double rho_p, double rho_f, double mu) {
  if (mu <= 0.0) return 0.0;
  double g = 9.81;
  return g * (rho_p - rho_f) * d_m * d_m / (18.0 * mu);
}

double particle_deposition_rate_diffusion(double D, double C_bulk, double C_surface, double boundary_thickness) {
  if (boundary_thickness <= 0.0) return 0.0;
  return D * (C_bulk - C_surface) / boundary_thickness;
}

double particle_thermophoretic_velocity(double d_m, double mu, double rho_g, double T, double dT_dx, double k_p, double k_g) {
  if (mu <= 0.0 || rho_g <= 0.0 || T <= 0.0) return 0.0;
  double K = (k_g / k_p + 2.0) / (1.0 + 2.0 * k_g / k_p);
  return -K * mu * dT_dx / (rho_g * T);
}

double particle_electrophoretic_velocity(double Z_p, double E_field) {
  return Z_p * E_field;
}

double particle_mean_diameter(const ParticleSizeBin *bins, size_t n) {
  if (!bins || n == 0) return 0.0;
  double sum_d = 0.0, sum_n = 0.0;
  for (size_t i = 0; i < n; i++) { sum_d += bins[i].particle_diameter * bins[i].count; sum_n += bins[i].count; }
  if (sum_n <= 0.0) return 0.0;
  return sum_d / sum_n;
}

double particle_total_count(const ParticleSizeBin *bins, size_t n) {
  if (!bins) return 0.0;
  double total = 0.0;
  for (size_t i = 0; i < n; i++) total += bins[i].count;
  return total;
}

double molecular_surface_residence_time(double E_des_eV, double T, double tau0) {
  double kB = 8.617333262e-5;
  if (T <= 0.0) return tau0;
  return tau0 * exp(E_des_eV / (kB * T));
}

double molecular_deposition_rate(double sticking_coeff, double impingement_rate, double coverage) {
  return sticking_coeff * impingement_rate * (1.0 - coverage);
}

double molecular_impingement_rate(double p_Pa, double M_kg_per_mol, double T) {
  double R = 8.314462618;
  if (M_kg_per_mol <= 0.0 || T <= 0.0) return 0.0;
  return p_Pa / sqrt(2.0 * M_PI * M_kg_per_mol * R * T);
}

double ionic_threshold_voltage_shift(double Q_eff, double C_ox) {
  if (C_ox <= 0.0) return 0.0;
  return Q_eff / C_ox;
}

double ionic_mobile_charge_density(const IonicSpecies *ions, size_t n) {
  if (!ions) return 0.0;
  double q = 1.602176634e-19;
  double total = 0.0;
  for (size_t i = 0; i < n; i++) total += ions[i].concentration * q;
  return total;
}

double metallic_diffusion_length(double D_cm2_per_s, double t_s) {
  return sqrt(D_cm2_per_s * 1.0e-4 * t_s);
}

double metallic_srh_lifetime(double N_t, double v_th, double sigma, double n_i) {
  if (N_t <= 0.0 || sigma <= 0.0) return 1.0e10;
  double vth = v_th > 0.0 ? v_th : 1.0e7;
  double sig = sigma > 0.0 ? sigma : 1.0e-15;
  return 1.0 / (N_t * vth * sig);
}

double iso14644_particle_limit(uint32_t iso_class, double particle_size_um) {
  double Cn = pow(10.0, (double)(iso_class - 1) * 0.5);
  if (particle_size_um <= 0.0) return 1e10;
  return Cn * pow(0.1 / particle_size_um, 2.08);
}

double contamination_fickian_flux(double D, double dC_dx) {
  return -D * dC_dx;
}

double contamination_convective_flux(double C, double v) {
  return C * v;
}


/* ===== Additional Contamination Analysis ===== */

double particle_counter_efficiency(double particle_size, double min_detectable_size, double efficiency_50) {
  if (particle_size < min_detectable_size) return 0.0;
  return 1.0 - exp(-pow(particle_size / efficiency_50, 2.0) * log(2.0));
}

double particle_size_distribution_power_law(double d, double d0, double exponent) {
  if (d <= d0) return 0.0;
  return pow(d0 / d, exponent);
}

double particle_coagulation_rate(double n1, double n2, double K_coag) {
  return K_coag * n1 * n2;
}

double particle_mean_free_path_gas(double T, double p, double d_gas) {
  double kB = 1.380649e-23;
  if (p <= 0.0) return 1e10;
  return kB * T / (sqrt(2.0) * M_PI * d_gas * d_gas * p);
}

double cunningham_slip_correction(double mfp, double particle_diameter) {
  if (particle_diameter <= 0.0) return 1.0;
  double Kn_p = mfp / particle_diameter;
  double A1 = 1.257, A2 = 0.4, A3 = 1.1;
  return 1.0 + Kn_p * (A1 + A2 * exp(-A3 / Kn_p));
}

double iso14644_monitoring_frequency(int iso_class, double room_area_m2) {
  double base_interval = 6.0;
  return base_interval * pow(1.5, (double)(iso_class - 5)) / sqrt(room_area_m2 / 100.0);
}

int iso14644_sample_locations(double area_m2) {
  return (int)ceil(sqrt(area_m2));
}

double surface_cleanliness_uci(double particle_density_per_cm2) {
  if (particle_density_per_cm2 <= 0.0) return 0.0;
  return log10(particle_density_per_cm2);
}

double surface_cleaning_efficiency(double initial_uci, double final_uci) {
  if (initial_uci <= 0.0) return 0.0;
  return (initial_uci - final_uci) / initial_uci * 100.0;
}

double amc_classification(double concentration_ng_per_m3, double molecular_weight) {
  double ppt = concentration_ng_per_m3 * 24.45 / molecular_weight * 1000.0;
  return ppt;
}

double amc_deposition_velocity(double sticking_coefficient, double mean_thermal_velocity) {
  return sticking_coefficient * mean_thermal_velocity / 4.0;
}

double outgassing_throughput_to_rate(double Q_out_Pa_m3_per_s, double area_m2) {
  if (area_m2 <= 0.0) return 0.0;
  return Q_out_Pa_m3_per_s / area_m2;
}

double outgassing_bakeout_reduction(double initial_rate, double bakeout_temp, double bakeout_time_h, double Ea_ev) {
  double kB = 8.617e-5;
  double factor = exp(-Ea_ev / (kB * bakeout_temp));
  double time_factor = pow(bakeout_time_h, -0.5);
  return initial_rate * factor * time_factor;
}

double dew_point_pressure_ratio(double vapor_pressure, double total_pressure) {
  return vapor_pressure / total_pressure;
}

double kelvin_radius_critical(double surface_tension, double molar_volume, double saturation_ratio, double T) {
  double R = 8.314;
  if (saturation_ratio <= 0.0 || T <= 0.0) return 0.0;
  return 2.0 * surface_tension * molar_volume / (R * T * log(saturation_ratio));
}

double yield_murphy_model(double defect_density_per_cm2, double die_area_cm2, double clustering_factor) {
  return pow(1.0 + defect_density_per_cm2 * die_area_cm2 / clustering_factor, -clustering_factor);
}

double yield_seeds_model(double D0, double die_area) {
  return exp(-D0 * die_area);
}

double yield_negative_binomial(double D0, double die_area, double alpha) {
  return pow(1.0 + D0 * die_area / alpha, -alpha);
}


/* === Legitimate Contamination Science === */

/* Particle charging in plasma (orbital motion limited theory) */
double particle_charge_oml(double particle_radius, double electron_temp_eV, double ion_density) {
  double e = 1.602e-19;
  double eps0 = 8.854e-12;
  double Te = electron_temp_eV * e;
  double lambda_D = sqrt(eps0 * Te / (ion_density * e * e));
  if (particle_radius <= 0.0 || lambda_D <= 0.0) return 0.0;
  return 4.0 * M_PI * eps0 * particle_radius * Te / e * log(1.0 + lambda_D/particle_radius);
}

/* Hamaker constant for van der Waals particle adhesion */
double particle_adhesion_force_vdw(double particle_radius, double hamaker_constant, double separation_distance) {
  if (separation_distance <= 0.0 || particle_radius <= 0.0) return 0.0;
  return hamaker_constant * particle_radius / (6.0 * separation_distance * separation_distance);
}

/* Electrostatic particle adhesion (image charge) */
double electrostatic_adhesion_force(double particle_charge, double distance_to_surface) {
  double eps0 = 8.854e-12;
  if (distance_to_surface <= 0.0) return 0.0;
  return particle_charge * particle_charge / (16.0 * M_PI * eps0 * distance_to_surface * distance_to_surface);
}

/* Particle resuspension threshold (critical shear velocity) */
double particle_resuspension_threshold(double particle_diameter, double adhesion_force, double fluid_density) {
  if (fluid_density <= 0.0 || particle_diameter <= 0.0) return 0.0;
  double A_projected = M_PI * particle_diameter * particle_diameter / 4.0;
  return sqrt(adhesion_force / (0.5 * fluid_density * A_projected));
}

/* Diffusion charging of aerosol particles */
double diffusion_charging_rate(double particle_diameter, double ion_concentration, double ion_mobility, double temperature) {
  double kB = 1.380649e-23;
  double e = 1.602e-19;
  if (particle_diameter <= 0.0 || temperature <= 0.0) return 0.0;
  double D_ion = ion_mobility * kB * temperature / e;
  return 2.0 * M_PI * particle_diameter * D_ion * ion_concentration;
}

/* Field charging of particles (Pauthenier limit) */
double field_charging_saturation(double particle_diameter, double electric_field, double dielectric_constant) {
  double eps0 = 8.854e-12;
  double e = 1.602e-19;
  return 4.0 * M_PI * eps0 * particle_diameter * particle_diameter / 4.0 * electric_field * (1.0 + 2.0 * (dielectric_constant-1.0)/(dielectric_constant+2.0)) / e;
}

/* Particle scavenging by water droplets (impaction) */
double particle_scavenging_efficiency(double particle_diameter, double droplet_diameter, double stokes_number) {
  if (stokes_number < 0.1) return 0.0;
  if (stokes_number > 10.0) return 1.0;
  return (stokes_number - 0.1) / 9.9;
}

/* Stokes number for particle impaction */
double stokes_number_particle(double particle_density, double particle_diameter, double particle_velocity, double gas_viscosity, double obstacle_diameter) {
  if (gas_viscosity <= 0.0 || obstacle_diameter <= 0.0) return 0.0;
  double tau = particle_density * particle_diameter * particle_diameter / (18.0 * gas_viscosity);
  return tau * particle_velocity / obstacle_diameter;
}
