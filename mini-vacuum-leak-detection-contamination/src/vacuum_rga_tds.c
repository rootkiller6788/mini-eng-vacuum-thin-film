#include "vacuum_leak_types.h"
#include <string.h>
#include <math.h>

void tds_config_init(TDSConfig *cfg) {
  if (!cfg) return;
  memset(cfg, 0, sizeof(*cfg));
  cfg->initial_temperature = 300.0;
  cfg->final_temperature = 1200.0;
  cfg->ramp_rate = 10.0;
  cfg->sample_area = 1.0e-4;
  cfg->pumping_speed_during_ramp = 0.1;
  cfg->num_mass_channels = 4;
  for (int i = 0; i < 4; i++) cfg->monitored_masses[i] = (uint8_t)((i+1)*18);
}

double tds_desorption_rate_polanyi_wagner(double T, double Ea, double nu, double order) {
  if (T <= 0.0) return 0.0;
  double kB = 8.617333262e-5;
  double rate = nu * exp(-Ea / (kB * T));
  return rate;
}

double tds_redhead_peak_temp(double Ea, double beta, double nu) {
  if (beta <= 0.0 || nu <= 0.0) return 0.0;
  double kB = 8.617333262e-5;
  double RH = Ea / (kB * log(nu * kB * Ea / (beta * kB) / log(nu * kB * Ea / beta)));
  return Ea / (kB * log(nu * 8.314 * Ea / (beta * 1e13)));
}

void tds_generate_spectrum(const TDSConfig *cfg, const double *Ea, const double *nu, const double *theta0, size_t ns, TDSPoint *spec, size_t np) {
  if (!cfg || !Ea || !nu || !theta0 || !spec || ns == 0 || np == 0) return;
  double dt = (cfg->final_temperature - cfg->initial_temperature) / (cfg->ramp_rate * (double)np);
  double kB = 8.617333262e-5;
  for (size_t i = 0; i < np; i++) {
    double T = cfg->initial_temperature + cfg->ramp_rate * i * dt;
    spec[i].temperature = T;
    for (size_t j = 0; j < ns && j < 16; j++) {
      double rate = nu[j] * pow(theta0[j], 1.0) * exp(-Ea[j] / (kB * T));
      spec[i].partial_pressure[j] = rate * 1.380649e-23 * T / cfg->pumping_speed_during_ramp;
      spec[i].desorption_rate[j] = rate;
    }
    spec[i].total_pressure = 0.0;
    for (int j = 0; j < 16; j++) spec[i].total_pressure += spec[i].partial_pressure[j];
  }
}

double rga_cracking_pattern_match(const double *measured, const double *reference, int n) {
  if (!measured || !reference || n <= 0) return 0.0;
  double sum_num = 0.0, sum_den_m = 0.0, sum_den_r = 0.0;
  for (int i = 0; i < n; i++) {
    sum_num += measured[i] * reference[i];
    sum_den_m += measured[i] * measured[i];
    sum_den_r += reference[i] * reference[i];
  }
  if (sum_den_m <= 0.0 || sum_den_r <= 0.0) return 0.0;
  return sum_num / sqrt(sum_den_m * sum_den_r);
}

void rga_composition_analysis(const double *partial_pressures, int n_masses, double *mole_fractions) {
  if (!partial_pressures || !mole_fractions || n_masses <= 0) return;
  double total = 0.0;
  for (int i = 0; i < n_masses; i++) total += partial_pressures[i];
  if (total <= 0.0) return;
  for (int i = 0; i < n_masses; i++) mole_fractions[i] = partial_pressures[i] / total;
}


/* ===== Additional RGA and TDS Analysis ===== */

double rga_total_pressure_from_spectrum(const double *partial_pressures, int n, const double *sensitivity_factors) {
  if (!partial_pressures || !sensitivity_factors || n <= 0) return 0.0;
  double total = 0.0;
  for (int i = 0; i < n; i++) total += partial_pressures[i] / sensitivity_factors[i];
  return total;
}

void rga_subtract_background(double *spectrum, const double *background, int n) {
  if (!spectrum || !background) return;
  for (int i = 0; i < n; i++) { spectrum[i] -= background[i]; if (spectrum[i] < 0.0) spectrum[i] = 0.0; }
}

double rga_peak_area(const double *intensity, int start_idx, int end_idx) {
  if (!intensity || start_idx > end_idx) return 0.0;
  double area = 0.0;
  for (int i = start_idx; i <= end_idx; i++) area += intensity[i];
  return area;
}

double tds_activation_energy_leading_edge(double T_onset, double beta, double nu) {
  double kB = 8.617e-5;
  return kB * T_onset * log(nu * kB * T_onset * T_onset / (beta * 50.0));
}

double tds_order_from_peak_shape(double T_peak, double FWHM, double beta) {
  double shape_factor = FWHM / T_peak;
  if (shape_factor < 0.03) return 2.0;
  if (shape_factor < 0.06) return 1.0;
  return 0.5;
}

double tds_coverage_from_peak_area(double peak_area, double pumping_speed, double sample_area, double T_avg) {
  double kB = 1.380649e-23;
  if (sample_area <= 0.0 || T_avg <= 0.0) return 0.0;
  return peak_area * pumping_speed / (kB * T_avg * sample_area);
}

double qms_transmission(double mz, double resolution, double rod_diameter, double frequency) {
  double mz_max = 2.0 * 1.602e-19 * 100.0 / (pow(2.0 * M_PI * frequency * rod_diameter, 2.0) * 1.66e-27);
  if (mz > mz_max) return 0.0;
  return 1.0 - mz / mz_max;
}

double qms_resolution_rod_voltage(double U_dc, double V_rf_amplitude, double mz) {
  double a = 8.0 * 1.602e-19 * U_dc / (1.66e-27 * mz * pow(2.0 * M_PI * 5e6, 2.0) * 0.005 * 0.005);
  double q = 4.0 * 1.602e-19 * V_rf_amplitude / (1.66e-27 * mz * pow(2.0 * M_PI * 5e6, 2.0) * 0.005 * 0.005);
  return q / a;
}

void tpd_simulate(const double *Ea, const double *nu, const double *theta0, size_t ns, double T_start, double T_end, double beta, double *result_T, double *result_rate, size_t npts) {
  if (!Ea || !nu || !theta0 || !result_T || !result_rate) return;
  double kB = 8.617e-5;
  double dT = (T_end - T_start) / (double)(npts - 1);
  for (size_t i = 0; i < npts; i++) {
    double T = T_start + i * dT;
    result_T[i] = T;
    result_rate[i] = 0.0;
    for (size_t j = 0; j < ns; j++) {
      double cov = theta0[j] * (1.0 - (double)i / (double)npts);
      if (cov < 0.0) cov = 0.0;
      result_rate[i] += nu[j] * cov * exp(-Ea[j] / (kB * T));
    }
  }
}

int rga_composition_from_cracking(const double *measured_intensities, int n_masses, const double *cracking_matrix, int n_species, double *composition) {
  if (!measured_intensities || !cracking_matrix || !composition || n_masses <= 0 || n_species <= 0) return -1;
  for (int j = 0; j < n_species; j++) composition[j] = 0.0;
  for (int i = 0; i < n_masses; i++) {
    int dominant_species = -1;
    double max_frac = 0.0;
    for (int j = 0; j < n_species; j++) {
      double frac = cracking_matrix[j * n_masses + i];
      if (frac > max_frac) { max_frac = frac; dominant_species = j; }
    }
    if (dominant_species >= 0) composition[dominant_species] += measured_intensities[i] * max_frac;
  }
  return 0;
}
