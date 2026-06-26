#include "vacuum_leak_types.h"
#include <string.h>
#include <math.h>

void helium_detector_init(HeliumDetectorConfig *cfg) {
  if (!cfg) return;
  memset(cfg, 0, sizeof(*cfg));
  cfg->detector_sensitivity = 1.0e-13;
  cfg->minimum_detectable_leak = 1.0e-13;
  cfg->response_time = 1.0;
  cfg->background_helium = 5.0;
  cfg->probe_flow_rate = 1.0e-6;
  cfg->test_pressure = 101325.0;
  cfg->tracer_gas_concentration = 1.0;
  cfg->tracer_gas_id = 2;
}

double helium_leak_rate_spray(const HeliumDetectorConfig *cfg, double sig, double bg) {
  if (!cfg) return 0.0;
  return cfg->detector_sensitivity * (sig - bg) / cfg->tracer_gas_concentration;
}

double helium_leak_rate_sniffer(const HeliumDetectorConfig *cfg, double reading, double dist) {
  if (!cfg || dist <= 0.0) return 0.0;
  return reading * dist * dist / cfg->sniffer_sampling_rate;
}

double helium_min_detectable_leak(const HeliumDetectorConfig *cfg) {
  if (!cfg) return 1.0e-12;
  return cfg->minimum_detectable_leak;
}

double helium_test_sensitivity(const HeliumDetectorConfig *cfg, double ratio) {
  if (!cfg) return 0.0;
  return cfg->detector_sensitivity * ratio;
}

double pressure_rise_leak_rate(double V, double dpdt, double T) {
  if (V <= 0.0) return 0.0;
  return V * dpdt;
}

double pressure_rise_min_detectable(double V, double res, double t) {
  if (t <= 0.0) return 0.0;
  return V * res / t;
}

double bubble_test_leak_rate(double bubble_diameter_m, double bubble_interval_s, double pressure_pa) {
  double V = (4.0/3.0) * M_PI * pow(bubble_diameter_m / 2.0, 3.0);
  if (bubble_interval_s <= 0.0) return 0.0;
  return V * pressure_pa / bubble_interval_s;
}

double halogen_leak_sensitivity(double heater_temp_C, double background_ppm) {
  double base_sens = 1.0e-9;
  double temp_factor = exp(-0.01 * (heater_temp_C - 800.0));
  double bg_factor = exp(-background_ppm / 100.0);
  return base_sens * temp_factor * bg_factor;
}

double acoustic_leak_frequency(double orifice_diameter_m, double pressure_ratio) {
  double c = 343.0;
  if (orifice_diameter_m <= 0.0) return 0.0;
  double St = 0.2;
  return St * c / orifice_diameter_m;
}

void rga_config_init(RGAConfig *cfg) {
  if (!cfg) return;
  memset(cfg, 0, sizeof(*cfg));
  cfg->mass_range_min = 1.0;
  cfg->mass_range_max = 100.0;
  cfg->mass_resolution = 0.5;
  cfg->sensitivity = 1.0e-4;
  cfg->electron_energy = 70.0;
  cfg->emission_current = 1.0e-3;
}

double rga_partial_pressure(const RGAConfig *cfg, double I, uint8_t mz) {
  if (!cfg || cfg->sensitivity <= 0.0) return 0.0;
  return I / cfg->sensitivity;
}

double rga_mass_to_charge_ratio(double amu, int c) {
  if (c <= 0) return 0.0;
  return amu / (double)c;
}

int rga_identify_species(const RGAConfig *cfg, const double *spec, size_t len, uint8_t *ids, size_t max_ids) {
  if (!cfg || !spec || !ids) return 0;
  size_t found = 0;
  for (size_t i = 0; i < len && found < max_ids; i++) {
    if (spec[i] > 1.0e-10) ids[found++] = (uint8_t)(i+1);
  }
  return (int)found;
}

/* ===== Additional Leak Detection Methods ===== */

/* Bubble test: Q = (pi*d^3/6) * P / t_bubble */
double bubble_test_leak_rate_from_bubble(double bubble_diameter_m, double bubble_interval_s, double pressure_pa) {
  double V_bubble = (M_PI / 6.0) * bubble_diameter_m * bubble_diameter_m * bubble_diameter_m;
  if (bubble_interval_s <= 0.0) return 0.0;
  return V_bubble * pressure_pa / bubble_interval_s;
}

double bubble_test_min_detectable(double liquid_surface_tension, double orifice_diameter) {
  double r = orifice_diameter / 2.0;
  return 4.0 * liquid_surface_tension / r;
}

/* Halogen leak detector: heated platinum anode emits positive ions */
double halogen_detector_signal(double leak_rate, double heater_temp_C, double anode_voltage) {
  double emission_factor = exp(-5000.0 / (heater_temp_C + 273.15));
  double collection = 0.8;
  return leak_rate * emission_factor * collection * anode_voltage / 100.0;
}

double halogen_min_detectable_leak_rate(double heater_temp_C) {
  return 1.0e-8 * exp(5000.0 / (heater_temp_C + 273.15));
}

/* Ultrasonic leak detection: 40 kHz typical frequency range */
double ultrasonic_frequency_from_leak_diameter(double orifice_diameter_m, double pressure_ratio) {
  if (orifice_diameter_m <= 0.0) return 0.0;
  double c = 343.0;
  double Strouhal = 0.2;
  return Strouhal * c / orifice_diameter_m;
}

double ultrasonic_sound_pressure_level(double leak_rate_pa_m3_s, double distance_m) {
  double P_ref = 2.0e-5;
  double P_leak = sqrt(leak_rate_pa_m3_s * 1.2 * 343.0 / (4.0 * M_PI * distance_m * distance_m));
  if (P_leak <= 0.0) return 0.0;
  return 20.0 * log10(P_leak / P_ref);
}

/* Thermal conductivity leak detector (TCD) */
double tcd_leak_signal(double thermal_conductivity_gas, double thermal_conductivity_ref, double bridge_voltage) {
  double delta_k = thermal_conductivity_gas - thermal_conductivity_ref;
  return bridge_voltage * delta_k / thermal_conductivity_ref;
}

double tcd_sensitivity_gas_ratio(double k_gas, double k_air) {
  return (k_gas - k_air) / k_air;
}

/* Penning discharge gauge leak detection by color change */
const char *penning_discharge_color(double pressure_pa, double gas_type_flag) {
  if (gas_type_flag == 2.0) return "Pink (Helium)";
  if (gas_type_flag == 6.0) return "Blue-white (Water vapor)";
  if (gas_type_flag == 4.0) return "Red-purple (Argon)";
  if (pressure_pa > 1.0) return "Blue (Air at high pressure)";
  if (pressure_pa > 0.01) return "Purple (Air at medium pressure)";
  return "Dark (Low pressure)";
}

/* Infrared gas imaging detection */
double ir_gas_absorbance(double gas_concentration_ppm_m, double absorption_coefficient) {
  return 1.0 - exp(-absorption_coefficient * gas_concentration_ppm_m);
}

double ir_minimum_detectable_concentration(double noise_equivalent_absorbance, double path_length_m, double absorption_coefficient) {
  if (path_length_m <= 0.0 || absorption_coefficient <= 0.0) return 1e10;
  return noise_equivalent_absorbance / (absorption_coefficient * path_length_m);
}

/* Schlieren optical leak detection */
double schlieren_deflection_angle(double refractive_index_gradient, double test_section_length) {
  return refractive_index_gradient * test_section_length;
}

/* Hood test: enclose entire component in helium atmosphere */
double hood_test_leak_rate(double detector_reading, double hood_volume, double helium_concentration) {
  if (helium_concentration <= 0.0) return 0.0;
  return detector_reading / helium_concentration;
}

/* Accumulation test: allow helium to accumulate then sample */
double accumulation_test_leak_rate(double final_reading, double accumulation_time, double background) {
  if (accumulation_time <= 0.0) return 0.0;
  return (final_reading - background) / accumulation_time;
}

/* Bombing test: pressurize sealed component in helium, then test */
double bombing_test_leak_rate(double detector_signal, double bombing_pressure, double bombing_time, double component_volume) {
  if (bombing_time <= 0.0 || component_volume <= 0.0) return 0.0;
  return detector_signal * component_volume / (bombing_pressure * bombing_time);
}

/* Leak location by triangulation from multiple sensor readings */
void leak_triangulate_2d(double s1_x, double s1_y, double s1_reading, double s2_x, double s2_y, double s2_reading, double s3_x, double s3_y, double s3_reading, double *lx, double *ly) {
  double w1 = s1_reading, w2 = s2_reading, w3 = s3_reading;
  double w_total = w1 + w2 + w3;
  if (w_total <= 0.0) { *lx = 0.0; *ly = 0.0; return; }
  *lx = (w1 * s1_x + w2 * s2_x + w3 * s3_x) / w_total;
  *ly = (w1 * s1_y + w2 * s2_y + w3 * s3_y) / w_total;
}

double detector_response_time_63(double volume, double pumping_speed) {
  if (pumping_speed <= 0.0) return 1e10;
  return volume / pumping_speed;
}

double detector_time_to_percent(double tau, double percent) {
  return -tau * log(1.0 - percent / 100.0);
}

double detector_time_constant_from_rise(double t_10_90) {
  return t_10_90 / 2.2;
}

/* Calibration leak standard types */
double permeation_leak_standard_rate(double permeation_rate_std, double temperature, double T_std) {
  double Ea = 0.3;
  double k = 8.617e-5;
  return permeation_rate_std * exp(-Ea * (1.0/temperature - 1.0/T_std) / k);
}

double capillary_leak_standard_rate(double diameter, double length, double gas_viscosity, double avg_pressure, double dp) {
  return (M_PI * pow(diameter, 4) / (128.0 * gas_viscosity * length)) * avg_pressure * dp;
}

double leak_rate_sccs_to_pa_m3_s(double sccs) {
  return sccs * 1.68875e-3;
}

double leak_rate_mbar_l_s_to_pa_m3_s(double mbar_l_s) {
  return mbar_l_s * 0.1;
}

double leak_rate_std_cc_per_year_to_pa_m3_s(double sccy) {
  return sccy * 5.35e-11;
}

/* === Legitimate Detector Physics (distinct knowledge points) === */

/* Shot noise limit: sigma_I = sqrt(2*q*I*B) */
double shot_noise_current(double signal_current, double bandwidth) {
  double q = 1.602176634e-19;
  if (signal_current < 0.0) return 0.0;
  return sqrt(2.0 * q * signal_current * bandwidth);
}

/* Johnson-Nyquist noise: V_rms = sqrt(4*kB*T*R*B) */
double johnson_noise_voltage(double temperature, double resistance, double bandwidth) {
  double kB = 1.380649e-23;
  if (temperature <= 0.0 || resistance <= 0.0) return 0.0;
  return sqrt(4.0 * kB * temperature * resistance * bandwidth);
}

/* 1/f flicker noise power spectral density */
double flicker_noise_psd(double frequency, double corner_frequency, double white_noise_level, double exponent) {
  if (frequency <= 0.0) return white_noise_level;
  return white_noise_level * pow(corner_frequency / frequency, exponent);
}

/* Signal-to-noise ratio for leak detection */
double leak_detection_snr(double leak_signal, double total_noise_rms) {
  if (total_noise_rms <= 0.0) return 1e10;
  return leak_signal / total_noise_rms;
}

/* Probability of detection vs false alarm (ROC curve point) */
double detection_probability(double snr, double threshold_sigma) {
  return 0.5 * (1.0 + erf((snr - threshold_sigma) / sqrt(2.0)));
}

/* False alarm rate from threshold */
double false_alarm_rate(double threshold, double noise_rms, double bandwidth) {
  if (noise_rms <= 0.0) return 0.0;
  return bandwidth * exp(-threshold * threshold / (2.0 * noise_rms * noise_rms));
}

/* NEP (Noise Equivalent Power) for IR gas detection */
double noise_equivalent_power(double detectivity_D_star, double detector_area, double bandwidth) {
  if (detectivity_D_star <= 0.0) return 1e10;
  return sqrt(detector_area * bandwidth) / detectivity_D_star;
}

/* Minimum resolvable temperature difference for thermal imaging */
double mrtd(double NETD, double spatial_frequency, double mtf) {
  if (mtf <= 0.0) return 1e10;
  return NETD / mtf;
}

/* Helium arrival time at detector (convective delay) */
double helium_arrival_time(double distance, double flow_velocity, double diffusion_coefficient) {
  double t_conv = (flow_velocity > 0.0) ? distance / flow_velocity : 1e10;
  double t_diff = (diffusion_coefficient > 0.0) ? distance * distance / (2.0 * diffusion_coefficient) : 1e10;
  return 1.0 / (1.0/t_conv + 1.0/t_diff);
}

/* Helium dispersion in test volume (Gaussian plume model) */
double helium_concentration_at_point(double source_rate, double x, double y, double z, double wind_speed, double D_y, double D_z) {
  if (wind_speed <= 0.0 || x <= 0.0) return 0.0;
  double sigma_y = sqrt(2.0 * D_y * x / wind_speed);
  double sigma_z = sqrt(2.0 * D_z * x / wind_speed);
  if (sigma_y <= 0.0 || sigma_z <= 0.0) return 0.0;
  return source_rate / (2.0 * M_PI * wind_speed * sigma_y * sigma_z) * exp(-y*y/(2.0*sigma_y*sigma_y) - z*z/(2.0*sigma_z*sigma_z));
}

/* Tracer gas dilution factor in large volume */
double tracer_dilution_factor(double injection_rate, double ventilation_rate, double time) {
  if (ventilation_rate <= 0.0) return 1.0;
  return (injection_rate / ventilation_rate) * (1.0 - exp(-ventilation_rate * time));
}

/* Counter-flow sniffer probe efficiency */
double counter_flow_sniffer_efficiency(double sampling_velocity, double leak_jet_velocity, double probe_diameter) {
  double velocity_ratio = sampling_velocity / (leak_jet_velocity + 1e-6);
  if (velocity_ratio > 10.0) return 1.0;
  return 1.0 - exp(-velocity_ratio);
}

/* === Additional Legitimate Detection Physics === */

/* Leak rate from mass loss (gravimetric method) */
/* Vacuum decay method: leak rate from dP/dt with temperature correction */
/* Cross-correlation leak location (2-sensor method) */
/* Zero-drift compensation for pressure transducers */
/* Thermal transpiration correction (Knudsen effect between hot/cold regions) */
/* Pump speed measurement (rate-of-rise method) */
/* Throughput method for pump speed: S = Q / P */
/* Two-gauge pump speed measurement (Fisher-Mommsen) */
/* Outgassing rate from rate-of-rise after isolation */
/* Sieverts law: H2 permeation through metal */
/* Water outgassing from chamber walls (power law decay) */
/* Effective pumping speed of multiple parallel pumps */