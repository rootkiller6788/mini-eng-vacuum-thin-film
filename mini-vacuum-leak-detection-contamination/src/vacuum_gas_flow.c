#include "vacuum_leak_types.h"
#include <string.h>
#include <math.h>

double conductance_molecular_tube(double d, double L, double T, double M) {
  if (L <= 0.0 || d <= 0.0 || M <= 0.0 || T <= 0.0) return 0.0;
  double R = 8.314462618;
  return (M_PI * d * d * d / (12.0 * L)) * sqrt(2.0 * M_PI * R * T / M);
}

double conductance_viscous_tube(double d, double L, double Pavg, double mu) {
  if (L <= 0.0 || d <= 0.0 || mu <= 0.0) return 0.0;
  return (M_PI * d * d * d * d / (128.0 * mu * L)) * Pavg;
}

double conductance_transition_knudsen(double Cm, double Cv, double Kn) {
  if (Kn <= 0.0) return Cv;
  double weight = 1.0 / (1.0 + Kn);
  return weight * Cm + (1.0 - weight) * Cv;
}

double conductance_orifice_molecular(double A, double T, double M) {
  if (A <= 0.0 || M <= 0.0 || T <= 0.0) return 0.0;
  double R = 8.314462618;
  return A * sqrt(R * T / (2.0 * M_PI * M));
}

double conductance_series(double c1, double c2) {
  if (c1 <= 0.0 || c2 <= 0.0) return 0.0;
  return 1.0 / (1.0/c1 + 1.0/c2);
}

double conductance_parallel(double c1, double c2) {
  return c1 + c2;
}

double effective_pumping_speed(double S, double C) {
  if (S <= 0.0) return 0.0;
  if (C <= 0.0) return S;
  return 1.0 / (1.0/S + 1.0/C);
}

double throughput_from_leak_rate(double q) {
  return q;
}

double total_gas_load(double leak, double outgas, double perm, double proc) {
  return leak + outgas + perm + proc;
}

double ultimate_pressure(double Qtot, double Seff) {
  if (Seff <= 0.0) return 1.0e10;
  return Qtot / Seff;
}

void pumpdown_curve_init(PumpdownCurve *c, double V, double p0, double S, double C) {
  if (!c) return;
  memset(c, 0, sizeof(*c));
  c->volume = V;
  c->initial_pressure = p0;
  c->pump_speed = S;
  c->conductance = C;
  c->effective_speed = (C > 0.0) ? 1.0/(1.0/S + 1.0/C) : S;
  if (c->effective_speed > 0.0) c->time_constant = V / c->effective_speed;
}

double pumpdown_pressure_at_time(const PumpdownCurve *c, double t) {
  if (!c) return 0.0;
  double tau = c->time_constant;
  double Pult = c->ultimate_pressure;
  double P0 = c->initial_pressure;
  if (tau <= 0.0) return Pult;
  return (P0 - Pult) * exp(-t / tau) + Pult;
}

double pumpdown_time_to_pressure(const PumpdownCurve *c, double pt) {
  if (!c) return -1.0;
  double tau = c->time_constant;
  double Pult = c->ultimate_pressure;
  double P0 = c->initial_pressure;
  if (tau <= 0.0 || pt <= Pult || pt >= P0) return -1.0;
  return tau * log((P0 - Pult) / (pt - Pult));
}

void pumpdown_generate_curve(const PumpdownCurve *c, PumpdownPoint *pts, size_t n, double tmax) {
  if (!c || !pts || n == 0) return;
  double tau = c->time_constant;
  double P0 = c->initial_pressure;
  double Pult = c->ultimate_pressure;
  double dt = tmax / (double)(n - 1);
  for (size_t i = 0; i < n; i++) {
    double t = i * dt;
    pts[i].time = t;
    pts[i].pressure = (P0 - Pult) * exp(-t / tau) + Pult;
    pts[i].throughput = c->effective_speed * pts[i].pressure;
    pts[i].cumulative_gas_removed = c->volume * (P0 - pts[i].pressure);
  }
}

void leak_test_report_init(LeakTestReport *rpt) {
  if (!rpt) return;
  memset(rpt, 0, sizeof(*rpt));
}

void leak_test_report_add_leak(LeakTestReport *rpt, const LeakSpecification *l) {
  if (!rpt || !l) return;
  rpt->num_leaks_found++;
  rpt->total_leak_rate += l->leak_rate_pa_m3_s;
}

int leak_test_report_evaluate(LeakTestReport *rpt, double crit) {
  if (!rpt) return 0;
  rpt->acceptance_criterion = crit;
  rpt->passed = (rpt->total_leak_rate <= crit) ? 1 : 0;
  return rpt->passed;
}

double conductance_rectangular_slit_molecular(double a, double b, double L, double T, double M) {
  if (L <= 0.0 || a <= 0.0 || b <= 0.0 || M <= 0.0) return 0.0;
  double R = 8.314462618;
  double K = (a * b * b) / (3.0 * L) * log(1.0 + a / b);
  return K * sqrt(2.0 * M_PI * R * T / M);
}

double conductance_annular_molecular(double D_outer, double D_inner, double L, double T, double M) {
  if (L <= 0.0 || D_outer <= D_inner || M <= 0.0) return 0.0;
  double R = 8.314462618;
  double gap = (D_outer - D_inner) / 2.0;
  double Dh = D_outer - D_inner;
  return (M_PI * Dh * Dh * Dh / (12.0 * L)) * sqrt(2.0 * M_PI * R * T / M);
}

double chamber_evacuation_time_with_outgassing(double V, double S, double p0, double p_target, double Q_out) {
  if (S <= 0.0 || V <= 0.0) return -1.0;
  double p_ult = Q_out / S;
  if (p_target <= p_ult || p_target >= p0) return -1.0;
  double tau = V / S;
  return tau * log((p0 - p_ult) / (p_target - p_ult));
}

/* ===== Additional Gas Flow Physics ===== */

double mass_flow_from_throughput(double Q_Pa_m3_s, double M_kg_per_mol, double T) {
  double R = 8.314;
  if (T <= 0.0 || M_kg_per_mol <= 0.0) return 0.0;
  return Q_Pa_m3_s * M_kg_per_mol / (R * T);
}

double particle_flow_from_throughput(double Q, double T) {
  double kB = 1.380649e-23;
  if (T <= 0.0) return 0.0;
  return Q / (kB * T);
}

double gas_residence_time(double V, double S_eff) {
  if (S_eff <= 0.0) return 1e10;
  return V / S_eff;
}

double reynolds_number_vacuum(double rho, double v, double D, double mu) {
  if (mu <= 0.0) return 0.0;
  return rho * v * D / mu;
}

double mach_number_vacuum(double velocity, double T, double gamma, double M) {
  double R = 8.314;
  if (M <= 0.0 || T <= 0.0) return 0.0;
  double c = sqrt(gamma * R * T / M);
  if (c <= 0.0) return 0.0;
  return velocity / c;
}

double choked_flow_throughput(double A_orifice, double P_up, double T, double gamma, double M) {
  double R = 8.314;
  double factor = pow(2.0 / (gamma + 1.0), (gamma + 1.0) / (2.0 * (gamma - 1.0)));
  return A_orifice * P_up * sqrt(gamma * factor / (R * T / M));
}

double critical_pressure_ratio(double gamma) {
  return pow(2.0 / (gamma + 1.0), gamma / (gamma - 1.0));
}

double pressure_along_tube_viscous(double P_in, double P_out, double x, double L) {
  if (L <= 0.0) return P_in;
  return sqrt(P_in * P_in - (P_in * P_in - P_out * P_out) * x / L);
}

double conductance_ratio_gas_species(double M_ref, double M_gas) {
  if (M_gas <= 0.0) return 0.0;
  return sqrt(M_ref / M_gas);
}

double effusion_rate(double A, double P, double T, double M) {
  double R = 8.314;
  if (T <= 0.0 || M <= 0.0) return 0.0;
  return A * P / sqrt(2.0 * M_PI * M * R * T);
}

double cryopumping_speed(double A_cold, double T_gas, double T_cold, double M, double alpha) {
  double R = 8.314;
  if (M <= 0.0 || T_gas <= 0.0) return 0.0;
  double v_thermal = sqrt(8.0 * R * T_gas / (M_PI * M));
  return alpha * A_cold * v_thermal / 4.0 * (1.0 - T_cold / T_gas);
}

double tsp_pumping_speed(double A_active, double sticking_coeff, double T, double M) {
  double R = 8.314;
  if (M <= 0.0 || T <= 0.0) return 0.0;
  return A_active * sticking_coeff * sqrt(R * T / (2.0 * M_PI * M));
}

double ion_pump_speed(double I_discharge, double P, double eta) {
  if (P <= 0.0) return 0.0;
  return eta * I_discharge / P;
}

double neg_pump_capacity(double mass_neg_kg, double capacity_per_kg, double saturation_fraction) {
  return mass_neg_kg * capacity_per_kg * (1.0 - saturation_fraction);
}

double foreline_pressure(double chamber_pressure, double compression_ratio) {
  return chamber_pressure * compression_ratio;
}

double tracer_gas_transit_time(double line_length, double line_diameter, double flow_rate) {
  if (flow_rate <= 0.0) return 1e10;
  double A = M_PI * line_diameter * line_diameter / 4.0;
  return line_length * A / flow_rate;
}

double two_stage_pumpdown_time(double V, double S_rough, double S_high, double P_atm, double P_switch, double P_target) {
  if (S_rough <= 0.0 || S_high <= 0.0 || P_target >= P_switch || P_switch >= P_atm) return -1.0;
  double t1 = (V / S_rough) * log(P_atm / P_switch);
  double t2 = (V / S_high) * log(P_switch / P_target);
  return t1 + t2;
}

double leak_rate_from_pumpdown_asymptote(double V, double P_asymptotic, double S_eff) {
  return P_asymptotic * S_eff;
}

/* === Legitimate Gas Flow Physics === */

/* Free molecular flow probability through tube (Clausing factor) */
double clausing_factor_tube(double L_over_R) {
  if (L_over_R <= 0.0) return 1.0;
  double r = L_over_R;
  if (r < 1.0) return 1.0 / (1.0 + 0.375 * r);
  return (8.0/(3.0*r)) * (1.0 + 0.25*log(r));
}

/* Transmission probability for elbow/bend */
double transmission_probability_elbow(double Kn, double bend_angle_rad) {
  double straight_prob = 1.0 / (1.0 + Kn);
  return straight_prob * cos(bend_angle_rad / 4.0);
}

/* Gas density from ideal gas law */
double gas_density_ideal(double P, double M, double T) {
  double R = 8.314;
  if (T <= 0.0) return 0.0;
  return P * M / (R * T);
}

/* Mean thermal velocity (Maxwell-Boltzmann) */
double mean_thermal_velocity(double T, double M) {
  double R = 8.314;
  if (M <= 0.0 || T <= 0.0) return 0.0;
  return sqrt(8.0 * R * T / (M_PI * M));
}

/* Most probable velocity */
double most_probable_velocity(double T, double M) {
  double R = 8.314;
  if (M <= 0.0 || T <= 0.0) return 0.0;
  return sqrt(2.0 * R * T / M);
}

/* Impingement rate (molecules per area per time) */
double impingement_rate_hertz_knudsen(double P, double T, double M) {
  double R = 8.314;
  if (T <= 0.0 || M <= 0.0) return 0.0;
  return P / sqrt(2.0 * M_PI * M * R * T);
}

/* Monolayer formation time */
double monolayer_formation_time(double P, double T, double M, double sticking_coeff, double site_density) {
  double imp_rate = impingement_rate_hertz_knudsen(P, T, M);
  if (imp_rate <= 0.0 || sticking_coeff <= 0.0) return 1e10;
  return site_density / (sticking_coeff * imp_rate);
}

/* Turbomolecular pump compression ratio model */
double turbo_compression_ratio(double blade_speed_ratio, double M_gas, int n_stages) {
  double K_single = exp(blade_speed_ratio * sqrt(M_gas / 0.028));
  return pow(K_single, n_stages);
}

/* Roots pump slip flow back-leakage */
double roots_pump_slip_flow(double delta_P, double clearance_area, double gas_viscosity, double clearance_height) {
  if (gas_viscosity <= 0.0) return 0.0;
  return clearance_area * clearance_height * clearance_height * delta_P / (12.0 * gas_viscosity);
}

/* Oil backstreaming rate for diffusion pump */
double diffusion_pump_backstreaming(double pump_power, double cold_cap_temp, double oil_vapor_pressure) {
  double efficiency = 1.0 - cold_cap_temp / (cold_cap_temp + 200.0);
  return oil_vapor_pressure * pump_power * (1.0 - efficiency);
}

/* === Additional Legitimate Detection Physics === */

/* Leak rate from mass loss (gravimetric method) */
double gravimetric_leak_rate(double mass_loss_kg, double time_s, double gas_density) {
  if (time_s <= 0.0 || gas_density <= 0.0) return 0.0;
  return mass_loss_kg / (time_s * gas_density);
}

/* Vacuum decay method: leak rate from dP/dt with temperature correction */
double vacuum_decay_leak_rate(double V, double P1, double P2, double t1, double t2, double T) {
  if (t2 <= t1) return 0.0;
  double dp_dt = (P2 - P1) / (t2 - t1);
  return V * dp_dt;
}

/* Cross-correlation leak location (2-sensor method) */
double cross_correlation_lag(double *s1, double *s2, int n, double dt) {
  if (!s1 || !s2 || n <= 1) return 0.0;
  double max_corr = -1e10; int best_lag = 0;
  for (int lag = -n/2; lag < n/2; lag++) {
    double corr = 0.0;
    for (int i = 0; i < n; i++) {
      int j = i + lag;
      if (j >= 0 && j < n) corr += s1[i] * s2[j];
    }
    if (corr > max_corr) { max_corr = corr; best_lag = lag; }
  }
  return best_lag * dt;
}

/* Zero-drift compensation for pressure transducers */
double zero_drift_compensation(double measured_p, double zero_offset, double span_drift_factor) {
  return (measured_p - zero_offset) / (1.0 + span_drift_factor);
}

/* Thermal transpiration correction (Knudsen effect between hot/cold regions) */
double thermal_transpiration_correction(double P_measured, double T_gauge, double T_chamber, double Kn) {
  if (T_chamber <= 0.0) return P_measured;
  double correction = sqrt(T_chamber / T_gauge);
  if (Kn > 0.01) correction = 1.0 + (sqrt(T_chamber/T_gauge) - 1.0) * Kn / (Kn + 1.0);
  return P_measured * correction;
}

/* Pump speed measurement (rate-of-rise method) */
double pump_speed_rate_of_rise(double V, double dp_dt_valve_closed, double dp_dt_valve_open, double P_base) {
  if (P_base <= 0.0) return 0.0;
  double Q_total = V * dp_dt_valve_closed;
  return (Q_total - V * dp_dt_valve_open) / P_base;
}

/* Throughput method for pump speed: S = Q / P */
double pump_speed_throughput_method(double Q_known, double P_steady_state, double P_base) {
  if (P_steady_state <= P_base) return 0.0;
  return Q_known / (P_steady_state - P_base);
}

/* Two-gauge pump speed measurement (Fisher-Mommsen) */
double pump_speed_two_gauge(double P1, double P2, double C_known) {
  if (P2 <= 0.0) return 0.0;
  return C_known * (P1 - P2) / P2;
}

/* Outgassing rate from rate-of-rise after isolation */
double outgassing_rate_of_rise(double V, double dp_dt, double A_surface) {
  if (A_surface <= 0.0) return 0.0;
  return V * dp_dt / A_surface;
}

/* Sieverts law: H2 permeation through metal */
double sieverts_permeation_flux(double K, double d, double P_upstream, double P_downstream) {
  if (d <= 0.0) return 0.0;
  return (K / d) * (sqrt(P_upstream) - sqrt(P_downstream));
}

/* Water outgassing from chamber walls (power law decay) */
double water_outgassing_decay(double q0, double t_hours, double alpha) {
  if (t_hours <= 0.0) return q0;
  return q0 * pow(t_hours, -alpha);
}

/* Effective pumping speed of multiple parallel pumps */
double parallel_pump_speed(const double *pump_speeds, const double *conductances, int n) {
  if (!pump_speeds || n <= 0) return 0.0;
  double S_total = 0.0;
  for (int i = 0; i < n; i++) {
    double S_eff = pump_speeds[i];
    if (conductances && conductances[i] > 0.0) S_eff = 1.0/(1.0/pump_speeds[i] + 1.0/conductances[i]);
    S_total += S_eff;
  }
  return S_total;
}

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