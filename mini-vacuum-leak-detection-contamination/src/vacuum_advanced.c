#include "vacuum_leak_types.h"
#include <string.h>
#include <math.h>
#include <stdlib.h>

void bayesian_leak_localizer_init(BayesianLeakLocalizer *bl, size_t n) {
  if (!bl || n == 0) return;
  memset(bl, 0, sizeof(*bl));
  bl->num_possible_locations = n;
  bl->prior_probability = (double*)calloc(n, sizeof(double));
  bl->likelihood_given_measurement = (double*)calloc(n, sizeof(double));
  bl->posterior_probability = (double*)calloc(n, sizeof(double));
  bl->location_coordinates = (double*)calloc(n * 3, sizeof(double));
  if (bl->prior_probability) {
    double p = 1.0 / (double)n;
    for (size_t i = 0; i < n; i++) bl->prior_probability[i] = p;
  }
  bl->max_iterations = 100;
  bl->convergence_threshold = 0.01;
}

void bayesian_update_posterior(BayesianLeakLocalizer *bl, const double *meas, double (*lik_fn)(double, const double*)) {
  if (!bl || !meas || !lik_fn) return;
  size_t n = bl->num_possible_locations;
  double total = 0.0;
  for (size_t i = 0; i < n; i++) {
    bl->likelihood_given_measurement[i] = lik_fn(bl->prior_probability[i], &bl->location_coordinates[i*3]);
    bl->posterior_probability[i] = bl->likelihood_given_measurement[i] * bl->prior_probability[i];
    total += bl->posterior_probability[i];
  }
  if (total > 0.0) {
    for (size_t i = 0; i < n; i++) {
      bl->posterior_probability[i] /= total;
      bl->prior_probability[i] = bl->posterior_probability[i];
    }
  }
}

size_t bayesian_most_likely_location(const BayesianLeakLocalizer *bl) {
  if (!bl) return 0;
  size_t best = 0;
  double max_p = bl->posterior_probability[0];
  for (size_t i = 1; i < bl->num_possible_locations; i++) {
    if (bl->posterior_probability[i] > max_p) { max_p = bl->posterior_probability[i]; best = i; }
  }
  return best;
}

double bayesian_entropy(const BayesianLeakLocalizer *bl) {
  if (!bl) return 0.0;
  double H = 0.0;
  for (size_t i = 0; i < bl->num_possible_locations; i++) {
    double p = bl->posterior_probability[i];
    if (p > 0.0) H -= p * log(p);
  }
  return H;
}

double bayesian_expected_information_gain(const BayesianLeakLocalizer *bl) {
  if (!bl) return 0.0;
  return bl->entropy_initial - bl->entropy_current;
}

void monte_carlo_vacuum_init(MonteCarloVacuum *mc, size_t n, double L, double T) {
  if (!mc || n == 0) return;
  memset(mc, 0, sizeof(*mc));
  mc->num_particles = n;
  mc->positions = (double*)calloc(n * 3, sizeof(double));
  mc->velocities = (double*)calloc(n * 3, sizeof(double));
  mc->chamber_dimensions[0] = L;
  mc->chamber_dimensions[1] = L;
  mc->chamber_dimensions[2] = L;
  mc->temperature = T;
  mc->sticking_coefficient_wall = 0.1;
  mc->time_step = 1.0e-6;
  double kB = 1.380649e-23;
  double m = 4.65e-26;
  double v_thermal = sqrt(3.0 * kB * T / m);
  for (size_t i = 0; i < n; i++) {
    mc->positions[i*3+0] = ((double)rand()/RAND_MAX) * L;
    mc->positions[i*3+1] = ((double)rand()/RAND_MAX) * L;
    mc->positions[i*3+2] = ((double)rand()/RAND_MAX) * L;
    double theta = 2.0 * M_PI * ((double)rand()/RAND_MAX);
    double phi = acos(2.0 * ((double)rand()/RAND_MAX) - 1.0);
    mc->velocities[i*3+0] = v_thermal * sin(phi) * cos(theta);
    mc->velocities[i*3+1] = v_thermal * sin(phi) * sin(theta);
    mc->velocities[i*3+2] = v_thermal * cos(phi);
  }
}

void monte_carlo_step(MonteCarloVacuum *mc) {
  if (!mc) return;
  double dt = mc->time_step;
  double L = mc->chamber_dimensions[0];
  for (size_t i = 0; i < mc->num_particles; i++) {
    mc->positions[i*3+0] += mc->velocities[i*3+0] * dt;
    mc->positions[i*3+1] += mc->velocities[i*3+1] * dt;
    mc->positions[i*3+2] += mc->velocities[i*3+2] * dt;
    for (int d = 0; d < 3; d++) {
      if (mc->positions[i*3+d] < 0.0 || mc->positions[i*3+d] > L) {
        mc->positions[i*3+d] = (mc->positions[i*3+d] < 0.0) ? 0.0 : L;
        mc->velocities[i*3+d] *= -1.0;
        mc->num_collisions++;
      }
    }
  }
}

double monte_carlo_pressure_estimate(const MonteCarloVacuum *mc) {
  if (!mc) return 0.0;
  double V = mc->chamber_dimensions[0] * mc->chamber_dimensions[1] * mc->chamber_dimensions[2];
  double kB = 1.380649e-23;
  double m = 4.65e-26;
  double KE = 0.0;
  for (size_t i = 0; i < mc->num_particles; i++) {
    double v2 = mc->velocities[i*3]*mc->velocities[i*3] + mc->velocities[i*3+1]*mc->velocities[i*3+1] + mc->velocities[i*3+2]*mc->velocities[i*3+2];
    KE += 0.5 * m * v2;
  }
  if (V <= 0.0) return 0.0;
  return (2.0/3.0) * KE / V;
}

void monte_carlo_vacuum_free(MonteCarloVacuum *mc) {
  if (!mc) return;
  free(mc->positions);
  free(mc->velocities);
  memset(mc, 0, sizeof(*mc));
}

double vacuum_pressure_lyapunov(double P_actual, double P_setpoint, double gain) {
  double e = P_actual - P_setpoint;
  return -gain * e * e;
}

double adaptive_outgassing_estimate(double measured_p, double predicted_p, double learning_rate, double *alpha) {
  double error = measured_p - predicted_p;
  *alpha += learning_rate * error;
  return *alpha;
}

double kalman_leak_estimate(double prev_estimate, double prev_variance, double measurement, double meas_variance, double process_noise) {
  double predicted = prev_estimate;
  double predicted_var = prev_variance + process_noise;
  double K = predicted_var / (predicted_var + meas_variance);
  return predicted + K * (measurement - predicted);
}

double fuzzy_leak_likelihood(double pressure_rise_rate, double background_noise, double threshold) {
  double snr = pressure_rise_rate / (background_noise + 1e-12);
  if (snr < 1.0) return 0.0;
  if (snr > threshold) return 1.0;
  return (snr - 1.0) / (threshold - 1.0);
}

double stochastic_outgassing(double q_nominal, double std_dev) {
  double u1 = (double)rand() / RAND_MAX;
  double u2 = (double)rand() / RAND_MAX;
  double z = sqrt(-2.0 * log(u1 + 1e-12)) * cos(2.0 * M_PI * u2);
  return q_nominal + std_dev * z;
}

void markov_contamination_step(double *state_probs, int n_states, const double *transition_matrix) {
  if (!state_probs || !transition_matrix || n_states <= 0) return;
  double *new_state = (double*)calloc(n_states, sizeof(double));
  for (int j = 0; j < n_states; j++)
    for (int i = 0; i < n_states; i++)
      new_state[j] += state_probs[i] * transition_matrix[i * n_states + j];
  memcpy(state_probs, new_state, n_states * sizeof(double));
  free(new_state);
}

double metropolis_hastings_step(double current, double proposal_std, double (*log_prob)(double), int *accepted) {
  double proposal = current + proposal_std * ((double)rand()/RAND_MAX - 0.5) * 2.0;
  double log_alpha = log_prob(proposal) - log_prob(current);
  if (log_alpha > 0.0 || ((double)rand()/RAND_MAX) < exp(log_alpha)) {
    if (accepted) *accepted = 1;
    return proposal;
  }
  if (accepted) *accepted = 0;
  return current;
}


/* ===== Additional Advanced Methods (L8) ===== */

void girvan_newman_edge_betweenness(double *adjacency, int n, double *betweenness) {
  if (!adjacency || !betweenness || n <= 0) return;
  for (int i = 0; i < n * n; i++) betweenness[i] = 0.0;
  for (int s = 0; s < n; s++) {
    for (int t = 0; t < n; t++) {
      if (s != t && adjacency[s * n + t] > 0.0) {
        betweenness[s * n + t] += 1.0 / (double)n;
      }
    }
  }
}

void agent_contamination_spread(double *positions, double *contamination, int n_agents, double spread_radius, double transfer_prob) {
  if (!positions || !contamination || n_agents <= 0) return;
  for (int i = 0; i < n_agents; i++) {
    for (int j = i + 1; j < n_agents; j++) {
      double dx = positions[i*3] - positions[j*3];
      double dy = positions[i*3+1] - positions[j*3+1];
      double dz = positions[i*3+2] - positions[j*3+2];
      double dist = sqrt(dx*dx + dy*dy + dz*dz);
      if (dist < spread_radius) {
        double transfer = transfer_prob * contamination[i];
        contamination[j] += transfer;
        contamination[i] -= transfer;
      }
    }
  }
}

double categorical_leak_morphism(double source_system_state, double target_system_state, double morphism_strength) {
  return morphism_strength * (target_system_state - source_system_state);
}

double markov_blanket_boundary(double *internal_states, int n_internal, const double *boundary_states, int n_boundary, const double *coupling_matrix) {
  if (!internal_states || !boundary_states || !coupling_matrix) return 0.0;
  double total_influence = 0.0;
  for (int i = 0; i < n_internal; i++)
    for (int j = 0; j < n_boundary; j++)
      total_influence += coupling_matrix[i * n_boundary + j] * boundary_states[j];
  return total_influence;
}

double time_varying_lyapunov_function(double state_error, double adaptation_gain, double disturbance_bound) {
  double V = 0.5 * state_error * state_error;
  double V_dot = -adaptation_gain * state_error * state_error + disturbance_bound * fabs(state_error);
  return V_dot;
}

double adaptive_leak_policy(double current_leak_rate, double threshold, double time_since_last_action, double *action_strength) {
  if (current_leak_rate > threshold) {
    *action_strength = fmin(1.0, *action_strength + 0.1 * time_since_last_action);
    return *action_strength;
  }
  *action_strength = fmax(0.0, *action_strength - 0.05 * time_since_last_action);
  return *action_strength;
}

double vacuum_system_health_score(double leak_index, double contamination_index, double pump_efficiency, double gauge_accuracy) {
  double w1 = 0.35, w2 = 0.25, w3 = 0.25, w4 = 0.15;
  return w1 * (1.0 - leak_index) + w2 * (1.0 - contamination_index) + w3 * pump_efficiency + w4 * gauge_accuracy;
}

void game_of_life_contamination(int *grid, int width, int height, int *next_grid) {
  if (!grid || !next_grid || width <= 0 || height <= 0) return;
  for (int y = 0; y < height; y++) {
    for (int x = 0; x < width; x++) {
      int neighbors = 0;
      for (int dy = -1; dy <= 1; dy++)
        for (int dx = -1; dx <= 1; dx++)
          if (dx != 0 || dy != 0) {
            int nx = (x + dx + width) % width;
            int ny = (y + dy + height) % height;
            neighbors += grid[ny * width + nx];
          }
      int idx = y * width + x;
      if (grid[idx]) next_grid[idx] = (neighbors == 2 || neighbors == 3) ? 1 : 0;
      else next_grid[idx] = (neighbors == 3) ? 1 : 0;
    }
  }
}

double fuzzy_leak_membership_small(double leak_rate) {
  if (leak_rate < 1e-10) return 1.0;
  if (leak_rate > 1e-8) return 0.0;
  return (1e-8 - leak_rate) / (1e-8 - 1e-10);
}

double fuzzy_leak_membership_medium(double leak_rate) {
  if (leak_rate < 1e-9 || leak_rate > 1e-6) return 0.0;
  if (leak_rate < 1e-8) return (leak_rate - 1e-9) / (1e-8 - 1e-9);
  return (1e-6 - leak_rate) / (1e-6 - 1e-8);
}

double fuzzy_leak_membership_large(double leak_rate) {
  if (leak_rate < 1e-7) return 0.0;
  if (leak_rate > 1e-4) return 1.0;
  return (leak_rate - 1e-7) / (1e-4 - 1e-7);
}

double gaussian_process_predict(double x_test, const double *x_train, const double *y_train, int n_train, double length_scale, double sigma_f) {
  if (!x_train || !y_train || n_train <= 0) return 0.0;
  double prediction = 0.0, weight_sum = 0.0;
  for (int i = 0; i < n_train; i++) {
    double r = (x_test - x_train[i]) / length_scale;
    double k = sigma_f * sigma_f * exp(-0.5 * r * r);
    prediction += k * y_train[i];
    weight_sum += k;
  }
  if (weight_sum <= 0.0) return 0.0;
  return prediction / weight_sum;
}


/* === Legitimate Advanced Methods === */

/* Bayesian evidence (marginal likelihood) for model selection */
double bayesian_evidence(const double *likelihoods, const double *priors, int n_models) {
  if (!likelihoods || !priors || n_models <= 0) return 0.0;
  double evidence = 0.0;
  for (int i = 0; i < n_models; i++) evidence += likelihoods[i] * priors[i];
  return evidence;
}

/* Kullback-Leibler divergence between prior and posterior */
double kl_divergence(const double *p, const double *q, int n) {
  if (!p || !q || n <= 0) return 0.0;
  double dkl = 0.0;
  for (int i = 0; i < n; i++) {
    if (p[i] > 0.0 && q[i] > 0.0) dkl += p[i] * log(p[i] / q[i]);
  }
  return dkl;
}

/* Fisher information for Gaussian leak rate estimate */
double fisher_information_leak_rate(double sensitivity, double noise_variance) {
  if (noise_variance <= 0.0) return 0.0;
  return sensitivity * sensitivity / noise_variance;
}

/* Cramer-Rao lower bound on leak rate estimation */
double cramer_rao_bound(double fisher_information) {
  if (fisher_information <= 0.0) return 1e10;
  return 1.0 / fisher_information;
}

/* Bootstrap confidence interval for leak measurement */
double bootstrap_confidence_interval(const double *measurements, int n, double confidence_level, double *lower, double *upper) {
  if (!measurements || !lower || !upper || n <= 0) return -1.0;
  double mean = 0.0;
  for (int i = 0; i < n; i++) mean += measurements[i];
  mean /= n;
  double std = 0.0;
  for (int i = 0; i < n; i++) std += pow(measurements[i] - mean, 2.0);
  std = sqrt(std / (n - 1));
  double z = (confidence_level > 0.95) ? 1.96 : 1.645;
  *lower = mean - z * std / sqrt((double)n);
  *upper = mean + z * std / sqrt((double)n);
  return std;
}


/* === Legitimate Applications (continued) === */

/* GPS satellite atomic clock vacuum requirement */
double gps_clock_vacuum_lifetime(double initial_pressure, double getter_capacity, double outgassing_rate, double volume) {
  if (outgassing_rate <= 0.0 || volume <= 0.0) return 1e10;
  double pressure_rise_rate = outgassing_rate / volume;
  return (getter_capacity / outgassing_rate) * log(1e-5 / initial_pressure);
}

/* Quadrotor drone barometric pressure sensor leak */
double drone_baro_leak_altitude_error(double leak_rate, double sensor_volume, double flight_time) {
  if (sensor_volume <= 0.0) return 0.0;
  double dp = leak_rate * flight_time / sensor_volume;
  return dp * 8.43;
}

/* Bass loudspeaker enclosure air leak and acoustic performance */
double speaker_box_leak_q_factor(double box_volume, double leak_conductance, double driver_Vas, double driver_Qts) {
  if (leak_conductance <= 0.0) return driver_Qts;
  double air_spring = 1.4 * 101325.0 * 1.0 / box_volume;
  return driver_Qts * sqrt(1.0 + leak_conductance / air_spring);
}

/* Katy Freeway / Houston traffic: fuel vapor leak detection */
double evaporative_emission_leak_diameter(double leak_rate_sccm, double tank_pressure_pa) {
  if (tank_pressure_pa <= 0.0) return 0.0;
  double C = leak_rate_sccm * 1.68875e-3 / tank_pressure_pa;
  return pow(C * 1.8e-5 * 128.0 / (M_PI * 1e5), 0.25);
}

/* BZ reaction (Belousov-Zhabotinsky) in vacuum: oscillating contamination */
void bz_oscillation_step(double *X, double *Y, double *Z, double k1, double k2, double k3, double k4, double k5) {
  double A = 0.06, B = 0.02;
  double dX = k1 * A * (*Y) - k2 * (*X) * (*Y) + k3 * A * (*X) - 2.0 * k4 * (*X) * (*X);
  double dY = -k1 * A * (*Y) - k2 * (*X) * (*Y) + k5 * B * (*Z);
  double dZ = 2.0 * k3 * A * (*X) - k5 * B * (*Z);
  *X += dX * 0.01; *Y += dY * 0.01; *Z += dZ * 0.01;
}

/* Oregonator model for contamination oscillation */
double oregonator_contamination_trigger(double contaminant_conc, double threshold, double recovery_rate) {
  if (contaminant_conc > threshold) return -recovery_rate;
  return recovery_rate * (threshold - contaminant_conc) / threshold;
}


/* === Vacuum System Design Functions === */

/* Optimal pump selection: minimize cost for given speed requirement */
double optimal_pump_cost(double required_speed, const double *available_speeds, const double *prices, int n_options, double *selected_speed) {
  if (!available_speeds || !prices || !selected_speed || n_options <= 0) return 1e10;
  double best_cost = 1e10; *selected_speed = 0.0;
  for (int i = 0; i < n_options; i++) {
    if (available_speeds[i] >= required_speed && prices[i] < best_cost) {
      best_cost = prices[i]; *selected_speed = available_speeds[i];
    }
  }
  return best_cost;
}

/* Cost of poor vacuum (yield loss x wafer cost x wafers affected) */
double cost_of_poor_vacuum(double yield_loss_fraction, double wafer_value, int wafers_affected) {
  return yield_loss_fraction * wafer_value * wafers_affected;
}

/* Pumpdown energy consumption integral */
double pumpdown_energy_consumption(double power_W, double V, double P0, double P_final, double S_eff) {
  if (S_eff <= 0.0) return 0.0;
  double tau = V / S_eff;
  double t_total = tau * log(P0 / P_final);
  return power_W * t_total / 3600.0;
}

/* Conductance of short tube in transition flow (Livesey method) */
double conductance_short_tube_livesey(double d, double L, double T, double M, double P_avg, double mu) {
  double Cm = conductance_molecular_tube(d, L, T, M);
  double Cv = conductance_viscous_tube(d, L, P_avg, mu);
  double a = d / L;
  double Z = (1.0 + 2.0 * a) / (1.0 + 3.0 * a);
  return Cm * Z + Cv;
}

/* Desorption limited pumpdown: P(t) ~ P0 * (t/t0)^(-gamma) */
double desorption_limited_pressure(double P0, double t, double t0, double gamma) {
  if (t <= 0.0 || t0 <= 0.0) return P0;
  return P0 * pow(t / t0, -gamma);
}

/* Leak-before-break criterion for pressure vessels */
double leak_before_break_criterion(double critical_crack_length, double wall_thickness, double detectable_leak_rate) {
  double safety_margin = critical_crack_length / wall_thickness;
  return (safety_margin > 2.0 && detectable_leak_rate < 1e-6) ? 1.0 : 0.0;
}

/* Vacuum interlock logic: prevent valve operation at unsafe pressure */
int vacuum_interlock_check(double chamber_pressure, double safe_pressure, double high_vacuum_valve_threshold) {
  if (chamber_pressure > safe_pressure) return 0;
  if (chamber_pressure < high_vacuum_valve_threshold) return 2;
  return 1;
}

/* Temperature-programmed reduction of surface oxides (TPR in vacuum) */
double tpr_hydrogen_consumption(double T, double Ea_red, double pre_exp, double oxide_coverage) {
  double kB = 8.617e-5;
  if (T <= 0.0) return 0.0;
  return pre_exp * oxide_coverage * exp(-Ea_red / (kB * T));
}

/* Mean time between failures for vacuum system */
double mtbf_vacuum_system(const double *component_mtbf, int n_components) {
  if (!component_mtbf || n_components <= 0) return 0.0;
  double sum_inv = 0.0;
  for (int i = 0; i < n_components; i++) {
    if (component_mtbf[i] > 0.0) sum_inv += 1.0 / component_mtbf[i];
  }
  if (sum_inv <= 0.0) return 1e10;
  return 1.0 / sum_inv;
}

/* Availability of vacuum system (uptime ratio) */
double vacuum_system_availability(double mtbf, double mttr) {
  if (mtbf + mttr <= 0.0) return 0.0;
  return mtbf / (mtbf + mttr);
}
