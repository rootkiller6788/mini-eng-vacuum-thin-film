/**
 * @file vacuum_regimes.h
 * @brief Vacuum Regimes, Pump-Down, Outgassing, System Design Parameters
 *
 * Reference Textbooks:
 *   - O'Hanlon (2003) "A User's Guide to Vacuum Technology" Ch.3-6
 *   - Roth (1994) "Vacuum Technology" Ch.5-8
 *   - Hoffman, Singh, Thomas (1998) "Handbook of Vacuum Science and Technology"
 *
 * Key Equations:
 *   Pump-down:   p(t) = p₀ exp(-S_eff · t / V) + Q/S_eff
 *   Outgassing:  q(t) = q₁ t^{−α}  (α ≈ 1 for metals, α ≈ 0.5-0.7 for plastics)
 *   Base pressure: p_base = Q_total / S_eff
 *   Leak rate:    Q_leak = V Δp/Δt
 *
 * Vacuum Pressure Ranges:
 *   Low:       10⁵ – 10² Pa
 *   Medium:    10² – 10⁻¹ Pa
 *   High:      10⁻¹ – 10⁻⁵ Pa
 *   Ultra-High: 10⁻⁵ – 10⁻⁹ Pa
 *   Extreme-High: < 10⁻⁹ Pa
 *
 * Course Mapping:
 *   - MIT 2.005: Vacuum system engineering
 *   - Stanford ME 346A: Thin film vacuum requirements
 *   - 清华 真空技术: 真空系统设计
 *   - ETH 151-0111: Vacuum physics and technology
 */

#ifndef VACUUM_REGIMES_H
#define VACUUM_REGIMES_H

#include <stddef.h>

/* =========================================================================
 * Vacuum Pressure Boundary Constants
 * ========================================================================= */

#define VACUUM_PA_ATM         101325.0
#define VACUUM_PA_LOW          100.0
#define VACUUM_PA_MEDIUM       0.1
#define VACUUM_PA_HIGH         1.0e-5
#define VACUUM_PA_UHV          1.0e-9

/* Torr equivalents */
#define VACUUM_TORR_ATM        760.0
#define VACUUM_TORR_LOW        0.75
#define VACUUM_TORR_MEDIUM     7.5e-4
#define VACUUM_TORR_HIGH       7.5e-8
#define VACUUM_TORR_UHV        7.5e-12

/* MFP at boundaries for N2 @ 300K (approx) */
#define VACUUM_MFP_ATM_M       6.8e-8
#define VACUUM_MFP_LOW_M       6.8e-5
#define VACUUM_MFP_MEDIUM_M    0.068
#define VACUUM_MFP_HIGH_M      680.0
#define VACUUM_MFP_UHV_M       6.8e7

/* =========================================================================
 * Data Structures
 * ========================================================================= */

typedef struct {
    double pressure_Pa;
    double temperature_K;
    double volume_m3;
    double surface_area_m2;
    double pump_speed_m3_s;
    double outgassing_rate_Pa_m3_s_m2;
    double leak_rate_Pa_m3_s;
    double base_pressure_Pa;
    double pumpdown_time_s;
} VacuumSystem;

typedef struct {
    double time_s;
    double pressure_Pa;
    double dPdt_Pa_s;
    double gas_load_total_Pa_m3_s;
    double outgassing_load_Pa_m3_s;
    double effective_speed_m3_s;
    double mfp_N2_m;
    double knudsen_number;
} PumpdownPoint;

typedef struct {
    const char *name;
    double outgassing_rate_Pa_m3_s_m2;  /**< After 1 hour pumping [Pa·m³/(s·m²)] */
    double decay_exponent;              /**< α in q ∼ t^{-α} */
    double diffusion_coefficient_m2_s;  /**< D for H₂ in material */
    double permeability_Pa_m3_m_s_m2_Pa; /**< K */
} MaterialOutgassing;

/* =========================================================================
 * Unit Conversions — L1 Definitions
 * ========================================================================= */

double pa_to_torr(double pa);
double torr_to_pa(double torr);
double pa_to_mbar(double pa);
double mbar_to_pa(double mbar);
double pa_to_atm(double pa);
double atm_to_pa(double atm);

/* =========================================================================
 * Vacuum Regime Classification — L1, L3
 * ========================================================================= */

/**
 * @brief Classify pressure into vacuum regime
 *
 * @param pressure_Pa  Pressure [Pa]
 * @return 0=Low, 1=Medium, 2=High, 3=UHV, 4=XHV
 */
int vacuum_regime_index(double pressure_Pa);

const char *vacuum_regime_name(double pressure_Pa);

/**
 * @brief Typical pump type for given vacuum regime
 */
const char *typical_pump_type(double pressure_Pa);

/* =========================================================================
 * Pump-Down Kinetics — L4 Conservation, L5 Engineering Methods
 * ========================================================================= */

/**
 * @brief Pump-down pressure vs time (constant S_eff, no outgassing)
 *
 * p(t) = p₀ exp(-S_eff · t / V)
 *
 * @param p0_Pa         Initial pressure [Pa]
 * @param S_eff_m3_s    Effective pumping speed [m³/s]
 * @param volume_m3     Chamber volume [m³]
 * @param time_s        Time [s]
 * @return p(t) [Pa]
 *
 * Complexity: O(1)
 */
double pumpdown_pressure(double p0_Pa, double S_eff_m3_s,
                         double volume_m3, double time_s);

/**
 * @brief Pump-down with outgassing and leak load
 *
 * p(t) = p₀ exp(-S_eff · t / V) + Q_total/S_eff [1 - exp(-S_eff · t / V)]
 *
 * where Q_total = Q_outgas + Q_leak + Q_process
 *
 * @param p0_Pa, S_eff_m3_s, volume_m3, time_s, Q_total_Pa_m3_s
 * @return p(t) [Pa]
 */
double pumpdown_with_gasload(double p0_Pa, double S_eff_m3_s,
                             double volume_m3, double time_s,
                             double Q_total_Pa_m3_s);

/**
 * @brief Time to reach target pressure (no outgassing)
 *
 * t = (V/S_eff) · ln(p₀/p_target)
 *
 * @param p0_Pa, p_target_Pa, S_eff_m3_s, volume_m3
 * @return Pump-down time [s]
 */
double pumpdown_time(double p0_Pa, double p_target_Pa,
                     double S_eff_m3_s, double volume_m3);

/**
 * @brief Time to reach target pressure with gas load
 *
 * t = (V/S_eff) · ln((p₀ - Q/S)/(p_target - Q/S))
 *
 * @return Time [s], or -1 if p_target ≤ Q/S (unreachable)
 */
double pumpdown_time_with_load(double p0_Pa, double p_target_Pa,
                               double S_eff_m3_s, double volume_m3,
                               double Q_total_Pa_m3_s);

/**
 * @brief Base pressure (ultimate pressure) limited by gas load
 *
 * p_base = Q_total / S_eff
 *
 * @param Q_total_Pa_m3_s  Total gas load [Pa·m³/s]
 * @param S_eff_m3_s       Effective pumping speed [m³/s]
 * @return Base pressure [Pa]
 */
double base_pressure(double Q_total_Pa_m3_s, double S_eff_m3_s);

/* =========================================================================
 * Outgassing — L5 Engineering Methods, L6 Engineering Problems
 * ========================================================================= */

/**
 * @brief Outgassing rate vs time (power-law decay)
 *
 * q(t) = q₁ (t/t₁)^{−α}
 *
 * Typical: q₁ = outgassing after 1 hour, t₁ = 3600 s
 *
 * @param q1_Pa_m3_s_m2   Outgassing rate at t1 [Pa·m³/(s·m²)]
 * @param t1_s            Reference time [s] (typically 3600)
 * @param time_s          Current time [s]
 * @param alpha           Decay exponent (0.5-1.2)
 * @return q(t) [Pa·m³/(s·m²)]
 *
 * Complexity: O(1)
 */
double outgassing_rate_time(double q1_Pa_m3_s_m2, double t1_s,
                            double time_s, double alpha);

/**
 * @brief Total outgassing load Q_out = q(t) · A
 *
 * @param q_rate_Pa_m3_s_m2  Specific outgassing rate
 * @param surface_area_m2    Exposed surface area [m²]
 * @return Q_out [Pa·m³/s]
 */
double outgassing_load(double q_rate_Pa_m3_s_m2, double surface_area_m2);

/**
 * @brief Time-integrated outgassed quantity
 *
 * Total gas released from time 0 to t:
 * Q_total = ∫₀ᵗ q₁ (τ/t₁)^{−α} A dτ
 *
 * @param q1_Pa_m3_s_m2, t1_s, time_s, alpha, surface_area_m2
 * @return Total gas released [Pa·m³]
 */
double outgassing_total_volume(double q1_Pa_m3_s_m2, double t1_s,
                               double time_s, double alpha,
                               double surface_area_m2);

/* =========================================================================
 * Leak Detection — L6 Engineering Problems
 * ========================================================================= */

/**
 * @brief Leak rate from pressure rise test
 *
 * Q_leak = V · Δp/Δt  [Pa·m³/s]
 *
 * Isolate chamber, measure pressure rise over time.
 *
 * @param volume_m3      Chamber volume [m³]
 * @param dp_Pa          Pressure rise [Pa]
 * @param dt_s           Time interval [s]
 * @return Leak rate [Pa·m³/s]
 */
double leak_rate_rise(double volume_m3, double dp_Pa, double dt_s);

/**
 * @brief Minimum detectable leak rate (with base outgassing)
 *
 * Q_min = V · (dp/dt)_min  where (dp/dt)_min limited by gauge resolution
 *
 * @param volume_m3, dp_min_Pa, dt_s
 * @return Q_min [Pa·m³/s]
 */
double min_detectable_leak(double volume_m3, double dp_min_Pa, double dt_s);

/* =========================================================================
 * Material Data — L3 Engineering Quantities
 * ========================================================================= */

void material_outgassing_init(MaterialOutgassing *mat, const char *name);

/**
 * @brief Get outgassing rate for common materials after 1 hour pumping
 *
 * Data from O'Hanlon (2003) and Roth (1994).
 *
 * Materials: "SS304", "SS304_electropolished", "Aluminum", "Al_fresh",
 * "Cu", "Viton", "Teflon", "PTFE", "Buna_N", "Epoxy",
 * "Glass", "Ceramic_Al2O3"
 *
 * @param mat  Output material data
 * @param name Material name
 * @return 0 on success, -1 if unknown
 */
int material_data_init(MaterialOutgassing *mat, const char *name);

/* =========================================================================
 * System Analysis — L7 Applications
 * ========================================================================= */

/**
 * @brief Full vacuum system steady-state analysis
 *
 * @param sys  VacuumSystem with inputs filled (pressure, volume, ...) 
 *             outputs base_pressure and pumpdown_time are computed.
 * @return 0 on success
 */
int vacuum_system_analyze(VacuumSystem *sys);

/**
 * @brief Pump-down trajectory (array of points)
 *
 * @param p0_Pa, S_eff_m3_s, volume_m3, Q_total_Pa_m3_s
 * @param t_max_s   Simulation duration [s]
 * @param n_points  Number of output points
 * @param points    Output array (caller-allocated, length n_points)
 * @return Number of points computed
 */
int pumpdown_trajectory(double p0_Pa, double S_eff_m3_s, double volume_m3,
                        double Q_total_Pa_m3_s,
                        double t_max_s, int n_points,
                        PumpdownPoint *points);

/**
 * @brief Print pumpdown trajectory to stdout (table format)
 */
void pumpdown_trajectory_print(const PumpdownPoint *points, int n);

/**
 * @brief Calculate required pumping speed to meet spec
 *
 * Considers both pumpdown time requirement and base pressure requirement.
 * Returns the larger of the two S requirements.
 *
 * @param volume_m3, p0_Pa, p_target_Pa, t_requirement_s
 * @param Q_total_Pa_m3_s  Steady-state gas load
 * @return Required S_eff [m³/s]
 */
double required_pumping_speed_spec(double volume_m3, double p0_Pa,
                                   double p_target_Pa, double t_requirement_s,
                                   double Q_total_Pa_m3_s);

#endif /* VACUUM_REGIMES_H */
