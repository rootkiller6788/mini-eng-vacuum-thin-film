/**
 * vacuum_system.h
 * ===============
 * Vacuum system design: chamber characterization, conductance calculations,
 * pump-down analysis, and system optimization.
 *
 * Reference: O'Hanlon, J.F. (2003) "A User's Guide to Vacuum Technology"
 *            Chapter 3 (Gas Flow and Pumping)
 *            Chapter 4 (System Design)
 *            Chapter 14 (Leak Detection)
 *
 * Additional: Roth, A. (1994) "Vacuum Technology" Chapter 4 (Conductance)
 *
 * Knowledge coverage: L4 Conservation Laws, L5 Engineering Methods,
 *                     L6 Engineering Problems, L7 Applications
 */

#ifndef VACUUM_SYSTEM_H
#define VACUUM_SYSTEM_H

#include "vacuum_types.h"

/* ============================================================================
 * L4: Conservation Laws ? Continuity Equation for Vacuum
 * ============================================================================ */

/**
 * Compute pressure evolution in a vacuum chamber.
 * First-order ODE from mass conservation:
 *   V * dp/dt = Q_total - S_eff * p
 *
 * This gives pressure after a time step dt.
 *
 * @param chamber         Current chamber state
 * @param S_eff_m3s       Effective pumping speed (m?/s)
 * @param dt_s            Time step (s)
 * @return New pressure (Pa)
 * Complexity: O(1)
 * Reference: O'Hanlon ?3.2, equation 3.4
 */
double vacuum_pressure_evolve(const VacuumChamber *chamber,
                               double S_eff_m3s, double dt_s);

/**
 * Compute steady-state ultimate pressure limited by outgassing.
 * At equilibrium: dp/dt = 0 ? p_ult = Q_outgas / S_eff
 *
 * @param outgassing_rate_Pam3s Total outgassing rate (Pa?m?/s)
 * @param S_eff_m3s            Effective pumping speed (m?/s)
 * @return Ultimate pressure (Pa)
 * Complexity: O(1)
 * Reference: O'Hanlon ?3.4
 */
double vacuum_ultimate_pressure(double outgassing_rate_Pam3s,
                                 double S_eff_m3s);

/**
 * Compute gas load balance for a vacuum chamber.
 * Q_total = Q_outgas + Q_leak + Q_process + Q_backstream
 *
 * @param outgassing_rate_Pam3s Surface outgassing (Pa?m?/s)
 * @param leak_rate_Pam3s       External leak rate (Pa?m?/s)
 * @param process_gas_Pam3s     Process gas injection rate (Pa?m?/s)
 * @param backstreaming_Pam3s   Backstreaming from pump (Pa?m?/s)
 * @return Total gas load (Pa?m?/s)
 * Complexity: O(1)
 */
double vacuum_total_gas_load(double outgassing_rate_Pam3s,
                              double leak_rate_Pam3s,
                              double process_gas_Pam3s,
                              double backstreaming_Pam3s);

/* ============================================================================
 * L4: Mean Free Path and Gas Flow Regime
 * ============================================================================ */

/**
 * Compute gas number density from pressure and temperature.
 * n = P / (k_B * T)  (ideal gas law)
 *
 * @param pressure_Pa   Pressure (Pa)
 * @param temperature_K Temperature (K)
 * @return Number density (molecules/m?)
 * Complexity: O(1)
 */
double vacuum_number_density(double pressure_Pa, double temperature_K);

/**
 * Compute mean free path for a gas species.
 * lambda = k_B * T / (sqrt(2) * pi * d? * p)
 *
 * @param pressure_Pa           Pressure (Pa)
 * @param temperature_K         Temperature (K)
 * @param collision_diameter_m  Gas kinetic collision diameter (m)
 * @return Mean free path (m)
 * Complexity: O(1)
 * Reference: O'Hanlon ?1.4, equation 1.10
 */
double vacuum_mean_free_path(double pressure_Pa, double temperature_K,
                              double collision_diameter_m);

/**
 * Compute Knudsen number to determine flow regime.
 * Kn = lambda / L
 *   Kn < 0.01:  Viscous flow (continuum)
 *   0.01 < Kn < 0.5: Transition flow (slip)
 *   Kn > 0.5:   Molecular flow
 *
 * @param mean_free_path_m         Mean free path (m)
 * @param characteristic_length_m  Characteristic dimension (tube diameter, gap) (m)
 * @return Knudsen number (dimensionless)
 * Complexity: O(1)
 */
double vacuum_knudsen_number(double mean_free_path_m,
                              double characteristic_length_m);

/**
 * Determine gas flow regime from Knudsen number.
 *
 * @param knudsen_number  Knudsen number
 * @return 0=Viscous, 1=Transition, 2=Molecular
 * Complexity: O(1)
 */
int vacuum_flow_regime(double knudsen_number);

/**
 * Compute mean molecular speed (Maxwell-Boltzmann distribution).
 * v_mean = sqrt(8 * k_B * T / (pi * m))
 *
 * @param temperature_K       Temperature (K)
 * @param molecular_mass_kg   Mass of single molecule (kg)
 * @return Mean molecular speed (m/s)
 * Complexity: O(1)
 */
double vacuum_mean_molecular_speed(double temperature_K,
                                    double molecular_mass_kg);

/**
 * Compute molecular impingement rate on a surface.
 * J = (1/4) * n * v_mean = P / sqrt(2 * pi * m * k_B * T)
 *
 * @param pressure_Pa        Pressure (Pa)
 * @param temperature_K      Temperature (K)
 * @param molecular_mass_kg  Molecular mass (kg)
 * @return Impingement rate (molecules/(m??s))
 * Complexity: O(1)
 */
double vacuum_impingement_rate(double pressure_Pa, double temperature_K,
                                double molecular_mass_kg);

/* ============================================================================
 * L5: Conductance Calculations
 * ============================================================================ */

/**
 * Conductance of a long circular tube in molecular flow.
 * C = (1/6) * sqrt(2*pi*k_B*T/m) * d?/L
 *
 * @param diameter_m     Tube diameter (m)
 * @param length_m       Tube length (m)
 * @param temperature_K  Gas temperature (K)
 * @param molecular_mass_kg Molecular mass (kg)
 * @return Conductance (m?/s)
 * Complexity: O(1)
 * Reference: O'Hanlon ?3.5, equation 3.16 (Knudsen formula)
 */
double vacuum_conductance_tube_molecular(double diameter_m, double length_m,
                                          double temperature_K,
                                          double molecular_mass_kg);

/**
 * Conductance of an orifice (thin aperture) in molecular flow.
 * C = (1/4) * v_mean * A = sqrt(k_B*T/(2*pi*m)) * A
 *
 * @param area_m2        Orifice area (m?)
 * @param temperature_K  Gas temperature (K)
 * @param molecular_mass_kg Molecular mass (kg)
 * @return Conductance (m?/s)
 * Complexity: O(1)
 * Reference: O'Hanlon ?3.5, equation 3.13
 */
double vacuum_conductance_orifice_molecular(double area_m2,
                                             double temperature_K,
                                             double molecular_mass_kg);

/**
 * Conductance of a long tube in viscous laminar flow (Poiseuille).
 * C = (pi * d? * p_avg) / (128 * mu * L)
 *
 * @param diameter_m     Tube diameter (m)
 * @param length_m       Tube length (m)
 * @param p_avg_Pa       Average pressure in tube (Pa) = (p1 + p2) / 2
 * @param viscosity_Pas  Dynamic viscosity (Pa?s)
 * @return Conductance (m?/s)
 * Complexity: O(1)
 * Reference: O'Hanlon ?3.5, equation 3.17
 */
double vacuum_conductance_tube_viscous(double diameter_m, double length_m,
                                        double p_avg_Pa, double viscosity_Pas);

/**
 * Total conductance of elements in series.
 * 1/C_total = 1/C1 + 1/C2 + ... + 1/Cn
 *
 * @param conductances   Array of individual conductances (m?/s)
 * @param n              Number of elements
 * @return Total series conductance (m?/s)
 * Complexity: O(n)
 */
double vacuum_conductance_series(const double *conductances, size_t n);

/**
 * Total conductance of elements in parallel.
 * C_total = C1 + C2 + ... + Cn
 *
 * @param conductances   Array of individual conductances (m?/s)
 * @param n              Number of elements
 * @return Total parallel conductance (m?/s)
 * Complexity: O(n)
 */
double vacuum_conductance_parallel(const double *conductances, size_t n);

/**
 * Compute the transmission probability for a cylindrical tube
 * in the molecular flow regime (Clausing factor).
 *
 * Alpha = 0.514 * d/L + 0.255 * (d/L)? + 0.0145 * (d/L)? for L/d > 1
 * Uses the Berman approximation (1965).
 *
 * @param diameter_m     Tube diameter (m)
 * @param length_m       Tube length (m)
 * @return Transmission probability (0..1)
 * Complexity: O(1)
 * Reference: Berman (1965) J. Appl. Phys. 36, 3356; Clausing (1932)
 */
double vacuum_clausing_factor(double diameter_m, double length_m);

/* ============================================================================
 * L5: Outgassing Models
 * ============================================================================ */

/**
 * Compute outgassing rate from surface area and specific outgassing rate.
 * Q_outgas = q_specific * A
 *
 * Typical specific outgassing rates after 1h pump-down:
 *   Stainless steel (unbaked):   1e-7  Pa?m?/(s?m?)
 *   Stainless steel (baked 250C): 1e-10 Pa?m?/(s?m?)
 *   Aluminum:                     1e-8  Pa?m?/(s?m?)
 *   Viton O-ring:                 1e-6  Pa?m?/(s?m?)
 *
 * @param surface_area_m2          Internal surface area (m?)
 * @param specific_outgassing_Pam3sm2 Specific outgassing rate (Pa?m?/(s?m?))
 * @return Total outgassing rate (Pa?m?/s)
 * Complexity: O(1)
 */
double vacuum_outgassing_rate(double surface_area_m2,
                               double specific_outgassing_Pam3sm2);

/**
 * Model outgassing time-dependence.
 * Outgassing typically follows power-law decay: q(t) = q_1h * (t/3600)^(-n)
 * where n ? 0.5?1.2 depending on material and preparation.
 *
 * @param q_1h_Pam3sm2    Outgassing rate after 1 hour (Pa?m?/(s?m?))
 * @param t_s             Time since start of pump-down (s)
 * @param exponent_n      Decay exponent n (typ. 0.5 to 1.2)
 * @return Specific outgassing rate at time t (Pa?m?/(s?m?))
 * Complexity: O(1)
 * Reference: O'Hanlon ?4.3, equation 4.5
 */
double vacuum_outgassing_decay(double q_1h_Pam3sm2, double t_s,
                                double exponent_n);

/* ============================================================================
 * L6: Vacuum System Design Problems
 * ============================================================================ */

/**
 * Size a vacuum pumping system for a given application.
 * Determines appropriate pump sizes and roughing/high-vacuum combination.
 *
 * @param volume_m3             Chamber volume (m?)
 * @param surface_area_m2       Internal surface area (m?)
 * @param target_pressure_Pa    Target operating pressure (Pa)
 * @param pump_down_time_s      Desired pump-down time (s)
 * @param clean_required        true if hydrocarbon-free required
 * @param[out] S_roughing_m3s   Required roughing pump speed (m?/s)
 * @param[out] S_hv_m3s         Required HV pump speed (m?/s)
 * @param[out] recommended_roughing Recommended roughing pump type
 * @param[out] recommended_hv   Recommended HV pump type
 * @return 0 on success, -1 on infeasible requirements
 * Complexity: O(1)
 */
int vacuum_system_size(double volume_m3, double surface_area_m2,
                        double target_pressure_Pa, double pump_down_time_s,
                        bool clean_required,
                        double *S_roughing_m3s, double *S_hv_m3s,
                        PumpType *recommended_roughing,
                        PumpType *recommended_hv);

/**
 * Optimize the crossover pressure for two-stage pump-down.
 * Minimizes total pump-down time by choosing optimal roughing?HV switch point.
 *
 * The objective: minimize T = T_roughing(p_xover) + T_HV(p_xover)
 * Solution uses Newton's method on dT/dp_xover = 0.
 *
 * @param volume_m3         Chamber volume (m?)
 * @param S_roughing_m3s    Roughing effective speed (m?/s)
 * @param S_hv_m3s          HV effective speed (m?/s)
 * @param p_initial_Pa      Initial pressure (Pa)
 * @param p_target_Pa       Target pressure (Pa)
 * @param outgassing_Pam3s  Outgassing load (Pa?m?/s)
 * @return Optimal crossover pressure (Pa)
 * Complexity: O(log(1/epsilon)) ? Newton iteration
 */
double vacuum_optimize_crossover(double volume_m3,
                                  double S_roughing_m3s, double S_hv_m3s,
                                  double p_initial_Pa, double p_target_Pa,
                                  double outgassing_Pam3s);

/* ============================================================================
 * L7: Engineering Applications
 * ============================================================================ */

/**
 * Design a vacuum system for semiconductor PVD (Physical Vapor Deposition).
 * Typical requirements for sputtering:
 *   - Base pressure: 1e-5 Pa
 *   - Operating pressure (Ar): 0.1-1 Pa
 *   - Pumping speed: sufficient for process gas throughput
 *   - Clean, hydrocarbon-free environment
 *
 * @param chamber_volume_m3   Chamber volume (m?)
 * @param process_flow_sccm   Argon process gas flow (sccm ? standard cm?/min)
 * @param[out] system_config  Configured vacuum system
 * @return 0 on success
 * Complexity: O(1)
 */
int vacuum_design_pvd_system(double chamber_volume_m3,
                              double process_flow_sccm,
                              VacuumSystemConfig *system_config);

/**
 * Design a vacuum system for space simulation chamber.
 * Typical requirements:
 *   - Base pressure: 1e-6 Pa (simulate LEO/MEO)
 *   - Large volume (10?100+ m?)
 *   - Thermal cycling capability (-150?C to +150?C)
 *   - Cryogenic pumping for water vapor
 *
 * @param chamber_volume_m3   Chamber volume (m?)
 * @param[out] system_config  Configured vacuum system
 * @return 0 on success
 * Complexity: O(1)
 */
int vacuum_design_space_simulator(double chamber_volume_m3,
                                   VacuumSystemConfig *system_config);

/**
 * Design a vacuum system for particle accelerator beamline.
 * Typical requirements:
 *   - Pressure: 1e-9 to 1e-11 Pa (UHV/XHV)
 *   - Distributed pumping along beamline
 *   - Radiation-resistant gauges and pumps
 *   - Very low hydrocarbon contamination
 *
 * @param beamline_length_m   Beamline section length (m)
 * @param beamline_diameter_m Beam pipe diameter (m)
 * @param[out] system_config  Configured vacuum system
 * @return 0 on success
 */
int vacuum_design_accelerator_beamline(double beamline_length_m,
                                        double beamline_diameter_m,
                                        VacuumSystemConfig *system_config);

/* ============================================================================
 * L6: System Performance Metrics
 * ============================================================================ */

/**
 * Compute the system efficiency factor.
 * Measures how close the effective pumping speed is to the nominal pump speed.
 * eta = S_eff / S_nominal
 *
 * @param S_eff_m3s     Effective speed at chamber (m?/s)
 * @param S_nominal_m3s Nominal pump speed (m?/s)
 * @return Efficiency factor (0..1)
 * Complexity: O(1)
 */
double vacuum_system_efficiency(double S_eff_m3s, double S_nominal_m3s);

/**
 * Estimate annual energy consumption of a vacuum pumping system.
 *
 * @param roughing_power_W  Roughing pump power (W)
 * @param hv_power_W        HV pump power (W)
 * @param duty_cycle        Fraction of time operating (0..1)
 * @return Annual energy consumption (kWh/year)
 * Complexity: O(1)
 */
double vacuum_annual_energy(double roughing_power_W, double hv_power_W,
                             double duty_cycle);

/**
 * Estimate system cost (capital + 5-year operating).
 * Uses simplified cost models for vacuum equipment.
 *
 * @param system_config  System configuration
 * @param[out] capital_cost   Estimated capital cost (USD)
 * @param[out] annual_op_cost Estimated annual operating cost (USD/year)
 * @param[out] five_year_tco  5-year total cost of ownership (USD)
 * Complexity: O(1)
 */
void vacuum_estimate_cost(const VacuumSystemConfig *system_config,
                           double *capital_cost, double *annual_op_cost,
                           double *five_year_tco);

#endif /* VACUUM_SYSTEM_H */