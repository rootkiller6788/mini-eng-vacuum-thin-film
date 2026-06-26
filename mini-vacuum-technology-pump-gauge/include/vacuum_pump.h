/**
 * vacuum_pump.h
 * =============
 * Vacuum pump models, performance characteristics, and selection algorithms.
 *
 * Reference: O'Hanlon, J.F. (2003) "A User's Guide to Vacuum Technology"
 *            Chapter 6 (Rotary Pumps)
 *            Chapter 7 (Dry Pumps)
 *            Chapter 8 (Diffusion Pumps)
 *            Chapter 9 (Turbomolecular Pumps)
 *            Chapter 10 (Cryogenic Pumps)
 *            Chapter 11 (Ion Pumps)
 *
 * Knowledge coverage: L2 Core Concepts, L5 Engineering Methods
 */

#ifndef VACUUM_PUMP_H
#define VACUUM_PUMP_H

#include "vacuum_types.h"

/* ============================================================================
 * L2: Pump Performance Functions
 * ============================================================================ */

/**
 * Compute the throughput of a pump from pressure and speed.
 * Fundamental relation: Q = p * S  (continuity equation for vacuum)
 *
 * @param pressure_Pa  Inlet pressure (Pa)
 * @param speed_m3s    Volumetric pumping speed (m?/s)
 * @return Throughput Q in Pa?m?/s
 * Complexity: O(1)
 * Reference: O'Hanlon ?3.1, equation 3.1
 */
double pump_throughput(double pressure_Pa, double speed_m3s);

/**
 * Compute effective pumping speed at chamber considering conductance.
 * 1/S_eff = 1/S_pump + 1/C  (series combination of pump and duct)
 *
 * @param S_pump_m3s     Pump nominal speed (m?/s)
 * @param conductance_m3s Duct/component conductance (m?/s)
 * @return Effective speed at chamber (m?/s)
 * Complexity: O(1)
 * Reference: O'Hanlon ?3.3, equation 3.6
 */
double pump_effective_speed(double S_pump_m3s, double conductance_m3s);

/**
 * Compute compression ratio from inlet and outlet pressures.
 * K = p_outlet / p_inlet
 *
 * @param p_inlet_Pa   Inlet pressure (Pa)
 * @param p_outlet_Pa  Outlet pressure (Pa)
 * @return Compression ratio (dimensionless)
 * Complexity: O(1)
 */
double pump_compression_ratio(double p_inlet_Pa, double p_outlet_Pa);

/**
 * Compute net pumping speed of two pumps in parallel.
 * S_total = S1 + S2  (for pumps acting on same chamber)
 *
 * @param S1_m3s  First pump speed (m?/s)
 * @param S2_m3s  Second pump speed (m?/s)
 * @return Total speed (m?/s)
 * Complexity: O(1)
 */
double pump_speed_parallel(double S1_m3s, double S2_m3s);

/**
 * Compute effective speed of two pumps in series (backing configuration).
 * Used when a high-vacuum pump exhausts into a backing pump.
 * 1/S_total = 1/S_HV + 1/S_backing  (only valid if compressible, O'Hanlon ?7.4)
 *
 * @param S_HV_m3s      High-vacuum pump speed (m?/s)
 * @param S_backing_m3s Backing pump speed (m?/s)
 * @return Total effective speed (m?/s)
 * Complexity: O(1)
 */
double pump_speed_series(double S_HV_m3s, double S_backing_m3s);

/* ============================================================================
 * L2: Pump Specifications ? Default Values
 * ============================================================================ */

/**
 * Initialize PumpSpec with typical values for a rotary vane pump.
 * Based on Edwards E2M series / Leybold Trivac characteristics.
 *
 * @param spec             Output pump spec
 * @param nominal_speed_m3s Nominal pumping speed (m?/s)
 * Complexity: O(1)
 */
void pump_spec_init_rotary_vane(PumpSpec *spec, double nominal_speed_m3s);

/**
 * Initialize PumpSpec with typical values for a turbomolecular pump.
 * Based on Pfeiffer HiPace / Edwards nEXT series.
 *
 * @param spec              Output pump spec
 * @param nominal_speed_m3s Nominal speed for N2 (m?/s)
 * Complexity: O(1)
 */
void pump_spec_init_turbomolecular(PumpSpec *spec, double nominal_speed_m3s);

/**
 * Initialize PumpSpec with typical values for an oil diffusion pump.
 * Based on Varian VHS / Edwards Diffstak series.
 *
 * @param spec              Output pump spec
 * @param nominal_speed_m3s Nominal pumping speed (m?/s)
 * Complexity: O(1)
 */
void pump_spec_init_diffusion(PumpSpec *spec, double nominal_speed_m3s);

/**
 * Initialize PumpSpec for a cryogenic pump.
 * Based on Leybold Coolvac / CTI Cryo-Torr series.
 *
 * @param spec              Output pump spec
 * @param nominal_speed_m3s Nominal speed for N2 (m?/s)
 * Complexity: O(1)
 */
void pump_spec_init_cryogenic(PumpSpec *spec, double nominal_speed_m3s);

/**
 * Initialize PumpSpec for a sputter ion pump.
 * Based on Varian VacIon / Gamma Vacuum TiTan series.
 *
 * @param spec              Output pump spec
 * @param nominal_speed_m3s Nominal speed for N2 (m?/s)
 * Complexity: O(1)
 */
void pump_spec_init_ion(PumpSpec *spec, double nominal_speed_m3s);

/**
 * Initialize PumpSpec for a dry scroll pump.
 * Based on Agilent TriScroll / Edwards nXDS series.
 *
 * @param spec              Output pump spec
 * @param nominal_speed_m3s Nominal pumping speed (m?/s)
 * Complexity: O(1)
 */
void pump_spec_init_scroll(PumpSpec *spec, double nominal_speed_m3s);

/**
 * Initialize PumpSpec for a Roots blower.
 * Based on Leybold RUVAC / Edwards EH series.
 *
 * @param spec              Output pump spec
 * @param nominal_speed_m3s Nominal pumping speed (m?/s)
 * Complexity: O(1)
 */
void pump_spec_init_roots(PumpSpec *spec, double nominal_speed_m3s);

/* ============================================================================
 * L5: Pump Selection and System Design Methods
 * ============================================================================ */

/**
 * Determine the required backing pump speed for a high-vacuum pump.
 * Based on maximum compression ratio and foreline pressure tolerance.
 *
 * Equation: S_backing >= S_HV * (p_in_HV / p_foreline_max)
 *
 * @param S_HV_m3s          High vacuum pump speed (m?/s)
 * @param p_in_HV_Pa        High vacuum pump inlet pressure (Pa)
 * @param p_foreline_max_Pa Maximum allowable foreline pressure (Pa)
 * @return Minimum required backing pump speed (m?/s)
 * Complexity: O(1)
 * Reference: O'Hanlon ?7.4
 */
double pump_calc_backing_speed(double S_HV_m3s, double p_in_HV_Pa,
                                double p_foreline_max_Pa);

/**
 * Select optimal pump combination for a given application.
 * Uses a rule-based expert system approach (ISO 21358 vacuum equipment selection).
 *
 * Evaluates:
 *  - Target pressure ? pump type filter
 *  - Required speed ? pump size
 *  - Cleanliness requirement ? oil-sealed vs dry
 *  - Cost and maintenance constraints
 *
 * @param target_pressure_Pa   Desired base pressure (Pa)
 * @param required_speed_m3s   Required effective speed (m?/s)
 * @param clean_required       true for oil-free / hydrocarbon-free
 * @param budget_factor        1.0 = typical, <1.0 = budget-constrained
 * @param[out] primary_pump    Selected primary high-vacuum pump
 * @param[out] roughing_pump   Selected roughing/backing pump
 * @return 0 on success, -1 if no feasible combination
 * Complexity: O(1)
 */
int pump_select_system(double target_pressure_Pa, double required_speed_m3s,
                        bool clean_required, double budget_factor,
                        PumpSpec *primary_pump, PumpSpec *roughing_pump);

/* ============================================================================
 * L5: Pump Speed Curve Modeling
 * ============================================================================ */

/**
 * Create a pumping speed curve from measured data points.
 * Points must be sorted by pressure ascending.
 *
 * @param curve      Output speed curve (owns the points array)
 * @param type       Pump type
 * @param points     Array of (p, S) data points
 * @param n_points   Number of data points
 * Complexity: O(n_points)
 */
void pump_speed_curve_create(PumpingSpeedCurve *curve, PumpType type,
                              const SpeedCurvePoint *points, size_t n_points);

/**
 * Destroy a pumping speed curve, freeing allocated memory.
 *
 * @param curve  Speed curve to destroy
 * Complexity: O(1)
 */
void pump_speed_curve_destroy(PumpingSpeedCurve *curve);

/**
 * Interpolate pumping speed at a given pressure from the speed curve.
 * Uses log-log linear interpolation (vacuum pumps are typically
 * characterized on log-log scales).
 *
 * @param curve       Pumping speed curve
 * @param pressure_Pa Inlet pressure (Pa)
 * @return Interpolated pumping speed (m?/s), 0 if out of range
 * Complexity: O(log n_points) binary search
 */
double pump_speed_curve_interpolate(const PumpingSpeedCurve *curve,
                                     double pressure_Pa);

/**
 * Build a default speed curve for a rotary vane pump.
 * Models the characteristic two-stage rotary vane performance:
 *   S ? S_max for p > p_max
 *   S ? S_max for p_knee < p < p_max
 *   S ? 0 as p ? ultimate pressure
 *
 * @param curve              Output curve
 * @param S_max_m3s          Maximum/nominal speed
 * @param ultimate_pressure_Pa Ultimate pressure
 * Complexity: O(1) ? generates ~20 synthetic points
 */
void pump_speed_curve_default_rotary_vane(PumpingSpeedCurve *curve,
                                           double S_max_m3s,
                                           double ultimate_pressure_Pa);

/**
 * Build a default speed curve for a turbomolecular pump.
 * TMP has relatively flat speed curve in molecular flow,
 * dropping at higher pressures due to transition to viscous flow.
 *
 * @param curve      Output curve
 * @param S_max_m3s  Maximum speed for N2
 * Complexity: O(1) ? generates ~20 synthetic points
 */
void pump_speed_curve_default_tmp(PumpingSpeedCurve *curve, double S_max_m3s);

/**
 * Build a default speed curve for a diffusion pump.
 * Characteristic flat speed in HV range, rapid drop at inlet pressure limit.
 *
 * @param curve      Output curve
 * @param S_max_m3s  Maximum speed for N2
 * Complexity: O(1)
 */
void pump_speed_curve_default_diffusion(PumpingSpeedCurve *curve,
                                         double S_max_m3s);

/* ============================================================================
 * L5: Pump-Down Time Calculation
 * ============================================================================ */

/**
 * Calculate pump-down time for a simple vacuum chamber.
 * Assumes constant pumping speed and negligible outgassing.
 *
 * Equation: t = (V / S_eff) * ln(p_initial / p_final)
 * Derived from continuity: V * dp/dt = -S_eff * p
 *
 * @param volume_m3         Chamber volume (m?)
 * @param S_eff_m3s         Effective pumping speed (m?/s)
 * @param p_initial_Pa      Initial pressure (Pa)
 * @param p_final_Pa        Target pressure (Pa)
 * @return Pump-down time (seconds)
 * Complexity: O(1)
 * Reference: O'Hanlon ?3.4, equation 3.12
 */
double pump_down_time_simple(double volume_m3, double S_eff_m3s,
                              double p_initial_Pa, double p_final_Pa);

/**
 * Calculate pump-down time with outgassing load.
 * Accounts for surface outgassing limiting ultimate pressure.
 *
 * Equation: t = (V / S_eff) * ln((p_initial - p_ult) / (p_final - p_ult))
 * where p_ult = Q_outgas / S_eff is the ultimate pressure.
 *
 * @param volume_m3          Chamber volume (m?)
 * @param S_eff_m3s          Effective pumping speed (m?/s)
 * @param p_initial_Pa       Initial pressure (Pa)
 * @param p_final_Pa         Target pressure (Pa)
 * @param outgassing_rate_Pam3s Total outgassing load (Pa?m?/s)
 * @return Pump-down time (seconds), INFINITY if p_final <= p_ult
 * Complexity: O(1)
 * Reference: O'Hanlon ?3.4, equation 3.14
 */
double pump_down_time_with_outgassing(double volume_m3, double S_eff_m3s,
                                       double p_initial_Pa, double p_final_Pa,
                                       double outgassing_rate_Pam3s);

/**
 * Calculate multi-stage pump-down profile.
 * Phase 1: Roughing with roughing pump (p_atm ? p_crossover)
 * Phase 2: High vacuum with HV pump (p_crossover ? p_target)
 *
 * @param volume_m3            Chamber volume (m?)
 * @param S_roughing_m3s       Roughing pump effective speed (m?/s)
 * @param S_hv_m3s             HV pump effective speed (m?/s)
 * @param p_initial_Pa         Initial pressure (atmospheric)
 * @param p_crossover_Pa       Crossover pressure (switch from roughing to HV)
 * @param p_final_Pa           Target pressure
 * @param outgassing_rate_Pam3s Outgassing load
 * @param[out] t_phase1_s      Time for roughing phase (s)
 * @param[out] t_phase2_s      Time for high vacuum phase (s)
 * @return Total pump-down time (s)
 * Complexity: O(1)
 */
double pump_down_time_two_stage(double volume_m3,
                                 double S_roughing_m3s, double S_hv_m3s,
                                 double p_initial_Pa, double p_crossover_Pa,
                                 double p_final_Pa,
                                 double outgassing_rate_Pam3s,
                                 double *t_phase1_s, double *t_phase2_s);

#endif /* VACUUM_PUMP_H */