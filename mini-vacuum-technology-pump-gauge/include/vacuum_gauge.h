/**
 * vacuum_gauge.h
 * ==============
 * Vacuum gauge models, calibration, sensitivity, and reading correction.
 *
 * Reference: O'Hanlon, J.F. (2003) "A User's Guide to Vacuum Technology"
 *            Chapter 2 (Pressure Measurement)
 *            Chapter 5 (Partial Pressure Analysis)
 *            Appendix B (Gas Correction Factors)
 *
 * Additional: Jousten, K. (2016) "Handbook of Vacuum Technology"
 *              Chapters 8-12 (Pressure Measurement)
 *
 * Knowledge coverage: L2 Core Concepts, L5 Engineering Methods
 */

#ifndef VACUUM_GAUGE_H
#define VACUUM_GAUGE_H

#include "vacuum_types.h"

/* ============================================================================
 * L2: Gauge Specification Initializers
 * ============================================================================ */

/**
 * Initialize GaugeSpec for a Pirani gauge.
 * Typical range: 5e-2 to 1e5 Pa
 * Principle: Heat loss from a hot wire depends on gas pressure
 *
 * @param spec  Output gauge specification
 * Complexity: O(1)
 * Reference: Pirani (1906)
 */
void gauge_spec_init_pirani(GaugeSpec *spec);

/**
 * Initialize GaugeSpec for a Bayard-Alpert hot cathode ionization gauge.
 * Typical range: 1e-9 to 1e-2 Pa
 * Principle: Electron-impact ionization, ion current ? pressure
 *
 * @param spec  Output gauge specification
 * Complexity: O(1)
 * Reference: Bayard & Alpert (1950) Rev. Sci. Instrum. 21, 571
 */
void gauge_spec_init_bayard_alpert(GaugeSpec *spec);

/**
 * Initialize GaugeSpec for a cold cathode Penning gauge.
 * Typical range: 1e-9 to 1e-2 Pa
 * Principle: Penning discharge in crossed E?B fields
 *
 * @param spec  Output gauge specification
 * Complexity: O(1)
 * Reference: Penning (1937) Physica 4, 71
 */
void gauge_spec_init_cold_cathode(GaugeSpec *spec);

/**
 * Initialize GaugeSpec for a capacitance manometer.
 * Typical range: 1e-3 to 1.33e5 Pa (depending on sensor head)
 * Principle: Pressure deflects a diaphragm, measured capacitively
 *
 * @param spec  Output gauge specification
 * @param full_scale_Pa Full scale pressure (Pa)
 * Complexity: O(1)
 */
void gauge_spec_init_capacitance_manometer(GaugeSpec *spec,
                                            double full_scale_Pa);

/**
 * Initialize GaugeSpec for a thermocouple gauge.
 * Typical range: 1e-1 to 1e3 Pa
 * Principle: Thermocouple measures temperature of a heated wire
 *
 * @param spec  Output gauge specification
 * Complexity: O(1)
 */
void gauge_spec_init_thermocouple(GaugeSpec *spec);

/**
 * Initialize GaugeSpec for a spinning rotor gauge.
 * Typical range: 1e-5 to 1 Pa
 * Principle: Rotor deceleration due to gas viscosity ? pressure
 * This is a primary standard ? no gas sensitivity correction needed.
 *
 * @param spec  Output gauge specification
 * Complexity: O(1)
 * Reference: Fremerey (1985) J. Vac. Sci. Technol. A 3, 1715
 */
void gauge_spec_init_spinning_rotor(GaugeSpec *spec);

/**
 * Initialize GaugeSpec for a convection-enhanced Pirani gauge.
 * Extended range: 1e-3 to 1.33e5 Pa
 * Principle: Pirani + convective heat loss at higher pressures
 *
 * @param spec  Output gauge specification
 * Complexity: O(1)
 */
void gauge_spec_init_convection_pirani(GaugeSpec *spec);

/* ============================================================================
 * L2: Gauge Reading Functions
 * ============================================================================ */

/**
 * Compute ion gauge current from pressure and sensitivity.
 * Fundamental relation: I_ion = S_gauge * I_e * P
 *
 * @param pressure_Pa     True pressure (Pa)
 * @param sensitivity_A_Pa Gauge sensitivity (A/Pa)
 * @param emission_current_A Electron emission current (A), typically 1e-3 A
 * @return Ion collector current (A)
 * Complexity: O(1)
 */
double gauge_ion_current(double pressure_Pa, double sensitivity_A_Pa,
                          double emission_current_A);

/**
 * Compute pressure from ion gauge current (inverse of above).
 * P = I_ion / (S_gauge * I_e)
 *
 * @param ion_current_A    Measured ion current (A)
 * @param sensitivity_A_Pa Gauge sensitivity (A/Pa)
 * @param emission_current_A Electron emission current (A)
 * @return Pressure (Pa), 0 if inputs invalid
 * Complexity: O(1)
 */
double gauge_pressure_from_ion_current(double ion_current_A,
                                        double sensitivity_A_Pa,
                                        double emission_current_A);

/**
 * Correct gauge reading for gas species sensitivity.
 * Ionization gauges have different sensitivities for different gases.
 * P_true = P_reading(N2 equivalent) / S_rel
 *
 * @param pressure_reading_Pa Pressure reading (N2-equivalent) (Pa)
 * @param relative_sensitivity Relative sensitivity factor (N2 = 1.0)
 * @return True pressure for the specific gas (Pa)
 * Complexity: O(1)
 * Reference: O'Hanlon Table 5.1, Appendix B
 */
double gauge_correct_for_gas(double pressure_reading_Pa,
                              double relative_sensitivity);

/**
 * Compute the x-ray limit for a Bayard-Alpert gauge.
 * X-ray limit sets the minimum measurable pressure due to
 * photoelectron current from soft X-rays at the collector.
 *
 * P_xray_limit = I_xray / (S * I_e)
 *
 * @param sensitivity_A_Pa Gauge sensitivity (A/Pa)
 * @param xray_current_A   X-ray photoelectron current (A), typically ~5e-12 A
 * @param emission_current_A Electron emission current (A)
 * @return X-ray limit pressure (Pa)
 * Complexity: O(1)
 * Reference: O'Hanlon ?5.4.2
 */
double gauge_xray_limit(double sensitivity_A_Pa, double xray_current_A,
                         double emission_current_A);

/* ============================================================================
 * L3: Engineering Quantities ? Gauge Pressure Ranges
 * ============================================================================ */

/**
 * Determine vacuum regime from pressure.
 *
 * @param pressure_Pa  Pressure in Pa
 * @return Corresponding vacuum regime
 * Complexity: O(1)
 */
VacuumRegime vacuum_classify_regime(double pressure_Pa);

/**
 * Get the standard pressure range for a given gauge type.
 *
 * @param type       Gauge type
 * @param[out] p_min Minimum measurable pressure (Pa)
 * @param[out] p_max Maximum measurable pressure (Pa)
 * Complexity: O(1)
 */
void gauge_get_pressure_range(GaugeType type, double *p_min, double *p_max);

/**
 * Recommend a suitable gauge type for a given pressure range.
 * Returns the most appropriate gauge based on accuracy, cost, and convenience.
 *
 * @param pressure_Pa Expected pressure to measure (Pa)
 * @return Recommended gauge type
 * Complexity: O(1)
 */
GaugeType gauge_recommend_for_pressure(double pressure_Pa);

/* ============================================================================
 * L5: Gauge Calibration Methods
 * ============================================================================ */

/**
 * Perform two-point calibration of a gauge reading.
 * Uses linear interpolation between two known reference pressures.
 *
 * P_corrected = offset + slope * P_reading
 * where slope = (P2 - P1) / (reading2 - reading1)
 *       offset = P1 - slope * reading1
 *
 * @param p_ref1_Pa      First reference pressure (Pa)
 * @param reading1_Pa    Gauge reading at reference 1 (Pa)
 * @param p_ref2_Pa      Second reference pressure (Pa)
 * @param reading2_Pa    Gauge reading at reference 2 (Pa)
 * @param[out] slope     Calibration slope
 * @param[out] offset_Pa Calibration offset (Pa)
 * Complexity: O(1)
 */
void gauge_calibrate_two_point(double p_ref1_Pa, double reading1_Pa,
                                double p_ref2_Pa, double reading2_Pa,
                                double *slope, double *offset_Pa);

/**
 * Apply calibration correction to a gauge reading.
 *
 * @param reading_Pa  Raw gauge reading (Pa)
 * @param slope       Calibration slope
 * @param offset_Pa   Calibration offset (Pa)
 * @return Corrected pressure (Pa)
 * Complexity: O(1)
 */
double gauge_apply_calibration(double reading_Pa, double slope,
                                double offset_Pa);

/**
 * Multiple-point calibration using least-squares linear regression.
 *
 * P = a + b * reading  (linear model)
 *
 * @param n_points       Number of calibration points
 * @param ref_pressures_Pa Array of reference pressures (Pa)
 * @param readings_Pa    Array of corresponding gauge readings (Pa)
 * @param[out] intercept_Pa Fitted intercept (Pa)
 * @param[out] slope      Fitted slope
 * @return R? goodness of fit (0..1), -1 on error
 * Complexity: O(n)
 */
double gauge_calibrate_linear_regression(size_t n_points,
                                          const double *ref_pressures_Pa,
                                          const double *readings_Pa,
                                          double *intercept_Pa,
                                          double *slope);

/* ============================================================================
 * L5: Leak Rate Measurement
 * ============================================================================ */

/**
 * Measure leak-up rate using the pressure rise method.
 * Isolate chamber from pump, measure dp/dt.
 * Q_leak = V * dp/dt
 *
 * @param volume_m3     Chamber volume (m?)
 * @param dp_dt_Pa_s    Measured pressure rise rate (Pa/s)
 * @return Leak rate (Pa?m?/s)
 * Complexity: O(1)
 * Reference: O'Hanlon ?14.3
 */
double gauge_leak_rate_from_rise(double volume_m3, double dp_dt_Pa_s);

/**
 * Estimate outgassing rate from pressure decay.
 * After pumping, close valve and measure pressure rise.
 * Q_outgas = V * (p_final - p_initial) / delta_t
 *
 * @param volume_m3     Chamber volume (m?)
 * @param p_initial_Pa  Initial pressure after isolation (Pa)
 * @param p_final_Pa    Final pressure after time delta_t (Pa)
 * @param delta_t_s     Measurement time interval (s)
 * @return Outgassing rate (Pa?m?/s)
 * Complexity: O(1)
 */
double gauge_outgassing_rate(double volume_m3, double p_initial_Pa,
                              double p_final_Pa, double delta_t_s);

/* ============================================================================
 * L5: Partial Pressure Analysis
 * ============================================================================ */

/**
 * Compute partial pressure of species i from total pressure and concentration.
 * p_i = c_i * P_total
 *
 * @param total_pressure_Pa Total pressure (Pa)
 * @param mole_fraction     Mole fraction of species i
 * @param sensitivity_factor Relative sensitivity factor for species i
 * @return Partial pressure (Pa)
 * Complexity: O(1)
 */
double gauge_partial_pressure(double total_pressure_Pa, double mole_fraction,
                               double sensitivity_factor);

/**
 * Interpret a residual gas analyzer (RGA) spectrum.
 * Given mass-to-charge peaks, identify common vacuum species.
 *
 * This is a simplified peak-matching algorithm for the most common
 * vacuum residual gas species: H2(2), He(4), H2O(18), N2(28), O2(32),
 * Ar(40), CO2(44).
 *
 * @param mass_amu       Array of mass numbers (amu)
 * @param peak_intensity  Array of peak intensities (arbitrary units)
 * @param n_peaks        Number of peaks
 * @param[out] dominant_species Most likely dominant gas species
 * @return 0 on success, -1 on error
 * Complexity: O(n_peaks)  ? simple rule-based matching
 */
int gauge_interpret_rga_spectrum(const double *mass_amu,
                                  const double *peak_intensity,
                                  size_t n_peaks,
                                  GasSpecies *dominant_species);

#endif /* VACUUM_GAUGE_H */