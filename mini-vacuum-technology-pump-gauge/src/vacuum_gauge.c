/**
 * vacuum_gauge.c
 * ==============
 * Implementation of vacuum gauge models: calibration, sensitivity,
 * pressure range recommendations, and gas correction.
 *
 * Reference: O'Hanlon, J.F. (2003) "A User's Guide to Vacuum Technology"
 *            Chapter 2 (Pressure Measurement), Chapter 5 (Partial Pressure)
 *
 * Knowledge coverage: L2 Core Concepts, L3 Engineering Quantities,
 *                     L5 Engineering Methods, L6 Problems
 */

#include "vacuum_gauge.h"
#include <math.h>
#include <string.h>

#ifndef INFINITY
#define INFINITY (1.0/0.0)
#endif

/* ============================================================================
 * L2: Gauge Specification Initializers
 * ============================================================================ */

void gauge_spec_init_pirani(GaugeSpec *spec) {
    if (!spec) return;
    memset(spec, 0, sizeof(GaugeSpec));
    spec->type           = GAUGE_PIRANI;
    spec->principle      = GAUGE_THERMAL_CONDUCTIVITY;
    strcpy(spec->model, "Pirani (std)");
    spec->p_min_Pa       = 5.0e-2;
    spec->p_max_Pa       = 1.0e5;
    spec->accuracy_pct   = 15.0;    /* +/-15% typical */
    spec->repeatability_pct = 2.0;
    spec->sensitivity_A_Pa = 0.0;   /* Not an ion gauge */
    spec->gas_dependent  = true;    /* Thermal conductivity varies with gas */
    spec->response_time_ms = 50.0;
    spec->filament_power_W = 0.5;
    spec->magnet_field_T = 0.0;
}

void gauge_spec_init_bayard_alpert(GaugeSpec *spec) {
    if (!spec) return;
    memset(spec, 0, sizeof(GaugeSpec));
    spec->type           = GAUGE_HOT_CATHODE_BA;
    spec->principle      = GAUGE_IONIZATION;
    strcpy(spec->model, "Bayard-Alpert (std)");
    spec->p_min_Pa       = 1.0e-9;
    spec->p_max_Pa       = 1.0e-2;
    spec->accuracy_pct   = 20.0;     /* +/-20% for typical B-A gauge */
    spec->repeatability_pct = 3.0;
    spec->sensitivity_A_Pa = 0.075;  /* 0.075 A/Pa = ~10 Torr^{-1} typical */
    spec->gas_dependent  = true;
    spec->response_time_ms = 10.0;
    spec->filament_power_W = 15.0;   /* ~3A at 5V */
    spec->magnet_field_T = 0.0;
}

void gauge_spec_init_cold_cathode(GaugeSpec *spec) {
    if (!spec) return;
    memset(spec, 0, sizeof(GaugeSpec));
    spec->type           = GAUGE_COLD_CATHODE_PENNING;
    spec->principle      = GAUGE_IONIZATION;
    strcpy(spec->model, "Penning Cold Cathode (std)");
    spec->p_min_Pa       = 1.0e-9;
    spec->p_max_Pa       = 1.0e-2;
    spec->accuracy_pct   = 30.0;     /* Cold cathode less accurate */
    spec->repeatability_pct = 10.0;
    spec->sensitivity_A_Pa = 0.1;    /* ~13 Torr^{-1} */
    spec->gas_dependent  = true;
    spec->response_time_ms = 100.0;
    spec->filament_power_W = 0.0;    /* No filament */
    spec->magnet_field_T = 0.1;      /* ~1000 Gauss */
}

void gauge_spec_init_capacitance_manometer(GaugeSpec *spec,
                                            double full_scale_Pa) {
    if (!spec) return;
    memset(spec, 0, sizeof(GaugeSpec));
    spec->type           = GAUGE_CAPACITANCE_MANOMETER;
    spec->principle      = GAUGE_MECHANICAL;
    strcpy(spec->model, "Capacitance Manometer (std)");
    spec->p_min_Pa       = full_scale_Pa * 1.0e-4;  /* 4 decades range */
    if (spec->p_min_Pa < 1.0e-3) spec->p_min_Pa = 1.0e-3;
    spec->p_max_Pa       = full_scale_Pa;
    spec->accuracy_pct   = 0.25;    /* High accuracy: +/-0.25% of reading */
    spec->repeatability_pct = 0.05;
    spec->sensitivity_A_Pa = 0.0;
    spec->gas_dependent  = false;   /* Mechanical ? gas independent! */
    spec->response_time_ms = 20.0;
    spec->filament_power_W = 0.0;
    spec->magnet_field_T = 0.0;
}

void gauge_spec_init_thermocouple(GaugeSpec *spec) {
    if (!spec) return;
    memset(spec, 0, sizeof(GaugeSpec));
    spec->type           = GAUGE_THERMOCOUPLE;
    spec->principle      = GAUGE_THERMAL_CONDUCTIVITY;
    strcpy(spec->model, "Thermocouple (std)");
    spec->p_min_Pa       = 1.0e-1;
    spec->p_max_Pa       = 1.0e3;
    spec->accuracy_pct   = 20.0;
    spec->repeatability_pct = 5.0;
    spec->sensitivity_A_Pa = 0.0;
    spec->gas_dependent  = true;
    spec->response_time_ms = 500.0;
    spec->filament_power_W = 1.0;
    spec->magnet_field_T = 0.0;
}

void gauge_spec_init_spinning_rotor(GaugeSpec *spec) {
    if (!spec) return;
    memset(spec, 0, sizeof(GaugeSpec));
    spec->type           = GAUGE_SPINNING_ROTOR_FG;
    spec->principle      = GAUGE_SPINNING_ROTOR;
    strcpy(spec->model, "Spinning Rotor (std)");
    spec->p_min_Pa       = 1.0e-5;
    spec->p_max_Pa       = 1.0;
    spec->accuracy_pct   = 1.0;     /* Primary standard: very accurate */
    spec->repeatability_pct = 0.5;
    spec->sensitivity_A_Pa = 0.0;
    spec->gas_dependent  = false;   /* Viscosity-based, gas independent! */
    spec->response_time_ms = 1000.0; /* seconds-level integration */
    spec->filament_power_W = 0.0;
    spec->magnet_field_T = 0.02;    /* Magnetic suspension */
}

void gauge_spec_init_convection_pirani(GaugeSpec *spec) {
    if (!spec) return;
    memset(spec, 0, sizeof(GaugeSpec));
    spec->type           = GAUGE_CONVECTION_ENHANCED;
    spec->principle      = GAUGE_THERMAL_CONDUCTIVITY;
    strcpy(spec->model, "Convection Pirani (std)");
    spec->p_min_Pa       = 1.0e-3;
    spec->p_max_Pa       = 1.33e5;  /* Up to atmosphere */
    spec->accuracy_pct   = 10.0;
    spec->repeatability_pct = 2.0;
    spec->sensitivity_A_Pa = 0.0;
    spec->gas_dependent  = true;
    spec->response_time_ms = 30.0;
    spec->filament_power_W = 0.3;
    spec->magnet_field_T = 0.0;
}

/* ============================================================================
 * L2: Gauge Reading Functions
 * ============================================================================ */

double gauge_ion_current(double pressure_Pa, double sensitivity_A_Pa,
                          double emission_current_A) {
    if (pressure_Pa < 0.0 || sensitivity_A_Pa <= 0.0 || emission_current_A <= 0.0)
        return 0.0;
    return sensitivity_A_Pa * emission_current_A * pressure_Pa;
}

double gauge_pressure_from_ion_current(double ion_current_A,
                                        double sensitivity_A_Pa,
                                        double emission_current_A) {
    if (ion_current_A <= 0.0 || sensitivity_A_Pa <= 0.0 || emission_current_A <= 0.0)
        return 0.0;
    return ion_current_A / (sensitivity_A_Pa * emission_current_A);
}

double gauge_correct_for_gas(double pressure_reading_Pa,
                              double relative_sensitivity) {
    if (relative_sensitivity <= 0.0) return pressure_reading_Pa;
    return pressure_reading_Pa / relative_sensitivity;
}

double gauge_xray_limit(double sensitivity_A_Pa, double xray_current_A,
                         double emission_current_A) {
    if (sensitivity_A_Pa <= 0.0 || emission_current_A <= 0.0) return 0.0;
    return xray_current_A / (sensitivity_A_Pa * emission_current_A);
}

/* ============================================================================
 * L3: Gauge Pressure Ranges
 * ============================================================================ */

void gauge_get_pressure_range(GaugeType type, double *p_min, double *p_max) {
    switch (type) {
        case GAUGE_BOURDON:
            *p_min = 1.0e4;    *p_max = 1.5e5;  break;
        case GAUGE_CAPACITANCE_MANOMETER:
            *p_min = 1.0e-3;   *p_max = 1.33e5; break;  /* Head-dependent */
        case GAUGE_PIEZORESISTIVE:
            *p_min = 1.0e0;    *p_max = 1.0e5;  break;
        case GAUGE_MCLEOD:
            *p_min = 1.0e-3;   *p_max = 1.0e3;  break;
        case GAUGE_PIRANI:
            *p_min = 5.0e-2;   *p_max = 1.0e5;  break;
        case GAUGE_THERMOCOUPLE:
            *p_min = 1.0e-1;   *p_max = 1.0e3;  break;
        case GAUGE_THERMISTOR:
            *p_min = 1.0e-2;   *p_max = 1.0e4;  break;
        case GAUGE_CONVECTION_ENHANCED:
            *p_min = 1.0e-3;   *p_max = 1.33e5; break;
        case GAUGE_HOT_CATHODE_BA:
            *p_min = 1.0e-9;   *p_max = 1.0e-2; break;
        case GAUGE_COLD_CATHODE_PENNING:
            *p_min = 1.0e-9;   *p_max = 1.0e-2; break;
        case GAUGE_COLD_CATHODE_MAGNETRON:
            *p_min = 1.0e-11;  *p_max = 1.0e-2; break;
        case GAUGE_EXTRACTOR:
            *p_min = 1.0e-11;  *p_max = 1.0e-2; break;
        case GAUGE_HOT_CATHODE_SCHULZ:
            *p_min = 1.0e-3;   *p_max = 1.0e2;  break;
        case GAUGE_SPINNING_ROTOR_FG:
            *p_min = 1.0e-5;   *p_max = 1.0;    break;
        case GAUGE_QUADRUPOLE_RGA:
            *p_min = 1.0e-10;  *p_max = 1.0e-3; break;
        case GAUGE_PARTIAL_PRESSURE:
            *p_min = 1.0e-10;  *p_max = 1.0e-2; break;
        default:
            *p_min = 1.0e5;    *p_max = 1.0e5;  break;
    }
}

GaugeType gauge_recommend_for_pressure(double pressure_Pa) {
    if (pressure_Pa <= 1.0e-10) return GAUGE_EXTRACTOR;  /* XHV */
    if (pressure_Pa <= 1.0e-7)  return GAUGE_HOT_CATHODE_BA;  /* UHV */
    if (pressure_Pa <= 1.0e0)   return GAUGE_COLD_CATHODE_PENNING; /* HV */
    if (pressure_Pa <= 1.0e3)   return GAUGE_PIRANI;  /* Medium vacuum */
    if (pressure_Pa <= 1.0e5)   return GAUGE_CONVECTION_ENHANCED;  /* Low-Mid */
    return GAUGE_BOURDON;  /* Atmospheric */
}

/* ============================================================================
 * L5: Gauge Calibration
 * ============================================================================ */

void gauge_calibrate_two_point(double p_ref1_Pa, double reading1_Pa,
                                double p_ref2_Pa, double reading2_Pa,
                                double *slope, double *offset_Pa) {
    if (!slope || !offset_Pa) return;

    double dr = reading2_Pa - reading1_Pa;
    if (fabs(dr) < 1.0e-15) {
        *slope    = 1.0;
        *offset_Pa = 0.0;
        return;
    }
    *slope    = (p_ref2_Pa - p_ref1_Pa) / dr;
    *offset_Pa = p_ref1_Pa - (*slope) * reading1_Pa;
}

double gauge_apply_calibration(double reading_Pa, double slope,
                                double offset_Pa) {
    return slope * reading_Pa + offset_Pa;
}

double gauge_calibrate_linear_regression(size_t n_points,
                                          const double *ref_pressures_Pa,
                                          const double *readings_Pa,
                                          double *intercept_Pa,
                                          double *slope) {
    if (!ref_pressures_Pa || !readings_Pa || !intercept_Pa || !slope)
        return -1.0;
    if (n_points < 2) return -1.0;

    double sum_x = 0.0, sum_y = 0.0, sum_xy = 0.0, sum_xx = 0.0;

    for (size_t i = 0; i < n_points; i++) {
        double x = readings_Pa[i];
        double y = ref_pressures_Pa[i];
        sum_x  += x;
        sum_y  += y;
        sum_xy += x * y;
        sum_xx += x * x;
    }

    double n = (double)n_points;
    double denom = n * sum_xx - sum_x * sum_x;

    if (fabs(denom) < 1.0e-15) {
        *intercept_Pa = 0.0;
        *slope        = 1.0;
        return -1.0;
    }

    *slope        = (n * sum_xy - sum_x * sum_y) / denom;
    *intercept_Pa = (sum_y - (*slope) * sum_x) / n;

    /* Compute R? */
    double y_mean = sum_y / n;
    double ss_res = 0.0, ss_tot = 0.0;
    for (size_t i = 0; i < n_points; i++) {
        double y_pred = (*intercept_Pa) + (*slope) * readings_Pa[i];
        ss_res += (ref_pressures_Pa[i] - y_pred) * (ref_pressures_Pa[i] - y_pred);
        ss_tot += (ref_pressures_Pa[i] - y_mean) * (ref_pressures_Pa[i] - y_mean);
    }
    return (ss_tot > 0.0) ? 1.0 - ss_res / ss_tot : 0.0;
}

/* ============================================================================
 * L5: Leak Rate and Outgassing Measurement
 * ============================================================================ */

double gauge_leak_rate_from_rise(double volume_m3, double dp_dt_Pa_s) {
    if (volume_m3 <= 0.0 || dp_dt_Pa_s < 0.0) return 0.0;
    return volume_m3 * dp_dt_Pa_s;
}

double gauge_outgassing_rate(double volume_m3, double p_initial_Pa,
                              double p_final_Pa, double delta_t_s) {
    if (volume_m3 <= 0.0 || delta_t_s <= 0.0) return 0.0;
    if (p_final_Pa < p_initial_Pa) return 0.0;
    return volume_m3 * (p_final_Pa - p_initial_Pa) / delta_t_s;
}

/* ============================================================================
 * L5: Partial Pressure Analysis
 * ============================================================================ */

double gauge_partial_pressure(double total_pressure_Pa, double mole_fraction,
                               double sensitivity_factor) {
    return total_pressure_Pa * mole_fraction / sensitivity_factor;
}

int gauge_interpret_rga_spectrum(const double *mass_amu,
                                  const double *peak_intensity,
                                  size_t n_peaks,
                                  GasSpecies *dominant_species) {
    if (!mass_amu || !peak_intensity || !dominant_species) return -1;
    if (n_peaks == 0) return -1;

    /* Common vacuum peaks: matching mass to species */
    typedef struct {
        double mass_amu;
        double tolerance;  /* +/- tolerance for matching */
        GasSpecies species;
        double intensity_ratio;  /* Expected ratio to main peak */
    } PeakMatch;

    static const PeakMatch known_peaks[] = {
        {2.0,  0.3, GAS_H2,   1.0},
        {4.0,  0.3, GAS_HE,   1.0},
        {14.0, 0.3, GAS_N2,   0.07},  /* N+ fragment */
        {16.0, 0.3, GAS_CH4,  0.9},   /* CH4+ */
        {17.0, 0.3, GAS_H2O,  0.23},  /* OH+ fragment */
        {18.0, 0.3, GAS_H2O,  1.0},   /* H2O+ main peak */
        {20.0, 0.3, GAS_NE,   1.0},
        {28.0, 0.3, GAS_N2,   1.0},   /* N2+ main peak */
        {28.0, 0.3, GAS_CO,   1.0},   /* CO+ overlaps with N2 */
        {32.0, 0.3, GAS_O2,   1.0},
        {40.0, 0.3, GAS_AR,   1.0},
        {44.0, 0.3, GAS_CO2,  1.0},
        {84.0, 0.5, GAS_KR,   1.0},
        {129.0,1.0, GAS_XE,   1.0},
    };
    static const int n_known = (int)(sizeof(known_peaks) / sizeof(known_peaks[0]));

    /* Score each species based on peak matching */
    double best_score = -1.0;
    GasSpecies best_gas = GAS_N2;

    for (int k = 0; k < n_known; k++) {
        double score = 0.0;
        int matched = 0;
        for (size_t i = 0; i < n_peaks; i++) {
            if (fabs(mass_amu[i] - known_peaks[k].mass_amu) < known_peaks[k].tolerance) {
                score += peak_intensity[i];
                matched = 1;
            }
        }
        if (matched && score > best_score) {
            best_score = score;
            best_gas   = known_peaks[k].species;
        }
    }

    *dominant_species = best_gas;
    return 0;
}