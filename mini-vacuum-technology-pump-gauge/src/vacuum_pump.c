/**
 * vacuum_pump.c
 * =============
 * Implementation of vacuum pump models: performance calculations,
 * pump-down analysis, speed curve modeling, and pump selection.
 *
 * Reference: O'Hanlon, J.F. (2003) "A User's Guide to Vacuum Technology"
 * Knowledge coverage: L2 Core Concepts, L5 Engineering Methods, L6 Problems
 */

#include "vacuum_pump.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifndef INFINITY
#define INFINITY (1.0/0.0)
#endif

#define EPSILON 1e-12

/* ============================================================================
 * L2: Pump Performance Fundamentals
 * ============================================================================ */

double pump_throughput(double pressure_Pa, double speed_m3s) {
    return pressure_Pa * speed_m3s;
}

double pump_effective_speed(double S_pump_m3s, double conductance_m3s) {
    if (S_pump_m3s <= 0.0 || conductance_m3s <= 0.0) return 0.0;
    return 1.0 / (1.0 / S_pump_m3s + 1.0 / conductance_m3s);
}

double pump_compression_ratio(double p_inlet_Pa, double p_outlet_Pa) {
    if (p_inlet_Pa <= EPSILON) return INFINITY;
    return p_outlet_Pa / p_inlet_Pa;
}

double pump_speed_parallel(double S1_m3s, double S2_m3s) {
    return S1_m3s + S2_m3s;
}

double pump_speed_series(double S_HV_m3s, double S_backing_m3s) {
    if (S_HV_m3s <= 0.0 || S_backing_m3s <= 0.0) return 0.0;
    return 1.0 / (1.0 / S_HV_m3s + 1.0 / S_backing_m3s);
}

/* ============================================================================
 * L2: Pump Specification Initializers
 * ============================================================================ */

void pump_spec_init_rotary_vane(PumpSpec *spec, double nominal_speed_m3s) {
    if (!spec) return;
    memset(spec, 0, sizeof(PumpSpec));
    spec->type           = PUMP_ROTARY_VANE;
    spec->mechanism      = PUMP_POSITIVE_DISPLACEMENT;
    strcpy(spec->model, "Rotary Vane (std)");
    spec->pumping_speed_m3s    = nominal_speed_m3s;
    spec->throughput_Pam3s     = 1.013e5 * nominal_speed_m3s;  /* at atm inlet */
    spec->ultimate_pressure_Pa = 5.0e-2;   /* Two-stage: 5e-2 Pa */
    spec->max_inlet_pressure_Pa = 1.2e5;
    spec->compression_ratio    = 2.0e6;    /* atm / 5e-2 Pa */
    spec->oil_sealed           = true;
    spec->power_consumption_W  = 750.0 * pow(nominal_speed_m3s / 0.005, 0.5);
    spec->mass_kg              = 30.0 * pow(nominal_speed_m3s / 0.005, 0.3);
    spec->rotational_speed_rpm = 1500.0;   /* typical 4-pole motor */
}

void pump_spec_init_turbomolecular(PumpSpec *spec, double nominal_speed_m3s) {
    if (!spec) return;
    memset(spec, 0, sizeof(PumpSpec));
    spec->type           = PUMP_TURBOMOLECULAR;
    spec->mechanism      = PUMP_MOMENTUM_TRANSFER;
    strcpy(spec->model, "Turbomolecular (std)");
    spec->pumping_speed_m3s    = nominal_speed_m3s;
    spec->ultimate_pressure_Pa = 1.0e-9;   /* With proper backing */
    spec->max_inlet_pressure_Pa = 100.0;   /* Transition to viscous */
    spec->compression_ratio    = 1.0e9;    /* For N2, lower for H2/He */
    spec->oil_sealed           = false;
    spec->power_consumption_W  = 200.0 + 800.0 * nominal_speed_m3s;
    spec->mass_kg              = 15.0 + 30.0 * nominal_speed_m3s;
    spec->rotational_speed_rpm = 48000.0;  /* Typical TMP speed */
}

void pump_spec_init_diffusion(PumpSpec *spec, double nominal_speed_m3s) {
    if (!spec) return;
    memset(spec, 0, sizeof(PumpSpec));
    spec->type           = PUMP_DIFFUSION;
    spec->mechanism      = PUMP_MOMENTUM_TRANSFER;
    strcpy(spec->model, "Oil Diffusion (std)");
    spec->pumping_speed_m3s    = nominal_speed_m3s;
    spec->ultimate_pressure_Pa = 1.0e-8;
    spec->max_inlet_pressure_Pa = 0.1;
    spec->compression_ratio    = 1.0e7;
    spec->oil_sealed           = false;  /* Not oil-sealed, but uses oil vapor */
    spec->power_consumption_W  = 500.0 + 2000.0 * sqrt(nominal_speed_m3s);
    spec->mass_kg              = 20.0 + 50.0 * nominal_speed_m3s;
    spec->rotational_speed_rpm = 0.0;     /* No moving parts */
    spec->cooling_water_Lmin   = 1.0 + 3.0 * nominal_speed_m3s;
}

void pump_spec_init_cryogenic(PumpSpec *spec, double nominal_speed_m3s) {
    if (!spec) return;
    memset(spec, 0, sizeof(PumpSpec));
    spec->type           = PUMP_CRYOGENIC;
    spec->mechanism      = PUMP_ENTRAPMENT;
    strcpy(spec->model, "Cryogenic (std)");
    spec->pumping_speed_m3s    = nominal_speed_m3s;
    spec->ultimate_pressure_Pa = 1.0e-11;
    spec->max_inlet_pressure_Pa = 0.1;
    spec->compression_ratio    = 1.0e13;
    spec->oil_sealed           = false;
    spec->power_consumption_W  = 3000.0 + 5000.0 * nominal_speed_m3s;
    spec->mass_kg              = 40.0 + 100.0 * nominal_speed_m3s;
    spec->rotational_speed_rpm = 0.0;
    spec->cooling_water_Lmin   = 2.0 + 5.0 * nominal_speed_m3s;
}

void pump_spec_init_ion(PumpSpec *spec, double nominal_speed_m3s) {
    if (!spec) return;
    memset(spec, 0, sizeof(PumpSpec));
    spec->type           = PUMP_ION;
    spec->mechanism      = PUMP_ENTRAPMENT;
    strcpy(spec->model, "Sputter Ion (std)");
    spec->pumping_speed_m3s    = nominal_speed_m3s;
    spec->ultimate_pressure_Pa = 1.0e-11;
    spec->max_inlet_pressure_Pa = 0.01;
    spec->compression_ratio    = 1.0e12;
    spec->oil_sealed           = false;
    spec->power_consumption_W  = 100.0 + 500.0 * nominal_speed_m3s;
    spec->mass_kg              = 10.0 + 50.0 * nominal_speed_m3s;
    spec->rotational_speed_rpm = 0.0;
}

void pump_spec_init_scroll(PumpSpec *spec, double nominal_speed_m3s) {
    if (!spec) return;
    memset(spec, 0, sizeof(PumpSpec));
    spec->type           = PUMP_SCROLL;
    spec->mechanism      = PUMP_POSITIVE_DISPLACEMENT;
    strcpy(spec->model, "Scroll (std)");
    spec->pumping_speed_m3s    = nominal_speed_m3s;
    spec->ultimate_pressure_Pa = 1.0;
    spec->max_inlet_pressure_Pa = 1.2e5;
    spec->compression_ratio    = 1.2e5;
    spec->oil_sealed           = false;
    spec->power_consumption_W  = 200.0 * pow(nominal_speed_m3s / 0.001, 0.4);
    spec->mass_kg              = 20.0 * pow(nominal_speed_m3s / 0.001, 0.3);
    spec->rotational_speed_rpm = 1700.0;
}

void pump_spec_init_roots(PumpSpec *spec, double nominal_speed_m3s) {
    if (!spec) return;
    memset(spec, 0, sizeof(PumpSpec));
    spec->type           = PUMP_ROOTS;
    spec->mechanism      = PUMP_POSITIVE_DISPLACEMENT;
    strcpy(spec->model, "Roots Blower (std)");
    spec->pumping_speed_m3s    = nominal_speed_m3s;
    spec->ultimate_pressure_Pa = 0.1;
    spec->max_inlet_pressure_Pa = 1.0e4;
    spec->compression_ratio    = 50.0;     /* Roots blowers have limited K0 */
    spec->oil_sealed           = false;
    spec->power_consumption_W  = 1500.0 * pow(nominal_speed_m3s / 0.1, 0.6);
    spec->mass_kg              = 50.0 * pow(nominal_speed_m3s / 0.1, 0.5);
    spec->rotational_speed_rpm = 3000.0;
}

/* ============================================================================
 * L5: Pump Selection Algorithm
 * ============================================================================ */

/**
 * Speed coefficient for scaling pump models.
 * Maps required speed to nearest standard pump size.
 */
static double standard_pump_size_m3s(PumpType type, double required_speed_m3s) {
    /* Standard pump sizes (approximate geometric progression) */
    static const double sizes[] = {
        1.0e-4, 2.5e-4, 5.0e-4,
        1.0e-3, 2.5e-3, 5.0e-3,
        1.0e-2, 2.5e-2, 5.0e-2,
        1.0e-1, 2.5e-1, 5.0e-1,
        1.0, 2.5, 5.0
    };
    static const int n_sizes = 14;

    double best = sizes[0];
    for (int i = 1; i < n_sizes; i++) {
        if (fabs(sizes[i] - required_speed_m3s) < fabs(best - required_speed_m3s)) {
            best = sizes[i];
        }
    }
    /* At minimum, ensure the size meets requirement */
    if (best < required_speed_m3s && best < sizes[n_sizes-1]) {
        for (int i = 0; i < n_sizes; i++) {
            if (sizes[i] >= required_speed_m3s) {
                best = sizes[i];
                break;
            }
        }
    }
    (void)type;
    return best;
}

int pump_select_system(double target_pressure_Pa, double required_speed_m3s,
                        bool clean_required, double budget_factor,
                        PumpSpec *primary_pump, PumpSpec *roughing_pump) {
    if (!primary_pump || !roughing_pump) return -1;
    if (target_pressure_Pa <= 0.0 || required_speed_m3s <= 0.0) return -1;
    if (budget_factor <= 0.0) return -1;

    PumpType best_hv;
    double speed_hv = standard_pump_size_m3s(PUMP_UNKNOWN, required_speed_m3s);

    /* Select high-vacuum pump based on pressure and cleanliness */
    if (target_pressure_Pa <= 1e-9) {
        /* UHV/XHV range */
        if (clean_required) {
            best_hv = PUMP_CRYOGENIC;
        } else {
            best_hv = (budget_factor >= 1.5) ? PUMP_CRYOGENIC : PUMP_ION;
        }
    } else if (target_pressure_Pa <= 1e-6) {
        /* High vacuum */
        if (clean_required) {
            best_hv = (budget_factor >= 1.2) ? PUMP_TURBOMOLECULAR : PUMP_ION;
        } else {
            best_hv = (budget_factor >= 1.0) ? PUMP_TURBOMOLECULAR : PUMP_DIFFUSION;
        }
    } else if (target_pressure_Pa <= 1e-1) {
        /* Medium vacuum */
        best_hv = (clean_required) ? PUMP_SCROLL : PUMP_ROOTS;
        /* May need backing */
    } else {
        /* Low vacuum */
        best_hv = (clean_required) ? PUMP_SCROLL : PUMP_ROTARY_VANE;
    }

    /* Select roughing/backing pump */
    PumpType best_roughing;
    double speed_roughing = 0.0;
    if (clean_required) {
        best_roughing = PUMP_SCROLL;
        speed_roughing = speed_hv * 0.2;  /* Roughing typically 20% of HV speed */
    } else {
        best_roughing = PUMP_ROTARY_VANE;
        speed_roughing = speed_hv * 0.1;
    }
    speed_roughing = standard_pump_size_m3s(PUMP_UNKNOWN, speed_roughing);

    /* Initialize specs */
    switch (best_hv) {
        case PUMP_TURBOMOLECULAR:
            pump_spec_init_turbomolecular(primary_pump, speed_hv); break;
        case PUMP_DIFFUSION:
            pump_spec_init_diffusion(primary_pump, speed_hv); break;
        case PUMP_CRYOGENIC:
            pump_spec_init_cryogenic(primary_pump, speed_hv); break;
        case PUMP_ION:
            pump_spec_init_ion(primary_pump, speed_hv); break;
        case PUMP_SCROLL:
            pump_spec_init_scroll(primary_pump, speed_hv); break;
        case PUMP_ROOTS:
            pump_spec_init_roots(primary_pump, speed_hv); break;
        default:
            pump_spec_init_rotary_vane(primary_pump, speed_hv); break;
    }

    switch (best_roughing) {
        case PUMP_SCROLL:
            pump_spec_init_scroll(roughing_pump, speed_roughing); break;
        default:
            pump_spec_init_rotary_vane(roughing_pump, speed_roughing); break;
    }

    return 0;
}

double pump_calc_backing_speed(double S_HV_m3s, double p_in_HV_Pa,
                                double p_foreline_max_Pa) {
    if (S_HV_m3s <= 0.0 || p_in_HV_Pa <= 0.0 || p_foreline_max_Pa <= 0.0) return 0.0;
    return S_HV_m3s * p_in_HV_Pa / p_foreline_max_Pa;
}

/* ============================================================================
 * L5: Pump Speed Curve Operations
 * ============================================================================ */

void pump_speed_curve_create(PumpingSpeedCurve *curve, PumpType type,
                              const SpeedCurvePoint *points, size_t n_points) {
    if (!curve || !points || n_points == 0) return;
    memset(curve, 0, sizeof(PumpingSpeedCurve));
    curve->type     = type;
    curve->n_points = n_points;
    curve->points   = (SpeedCurvePoint*)malloc(n_points * sizeof(SpeedCurvePoint));
    if (!curve->points) return;
    memcpy(curve->points, points, n_points * sizeof(SpeedCurvePoint));

    /* Find min/max */
    curve->p_min_Pa  = points[0].pressure_Pa;
    curve->p_max_Pa  = points[0].pressure_Pa;
    curve->S_max_m3s = points[0].speed_m3s;
    for (size_t i = 1; i < n_points; i++) {
        if (points[i].pressure_Pa < curve->p_min_Pa) curve->p_min_Pa = points[i].pressure_Pa;
        if (points[i].pressure_Pa > curve->p_max_Pa) curve->p_max_Pa = points[i].pressure_Pa;
        if (points[i].speed_m3s > curve->S_max_m3s) curve->S_max_m3s = points[i].speed_m3s;
    }
}

void pump_speed_curve_destroy(PumpingSpeedCurve *curve) {
    if (!curve) return;
    free(curve->points);
    curve->points = NULL;
    curve->n_points = 0;
}

double pump_speed_curve_interpolate(const PumpingSpeedCurve *curve,
                                     double pressure_Pa) {
    if (!curve || !curve->points || curve->n_points == 0) return 0.0;
    if (pressure_Pa < curve->p_min_Pa || pressure_Pa > curve->p_max_Pa) return 0.0;

    /* Binary search for interval */
    size_t lo = 0, hi = curve->n_points - 1;
    while (lo < hi) {
        size_t mid = (lo + hi + 1) / 2;
        if (curve->points[mid].pressure_Pa <= pressure_Pa) {
            lo = mid;
        } else {
            hi = mid - 1;
        }
    }

    if (lo >= curve->n_points - 1) {
        return curve->points[curve->n_points - 1].speed_m3s;
    }

    /* Log-log interpolation */
    double p1 = curve->points[lo].pressure_Pa;
    double p2 = curve->points[lo + 1].pressure_Pa;
    double S1 = curve->points[lo].speed_m3s;
    double S2 = curve->points[lo + 1].speed_m3s;

    if (p1 <= 0.0 || p2 <= 0.0 || S1 <= 0.0 || S2 <= 0.0) {
        /* Fall back to linear interpolation */
        double frac = (pressure_Pa - p1) / (p2 - p1);
        return S1 + frac * (S2 - S1);
    }

    double log_p  = log(pressure_Pa);
    double log_p1 = log(p1);
    double log_p2 = log(p2);
    double log_S1 = log(S1);
    double log_S2 = log(S2);

    double frac = (log_p - log_p1) / (log_p2 - log_p1);
    return exp(log_S1 + frac * (log_S2 - log_S1));
}

/* ============================================================================
 * L5: Default Speed Curve Generators
 * ============================================================================ */

#define CURVE_DEFAULT_NPOINTS  25

void pump_speed_curve_default_rotary_vane(PumpingSpeedCurve *curve,
                                           double S_max_m3s,
                                           double ultimate_pressure_Pa) {
    if (!curve) return;
    SpeedCurvePoint pts[CURVE_DEFAULT_NPOINTS];

    double p_min = ultimate_pressure_Pa * 1.1;
    double p_max = 1.013e5;
    double p_knee = ultimate_pressure_Pa * 100.0;  /* Speed starts dropping */

    for (int i = 0; i < CURVE_DEFAULT_NPOINTS; i++) {
        double t = (double)i / (CURVE_DEFAULT_NPOINTS - 1);
        double p = p_min * pow(p_max / p_min, t);  /* log-spaced */

        double S;
        if (p < p_knee) {
            /* Loss of compression approaching ultimate */
            S = S_max_m3s * (p - ultimate_pressure_Pa) / (p_knee - ultimate_pressure_Pa);
            if (S < 0.0) S = 0.0;
        } else {
            S = S_max_m3s;  /* Constant speed in operating range */
        }

        pts[i].pressure_Pa = p;
        pts[i].speed_m3s   = S;
    }

    pump_speed_curve_create(curve, PUMP_ROTARY_VANE, pts, CURVE_DEFAULT_NPOINTS);
}

void pump_speed_curve_default_tmp(PumpingSpeedCurve *curve, double S_max_m3s) {
    if (!curve) return;
    SpeedCurvePoint pts[CURVE_DEFAULT_NPOINTS];

    double p_min = 1.0e-9;
    double p_max = 100.0;
    double p_transition = 1.0;  /* Onset of viscous effects */

    for (int i = 0; i < CURVE_DEFAULT_NPOINTS; i++) {
        double t = (double)i / (CURVE_DEFAULT_NPOINTS - 1);
        double p = p_min * pow(p_max / p_min, t);

        double S;
        if (p <= p_transition) {
            S = S_max_m3s;  /* Flat in molecular flow */
        } else {
            /* Degrades in transition/viscous flow */
            double ratio = p / p_transition;
            S = S_max_m3s / (1.0 + 0.5 * log10(ratio) * log10(ratio));
            if (S < 0.1 * S_max_m3s) S = 0.1 * S_max_m3s;
        }

        pts[i].pressure_Pa = p;
        pts[i].speed_m3s   = S;
    }

    pump_speed_curve_create(curve, PUMP_TURBOMOLECULAR, pts, CURVE_DEFAULT_NPOINTS);
}

void pump_speed_curve_default_diffusion(PumpingSpeedCurve *curve,
                                         double S_max_m3s) {
    if (!curve) return;
    SpeedCurvePoint pts[CURVE_DEFAULT_NPOINTS];

    double p_min = 1.0e-9;
    double p_max = 0.1;
    double p_critical = 0.05;  /* Critical inlet pressure */

    for (int i = 0; i < CURVE_DEFAULT_NPOINTS; i++) {
        double t = (double)i / (CURVE_DEFAULT_NPOINTS - 1);
        double p = p_min * pow(p_max / p_min, t);

        double S;
        if (p <= p_critical) {
            S = S_max_m3s;
        } else {
            S = S_max_m3s * exp(-5.0 * (p - p_critical) / p_critical);
            if (S < 0.01 * S_max_m3s) S = 0.01 * S_max_m3s;
        }

        pts[i].pressure_Pa = p;
        pts[i].speed_m3s   = S;
    }

    pump_speed_curve_create(curve, PUMP_DIFFUSION, pts, CURVE_DEFAULT_NPOINTS);
}

/* ============================================================================
 * L5: Pump-Down Time Calculations
 * ============================================================================ */

double pump_down_time_simple(double volume_m3, double S_eff_m3s,
                              double p_initial_Pa, double p_final_Pa) {
    if (volume_m3 <= 0.0 || S_eff_m3s <= 0.0) return INFINITY;
    if (p_initial_Pa <= p_final_Pa) return 0.0;
    if (p_final_Pa <= 0.0 || p_initial_Pa <= 0.0) return INFINITY;
    return (volume_m3 / S_eff_m3s) * log(p_initial_Pa / p_final_Pa);
}

double pump_down_time_with_outgassing(double volume_m3, double S_eff_m3s,
                                       double p_initial_Pa, double p_final_Pa,
                                       double outgassing_rate_Pam3s) {
    if (volume_m3 <= 0.0 || S_eff_m3s <= 0.0) return INFINITY;
    if (p_initial_Pa <= p_final_Pa) return 0.0;

    /* Ultimate pressure limited by outgassing */
    double p_ult = outgassing_rate_Pam3s / S_eff_m3s;
    if (p_final_Pa <= p_ult + EPSILON) return INFINITY;  /* Cannot reach */
    if (p_initial_Pa <= p_ult) return INFINITY;

    double numerator   = p_initial_Pa - p_ult;
    double denominator = p_final_Pa - p_ult;

    if (numerator <= 0.0 || denominator <= 0.0) return INFINITY;

    return (volume_m3 / S_eff_m3s) * log(numerator / denominator);
}

double pump_down_time_two_stage(double volume_m3,
                                 double S_roughing_m3s, double S_hv_m3s,
                                 double p_initial_Pa, double p_crossover_Pa,
                                 double p_final_Pa,
                                 double outgassing_rate_Pam3s,
                                 double *t_phase1_s, double *t_phase2_s) {
    /* Phase 1: Roughing (no outgassing significant at high pressures) */
    double t1 = pump_down_time_simple(volume_m3, S_roughing_m3s,
                                       p_initial_Pa, p_crossover_Pa);
    if (t_phase1_s) *t_phase1_s = t1;

    /* Phase 2: High vacuum (outgassing becomes dominant) */
    double t2 = pump_down_time_with_outgassing(volume_m3, S_hv_m3s,
                                                p_crossover_Pa, p_final_Pa,
                                                outgassing_rate_Pam3s);
    if (t_phase2_s) *t_phase2_s = t2;

    if (isinf(t1) || isinf(t2)) return INFINITY;
    return t1 + t2;
}