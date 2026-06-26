#ifndef VACUUM_DETECTION_H
#define VACUUM_DETECTION_H
#include <stdint.h>
#include "vacuum_leak_types.h"

/* Leak detection strategy configuration */
typedef enum {
    STRATEGY_SEQUENTIAL = 0,
    STRATEGY_BINARY_SEARCH = 1,
    STRATEGY_GRID_SCAN = 2,
    STRATEGY_RANDOM_SAMPLING = 3,
    STRATEGY_BAYESIAN_ADAPTIVE = 4
} DetectionStrategy;

/* Leak test procedure step */
typedef struct {
    int      step_number;
    char     action[64];
    double   duration_s;
    double   target_pressure;
    double   stabilization_time;
    uint32_t flags;
} LeakTestStep;

/* Leak test procedure (sequence of steps) */
typedef struct {
    char          procedure_name[64];
    LeakTestStep  *steps;
    size_t        num_steps;
    double        total_duration;
    double        acceptance_criterion;
} LeakTestProcedure;

/* Detector calibration record */
typedef struct {
    double   calibration_date;
    double   calibration_factor;
    double   reference_leak_rate;
    double   uncertainty_percent;
    char     reference_standard[32];
    char     calibrated_by[32];
    double   next_calibration_due;
} CalibrationRecord;

#define CAL_FLAG_EXPIRED    (1u<<0)
#define CAL_FLAG_NIST_TRACE (1u<<1)

#ifdef __cplusplus
extern "C" {
#endif

void detection_strategy_name(DetectionStrategy s, char *buf, size_t size);
double optimal_scan_speed(DetectionStrategy s, double area, double sensitivity, double time_limit);
void leak_test_procedure_init(LeakTestProcedure *proc, const char *name);
void leak_test_procedure_add_step(LeakTestProcedure *proc, const LeakTestStep *step);
int calibration_record_is_valid(const CalibrationRecord *cal, double current_date);

#ifdef __cplusplus
}
#endif
#endif
