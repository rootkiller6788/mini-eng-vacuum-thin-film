#ifndef VACUUM_ANALYSIS_H
#define VACUUM_ANALYSIS_H
#include <stddef.h>
#include "vacuum_leak_types.h"

/* Statistical analysis for leak rate measurements */
typedef struct {
    double   mean;
    double   std_dev;
    double   min_val;
    double   max_val;
    double   median;
    double   percentile_95;
    size_t   sample_count;
    double   confidence_interval_95[2];
} LeakRateStatistics;

/* Trend analysis for long-term monitoring */
typedef enum {
    TREND_STABLE      = 0,
    TREND_INCREASING  = 1,
    TREND_DECREASING  = 2,
    TREND_CYCLIC      = 3,
    TREND_CHAOTIC     = 4
} TrendType;

typedef struct {
    double   *time_points;
    double   *leak_rates;
    size_t   num_points;
    double   slope;
    double   intercept;
    double   r_squared;
    TrendType trend;
} LeakTrend;

/* Cost-benefit analysis for leak repair */
typedef struct {
    double   repair_cost;
    double   downtime_cost;
    double   gas_loss_cost_per_year;
    double   contamination_risk_cost;
    double   payback_period_years;
    double   net_present_value;
    int      recommended_action;
} LeakRepairAnalysis;

#ifdef __cplusplus
extern "C" {
#endif

void leak_rate_statistics_compute(const double *measurements, size_t n, LeakRateStatistics *stats);
void leak_trend_init(LeakTrend *trend, const double *times, const double *rates, size_t n);
TrendType leak_trend_classify(const LeakTrend *trend);
void leak_trend_forecast(const LeakTrend *trend, double future_time, double *predicted_rate, double *uncertainty);
void leak_repair_analysis_compute(LeakRepairAnalysis *analysis, double leak_rate, double gas_cost_per_m3);
int leak_repair_decision(const LeakRepairAnalysis *analysis);

#ifdef __cplusplus
}
#endif
#endif
