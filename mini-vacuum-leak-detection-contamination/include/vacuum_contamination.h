#ifndef VACUUM_CONTAMINATION_H
#define VACUUM_CONTAMINATION_H
#include <stddef.h>

/* Contamination-specific type forward declarations */
/* These complement vacuum_leak_types.h */

/* Surface cleanliness levels per IEST-STD-CC1246 */
typedef enum {
    CLEAN_LEVEL_50  = 50,
    CLEAN_LEVEL_100 = 100,
    CLEAN_LEVEL_200 = 200,
    CLEAN_LEVEL_300 = 300,
    CLEAN_LEVEL_500 = 500,
    CLEAN_LEVEL_750 = 750,
    CLEAN_LEVEL_1000 = 1000
} SurfaceCleanlinessLevel;

/* Particle fallout rate categories */
typedef enum {
    FALLOUT_CRITICAL   = 0,
    FALLOUT_CONTROLLED = 1,
    FALLOUT_MONITORED  = 2,
    FALLOUT_UNCONTROLLED = 3
} FalloutCategory;

/* Contamination event record for tracking */
typedef struct {
    double   timestamp;
    int      event_type;
    char     description[128];
    double   severity;
    double   location[3];
    uint32_t flags;
} ContaminationEvent;

#define CONTAM_EVENT_FLAG_CRITICAL  (1u<<0)
#define CONTAM_EVENT_FLAG_RESOLVED  (1u<<1)
#define CONTAM_EVENT_FLAG_RECURRING (1u<<2)

/* Environmental monitoring data point */
typedef struct {
    double   temperature;
    double   humidity;
    double   pressure;
    double   particle_count_0_5um;
    double   particle_count_5_0um;
    double   amc_total_ppb;
    double   esd_voltage;
    uint32_t timestamp;
} EnvironmentSample;

#ifdef __cplusplus
extern "C" {
#endif

const char *surface_cleanliness_level_name(SurfaceCleanlinessLevel level);
double fallout_rate_to_category(double particles_per_m2_per_hour, FalloutCategory *cat);
void contamination_event_init(ContaminationEvent *evt);
void environment_sample_record(EnvironmentSample *sample);

#ifdef __cplusplus
}
#endif
#endif
