#ifndef VACUUM_TYPES_H
#define VACUUM_TYPES_H

#include <stddef.h>
#include <stdint.h>
#include <stdbool.h>

typedef enum {
    VACUUM_LOW          = 0,
    VACUUM_MEDIUM       = 1,
    VACUUM_HIGH         = 2,
    VACUUM_ULTRA_HIGH   = 3,
    VACUUM_EXTREME_HIGH = 4
} VacuumRegime;

#define VACUUM_PA_TO_TORR       (7.50062e-3)
#define VACUUM_PA_TO_MBAR       (1.0e-2)
#define VACUUM_PA_TO_ATM        (9.86923e-6)
#define VACUUM_PA_TO_PSI        (1.45038e-4)
#define VACUUM_PA_TO_MICRON     (7.50062)
#define VACUUM_TORR_TO_PA       (133.322)
#define VACUUM_MBAR_TO_PA       (100.0)
#define VACUUM_ATM_TO_PA        (101325.0)
#define VACUUM_STP_TEMPERATURE  (273.15)
#define VACUUM_STP_PRESSURE_PA  (101325.0)
#define VACUUM_ROOM_TEMPERATURE (296.15)

typedef enum {
    PUMP_POSITIVE_DISPLACEMENT  = 0,
    PUMP_MOMENTUM_TRANSFER      = 1,
    PUMP_ENTRAPMENT             = 2,
    PUMP_KINETIC                = 3
} PumpMechanism;

typedef enum {
    PUMP_ROTARY_VANE        = 0,
    PUMP_ROTARY_PISTON      = 1,
    PUMP_SCROLL             = 2,
    PUMP_DIAPHRAGM          = 3,
    PUMP_PISTON             = 4,
    PUMP_CLAW               = 5,
    PUMP_SCREW              = 6,
    PUMP_LIQUID_RING        = 7,
    PUMP_ROOTS              = 8,
    PUMP_TURBOMOLECULAR     = 9,
    PUMP_MOLECULAR_DRAG     = 10,
    PUMP_DIFFUSION          = 11,
    PUMP_VAPOR_BOOSTER      = 12,
    PUMP_STEAM_EJECTOR      = 13,
    PUMP_CRYOGENIC          = 14,
    PUMP_SORPTION           = 15,
    PUMP_ION                = 16,
    PUMP_GETTER             = 17,
    PUMP_CRYOSORPTION       = 18,
    PUMP_UNKNOWN            = 99
} PumpType;

typedef enum {
    GAUGE_MECHANICAL           = 0,
    GAUGE_THERMAL_CONDUCTIVITY = 1,
    GAUGE_IONIZATION           = 2,
    GAUGE_SPINNING_ROTOR       = 3,
    GAUGE_VISCOSITY            = 4,
    GAUGE_OPTICAL              = 5
} GaugePrinciple;

typedef enum {
    GAUGE_BOURDON             = 0,
    GAUGE_CAPACITANCE_MANOMETER = 1,
    GAUGE_PIEZORESISTIVE      = 2,
    GAUGE_MCLEOD              = 3,
    GAUGE_PIRANI              = 4,
    GAUGE_THERMOCOUPLE        = 5,
    GAUGE_THERMISTOR          = 6,
    GAUGE_CONVECTION_ENHANCED = 7,
    GAUGE_HOT_CATHODE_BA      = 8,
    GAUGE_COLD_CATHODE_PENNING = 9,
    GAUGE_COLD_CATHODE_MAGNETRON = 10,
    GAUGE_EXTRACTOR           = 11,
    GAUGE_HOT_CATHODE_SCHULZ  = 12,
    GAUGE_SPINNING_ROTOR_FG   = 13,
    GAUGE_QUADRUPOLE_RGA      = 14,
    GAUGE_PARTIAL_PRESSURE    = 15,
    GAUGE_UNKNOWN             = 99
} GaugeType;

typedef enum {
    GAS_N2       = 0,
    GAS_O2       = 1,
    GAS_AR       = 2,
    GAS_HE       = 3,
    GAS_H2       = 4,
    GAS_H2O      = 5,
    GAS_CO2      = 6,
    GAS_CO       = 7,
    GAS_CH4      = 8,
    GAS_NE       = 9,
    GAS_KR       = 10,
    GAS_XE       = 11,
    GAS_SF6      = 12,
    GAS_CF4      = 13,
    GAS_DRY_AIR  = 14
} GasSpecies;

typedef struct {
    PumpType    type;
    PumpMechanism mechanism;
    char        model[64];
    double      inlet_pressure_Pa;
    double      outlet_pressure_Pa;
    double      pumping_speed_m3s;
    double      throughput_Pam3s;
    double      ultimate_pressure_Pa;
    double      max_inlet_pressure_Pa;
    double      compression_ratio;
    double      power_consumption_W;
    double      mass_kg;
    double      cooling_water_Lmin;
    bool        oil_sealed;
    double      rotational_speed_rpm;
} PumpSpec;

typedef struct {
    GaugeType       type;
    GaugePrinciple  principle;
    char            model[64];
    double          p_min_Pa;
    double          p_max_Pa;
    double          accuracy_pct;
    double          repeatability_pct;
    double          sensitivity_A_Pa;
    bool            gas_dependent;
    double          response_time_ms;
    double          filament_power_W;
    double          magnet_field_T;
} GaugeSpec;

typedef struct {
    GasSpecies  species;
    char        name[16];
    char        formula[8];
    double      molar_mass_kg;
    double      molecular_mass_kg;
    double      collision_diameter_m;
    double      ionization_potential_eV;
    double      gauge_sensitivity_factor;
    double      specific_heat_ratio;
} GasProperties;

typedef struct {
    double      volume_m3;
    double      pressure_Pa;
    double      temperature_K;
    double      surface_area_m2;
    double      outgassing_rate_Pam3s;
    double      leak_rate_Pam3s;
    double      gas_load_Pam3s;
    double      pumping_speed_effective_m3s;
    double      conductance_m3s;
} VacuumChamber;

typedef struct {
    double      knudsen_number;
    double      reynolds_number;
    double      mach_number;
} FlowDimensionlessNumbers;

typedef struct {
    double      pressure_Pa;
    double      speed_m3s;
} SpeedCurvePoint;

typedef struct {
    PumpType        type;
    size_t          n_points;
    SpeedCurvePoint *points;
    double          S_max_m3s;
    double          p_min_Pa;
    double          p_max_Pa;
} PumpingSpeedCurve;

typedef struct {
    PumpSpec    roughing_pump;
    PumpSpec    high_vacuum_pump;
    PumpSpec    *backing_pump;
    size_t      n_gauges;
    GaugeSpec   *gauges;
    VacuumChamber chamber;
    double      roughing_line_conductance_m3s;
    double      hi_vac_line_conductance_m3s;
    double      valve_conductance_m3s;
} VacuumSystemConfig;

/* ============================================================================
 * L1: Utility Functions — Unit Conversions
 * ============================================================================ */

double vacuum_pa_to_torr(double pa);
double vacuum_torr_to_pa(double torr);
double vacuum_pa_to_mbar(double pa);
double vacuum_mbar_to_pa(double mbar);
double vacuum_pa_to_atm(double pa);
double vacuum_atm_to_pa(double atm);

/* ============================================================================
 * L1: Type Descriptor Functions
 * ============================================================================ */

const char* vacuum_regime_name(VacuumRegime regime);
void vacuum_regime_description(VacuumRegime regime, char *buf, size_t bufsz);

const char* pump_type_name(PumpType type);
void pump_type_pressure_range(PumpType type, double *p_min, double *p_max);
bool pump_is_dry(PumpType type);

const char* gauge_type_name(GaugeType type);

const char* gas_species_name(GasSpecies species);

#endif