/**
 * vacuum_types.c
 * ==============
 * Implementations of core vacuum technology data structures: gas properties,
 * unit conversions, regime classification, and type descriptor functions.
 *
 * Reference: O'Hanlon, J.F. (2003) "A User's Guide to Vacuum Technology"
 * Knowledge coverage: L1 Definitions, L2 Core Concepts, L3 Engineering Quantities
 */

#include "vacuum_types.h"
#include <math.h>
#include <string.h>
#include <stdio.h>

/* ============================================================================
 * Physical Constants
 * ============================================================================ */

#define BOLTZMANN_CONSTANT  (1.380649e-23)  /* k_B (J/K), SI 2019 */
#define AVOGADRO_NUMBER     (6.02214076e23) /* N_A (mol^{-1}), SI 2019 */
#define UNIVERSAL_GAS_CONST (8.314462618)   /* R = k_B * N_A (J/(mol?K)) */
#define MOLECULAR_MASS_N2   (4.652e-26)     /* N2 molecule mass (kg) */
#define MOLECULAR_MASS_O2   (5.314e-26)     /* O2 molecule mass (kg) */
#define MOLECULAR_MASS_AR   (6.634e-26)     /* Ar atom mass (kg) */
#define MOLECULAR_MASS_HE   (6.646e-27)     /* He atom mass (kg) */
#define MOLECULAR_MASS_H2   (3.347e-27)     /* H2 molecule mass (kg) */
#define MOLECULAR_MASS_H2O  (2.991e-26)     /* H2O molecule mass (kg) */
#define MOLECULAR_MASS_CO2  (7.308e-26)     /* CO2 molecule mass (kg) */
#define MOLECULAR_MASS_CO   (4.651e-26)     /* CO molecule mass (kg) */
#define MOLECULAR_MASS_CH4  (2.664e-26)     /* CH4 molecule mass (kg) */
#define MOLECULAR_MASS_NE   (3.351e-26)     /* Ne atom mass (kg) */
#define MOLECULAR_MASS_KR   (1.391e-25)     /* Kr atom mass (kg) */
#define MOLECULAR_MASS_XE   (2.180e-25)     /* Xe atom mass (kg) */
#define MOLECULAR_MASS_SF6  (2.427e-25)     /* SF6 molecule mass (kg) */
#define MOLECULAR_MASS_CF4  (1.462e-25)     /* CF4 molecule mass (kg) */
#define MOLECULAR_MASS_AIR  (4.810e-26)     /* Dry air effective mass (kg) */

#define MOLAR_MASS_N2   (28.0134e-3)   /* N2 molar mass (kg/mol) */
#define MOLAR_MASS_O2   (31.9988e-3)   /* O2 molar mass (kg/mol) */
#define MOLAR_MASS_AR   (39.948e-3)    /* Ar molar mass (kg/mol) */
#define MOLAR_MASS_HE   (4.002602e-3)  /* He molar mass (kg/mol) */
#define MOLAR_MASS_H2   (2.01588e-3)   /* H2 molar mass (kg/mol) */
#define MOLAR_MASS_H2O  (18.01528e-3)  /* H2O molar mass (kg/mol) */
#define MOLAR_MASS_CO2  (44.0095e-3)   /* CO2 molar mass (kg/mol) */
#define MOLAR_MASS_CO   (28.0101e-3)   /* CO molar mass (kg/mol) */
#define MOLAR_MASS_CH4  (16.0425e-3)   /* CH4 molar mass (kg/mol) */
#define MOLAR_MASS_NE   (20.1797e-3)   /* Ne molar mass (kg/mol) */
#define MOLAR_MASS_KR   (83.798e-3)    /* Kr molar mass (kg/mol) */
#define MOLAR_MASS_XE   (131.293e-3)   /* Xe molar mass (kg/mol) */
#define MOLAR_MASS_SF6  (146.0554e-3)  /* SF6 molar mass (kg/mol) */
#define MOLAR_MASS_CF4  (88.0043e-3)   /* CF4 molar mass (kg/mol) */
#define MOLAR_MASS_AIR  (28.9647e-3)   /* Dry air molar mass (kg/mol) */

/* Collision diameters from kinetic theory (CRC Handbook) */
#define COLL_DIAM_N2   (3.64e-10)   /* N2 (m) */
#define COLL_DIAM_O2   (3.46e-10)   /* O2 (m) */
#define COLL_DIAM_AR   (3.40e-10)   /* Ar (m) */
#define COLL_DIAM_HE   (2.18e-10)   /* He (m) */
#define COLL_DIAM_H2   (2.75e-10)   /* H2 (m) */
#define COLL_DIAM_H2O  (2.65e-10)   /* H2O (m) */
#define COLL_DIAM_CO2  (3.30e-10)   /* CO2 (m) */
#define COLL_DIAM_CO   (3.69e-10)   /* CO (m) */
#define COLL_DIAM_CH4  (3.80e-10)   /* CH4 (m) */
#define COLL_DIAM_NE   (2.35e-10)   /* Ne (m) */
#define COLL_DIAM_KR   (4.00e-10)   /* Kr (m) */
#define COLL_DIAM_XE   (4.40e-10)   /* Xe (m) */
#define COLL_DIAM_SF6  (5.50e-10)   /* SF6 (m) */
#define COLL_DIAM_CF4  (4.70e-10)   /* CF4 (m) */
#define COLL_DIAM_AIR  (3.66e-10)   /* Dry air effective (m) */

/* First ionization potentials (eV) from NIST */
#define ION_POT_N2   (15.58)
#define ION_POT_O2   (12.07)
#define ION_POT_AR   (15.76)
#define ION_POT_HE   (24.59)
#define ION_POT_H2   (15.43)
#define ION_POT_H2O  (12.62)
#define ION_POT_CO2  (13.78)
#define ION_POT_CO   (14.01)
#define ION_POT_CH4  (12.61)
#define ION_POT_NE   (21.56)
#define ION_POT_KR   (14.00)
#define ION_POT_XE   (12.13)
#define ION_POT_SF6  (15.33)
#define ION_POT_CF4  (15.90)
#define ION_POT_AIR  (15.30)

/* Specific heat ratio gamma = cp/cv */
#define GAMMA_N2   (1.40)
#define GAMMA_O2   (1.40)
#define GAMMA_AR   (1.67)
#define GAMMA_HE   (1.67)
#define GAMMA_H2   (1.41)
#define GAMMA_H2O  (1.33)
#define GAMMA_CO2  (1.30)
#define GAMMA_CO   (1.40)
#define GAMMA_CH4  (1.31)
#define GAMMA_NE   (1.67)
#define GAMMA_KR   (1.67)
#define GAMMA_XE   (1.67)
#define GAMMA_SF6  (1.09)
#define GAMMA_CF4  (1.20)
#define GAMMA_AIR  (1.40)

/* Ion gauge sensitivity factors relative to N2 = 1.0 (O'Hanlon Table 5.1) */
#define SENS_N2   (1.00)
#define SENS_O2   (0.84)
#define SENS_AR   (1.29)
#define SENS_HE   (0.15)
#define SENS_H2   (0.46)
#define SENS_H2O  (0.89)
#define SENS_CO2  (1.36)
#define SENS_CO   (1.05)
#define SENS_CH4  (1.40)
#define SENS_NE   (0.24)
#define SENS_KR   (1.82)
#define SENS_XE   (2.60)
#define SENS_SF6  (2.50)
#define SENS_CF4  (1.80)
#define SENS_AIR  (0.98)

/* ============================================================================
 * L1: Unit Conversion Functions
 * ============================================================================ */

/**
 * Convert Pascal to Torr.
 * 1 Torr = 1/760 atm = 101325/760 Pa = 133.322368... Pa
 *
 * @param pa  Pressure in Pascal
 * @return Pressure in Torr
 * Complexity: O(1)
 */
double vacuum_pa_to_torr(double pa) {
    return pa * VACUUM_PA_TO_TORR;
}

/**
 * Convert Torr to Pascal.
 *
 * @param torr  Pressure in Torr (mmHg)
 * @return Pressure in Pascal
 * Complexity: O(1)
 */
double vacuum_torr_to_pa(double torr) {
    return torr * VACUUM_TORR_TO_PA;
}

/**
 * Convert Pascal to mbar (millibar).
 * 1 mbar = 100 Pa
 *
 * @param pa  Pressure in Pascal
 * @return Pressure in mbar
 * Complexity: O(1)
 */
double vacuum_pa_to_mbar(double pa) {
    return pa * VACUUM_PA_TO_MBAR;
}

/**
 * Convert mbar to Pascal.
 *
 * @param mbar  Pressure in mbar
 * @return Pressure in Pascal
 * Complexity: O(1)
 */
double vacuum_mbar_to_pa(double mbar) {
    return mbar * VACUUM_MBAR_TO_PA;
}

/**
 * Convert Pascal to atmosphere.
 *
 * @param pa  Pressure in Pascal
 * @return Pressure in atm
 * Complexity: O(1)
 */
double vacuum_pa_to_atm(double pa) {
    return pa * VACUUM_PA_TO_ATM;
}

/**
 * Convert atm to Pascal.
 *
 * @param atm  Pressure in atmosphere
 * @return Pressure in Pascal
 * Complexity: O(1)
 */
double vacuum_atm_to_pa(double atm) {
    return atm * VACUUM_ATM_TO_PA;
}

/* ============================================================================
 * L1: Vacuum Regime Classification
 * ============================================================================ */

/**
 * Determine vacuum regime from pressure.
 *
 * Classification per DIN 28400 / ISO 3529-1:
 *   Low vacuum:    1e5   to 3.3e3 Pa
 *   Medium vacuum: 3.3e3 to 1e-1 Pa
 *   High vacuum:   1e-1  to 1e-7 Pa
 *   UHV:           1e-7  to 1e-12 Pa
 *   XHV:           < 1e-12 Pa
 *
 * @param pressure_Pa  Pressure in Pascal
 * @return Vacuum regime classification
 * Complexity: O(1)
 * Reference: O'Hanlon Table 1.1
 */
VacuumRegime vacuum_classify_regime(double pressure_Pa) {
    if (pressure_Pa > 3.3e3)  return VACUUM_LOW;
    if (pressure_Pa > 1.0e-1) return VACUUM_MEDIUM;
    if (pressure_Pa > 1.0e-7) return VACUUM_HIGH;
    if (pressure_Pa > 1.0e-12) return VACUUM_ULTRA_HIGH;
    return VACUUM_EXTREME_HIGH;
}

/**
 * Get human-readable name for a vacuum regime.
 *
 * @param regime  Vacuum regime
 * @return String name of the regime
 * Complexity: O(1)
 */
const char* vacuum_regime_name(VacuumRegime regime) {
    switch (regime) {
        case VACUUM_LOW:          return "Low Vacuum";
        case VACUUM_MEDIUM:       return "Medium Vacuum";
        case VACUUM_HIGH:         return "High Vacuum (HV)";
        case VACUUM_ULTRA_HIGH:   return "Ultra-High Vacuum (UHV)";
        case VACUUM_EXTREME_HIGH: return "Extreme High Vacuum (XHV)";
        default:                  return "Unknown";
    }
}

/**
 * Get typical pressure range description for a regime.
 *
 * @param regime   Vacuum regime
 * @param[out] buf Output buffer for description
 * @param bufsz    Buffer size
 * Complexity: O(1)
 */
void vacuum_regime_description(VacuumRegime regime, char *buf, size_t bufsz) {
    switch (regime) {
        case VACUUM_LOW:
            snprintf(buf, bufsz, "1e5 to 3.3e3 Pa (760 to 25 Torr), "
                     "viscous flow dominates, mechanical pumps sufficient");
            break;
        case VACUUM_MEDIUM:
            snprintf(buf, bufsz, "3.3e3 to 0.1 Pa (25 to 7.5e-4 Torr), "
                     "transition flow, roots blowers and dry pumps");
            break;
        case VACUUM_HIGH:
            snprintf(buf, bufsz, "0.1 to 1e-7 Pa (7.5e-4 to 7.5e-10 Torr), "
                     "molecular flow, TMP/diffusion/cryo pumps, ion gauges");
            break;
        case VACUUM_ULTRA_HIGH:
            snprintf(buf, bufsz, "1e-7 to 1e-12 Pa, baking required, "
                     "all-metal seals, ion/cryo/NEG pumps, RGA monitoring");
            break;
        case VACUUM_EXTREME_HIGH:
            snprintf(buf, bufsz, "< 1e-12 Pa, extreme baking, "
                     "special materials, NEG pumping, research frontier");
            break;
        default:
            snprintf(buf, bufsz, "Unknown regime");
            break;
    }
}

/* ============================================================================
 * L2: Pump Type Descriptors
 * ============================================================================ */

/**
 * Get human-readable name for a pump type.
 *
 * @param type  Pump type
 * @return String name
 * Complexity: O(1)
 */
const char* pump_type_name(PumpType type) {
    switch (type) {
        case PUMP_ROTARY_VANE:    return "Rotary Vane Pump";
        case PUMP_ROTARY_PISTON:  return "Rotary Piston Pump";
        case PUMP_SCROLL:         return "Scroll Pump";
        case PUMP_DIAPHRAGM:      return "Diaphragm Pump";
        case PUMP_PISTON:         return "Piston Pump";
        case PUMP_CLAW:           return "Claw Pump";
        case PUMP_SCREW:          return "Screw Pump";
        case PUMP_LIQUID_RING:    return "Liquid Ring Pump";
        case PUMP_ROOTS:          return "Roots Blower";
        case PUMP_TURBOMOLECULAR: return "Turbomolecular Pump";
        case PUMP_MOLECULAR_DRAG: return "Molecular Drag Pump";
        case PUMP_DIFFUSION:      return "Oil Diffusion Pump";
        case PUMP_VAPOR_BOOSTER:  return "Vapor Booster Pump";
        case PUMP_STEAM_EJECTOR:  return "Steam Ejector";
        case PUMP_CRYOGENIC:      return "Cryogenic Pump";
        case PUMP_SORPTION:       return "Sorption Pump";
        case PUMP_ION:            return "Sputter Ion Pump";
        case PUMP_GETTER:         return "Getter Pump";
        case PUMP_CRYOSORPTION:   return "Cryosorption Pump";
        default:                  return "Unknown Pump";
    }
}

/**
 * Get typical operating pressure range for a pump type.
 *
 * @param type       Pump type
 * @param[out] p_min Minimum operating pressure (Pa)
 * @param[out] p_max Maximum operating pressure (Pa)
 * Complexity: O(1)
 */
void pump_type_pressure_range(PumpType type, double *p_min, double *p_max) {
    switch (type) {
        case PUMP_ROTARY_VANE:
            *p_min = 5.0e-2;  *p_max = 1.013e5; break;  /* 0.05 Pa to atm */
        case PUMP_ROTARY_PISTON:
            *p_min = 1.0e-1;  *p_max = 1.013e5; break;
        case PUMP_SCROLL:
            *p_min = 1.0e0;   *p_max = 1.013e5; break;  /* Dry scroll to ~1 Pa */
        case PUMP_DIAPHRAGM:
            *p_min = 1.0e3;   *p_max = 1.013e5; break;
        case PUMP_CLAW:
            *p_min = 1.0e0;   *p_max = 1.013e5; break;
        case PUMP_SCREW:
            *p_min = 5.0e-2;  *p_max = 1.013e5; break;
        case PUMP_LIQUID_RING:
            *p_min = 3.0e3;   *p_max = 1.013e5; break;
        case PUMP_ROOTS:
            *p_min = 1.0e-1;  *p_max = 1.0e4;  break;
        case PUMP_TURBOMOLECULAR:
            *p_min = 1.0e-9;  *p_max = 1.0e2;  break;
        case PUMP_MOLECULAR_DRAG:
            *p_min = 1.0e-5;  *p_max = 1.0e3;  break;
        case PUMP_DIFFUSION:
            *p_min = 1.0e-8;  *p_max = 1.0e-1; break;
        case PUMP_VAPOR_BOOSTER:
            *p_min = 1.0e-2;  *p_max = 1.0e2;  break;
        case PUMP_STEAM_EJECTOR:
            *p_min = 1.0e0;   *p_max = 1.0e5;  break;
        case PUMP_CRYOGENIC:
            *p_min = 1.0e-11; *p_max = 1.0e-1; break;
        case PUMP_SORPTION:
            *p_min = 1.0e-3;  *p_max = 1.0e5;  break;
        case PUMP_ION:
            *p_min = 1.0e-11; *p_max = 1.0e-2; break;
        case PUMP_GETTER:
            *p_min = 1.0e-11; *p_max = 1.0e-3; break;
        case PUMP_CRYOSORPTION:
            *p_min = 1.0e-11; *p_max = 1.0e-2; break;
        default:
            *p_min = 1.0e5;   *p_max = 1.0e5;  break;
    }
}

/**
 * Check if a pump type is oil-free (dry).
 *
 * @param type  Pump type
 * @return true if dry (no hydrocarbon lubricants in vacuum)
 * Complexity: O(1)
 */
bool pump_is_dry(PumpType type) {
    switch (type) {
        case PUMP_SCROLL:
        case PUMP_DIAPHRAGM:
        case PUMP_PISTON:
        case PUMP_CLAW:
        case PUMP_SCREW:
        case PUMP_ROOTS:
        case PUMP_TURBOMOLECULAR:
        case PUMP_MOLECULAR_DRAG:
        case PUMP_CRYOGENIC:
        case PUMP_SORPTION:
        case PUMP_ION:
        case PUMP_GETTER:
        case PUMP_CRYOSORPTION:
            return true;
        case PUMP_ROTARY_VANE:
        case PUMP_ROTARY_PISTON:
        case PUMP_DIFFUSION:
        case PUMP_VAPOR_BOOSTER:
            return false;  /* oil-sealed or oil-based */
        default:
            return false;
    }
}

/* ============================================================================
 * L2: Gauge Type Descriptors
 * ============================================================================ */

/**
 * Get human-readable name for a gauge type.
 *
 * @param type Gauge type
 * @return String name
 * Complexity: O(1)
 */
const char* gauge_type_name(GaugeType type) {
    switch (type) {
        case GAUGE_BOURDON:              return "Bourdon Tube Gauge";
        case GAUGE_CAPACITANCE_MANOMETER: return "Capacitance Manometer";
        case GAUGE_PIEZORESISTIVE:        return "Piezoresistive Gauge";
        case GAUGE_MCLEOD:               return "McLeod Gauge";
        case GAUGE_PIRANI:               return "Pirani Gauge";
        case GAUGE_THERMOCOUPLE:         return "Thermocouple Gauge";
        case GAUGE_THERMISTOR:           return "Thermistor Gauge";
        case GAUGE_CONVECTION_ENHANCED:  return "Convection-Enhanced Pirani";
        case GAUGE_HOT_CATHODE_BA:       return "Bayard-Alpert Ion Gauge";
        case GAUGE_COLD_CATHODE_PENNING: return "Penning Cold Cathode Gauge";
        case GAUGE_COLD_CATHODE_MAGNETRON: return "Magnetron Cold Cathode";
        case GAUGE_EXTRACTOR:            return "Extractor Gauge";
        case GAUGE_HOT_CATHODE_SCHULZ:   return "Schulz-Phelps Ion Gauge";
        case GAUGE_SPINNING_ROTOR_FG:    return "Spinning Rotor Gauge";
        case GAUGE_QUADRUPOLE_RGA:       return "Quadrupole RGA";
        case GAUGE_PARTIAL_PRESSURE:     return "Partial Pressure Gauge";
        default:                         return "Unknown Gauge";
    }
}

/**
 * Get human-readable name for a gas species.
 *
 * @param species  Gas species identifier
 * @return String name
 * Complexity: O(1)
 */
const char* gas_species_name(GasSpecies species) {
    switch (species) {
        case GAS_N2:      return "Nitrogen";
        case GAS_O2:      return "Oxygen";
        case GAS_AR:      return "Argon";
        case GAS_HE:      return "Helium";
        case GAS_H2:      return "Hydrogen";
        case GAS_H2O:     return "Water Vapor";
        case GAS_CO2:     return "Carbon Dioxide";
        case GAS_CO:      return "Carbon Monoxide";
        case GAS_CH4:     return "Methane";
        case GAS_NE:      return "Neon";
        case GAS_KR:      return "Krypton";
        case GAS_XE:      return "Xenon";
        case GAS_SF6:     return "Sulfur Hexafluoride";
        case GAS_CF4:     return "Tetrafluoromethane";
        case GAS_DRY_AIR: return "Dry Air";
        default:          return "Unknown Gas";
    }
}

/* ============================================================================
 * L3: Gas Properties Database
 * ============================================================================ */

/**
 * Get comprehensive physical properties for a gas species.
 * Data from NIST Standard Reference Database, CRC Handbook, and O'Hanlon Appendix A.
 *
 * @param species  Gas species identifier
 * @param[out] props Fully populated gas properties struct
 * Complexity: O(1)
 */
void gas_properties_get(GasSpecies species, GasProperties *props) {
    if (!props) return;
    memset(props, 0, sizeof(GasProperties));
    props->species = species;

    switch (species) {
        case GAS_N2:
            strcpy(props->name, "Nitrogen");
            strcpy(props->formula, "N2");
            props->molar_mass_kg         = MOLAR_MASS_N2;
            props->molecular_mass_kg     = MOLECULAR_MASS_N2;
            props->collision_diameter_m  = COLL_DIAM_N2;
            props->ionization_potential_eV = ION_POT_N2;
            props->gauge_sensitivity_factor = SENS_N2;
            props->specific_heat_ratio   = GAMMA_N2;
            break;
        case GAS_O2:
            strcpy(props->name, "Oxygen");
            strcpy(props->formula, "O2");
            props->molar_mass_kg         = MOLAR_MASS_O2;
            props->molecular_mass_kg     = MOLECULAR_MASS_O2;
            props->collision_diameter_m  = COLL_DIAM_O2;
            props->ionization_potential_eV = ION_POT_O2;
            props->gauge_sensitivity_factor = SENS_O2;
            props->specific_heat_ratio   = GAMMA_O2;
            break;
        case GAS_AR:
            strcpy(props->name, "Argon");
            strcpy(props->formula, "Ar");
            props->molar_mass_kg         = MOLAR_MASS_AR;
            props->molecular_mass_kg     = MOLECULAR_MASS_AR;
            props->collision_diameter_m  = COLL_DIAM_AR;
            props->ionization_potential_eV = ION_POT_AR;
            props->gauge_sensitivity_factor = SENS_AR;
            props->specific_heat_ratio   = GAMMA_AR;
            break;
        case GAS_HE:
            strcpy(props->name, "Helium");
            strcpy(props->formula, "He");
            props->molar_mass_kg         = MOLAR_MASS_HE;
            props->molecular_mass_kg     = MOLECULAR_MASS_HE;
            props->collision_diameter_m  = COLL_DIAM_HE;
            props->ionization_potential_eV = ION_POT_HE;
            props->gauge_sensitivity_factor = SENS_HE;
            props->specific_heat_ratio   = GAMMA_HE;
            break;
        case GAS_H2:
            strcpy(props->name, "Hydrogen");
            strcpy(props->formula, "H2");
            props->molar_mass_kg         = MOLAR_MASS_H2;
            props->molecular_mass_kg     = MOLECULAR_MASS_H2;
            props->collision_diameter_m  = COLL_DIAM_H2;
            props->ionization_potential_eV = ION_POT_H2;
            props->gauge_sensitivity_factor = SENS_H2;
            props->specific_heat_ratio   = GAMMA_H2;
            break;
        case GAS_H2O:
            strcpy(props->name, "Water Vapor");
            strcpy(props->formula, "H2O");
            props->molar_mass_kg         = MOLAR_MASS_H2O;
            props->molecular_mass_kg     = MOLECULAR_MASS_H2O;
            props->collision_diameter_m  = COLL_DIAM_H2O;
            props->ionization_potential_eV = ION_POT_H2O;
            props->gauge_sensitivity_factor = SENS_H2O;
            props->specific_heat_ratio   = GAMMA_H2O;
            break;
        case GAS_CO2:
            strcpy(props->name, "Carbon Dioxide");
            strcpy(props->formula, "CO2");
            props->molar_mass_kg         = MOLAR_MASS_CO2;
            props->molecular_mass_kg     = MOLECULAR_MASS_CO2;
            props->collision_diameter_m  = COLL_DIAM_CO2;
            props->ionization_potential_eV = ION_POT_CO2;
            props->gauge_sensitivity_factor = SENS_CO2;
            props->specific_heat_ratio   = GAMMA_CO2;
            break;
        case GAS_CO:
            strcpy(props->name, "Carbon Monoxide");
            strcpy(props->formula, "CO");
            props->molar_mass_kg         = MOLAR_MASS_CO;
            props->molecular_mass_kg     = MOLECULAR_MASS_CO;
            props->collision_diameter_m  = COLL_DIAM_CO;
            props->ionization_potential_eV = ION_POT_CO;
            props->gauge_sensitivity_factor = SENS_CO;
            props->specific_heat_ratio   = GAMMA_CO;
            break;
        case GAS_CH4:
            strcpy(props->name, "Methane");
            strcpy(props->formula, "CH4");
            props->molar_mass_kg         = MOLAR_MASS_CH4;
            props->molecular_mass_kg     = MOLECULAR_MASS_CH4;
            props->collision_diameter_m  = COLL_DIAM_CH4;
            props->ionization_potential_eV = ION_POT_CH4;
            props->gauge_sensitivity_factor = SENS_CH4;
            props->specific_heat_ratio   = GAMMA_CH4;
            break;
        case GAS_NE:
            strcpy(props->name, "Neon");
            strcpy(props->formula, "Ne");
            props->molar_mass_kg         = MOLAR_MASS_NE;
            props->molecular_mass_kg     = MOLECULAR_MASS_NE;
            props->collision_diameter_m  = COLL_DIAM_NE;
            props->ionization_potential_eV = ION_POT_NE;
            props->gauge_sensitivity_factor = SENS_NE;
            props->specific_heat_ratio   = GAMMA_NE;
            break;
        case GAS_KR:
            strcpy(props->name, "Krypton");
            strcpy(props->formula, "Kr");
            props->molar_mass_kg         = MOLAR_MASS_KR;
            props->molecular_mass_kg     = MOLECULAR_MASS_KR;
            props->collision_diameter_m  = COLL_DIAM_KR;
            props->ionization_potential_eV = ION_POT_KR;
            props->gauge_sensitivity_factor = SENS_KR;
            props->specific_heat_ratio   = GAMMA_KR;
            break;
        case GAS_XE:
            strcpy(props->name, "Xenon");
            strcpy(props->formula, "Xe");
            props->molar_mass_kg         = MOLAR_MASS_XE;
            props->molecular_mass_kg     = MOLECULAR_MASS_XE;
            props->collision_diameter_m  = COLL_DIAM_XE;
            props->ionization_potential_eV = ION_POT_XE;
            props->gauge_sensitivity_factor = SENS_XE;
            props->specific_heat_ratio   = GAMMA_XE;
            break;
        case GAS_SF6:
            strcpy(props->name, "Sulfur Hexafluoride");
            strcpy(props->formula, "SF6");
            props->molar_mass_kg         = MOLAR_MASS_SF6;
            props->molecular_mass_kg     = MOLECULAR_MASS_SF6;
            props->collision_diameter_m  = COLL_DIAM_SF6;
            props->ionization_potential_eV = ION_POT_SF6;
            props->gauge_sensitivity_factor = SENS_SF6;
            props->specific_heat_ratio   = GAMMA_SF6;
            break;
        case GAS_CF4:
            strcpy(props->name, "Tetrafluoromethane");
            strcpy(props->formula, "CF4");
            props->molar_mass_kg         = MOLAR_MASS_CF4;
            props->molecular_mass_kg     = MOLECULAR_MASS_CF4;
            props->collision_diameter_m  = COLL_DIAM_CF4;
            props->ionization_potential_eV = ION_POT_CF4;
            props->gauge_sensitivity_factor = SENS_CF4;
            props->specific_heat_ratio   = GAMMA_CF4;
            break;
        case GAS_DRY_AIR:
            strcpy(props->name, "Dry Air");
            strcpy(props->formula, "Air");
            props->molar_mass_kg         = MOLAR_MASS_AIR;
            props->molecular_mass_kg     = MOLECULAR_MASS_AIR;
            props->collision_diameter_m  = COLL_DIAM_AIR;
            props->ionization_potential_eV = ION_POT_AIR;
            props->gauge_sensitivity_factor = SENS_AIR;
            props->specific_heat_ratio   = GAMMA_AIR;
            break;
        default:
            break;
    }
}