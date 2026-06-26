/**
 * @file evaporation.h
 * @brief Thermal and E-beam Evaporation - Hertz-Knudsen Theory
 *
 * Thermal evaporation is one of the oldest and most widely used PVD
 * techniques. Material is heated to its evaporation temperature in
 * vacuum, and atoms travel in straight lines to the substrate.
 *
 * References:
 *   - Ohring, M. (2002) "Materials Science of Thin Films", 2nd Ed, Ch. 3
 *   - Ohannlon, J.F. (2003) "A User Guide to Vacuum Technology", 3rd Ed
 *   - Knudsen, M. (1909) Ann. Phys. 29, 179
 */

#ifndef EVAPORATION_H
#define EVAPORATION_H

#include <stddef.h>

#define EVAP_R_GAS      8.314462618    /* Universal gas constant [J/(mol*K)] */
#define EVAP_KB         1.380649e-23   /* Boltzmann constant [J/K] */
#define EVAP_NA         6.02214076e23  /* Avogadro number */
#define EVAP_P_STD      101325.0       /* Standard atmosphere [Pa] */
#define EVAP_TORR2PA    133.322368     /* 1 Torr = 133.322 Pa */

/* ============================================================================
 * L1: Core Data Structures - Evaporation Definitions
 * ===========================================================================*/

/**
 * @brief Evaporant material properties
 */
typedef struct {
    double molar_mass;    /* Molar mass [kg/mol] */
    double density;       /* Solid/liquid density [kg/m^3] */
    double A_antoine;     /* Antoine parameter A (log10(P[Pa]) = A - B/(T+C)) */
    double B_antoine;     /* Antoine equation parameter B */
    double C_antoine;     /* Antoine equation parameter C */
    double H_vap;         /* Heat of vaporization [J/mol] */
    double T_melt;        /* Melting temperature [K] */
    double T_boil;        /* Boiling temperature at 1 atm [K] */
    double alpha_stick;   /* Sticking coefficient on substrate [0-1] */
    char   name[32];      /* Material name */
} Evaporant;

/**
 * @brief Evaporation source geometry parameters
 */
typedef struct {
    double area;          /* Source emission area [m^2] */
    double height;        /* Source height above substrate plane [m] */
    double radius;        /* Source radius (for small-area/disc source) [m] */
    int    source_type;   /* 0=point source, 1=small area, 2=Knudsen cell */
    double orifice_area;  /* Knudsen cell orifice area [m^2] */
    double cell_length;   /* Knudsen cell channel length [m] */
} EvapSource;

/**
 * @brief Substrate configuration
 */
typedef struct {
    double radius;        /* Substrate radius [m] */
    double distance;      /* Source-to-substrate distance [m] */
    double offset;        /* Lateral offset from source axis [m] */
    double tilt;          /* Substrate tilt angle [rad] */
    double rotation_rate; /* Rotation rate [rad/s], 0 = static */
} SubstrateConfig;

/**
 * @brief Evaporation rate result
 */
typedef struct {
    double vapor_pressure;     /* Equilibrium vapor pressure [Pa] */
    double evaporation_flux;   /* Mass flux from source [kg/(m^2*s)] */
    double molecular_flux;     /* Molecular flux [molecules/(m^2*s)] */
    double deposition_rate;    /* Deposition rate at substrate center [m/s] */
    double source_temp;        /* Source temperature [K] */
    double arrival_rate;       /* Arrival rate at substrate [atoms/(m^2*s)] */
    double impingement_rate;   /* Impingement rate from residual gas [atoms/(m^2*s)] */
} EvapResult;

/**
 * @brief Electron-beam evaporation parameters
 */
typedef struct {
    double voltage;       /* Accelerating voltage [kV] */
    double current;       /* Beam current [mA] */
    double beam_area;     /* Beam spot area on source [m^2] */
    double efficiency;    /* Power coupling efficiency [0-1] */
} EBeamParams;

/**
 * @brief Thickness profile result across substrate
 */
typedef struct {
    double *radius_pos;   /* Radial positions on substrate [m] */
    double *thickness;    /* Normalized thickness at each position */
    size_t  n_points;     /* Number of profile points */
    double uniformity;    /* Uniformity = t_min/t_max */
    double avg_thickness; /* Average normalized thickness */
} ThicknessProfile;

/* ============================================================================
 * L2: Core Evaporation Functions
 * ===========================================================================*/

/**
 * Compute vapor pressure using the Antoine equation:
 *   log10(P) = A - B/(T + C)   [P in bar, T in K]
 * This is the most widely used vapor pressure correlation for
 * engineering calculations.
 */
int evap_vapor_pressure_antoine(const Evaporant *mat, double T, double *P_out);

/**
 * Compute vapor pressure using the Clausius-Clapeyron equation:
 *   P = P0 * exp(-H_vap/R * (1/T - 1/T0))
 * This form is useful when only H_vap and one reference point are known.
 */
int evap_vapor_pressure_clausius(const Evaporant *mat, double T, double T_ref,
                                  double P_ref, double *P_out);

/**
 * Compute evaporation flux using the Hertz-Knudsen equation:
 *   Phi = alpha_v * (P_eq - P_ambient) / sqrt(2*pi*M*R*T)
 *
 * where alpha_v is the evaporation coefficient (~1 for metals),
 * P_eq is the equilibrium vapor pressure, M is molar mass.
 *
 * This is the fundamental kinetic theory equation for evaporation rate.
 */
int evap_hertz_knudsen_flux(const Evaporant *mat, double T, double P_ambient,
                             double alpha_v, double *flux_mass,
                             double *flux_molecular);

/**
 * Compute free molecular flow rate through a Knudsen cell orifice:
 *   Q = A_orifice * (P_eq - P_chamber) / sqrt(2*pi*M*R*T)
 *
 * The Clausing factor accounts for finite channel length.
 */
int evap_knudsen_cell_flux(const Evaporant *mat, const EvapSource *src,
                            double T, double P_chamber, EvapResult *result);

/**
 * Clausing factor for a cylindrical tube:
 *   K_c = 1 / (1 + 0.375 * L/r)  for L/r < 10
 *
 * Accounts for the reduced conductance of a finite-length channel
 * compared to an ideal thin orifice.
 */
int evap_clausing_factor(double length, double radius, double *K_c);

/**
 * Deposition rate from a point source at substrate position:
 *   R = (Phi_e * A_src * cos(theta)) / (pi * rho_film * r^2)
 *
 * where theta is the angle between source normal and line-of-sight.
 */
int evap_point_source_rate(const EvapSource *src, const Evaporant *mat,
                            double T, double x, double y, double z,
                            double *rate_out);

/**
 * Deposition rate from a small area source (cosine emitter):
 *   R = (Phi_e * A_src * cos(phi) * cos(theta)) / (pi * rho_film * r^2)
 *
 * where phi is the emission angle and theta is the incidence angle.
 */
int evap_small_area_rate(const EvapSource *src, const Evaporant *mat,
                          double T, double x, double y, double z,
                          double *rate_out);

/**
 * Compute deposition rate at substrate center (simplest case,
 * source directly above substrate center).
 */
int evap_center_rate(const Evaporant *mat, const EvapSource *src,
                      double T, EvapResult *result);

/**
 * Compute thickness profile across substrate radius for a stationary
 * substrate with point or small-area source.
 */
int evap_thickness_profile(const Evaporant *mat, const EvapSource *src,
                            const SubstrateConfig *sub, double T,
                            size_t n, ThicknessProfile *profile);

/**
 * Compute thickness profile for planetary rotation system.
 * The substrate rotates around its own axis while revolving
 * around the chamber axis, improving uniformity.
 *
 * d/d0 = (1 + (r/h)^2) / ((1 + (r/h)^2)^2 - 4*(r/h)^2*cos^2(omega*t))^(3/2)
 */
int evap_planetary_profile(const Evaporant *mat, const EvapSource *src,
                            const SubstrateConfig *sub, double T,
                            size_t n_steps, ThicknessProfile *profile);

/**
 * E-beam evaporation power required:
 *   P = H_vap * dm/dt + epsilon * sigma * A * (T^4 - T_amb^4)
 *
 * Balances latent heat of vaporization plus radiative heat loss.
 */
int evap_ebeam_power(const Evaporant *mat, double T, double rate_mass,
                      const EBeamParams *beam, double *P_required);

/**
 * Compute the mean free path in the evaporation chamber:
 *   lambda = k_B * T / (sqrt(2) * pi * d^2 * P)
 *
 * For line-of-sight deposition, lambda should be much larger than
 * the source-to-substrate distance.
 */
int evap_mean_free_path(double T, double P, double mol_diameter,
                         double *lambda_out);

/**
 * Compute the fraction of evaporated atoms that reach the substrate
 * without gas-phase collisions:
 *   f = exp(-d / lambda)
 */
int evap_transmission_fraction(double distance, double lambda,
                                double *fraction_out);

/**
 * Compute the impingement rate of residual gas molecules:
 *   Z = P / sqrt(2*pi*M_gas*R*T)
 *
 * This determines the contamination rate during deposition.
 * The ratio of deposition flux to impingement flux determines film purity.
 */
int evap_impingement_rate(double P, double T, double M_gas,
                           double *Z_out);

/**
 * Compute required source temperature to achieve target deposition rate.
 * Solves inverse problem of the Hertz-Knudsen equation.
 */
int evap_source_temperature(const Evaporant *mat, double target_rate,
                             double distance, double P_chamber,
                             double *T_out);

/**
 * Compute the cosine emission distribution value at angle phi.
 * Knudsen cosine law: I(phi) = I0 * cos(phi)
 */
int evap_cosine_emission(double phi, double I0, double *I_out);

/**
 * Film thickness at a point on substrate from extended source.
 * Integrates over source area using midpoint rule.
 */
int evap_extended_source_profile(const Evaporant *mat, const EvapSource *src,
                                  const SubstrateConfig *sub, double T,
                                  size_t n_radial, size_t n_angular,
                                  ThicknessProfile *profile);

/**
 * Initialize common evaporant materials with Antoine coefficients
 */
Evaporant evap_material_Al(void);
Evaporant evap_material_Cu(void);
Evaporant evap_material_Au(void);
Evaporant evap_material_Ag(void);
Evaporant evap_material_Cr(void);
Evaporant evap_material_SiO(void);

/**
 * Free memory allocated in ThicknessProfile
 */
void evap_thickness_profile_free(ThicknessProfile *profile);

#endif /* EVAPORATION_H */
