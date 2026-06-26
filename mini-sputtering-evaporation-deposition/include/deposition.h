/**
 * @file deposition.h
 * @brief Thin Film Deposition Rate, Uniformity, and Process Control
 *
 * Calculates deposition rates, thickness profiles, and uniformity
 * for PVD processes. Incorporates geometric factors, sticking coefficients,
 * and resputtering effects.
 *
 * References:
 *   - Ohring, M. (2002) "Materials Science of Thin Films", 2nd Ed, Ch. 5
 *   - Smith, D.L. (1995) "Thin-Film Deposition", McGraw-Hill
 */

#ifndef DEPOSITION_H
#define DEPOSITION_H

#include <stddef.h>

/* ============================================================================
 * L1: Data Structures
 * ===========================================================================*/

/**
 * @brief Film deposition process parameters
 */
typedef struct {
    double base_pressure;     /* Base pressure before deposition [Pa] */
    double process_pressure;  /* Pressure during deposition [Pa] */
    double substrate_temp;    /* Substrate temperature [K] */
    double deposition_time;   /* Deposition duration [s] */
    double target_thickness;  /* Target film thickness [m] */
    double film_density;      /* Film density [kg/m^3] */
    double molar_mass;        /* Molar mass of film material [kg/mol] */
    double sticking_coeff;    /* Sticking coefficient [0-1] */
    double tooling_factor;    /* Tooling factor (QCM calibration) [0-1] */
} DepositionParams;

/**
 * @brief Deposition rate and uniformity result
 */
typedef struct {
    double rate_center;       /* Deposition rate at substrate center [m/s] */
    double rate_angstrom_s;   /* Deposition rate [Angstrom/s] */
    double rate_nm_min;       /* Deposition rate [nm/min] */
    double thickness_center;  /* Film thickness at center [m] */
    double uniformity;        /* Uniformity = (t_max - t_min) / (t_max + t_min) */
    double non_uniformity_pct; /* (t_max-t_min)/t_avg * 100% */
    double mass_per_area;     /* Mass deposited per unit area [kg/m^2] */
    double arrival_flux;      /* Arriving atom flux [atoms/(m^2*s)] */
    double coverage;          /* Fractional surface coverage [0-1] */
} DepositionResult;

/**
 * @brief Quartz Crystal Microbalance (QCM) parameters
 */
typedef struct {
    double f0;                /* Unloaded resonant frequency [Hz] */
    double Z_quartz;          /* Acoustic impedance of quartz [kg/(m^2*s)] */
    double Z_film;            /* Acoustic impedance of film [kg/(m^2*s)] */
    double density_quartz;    /* Density of quartz [kg/m^3] */
    double shear_modulus;     /* Shear modulus of quartz [Pa] */
    double active_area;       /* Active electrode area [m^2] */
    double sensitivity;       /* Mass sensitivity [Hz*m^2/kg] */
} QCMParams;

/**
 * @brief Step coverage model parameters
 */
typedef struct {
    double trench_width;      /* Trench width [m] */
    double trench_depth;      /* Trench depth [m] */
    double aspect_ratio;      /* Aspect ratio = depth/width */
    double sidewall_angle;    /* Sidewall angle [rad] from horizontal */
    double arrival_angular;   /* Angular spread of arriving flux [rad] */
} TrenchGeometry;

/* ============================================================================
 * L2-L5: Deposition Functions
 * ===========================================================================*/

/**
 * Compute deposition rate from mass flux:
 *   R = Phi_mass / rho_film  [m/s]
 */
int dep_rate_from_mass_flux(double mass_flux, double rho_film, double *R_out);

/**
 * Convert deposition rate between common units:
 *   [m/s] <-> [Angstrom/s] <-> [nm/min] <-> [mum/hour]
 */
int dep_rate_convert(double rate_ms, double *rate_As, double *rate_nm_min,
                      double *rate_um_hr);

/**
 * Compute required deposition time to achieve target thickness:
 *   t = d_target / R   [s]
 */
int dep_time_for_thickness(double target_thickness, double rate,
                            double *t_out);

/**
 * Compute film thickness from rate and time:
 *   d = R * t   [m]
 */
int dep_thickness_from_rate(double rate, double time, double *d_out);

/**
 * Arrival rate of atoms at substrate:
 *   J = R * rho * N_A / M   [atoms/(m^2*s)]
 *
 * From deposition rate and film properties.
 */
int dep_arrival_rate(const DepositionParams *params, double dep_rate,
                      double *arrival_out);

/**
 * Monolayer formation time:
 *   t_ML = N_sites / J
 *
 * where N_sites ~ 10^19 atoms/m^2 for typical surfaces.
 */
int dep_monolayer_time(double arrival_flux, double site_density,
                        double *t_ML_out);

/**
 * Film thickness uniformity over a flat substrate:
 *   U = 1 - (t_max - t_min) / (t_max + t_min)
 *
 * Computed from thickness array.
 */
int dep_uniformity(const double *thickness, size_t n,
                    double *uniformity_out, double *non_uniformity_pct);

/**
 * Effective deposition rate accounting for sticking coefficient:
 *   R_eff = alpha * R_incident
 */
int dep_effective_rate(double incident_rate, double sticking_coeff,
                        double *R_eff_out);

/**
 * Re-sputtering corrected deposition rate:
 *   R_net = R_deposition - R_resputter
 *
 * where R_resputter = Y_resput * J_ion * resputter_fraction
 */
int dep_net_rate(double R_dep, double Y_resput, double J_ion,
                  double resput_fraction, double *R_net_out);

/**
 * Film density ratio (film vs bulk):
 *   rho_ratio = 1 / (1 + alpha*(T_sub/T_melt))
 *
 * Empirical Movchan-Demchishin zone model for evaporated films.
 * Zone 1 (T/T_m < 0.3): porous, columnar
 * Zone 2 (0.3 < T/T_m < 0.5): dense columnar
 * Zone 3 (T/T_m > 0.5): recrystallized, bulk-like
 */
int dep_density_ratio(double T_sub, double T_melt, double *rho_ratio,
                       int *zone_out);

/**
 * Surface coverage from random deposition (Poisson):
 *   coverage = 1 - exp(-J * A_atom * t)
 *
 * where A_atom ~ pi * r_atom^2 is the effective area per atom.
 */
int dep_surface_coverage(double arrival_flux, double atom_area,
                          double time, double *coverage_out);

/**
 * Compute the QCM frequency shift from mass loading
 * (Sauerbrey equation, valid for df/f < 2%):
 *
 *   df = -2 * f0^2 * dm / (A * sqrt(rho_q * mu_q))
 *
 * where dm = mass per unit area deposited.
 */
int dep_qcm_frequency_shift(const QCMParams *qcm, double mass_per_area,
                             double *df_out);

/**
 * Compute mass per area from QCM frequency shift:
 *   dm/A = -df * sqrt(rho_q * mu_q) / (2 * f0^2)
 */
int dep_qcm_mass_from_shift(const QCMParams *qcm, double df,
                             double *mass_per_area_out);

/**
 * QCM thickness with Z-match correction (for thick films >2% df):
 *   d = (N_q * rho_q / (pi * rho_film * Z * f_c)) * atan(Z * tan(pi*(f_q-f_c)/f_q))
 *
 * where N_q = f_q * sqrt(rho_q/mu_q)/2 is the frequency constant.
 */
int dep_qcm_thickness_z_match(const QCMParams *qcm, double df,
                               double rho_film, double *thickness_out);

/**
 * Tooling factor calibration:
 *   TF = d_QCM / d_substrate
 *
 * Accounts for geometric difference between QCM position and substrate.
 */
int dep_tooling_factor(double thick_qcm, double thick_substrate,
                        double *tf_out);

/**
 * Correct deposition rate using tooling factor:
 *   R_substrate = R_QCM / TF
 */
int dep_tooling_correct_rate(double R_qcm, double tooling_factor,
                              double *R_substrate_out);

/**
 * Total mass deposited on substrate:
 *   m = rho_film * A_substrate * d   [kg]
 */
int dep_total_mass(double rho_film, double area, double thickness,
                    double *mass_out);

/**
 * Impingement-to-deposition flux ratio (contamination metric):
 *   R_contam = Z_gas / J_dep
 *
 * Lower ratio means cleaner film.
 */
int dep_contamination_ratio(double P_gas, double T, double M_gas,
                              double dep_flux, double *ratio_out);

/**
 * Compute optimal source-substrate distance for given uniformity:
 *   h_opt = r_sub * sqrt(2/U_min - 2)
 *
 * For point source over stationary substrate.
 */
int dep_optimal_distance(double substrate_radius, double U_min,
                          double *h_opt);

/**
 * Compute source-substrate configuration efficiency:
 *   eta = (rate * area) / (total_evaporated)
 *
 * Fraction of evaporated material that lands on substrate.
 */
int dep_collection_efficiency(double substrate_area, double distance,
                               double cos_theta, double *eta_out);

/**
 * Estimate film growth mode from surface energies:
 *
 * Volmer-Weber (island): gamma_f + gamma_i > gamma_s
 * Frank-van der Merwe (layer): gamma_f + gamma_i <= gamma_s
 * Stranski-Krastanov (mixed): initial layers then islands
 */
int dep_growth_mode(double gamma_film, double gamma_interface,
                     double gamma_substrate, int *mode_out);

#endif /* DEPOSITION_H */
