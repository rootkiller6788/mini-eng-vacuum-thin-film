/**
 * @file thermal_stress.h
 * @brief Thermal Stress in Thin Films — Mismatch, Multilayers, Annealing
 *
 * Thermal stress is the dominant extrinsic stress component in thin films
 * deposited at elevated temperature and cooled to room temperature. The
 * fundamental relation is:
 *
 *   σ_thermal = E_f/(1-ν_f) · (α_f - α_s) · ΔT
 *
 * where α_f, α_s are CTE of film and substrate, ΔT = T_dep - T_ambient.
 *
 * For multilayers, stress accumulates across layers, requiring analysis
 * of the composite neutral plane and curvature evolution. Annealing can
 * relax thermal stress through plastic deformation and diffusion.
 *
 * References:
 *   - Ohring, M. (2002) Materials Science of Thin Films, Ch. 12
 *   - Freund, L.B. & Suresh, S. (2003) Thin Film Materials, Cambridge
 *   - Hsueh, C.H. (2002) Thin Solid Films 418:182
 *   - Townsend, P.H. et al. (1987) MRS Proc. 92:223
 *   - Flinn, P.A. et al. (1987) IEEE Trans. Electron Dev. 34:689
 */

#ifndef THERMAL_STRESS_H
#define THERMAL_STRESS_H

#include "thin_film_stress.h"
#include <stddef.h>

/* =========================================================================
 * L1: Thermal Stress Definitions
 * ========================================================================= */

/** Thermal history of a film */
typedef struct {
    double T_deposition;       /* T_dep [K], film growth temperature */
    double T_ambient;          /* T_0 [K], room/operating temperature */
    double T_annealing;        /* T_ann [K], if annealed */
    double delta_T;            /* ΔT = T_dep - T_ambient [K] */
    double cooling_rate;       /* dT/dt [K/s] */
    double dwell_time;         /* annealing dwell time [s] */
} ThermalHistory;

/** Thermal stress analysis result */
typedef struct {
    double sigma_thermal;      /* thermal mismatch stress [Pa] */
    double strain_thermal;     /* thermal mismatch strain = Δα·ΔT */
    double cte_mismatch;       /* Δα = α_f - α_s [K^-1] */
    double elastic_energy;     /* stored elastic energy density [J/m^3] */
    double plastic_strain;     /* plastic strain if yielded [dimensionless] */
    double delta_T;            /* ΔT = T_dep - T_ambient [K] */
    int    has_yielded;        /* 1 if exceeded yield strength */
} ThermalStressResult;

/** Thin film multilayer thermal stress */
typedef struct {
    size_t   n_layers;
    double  *thickness;        /* [m] array */
    double  *cte;              /* [K^-1] array */
    double  *modulus;          /* [Pa] array, biaxial E/(1-ν) */
    double  *residual_stress;  /* [Pa] array, post-processing stress */
    double   neutral_plane;    /* z_n [m], from bottom */
    double   curvature;        /* κ [m^-1] */
    double   total_thickness;
    double   substrate_cte;
    double   substrate_modulus;
    double   substrate_thickness;
} MultilayerThermal;

/** Temperature-dependent material properties for non-isothermal analysis */
typedef struct {
    double T_ref;              /* reference temperature [K] */
    double cte_at_ref;         /* α(T_ref) [K^-1] */
    double cte_dT;             /* dα/dT, linear approximation [K^-2] */
    double E_at_ref;           /* E(T_ref) [Pa] */
    double E_dT;               /* dE/dT [Pa/K] */
} TemperatureDependentProps;

/* =========================================================================
 * L2: Thermal Mismatch Stress
 * ========================================================================= */

int thermal_mismatch_stress(const ThinFilm *film, const Substrate *substrate,
                            double T_dep, double T_ambient,
                            ThermalStressResult *result);

int thermal_mismatch_stress_full(const FilmMaterial *film_mat,
                                 const FilmMaterial *sub_mat,
                                 double film_thickness,
                                 double T_dep, double T_ambient,
                                 ThermalStressResult *result);

double thermal_strain(double alpha_f, double alpha_s,
                      double T_dep, double T_ambient);

double thermal_stress_biaxial(double alpha_f, double alpha_s,
                              double T_dep, double T_ambient,
                              double E_f, double nu_f);

int thermal_stress_with_temperature_dependent_cte(
    const TemperatureDependentProps *film,
    const TemperatureDependentProps *sub,
    double T_dep, double T_ambient,
    double film_modulus,
    ThermalStressResult *result);

/* =========================================================================
 * L3: Multilayer Thermal Stress
 * ========================================================================= */

int multilayer_neutral_plane(MultilayerThermal *ml);

int multilayer_curvature_thermal(MultilayerThermal *ml, double delta_T);

int multilayer_stress_distribution(MultilayerThermal *ml, double *z_coords,
                                   size_t n_z, double *stress_profile);

int multilayer_townsend_stoney(MultilayerThermal *ml, double delta_T);

int multilayer_add_layer(MultilayerThermal *ml, double thickness,
                         double cte, double modulus);

void multilayer_init(MultilayerThermal *ml, size_t max_layers,
                     double sub_cte, double sub_modulus, double sub_thickness);

void multilayer_free(MultilayerThermal *ml);

/* =========================================================================
 * L4: Annealing & Stress Relaxation
 * ========================================================================= */

double annealing_stress_relaxation(double sigma_initial, double T_anneal,
                                   double t_anneal, double Q_creep,
                                   double n_creep, double E_f);

int isothermal_relaxation_curve(const double *time_points,
                                const double *stress_points, size_t n,
                                double *tau_relax, double *sigma_inf);

double grain_growth_during_annealing(double grain_initial,
                                     double T_anneal, double t_anneal,
                                     double Q_growth, double n_growth);

double recrystallization_fraction(double T, double t,
                                  double Q_rex, double n_avrami);

/* =========================================================================
 * L5: Cu/Low-k & Semiconductor Applications
 * ========================================================================= */

int cu_damascene_stress(const ThermalHistory *history,
                        double cu_thickness, double barrier_thickness,
                        double linewidth, double aspect_ratio,
                        ThermalStressResult *result);

double via_stress_concentration(double sigma_far_field,
                                double via_diameter, double via_spacing,
                                double film_thickness);

double electroplated_cu_stress(double current_density,
                               double plating_time, double bath_temp,
                               double room_temp, double E_cu, double nu_cu);

/* =========================================================================
 * L6: Engineering Thermal Stress Assessment
 * ========================================================================= */

double stress_free_temperature(const ThinFilm *film, const Substrate *substrate,
                               double measured_stress);

int thermal_cycling_stress_range(double T_min, double T_max,
                                 const FilmMaterial *film,
                                 const FilmMaterial *sub,
                                 double *stress_range, double *strain_range);

double critical_temperature_drop_for_yield(const FilmMaterial *film,
                                           const FilmMaterial *sub);

double bimetallic_strip_curvature(double alpha1, double alpha2,
                                  double E1, double E2,
                                  double t1, double t2,
                                  double delta_T);

int thermal_barrier_coating_stress(double T_surface, double T_substrate,
                                   double t_tbc, double t_bond,
                                   double t_sub, double *sigma_tbc_out);

const char *thermal_stress_sign_text(double sigma);

#endif /* THERMAL_STRESS_H */
