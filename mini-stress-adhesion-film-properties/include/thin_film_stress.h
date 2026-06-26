/**
 * @file thin_film_stress.h
 * @brief Thin Film Stress — Definitions, Stoney Equation, Stress Origins
 *
 * Thin film stress is one of the most critical properties governing the
 * reliability and performance of thin film devices. Stress in thin films
 * arises from two primary sources:
 *
 *   1. Intrinsic stress σ_int — generated during film growth (grain boundary
 *      formation, point defect incorporation, phase transformations).
 *   2. Extrinsic stress σ_ext — induced post-deposition (thermal mismatch,
 *      environmental effects, electromigration).
 *
 * Total stress: σ_total = σ_int + σ_ext
 *
 * The seminal Stoney equation (1909) relates film stress to substrate
 * curvature:
 *   σ_f = (E_s * t_s^2) / (6 * (1 - ν_s) * t_f) * (1/R - 1/R_0)
 *
 * where E_s = substrate Young's modulus, ν_s = substrate Poisson ratio,
 * t_s = substrate thickness, t_f = film thickness, R = curvature radius.
 *
 * References:
 *   - Stoney, G.G. (1909) Proc. R. Soc. Lond. A 82:172
 *   - Ohring, M. (2002) Materials Science of Thin Films, 2nd Ed, Ch. 12
 *   - Freund, L.B. & Suresh, S. (2003) Thin Film Materials, Cambridge
 *   - Nix, W.D. & Clemens, B.M. (1999) J. Mater. Res. 14:3467
 *   - Doerner, M.F. & Nix, W.D. (1988) CRC Crit. Rev. Solid State 21:447
 */

#ifndef THIN_FILM_STRESS_H
#define THIN_FILM_STRESS_H

#include <stddef.h>

/* =========================================================================
 * Physical Constants
 * ========================================================================= */
#define STRESS_GPA_TO_PA      1.0e9
#define STRESS_MPA_TO_PA      1.0e6
#define STRESS_THERMAL_EXP_SI 1.0e-6

/* =========================================================================
 * L1: Core Stress Definitions
 * ========================================================================= */

/** Sign convention: tensile stress > 0, compressive stress < 0 */
typedef enum {
    STRESS_TENSILE   =  1,
    STRESS_COMPRESSIVE = -1,
    STRESS_ZERO      =  0
} StressSign;

/** Stress state of a thin film */
typedef struct {
    double sigma_xx;
    double sigma_yy;
    double sigma_xy;
    double sigma_eq;
    double sigma_hydro;
    double principal_1;
    double principal_2;
    double max_shear;
    StressSign sign;
} FilmStress;

/** Film material properties relevant to stress analysis */
typedef struct {
    double youngs_modulus;
    double poisson_ratio;
    double biaxial_modulus;
    double shear_modulus;
    double hardness;
    double yield_strength;
    double cte;
    double density;
    double specific_heat;
} FilmMaterial;

/** Substrate properties for Stoney analysis */
typedef struct {
    double youngs_modulus;
    double poisson_ratio;
    double curvature_initial;
    double curvature_final;
    FilmMaterial material;
} Substrate;

/** Thin film physical description */
typedef struct {
    double thickness;
    double stress_intrinsic;
    double stress_extrinsic;
    double stress_total;
    FilmMaterial material;
} ThinFilm;

/** Multilayer film stack for composite stress analysis */
typedef struct {
    ThinFilm *layers;
    double   *interface_adhesion;
    size_t    n_layers;
    double    total_thickness;
    Substrate substrate;
} FilmStack;

/* =========================================================================
 * L2: Stoney Equation & Curvature-Based Stress
 * ========================================================================= */

int stoney_stress(const ThinFilm *film, const Substrate *substrate,
                  double *sigma_out);

int stoney_generalized(const ThinFilm *film, const Substrate *substrate,
                       double *sigma_out, double *correction_factor);

int wafer_bow_to_curvature(double bow_delta, double wafer_diam,
                           double *curvature);

/* =========================================================================
 * L3: Stress Components & Tensor Analysis
 * ========================================================================= */

double von_mises_stress(double s1, double s2, double s3);

double strain_energy_density(double stress, double E, double nu, int biaxial);

double stress_relaxation(double sigma_0, double t, double T,
                         double Q_activation, double tau_0);

double biaxial_modulus(double E, double nu);

double plane_strain_modulus(double E, double nu);

/* =========================================================================
 * L4: Stress Origins & Models
 * ========================================================================= */

double intrinsic_stress_grain_coalescence(double delta_gamma, double grain_size,
                                          double E, double nu);

double intrinsic_stress_atomic_peening(double defect_fraction,
                                       double particle_energy,
                                       double E_threshold,
                                       double E, double nu);

int incremental_stress(const double *thickness_array,
                       const double *stress_array, size_t n,
                       double *sigma_thk_grad);

double eshelby_inclusion_stress(double misfit_strain, double aspect_ratio,
                                double E, double nu);

/* =========================================================================
 * L5: Failure Criteria & Yield
 * ========================================================================= */

int stress_yield_check(double stress, const FilmMaterial *material,
                       int criterion);

double critical_thickness_misfit(double misfit_strain, double burgers_vector,
                                 double nu);

double stress_intensity_factor(double stress, double crack_length,
                               double geometry_Y);

double critical_stress_for_crack(double fracture_toughness,
                                 double crack_length, double geometry_Y);

/* =========================================================================
 * L6-L7: Engineering Utilities
 * ========================================================================= */

int wafer_bow_from_stress(double film_stress, double film_thickness,
                          const Substrate *substrate, double wafer_diameter,
                          double *bow_out);

double curvature_radius_from_stress(double sigma_f, double t_f,
                                    double E_s, double nu_s, double t_s);

double coherent_epitaxial_stress(double a_film, double a_substrate,
                                 double E_f, double nu_f);

double stored_elastic_energy(double stress, double E, double nu,
                             double area, double thickness);

int stress_depth_profile(const double *etch_depth, const double *curvature,
                         size_t n, double *stress_profile,
                         double E_s, double nu_s, double t_s);

double hydrostatic_stress(const FilmStress *sigma);

int deviatoric_stress(const FilmStress *sigma, FilmStress *dev);

void film_stress_init(FilmStress *s);

void film_stress_from_biaxial(double sigma_xx, double sigma_yy, FilmStress *s);

const char *stress_sign_name(StressSign sign);

#endif /* THIN_FILM_STRESS_H */
