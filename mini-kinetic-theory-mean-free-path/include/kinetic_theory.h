/**
 * @file kinetic_theory.h
 * @brief Kinetic Theory of Gases — Maxwell-Boltzmann Statistics & Molecular Dynamics
 *
 * Reference Textbooks:
 *   - Bird, Stewart, Lightfoot (2007) "Transport Phenomena" Ch.1
 *   - Present (1958) "Kinetic Theory of Gases"
 *   - Chapman & Cowling (1970) "The Mathematical Theory of Non-Uniform Gases"
 *   - Cengel & Boles (2014) "Thermodynamics: An Engineering Approach" Ch.16
 *
 * Key Equations:
 *   Maxwell-Boltzmann speed distribution:
 *     f(v) = 4π (m/(2πkT))^(3/2) v² exp(-mv²/(2kT))
 *
 *   Mean speed:               ⟨v⟩ = √(8kT/πm)
 *   RMS speed:              v_rms = √(3kT/m)
 *   Most probable speed:     v_mp = √(2kT/m)
 *
 *   Equipartition theorem: ⟨E⟩ = (1/2)kT per quadratic degree of freedom
 *
 *   Ideal gas law (kinetic): p = nkT = (1/3)nm⟨v²⟩
 *
 * Course Mapping:
 *   - MIT 2.005 Thermal-Fluids: Kinetic theory foundation
 *   - Stanford ME 346A: Molecular basis of transport
 *   - Berkeley ME 105: Statistical thermodynamics
 *   - ETH 151-0111: Gas kinetics
 *   - 清华 工程热力学: 气体分子运动论
 */

#ifndef KINETIC_THEORY_H
#define KINETIC_THEORY_H

#include <math.h>
#include <stddef.h>

/* Ensure M_PI is defined (POSIX extension, may be missing) */
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
#ifndef M_SQRT2
#define M_SQRT2 1.4142135623730951
#endif
#ifndef M_SQRTPI
#define M_SQRTPI 1.7724538509055160
#endif

/* =========================================================================
 * Physical Constants (CODATA 2018 / NIST)
 * ========================================================================= */

#define KINETIC_KB 1.380649e-23
#define KINETIC_NA 6.02214076e23
#define KINETIC_R  8.314462618
#define KINETIC_AMU 1.66053906660e-27
#define KINETIC_T0 273.15
#define KINETIC_P0 101325.0
#define KINETIC_ME 9.1093837015e-31
#define KINETIC_MP 1.67262192369e-27

/* Molecular masses [kg] */
#define KINETIC_M_N2    (28.0134 * KINETIC_AMU)
#define KINETIC_M_O2    (31.9988 * KINETIC_AMU)
#define KINETIC_M_AR    (39.9480 * KINETIC_AMU)
#define KINETIC_M_H2    (2.01588 * KINETIC_AMU)
#define KINETIC_M_HE    (4.002602 * KINETIC_AMU)
#define KINETIC_M_H2O   (18.01528 * KINETIC_AMU)
#define KINETIC_M_CO2   (44.0095 * KINETIC_AMU)
#define KINETIC_M_XE    (131.293 * KINETIC_AMU)
#define KINETIC_M_CH4   (16.0425 * KINETIC_AMU)
#define KINETIC_M_NH3   (17.0305 * KINETIC_AMU)

/* Collision diameters [m] */
#define KINETIC_D_N2    3.798e-10
#define KINETIC_D_O2    3.467e-10
#define KINETIC_D_AR    3.418e-10
#define KINETIC_D_H2    2.827e-10
#define KINETIC_D_HE    2.551e-10
#define KINETIC_D_CO2   3.941e-10
#define KINETIC_D_CH4   3.758e-10
#define KINETIC_D_H2O   2.641e-10
#define KINETIC_D_XE    4.055e-10
#define KINETIC_D_NH3   2.900e-10

/* =========================================================================
 * Data Structures
 * ========================================================================= */

typedef struct {
    double mass_kg;
    double temperature_K;
    double normalization;
    double alpha;
} MBDistribution;

typedef struct {
    double vx, vy, vz;
    double speed;
} VelocitySample;

typedef struct {
    const char *name;
    double mass_kg;
    double collision_diameter_m;
    double lj_epsilon_K;
    double lj_sigma_m;
    unsigned int degrees_of_freedom;
} GasSpecies;

typedef struct {
    double moment_0;
    double moment_1;
    double moment_2;
    double moment_3;
    double moment_4;
} VDFMoments;

/* =========================================================================
 * Core Distribution Functions — L1 Definitions
 * ========================================================================= */

double mb_speed_pdf(double speed_m_s, double mass_kg, double temperature_K);
void   mb_distribution_init(MBDistribution *dist, double mass_kg, double temperature_K);
double mb_distribution_eval(const MBDistribution *dist, double speed_m_s);
double mb_speed_cdf(double speed_m_s, double mass_kg, double temperature_K);
double mb_speed_inv_cdf(double p, double mass_kg, double temperature_K);

/* =========================================================================
 * Characteristic Speeds — L1 Definitions
 * ========================================================================= */

double mean_thermal_speed(double mass_kg, double temperature_K);
double rms_speed(double mass_kg, double temperature_K);
double most_probable_speed(double mass_kg, double temperature_K);
void   characteristic_speeds(double mass_kg, double temperature_K,
                             double *v_mean, double *v_rms_out, double *v_mp_out);

/* =========================================================================
 * Distribution Moments — L2 Core Concepts
 * ========================================================================= */

double mb_moment(unsigned int n, double mass_kg, double temperature_K);
void   mb_moments_all(double mass_kg, double temperature_K, VDFMoments *out);

/* =========================================================================
 * 3D Velocity Distribution — L2 Core Concepts
 * ========================================================================= */

double mb_velocity_3d_pdf(double vx, double vy, double vz,
                          double mass_kg, double temperature_K);
double mb_velocity_component_sample(double mass_kg, double temperature_K,
                                     double rng_uniform);
void   mb_velocity_3d_sample(double mass_kg, double temperature_K,
                             double rng1, double rng2, double rng3,
                             VelocitySample *out);

/* =========================================================================
 * Ideal Gas Law & Number Density — L1/L4 Conservation Laws
 * ========================================================================= */

double number_density(double pressure_Pa, double temperature_K);
double pressure_from_density(double n, double temperature_K);
double loschmidt_constant(void);

/* =========================================================================
 * Collision Frequency — L2 Core Concepts
 * ========================================================================= */

double collision_frequency_per_molecule(double n, double collision_diameter_m,
                                         double mass_kg, double temperature_K);
double collision_rate_per_volume(double n, double collision_diameter_m,
                                 double mass_kg, double temperature_K);
double mean_relative_speed(double mass1_kg, double mass2_kg, double temperature_K);

/* =========================================================================
 * Energy Distribution — L2 Core Concepts
 * ========================================================================= */

double mb_energy_pdf(double energy_J, double temperature_K);
double most_probable_energy(double temperature_K);
double mean_kinetic_energy(double temperature_K);

/* =========================================================================
 * Equipartition — L3 Engineering Quantities
 * ========================================================================= */

double internal_energy_density(unsigned int degrees_of_freedom,
                               double n, double temperature_K);
double specific_heat_cv(unsigned int degrees_of_freedom);
double adiabatic_index(unsigned int degrees_of_freedom);

/* =========================================================================
 * Binary Gas Mixtures — L8 Advanced
 * ========================================================================= */

double mean_relative_speed_mixture(double mass1_kg, double mass2_kg,
                                    double temperature_K);
double reduced_mass(double mass1_kg, double mass2_kg);
double collision_diameter_mixture(double d1_m, double d2_m);

/* =========================================================================
 * Gas Species Presets — Engineering Convenience
 * ========================================================================= */

int  gas_species_init(GasSpecies *spec, const char *name);
void gas_species_print(const GasSpecies *spec);

#endif /* KINETIC_THEORY_H */
