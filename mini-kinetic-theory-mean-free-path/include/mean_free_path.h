/**
 * @file mean_free_path.h
 * @brief Mean Free Path — Collision Theory, Knudsen Number, Flow Regimes
 *
 * Reference Textbooks:
 *   - O'Hanlon (2003) "A User's Guide to Vacuum Technology" Ch.2
 *   - Ohring (2002) "Materials Science of Thin Films" Ch.3
 *   - Bird, Stewart, Lightfoot (2007) "Transport Phenomena" Ch.1
 *   - Roth (1994) "Vacuum Technology" Ch.2
 *
 * Key Equations:
 *   Mean Free Path (hard sphere):      λ = 1 / (√2 π d² n) = kT / (√2 π d² p)
 *   Collision Cross-Section (sphere):  σ = πd²
 *   Knudsen Number:                    Kn = λ / L
 *   Flow Regimes:  continuum (Kn<0.01), slip (0.01<Kn<0.1),
 *                  transition (0.1<Kn<10), free molecular (Kn>10)
 *   MFP in gas mixture (species i):    λᵢ = 1 / Σⱼ (√2 π dᵢⱼ² nⱼ √(1+mᵢ/mⱼ))
 *
 * Course Mapping:
 *   - MIT 2.005: Continuum breakdown, Knudsen layers
 *   - Stanford ME 351A: Rarefied gas dynamics
 *   - Berkeley ME 106: Molecular flow fundamentals
 *   - 清华 传热学: 稀薄气体传热
 *   - ETH 151-0111: Micro/nano gas flows
 */

#ifndef MEAN_FREE_PATH_H
#define MEAN_FREE_PATH_H

#include <stddef.h>

/* =========================================================================
 * Flow Regime Enumeration — L1 Definitions
 * ========================================================================= */

typedef enum {
    FLOW_CONTINUUM = 0,
    FLOW_SLIP = 1,
    FLOW_TRANSITION = 2,
    FLOW_FREE_MOLECULAR = 3
} FlowRegime;

typedef enum {
    VACUUM_LOW = 0,
    VACUUM_MEDIUM = 1,
    VACUUM_HIGH = 2,
    VACUUM_ULTRA_HIGH = 3,
    VACUUM_EXTREME_HIGH = 4
} VacuumLevel;

/* =========================================================================
 * Cross-Section Models — L1 Definitions
 * ========================================================================= */

typedef enum {
    CS_HARD_SPHERE = 0,
    CS_LENNARD_JONES = 1,
    CS_VARIABLE_HARD_SPHERE = 2,
    CS_VARIABLE_SOFT_SPHERE = 3
} CrossSectionModel;

/* =========================================================================
 * MFP Calculation Context
 * ========================================================================= */

typedef struct {
    CrossSectionModel model;
    double diameter_m;
    double lj_epsilon_K;
    double lj_sigma_m;
    double viscosity_index;
    double reference_temperature_K;
    double reference_diameter_m;
} MFPCollisionParams;

typedef struct {
    double mean_free_path_m;
    double knudsen_number;
    FlowRegime regime;
    double collision_frequency_per_s;
    double number_density_m3;
    double pressure_Pa;
    double temperature_K;
} MFPResult;

/* =========================================================================
 * Mean Free Path — Core L1/L4
 * ========================================================================= */

/**
 * @brief Mean free path for single-species hard-sphere gas
 *
 * λ = 1 / (√2 π d² n) = kT / (√2 π d² p)
 *
 * @param number_density_m3  n [m⁻³]
 * @param collision_diameter_m  Hard-sphere diameter d [m]
 * @return λ [m]
 *
 * Complexity: O(1)
 * Reference: Maxwell (1860), Clausius (1858)
 */
double mfp_hard_sphere(double number_density_m3, double collision_diameter_m);

/**
 * @brief Mean free path from pressure and temperature
 *
 * λ = kT / (√2 π d² p)
 *
 * @param pressure_Pa  Pressure [Pa]
 * @param temperature_K Temperature [K]
 * @param collision_diameter_m  d [m]
 * @return λ [m]
 *
 * Complexity: O(1)
 */
double mfp_from_pressure(double pressure_Pa, double temperature_K,
                         double collision_diameter_m);

/**
 * @brief Mean free path using Lennard-Jones potential correction
 *
 * λ_LJ = λ_hs / Ω^(2,2)*(T*)
 * where T* = kT/ε and Ω^(2,2)* is the collision integral
 *
 * Uses Neufeld-Jantzen-Aziz empirical correlation for Ω^(2,2)*:
 * Ω^(2,2)* = 1.16145/T*^0.14874 + 0.52487/exp(0.77320 T*) +
 *            2.16178/exp(2.43787 T*)
 *
 * @param pressure_Pa     Pressure [Pa]
 * @param temperature_K   Temperature [K]
 * @param epsilon_K       LJ energy parameter ε/kB [K]
 * @param sigma_m         LJ length parameter σ [m]
 * @return λ [m]
 *
 * Complexity: O(1)
 * Reference: Neufeld, Jantzen, Aziz (1972), J. Chem. Phys. 57, 1100
 */
double mfp_lennard_jones(double pressure_Pa, double temperature_K,
                         double epsilon_K, double sigma_m);

/**
 * @brief Mean free path using variable hard sphere model
 *
 * d_ref = d(T_ref), d(T) = d_ref (T_ref/T)^ν
 * where ν is the viscosity index (~0.5 for hard sphere, ~0.7-1.0 for real gases)
 *
 * λ_VHS = kT / (√2 π d(T)² p)
 *
 * @param pressure_Pa     Pressure [Pa]
 * @param temperature_K   Temperature [K]
 * @param ref_diameter_m  Reference diameter at T_ref [m]
 * @param ref_temp_K      Reference temperature [K]
 * @param viscosity_index ν exponent
 * @return λ [m]
 *
 * Complexity: O(1)
 * Reference: Bird (1994) "Molecular Gas Dynamics and DSMC"
 */
double mfp_variable_hard_sphere(double pressure_Pa, double temperature_K,
                                double ref_diameter_m, double ref_temp_K,
                                double viscosity_index);

/* =========================================================================
 * MFP in Gas Mixtures — L8 Advanced
 * ========================================================================= */

/**
 * @brief MFP of species i in a binary gas mixture
 *
 * λᵢ = 1 / ( √2 π dᵢ² nᵢ     + π dᵢⱼ² nⱼ √(1 + mᵢ/mⱼ) )
 *     = 1 / ( √2 π dᵢ² nᵢ × [1 + (dᵢⱼ/dᵢ)² (nⱼ/(√2nᵢ)) √(1 + mᵢ/mⱼ)] )
 *
 * @param n_i, n_j        Number densities [m⁻³]
 * @param d_i, d_j        Collision diameters [m]
 * @param m_i, m_j        Molecular masses [kg]
 * @return λᵢ [m]
 *
 * Complexity: O(1)
 * Reference: Chapman & Cowling (1970)
 */
double mfp_binary_mixture(double n_i, double n_j,
                          double d_i, double d_j,
                          double m_i, double m_j);

/**
 * @brief Effective MFP for multi-component mixture (Wilke approximation)
 *
 * 1/λ_mix = Σ (x_i / λ_i)
 *
 * @param mole_fractions  x_i [dimensionless], length = n_species
 * @param mfp_array       λ_i [m], length = n_species
 * @param n_species       Number of species
 * @return λ_mix [m]
 *
 * Complexity: O(n_species)
 */
double mfp_mixture_effective(const double *mole_fractions,
                             const double *mfp_array,
                             size_t n_species);

/* =========================================================================
 * Electron Mean Free Path — L7 Applications
 * ========================================================================= */

/**
 * @brief Electron-neutral MFP for low-temperature plasmas
 *
 * λ_e = 1 / (n_n σ_en)
 *
 * where σ_en is the energy-dependent electron-neutral collision cross-section.
 * For low-energy electrons (<10 eV), use total cross-section.
 *
 * @param neutral_density_m3  n_n [m⁻³]
 * @param cross_section_m2    σ_en [m²]
 * @return λ_e [m]
 *
 * Complexity: O(1)
 * Reference: Lieberman & Lichtenberg (2005) "Principles of Plasma Discharges"
 */
double mfp_electron_neutral(double neutral_density_m3, double cross_section_m2);

/**
 * @brief Electron-neutral collision cross-section for Ar (Ramsauer minimum)
 *
 * Approximate cross-section at given electron energy using a rational fit
 * to experimental data (1-20 eV range).
 *
 * @param electron_energy_eV  E [eV]
 * @return σ_en [m²]
 *
 * Complexity: O(1)
 * Reference: Phelps & Petrovic (1999) Plasma Sources Sci. Technol. 8, R21
 */
double cross_section_e_ar(double electron_energy_eV);

/* =========================================================================
 * Knudsen Number — L1 Definitions, L3 Engineering
 * ========================================================================= */

/**
 * @brief Knudsen number Kn = λ / L
 *
 * Characterizes degree of rarefaction. L is characteristic length
 * (channel width, particle diameter, film thickness, etc.)
 *
 * @param mfp_m          Mean free path λ [m]
 * @param char_length_m  Characteristic length L [m]
 * @return Kn [dimensionless]
 *
 * Complexity: O(1)
 * Reference: Knudsen (1909)
 */
double knudsen_number(double mfp_m, double char_length_m);

/**
 * @brief Classify flow regime based on Knudsen number
 *
 * Kn < 0.01      → Continuum (Navier-Stokes valid)
 * 0.01 ≤ Kn < 0.1 → Slip flow (slip BCs needed)
 * 0.1 ≤ Kn < 10   → Transition (difficult to model)
 * Kn ≥ 10         → Free molecular (collisionless)
 *
 * @param kn  Knudsen number
 * @return FlowRegime enum
 *
 * Complexity: O(1)
 */
FlowRegime knudsen_regime_classify(double kn);

/**
 * @brief Get descriptive name string for flow regime
 *
 * @param regime  FlowRegime enum value
 * @return Constant string: "Continuum","Slip","Transition","Free Molecular"
 */
const char *flow_regime_name(FlowRegime regime);

/* =========================================================================
 * Vacuum Regime Classification — L1 Definitions, L3 Engineering
 * ========================================================================= */

/**
 * @brief Classify vacuum level by pressure
 *
 * Low:       p > 100 Pa        (atmosphere to rough)
 * Medium:    0.1 < p ≤ 100     (rough to medium vacuum)
 * High:      1e-5 < p ≤ 0.1    (high vacuum, CVD/PVD range)
 * UHV:       1e-9 < p ≤ 1e-5   (ultra-high vacuum)
 * XHV:       p ≤ 1e-9          (extreme high vacuum)
 *
 * @param pressure_Pa  Pressure [Pa]
 * @return VacuumLevel enum
 */
VacuumLevel vacuum_level_classify(double pressure_Pa);

/**
 * @brief Get descriptive name for vacuum level
 */
const char *vacuum_level_name(VacuumLevel level);

/**
 * @brief Typical MFP range for given vacuum level (N₂ at 300K)
 *
 * @param level  VacuumLevel enum
 * @return Characteristic MFP [m]
 *
 * Example: VACUUM_HIGH → ~0.1-1000 m (covers 1e-5 to 0.1 Pa)
 */
double typical_mfp_for_vacuum(VacuumLevel level);

/* =========================================================================
 * Continuum Breakdown & Transitions — L5 Engineering Methods
 * ========================================================================= */

/**
 * @brief Continuum breakdown parameter (Bird's parameter)
 *
 * P = (λ/ρ)(dρ/dx) — when P exceeds ~0.01-0.05, continuum assumptions fail
 *
 * Simplified: if Kn > 0.01, continuum equations need correction.
 *
 * @param kn  Knudsen number
 * @return 1 if continuum assumptions valid, 0 if breakdown
 */
int continuum_valid(double kn);

/**
 * @brief First-order velocity slip correction (Maxwell 1879)
 *
 * u_slip = (2-σ_v)/σ_v · λ ∂u/∂y|_wall
 *
 * where σ_v is the tangential momentum accommodation coefficient (TMAC).
 * Returns the slip coefficient C_s = (2-σ_v)/σ_v.
 *
 * @param tmac  Tangential momentum accommodation coefficient σ_v ∈ (0, 1]
 * @return Slip coefficient C_s
 */
double maxwell_slip_coefficient(double tmac);

/**
 * @brief Temperature jump coefficient (von Smoluchowski 1898)
 *
 * T_jump = (2-σ_T)/σ_T · (2γ/(γ+1))/Pr · λ ∂T/∂y|_wall
 *
 * Returns the jump coefficient C_T.
 *
 * @param tmac_energy  Energy accommodation coefficient σ_T
 * @param gamma        Adiabatic index c_p/c_v
 * @param Pr           Prandtl number
 * @return Temperature jump coefficient
 */
double temperature_jump_coefficient(double tmac_energy, double gamma, double Pr);

/* =========================================================================
 * Porous Media & Effective MFP — L8 Advanced
 * ========================================================================= */

/**
 * @brief Effective MFP in porous media (Klinkenberg effect)
 *
 * λ_eff = λ [1 + b(Kn)/p]
 * where b depends on pore geometry.
 *
 * For cylindrical pores of radius r_pore:
 * λ_eff = λ / (1 + λ/r_pore)  (Bosonquet interpolation)
 *
 * @param mfp_m   Bulk MFP [m]
 * @param pore_radius_m  Characteristic pore radius [m]
 * @return λ_eff [m]
 *
 * Complexity: O(1)
 */
double mfp_porous_medium(double mfp_m, double pore_radius_m);

/* =========================================================================
 * MFP Diagnostic Functions — L6 Engineering Problems
 * ========================================================================= */

/**
 * @brief Compute comprehensive MFP analysis for a given condition
 *
 * Fills all fields of MFPResult. One-stop function for diagnostics.
 *
 * @param pressure_Pa      Pressure [Pa]
 * @param temperature_K    Temperature [K]
 * @param diameter_m       Collision diameter [m]
 * @param char_length_m    Characteristic length for Kn [m]
 * @param params           Collision model parameters (or NULL for hard-sphere)
 * @param result           Output structure
 * @return 0 on success, -1 on invalid input
 */
int mfp_analyze(double pressure_Pa, double temperature_K,
                double diameter_m, double char_length_m,
                const MFPCollisionParams *params,
                MFPResult *result);

/**
 * @brief Critical pressure to achieve desired MFP
 *
 * p_crit = kT / (√2 π d² λ_target)
 *
 * @param target_mfp_m    Desired MFP [m]
 * @param temperature_K   Temperature [K]
 * @param diameter_m      Collision diameter [m]
 * @return Critical pressure [Pa] below which MFP ≥ λ_target
 *
 * Complexity: O(1)
 */
double critical_pressure_for_mfp(double target_mfp_m, double temperature_K,
                                 double diameter_m);

/**
 * @brief Estimate throw distance for thin film deposition
 *
 * Calculates the source-substrate distance where MFP equals throw,
 * giving the transition between line-of-sight and diffusive transport.
 *
 * @param pressure_Pa     Chamber pressure [Pa]
 * @param temperature_K   Temperature [K]
 * @param diameter_m      Collision diameter [m]
 * @param utilization      Desired fraction of particles arriving without collision
 * @return Throw distance [m]
 *
 * Formula: L = λ · ln(1/utilization)
 * Based on Beer-Lambert: I/I₀ = exp(-L/λ)
 *
 * Complexity: O(1)
 */
double deposition_throw_distance(double pressure_Pa, double temperature_K,
                                 double diameter_m, double utilization);

#endif /* MEAN_FREE_PATH_H */
