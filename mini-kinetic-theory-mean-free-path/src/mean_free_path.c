/**
 * @file mean_free_path.c
 * @brief Mean Free Path, Knudsen Number, Flow Regime Implementation
 *
 * Knowledge Points Covered:
 *   L1: MFP definition (hard sphere, LJ, VHS), Knudsen number, flow regimes
 *   L3: Engineering quantities (MFP at various pressures, Kn ranges)
 *   L5: Continuum breakdown, slip/jump corrections, throw distance
 *   L6: Critical pressure, deposition throw distance
 *   L7: Electron-neutral MFP for plasma applications
 *   L8: MFP in mixtures, porous media
 */

#include <math.h>
#include <string.h>
#include <stdio.h>

#include "kinetic_theory.h"
#include "mean_free_path.h"

/* =========================================================================
 * Collision Integrals — Must be defined before MFP functions that use them
 * ========================================================================= */

/* Neufeld-Jantzen-Aziz (1972) Omega^(2,2)* correlation */
double omega22_collision_integral(double T_star)
{
    if (T_star <= 0.0) return INFINITY;
    return 1.16145 / pow(T_star, 0.14874)
           + 0.52487 / exp(0.77320 * T_star)
           + 2.16178 / exp(2.43787 * T_star);
}

/* Omega^(1,1)* collision integral for diffusion */
double omega11_collision_integral(double T_star)
{
    if (T_star <= 0.0) return INFINITY;
    return 1.06036 / pow(T_star, 0.15610)
           + 0.19300 / exp(0.47635 * T_star)
           + 1.03587 / exp(1.52996 * T_star)
           + 1.76474 / exp(3.89411 * T_star);
}

/* =========================================================================
 * Mean Free Path — Core Calculations
 * ========================================================================= */

double mfp_hard_sphere(double number_density_m3, double collision_diameter_m)
{
    /* λ = 1 / (√2 π d² n) */
    if (number_density_m3 <= 0.0 || collision_diameter_m <= 0.0)
        return INFINITY;

    double sigma = M_PI * collision_diameter_m * collision_diameter_m;
    return 1.0 / (M_SQRT2 * sigma * number_density_m3);
}

double mfp_from_pressure(double pressure_Pa, double temperature_K,
                         double collision_diameter_m)
{
    /* λ = kT / (√2 π d² p) */
    if (pressure_Pa <= 0.0 || temperature_K <= 0.0 || collision_diameter_m <= 0.0)
        return INFINITY;

    double n = number_density(pressure_Pa, temperature_K);
    return mfp_hard_sphere(n, collision_diameter_m);
}

double mfp_lennard_jones(double pressure_Pa, double temperature_K,
                         double epsilon_K, double sigma_m)
{
    /* λ_LJ = kT / (√2 π σ² p Ω^(2,2)*(T*))
     * T* = kT/ε, Ω^(2,2)* from Neufeld correlation */
    if (pressure_Pa <= 0.0 || temperature_K <= 0.0
        || epsilon_K <= 0.0 || sigma_m <= 0.0)
        return INFINITY;

    double T_star = temperature_K / epsilon_K;
    double omega = omega22_collision_integral(T_star);

    double n = number_density(pressure_Pa, temperature_K);
    double sigma = M_PI * sigma_m * sigma_m;

    if (n <= 0.0 || sigma <= 0.0 || omega <= 0.0) return INFINITY;

    return 1.0 / (M_SQRT2 * sigma * omega * n);
}


double mfp_variable_hard_sphere(double pressure_Pa, double temperature_K,
                                double ref_diameter_m, double ref_temp_K,
                                double viscosity_index)
{
    /* d(T) = d_ref (T_ref/T)^ν
     * λ = kT / (√2 π d(T)² p) */
    if (pressure_Pa <= 0.0 || temperature_K <= 0.0
        || ref_diameter_m <= 0.0 || ref_temp_K <= 0.0)
        return INFINITY;

    double d_T = ref_diameter_m * pow(ref_temp_K / temperature_K, viscosity_index);
    return mfp_from_pressure(pressure_Pa, temperature_K, d_T);
}

/* =========================================================================
 * MFP in Gas Mixtures
 * ========================================================================= */

double mfp_binary_mixture(double n_i, double n_j,
                          double d_i, double d_j,
                          double m_i, double m_j)
{
    /* λᵢ = 1 / [ √2 π dᵢ² nᵢ + π dᵢⱼ² nⱼ √(1 + mᵢ/mⱼ) ]
     * dᵢⱼ = (d_i + d_j)/2 */
    if (n_i <= 0.0 || n_j < 0.0 || d_i <= 0.0 || d_j <= 0.0
        || m_i <= 0.0 || m_j <= 0.0)
        return INFINITY;

    double d_ij = 0.5 * (d_i + d_j);
    double sigma_i = M_PI * d_i * d_i;
    double sigma_ij = M_PI * d_ij * d_ij;

    double denominator = M_SQRT2 * sigma_i * n_i
                         + sigma_ij * n_j * sqrt(1.0 + m_i / m_j);

    if (denominator <= 0.0) return INFINITY;
    return 1.0 / denominator;
}

double mfp_mixture_effective(const double *mole_fractions,
                             const double *mfp_array,
                             size_t n_species)
{
    /* 1/λ_mix = Σ(x_i/λ_i) — Wilke approximation */
    if (!mole_fractions || !mfp_array || n_species == 0) return INFINITY;

    double inv_mfp = 0.0;
    for (size_t i = 0; i < n_species; i++) {
        if (mfp_array[i] > 0.0 && mole_fractions[i] > 0.0) {
            inv_mfp += mole_fractions[i] / mfp_array[i];
        }
    }

    if (inv_mfp <= 0.0) return INFINITY;
    return 1.0 / inv_mfp;
}

/* =========================================================================
 * Electron Mean Free Path
 * ========================================================================= */

double mfp_electron_neutral(double neutral_density_m3, double cross_section_m2)
{
    /* λ_e = 1 / (n_n σ_en) — no √2 factor (electron is point particle) */
    if (neutral_density_m3 <= 0.0 || cross_section_m2 <= 0.0)
        return INFINITY;
    return 1.0 / (neutral_density_m3 * cross_section_m2);
}

double cross_section_e_ar(double electron_energy_eV)
{
    /* Ar electron-neutral total cross-section
     * Ramsauer-Townsend minimum at ~0.3 eV (~5×10⁻²¹ m²)
     * Data fit to Phelps & Petrovic (1999) */
    if (electron_energy_eV <= 0.0) return 0.0;

    double E = electron_energy_eV;

    /* Piecewise rational approximation */
    if (E < 0.3) {
        /* Rising from threshold */
        return 5.0e-21 * (E / 0.3);
    } else if (E < 1.0) {
        /* Ramsauer minimum region */
        return 5.0e-21 * (1.0 - 0.3 * (E - 0.3) / 0.7);
    } else if (E < 10.0) {
        /* Rising to peak at ~10 eV: σ_max ~ 2×10⁻¹⁹ m² */
        return 2.0e-19 * pow(E / 10.0, 0.5);
    } else if (E < 100.0) {
        /* Gradual decline at higher energies */
        return 2.0e-19 * pow(10.0 / E, 0.8);
    } else {
        return 2.0e-19 * pow(10.0 / E, 1.2);
    }
}

/* =========================================================================
 * Knudsen Number & Flow Regime
 * ========================================================================= */

double knudsen_number(double mfp_m, double char_length_m)
{
    /* Kn = λ / L */
    if (char_length_m <= 0.0) return INFINITY;
    if (mfp_m < 0.0) return -1.0;
    return mfp_m / char_length_m;
}

FlowRegime knudsen_regime_classify(double kn)
{
    if (kn < 0.0) return FLOW_CONTINUUM;
    if (kn < 0.01) return FLOW_CONTINUUM;
    if (kn < 0.1)  return FLOW_SLIP;
    if (kn < 10.0) return FLOW_TRANSITION;
    return FLOW_FREE_MOLECULAR;
}

const char *flow_regime_name(FlowRegime regime)
{
    switch (regime) {
        case FLOW_CONTINUUM:       return "Continuum";
        case FLOW_SLIP:            return "Slip Flow";
        case FLOW_TRANSITION:      return "Transition";
        case FLOW_FREE_MOLECULAR:  return "Free Molecular";
        default:                   return "Unknown";
    }
}

/* =========================================================================
 * Vacuum Regime Classification
 * ========================================================================= */

VacuumLevel vacuum_level_classify(double pressure_Pa)
{
    if (pressure_Pa > 100.0)        return VACUUM_LOW;
    if (pressure_Pa > 0.1)          return VACUUM_MEDIUM;
    if (pressure_Pa > 1.0e-5)       return VACUUM_HIGH;
    if (pressure_Pa > 1.0e-9)       return VACUUM_ULTRA_HIGH;
    return VACUUM_EXTREME_HIGH;
}

const char *vacuum_level_name(VacuumLevel level)
{
    switch (level) {
        case VACUUM_LOW:          return "Low Vacuum";
        case VACUUM_MEDIUM:       return "Medium Vacuum";
        case VACUUM_HIGH:         return "High Vacuum (HV)";
        case VACUUM_ULTRA_HIGH:   return "Ultra-High Vacuum (UHV)";
        case VACUUM_EXTREME_HIGH: return "Extreme High Vacuum (XHV)";
        default:                  return "Unknown";
    }
}

double typical_mfp_for_vacuum(VacuumLevel level)
{
    /* MFP for N₂ at 300K at representative pressures */
    switch (level) {
        case VACUUM_LOW:
            return mfp_from_pressure(1000.0, 300.0, KINETIC_D_N2);
        case VACUUM_MEDIUM:
            return mfp_from_pressure(1.0, 300.0, KINETIC_D_N2);
        case VACUUM_HIGH:
            return mfp_from_pressure(1.0e-3, 300.0, KINETIC_D_N2);
        case VACUUM_ULTRA_HIGH:
            return mfp_from_pressure(1.0e-7, 300.0, KINETIC_D_N2);
        case VACUUM_EXTREME_HIGH:
            return mfp_from_pressure(1.0e-10, 300.0, KINETIC_D_N2);
        default:
            return 0.0;
    }
}

/* =========================================================================
 * Continuum Breakdown & Transitions
 * ========================================================================= */

int continuum_valid(double kn)
{
    /* Bird's continuum breakdown parameter: Kn < 0.01 */
    return (kn >= 0.0 && kn < 0.01) ? 1 : 0;
}

double maxwell_slip_coefficient(double tmac)
{
    /* C_s = (2-σ_v)/σ_v */
    if (tmac <= 0.0 || tmac > 1.0) return INFINITY;
    return (2.0 - tmac) / tmac;
}

double temperature_jump_coefficient(double tmac_energy, double gamma, double Pr)
{
    /* C_T = (2-σ_T)/σ_T · (2γ/(γ+1))/Pr */
    if (tmac_energy <= 0.0 || tmac_energy > 1.0
        || gamma <= 1.0 || Pr <= 0.0)
        return INFINITY;

    return ((2.0 - tmac_energy) / tmac_energy)
           * (2.0 * gamma / (gamma + 1.0)) / Pr;
}

/* =========================================================================
 * Porous Media MFP
 * ========================================================================= */

double mfp_porous_medium(double mfp_m, double pore_radius_m)
{
    /* Bosonquet interpolation: λ_eff = λ / (1 + λ/r_pore)
     * For small pores, MFP is limited by pore size */
    if (mfp_m <= 0.0 || pore_radius_m <= 0.0) return 0.0;
    return mfp_m / (1.0 + mfp_m / pore_radius_m);
}

/* =========================================================================
 * MFP Diagnostics
 * ========================================================================= */

int mfp_analyze(double pressure_Pa, double temperature_K,
                double diameter_m, double char_length_m,
                const MFPCollisionParams *params,
                MFPResult *result)
{
    if (!result) return -1;
    if (pressure_Pa <= 0.0 || temperature_K <= 0.0
        || diameter_m <= 0.0 || char_length_m <= 0.0)
        return -1;

    double lambda;

    if (params) {
        switch (params->model) {
            case CS_HARD_SPHERE:
                lambda = mfp_from_pressure(pressure_Pa, temperature_K, diameter_m);
                break;
            case CS_LENNARD_JONES:
                lambda = mfp_lennard_jones(pressure_Pa, temperature_K,
                                           params->lj_epsilon_K, params->lj_sigma_m);
                break;
            case CS_VARIABLE_HARD_SPHERE:
                lambda = mfp_variable_hard_sphere(pressure_Pa, temperature_K,
                                                  params->reference_diameter_m,
                                                  params->reference_temperature_K,
                                                  params->viscosity_index);
                break;
            case CS_VARIABLE_SOFT_SPHERE:
                /* VSS: similar to VHS with angular scattering parameter α */
                lambda = mfp_variable_hard_sphere(pressure_Pa, temperature_K,
                                                  params->reference_diameter_m,
                                                  params->reference_temperature_K,
                                                  params->viscosity_index);
                break;
            default:
                lambda = mfp_from_pressure(pressure_Pa, temperature_K, diameter_m);
                break;
        }
    } else {
        lambda = mfp_from_pressure(pressure_Pa, temperature_K, diameter_m);
    }

    double n = number_density(pressure_Pa, temperature_K);
    double kn = knudsen_number(lambda, char_length_m);

    result->mean_free_path_m = lambda;
    result->knudsen_number = kn;
    result->regime = knudsen_regime_classify(kn);
    result->number_density_m3 = n;
    result->pressure_Pa = pressure_Pa;
    result->temperature_K = temperature_K;

    /* Collision frequency for N2-like mass */
    if (diameter_m > 0.0) {
        double mass_est = KINETIC_M_N2;  /* default to N2 */
        result->collision_frequency_per_s =
            collision_frequency_per_molecule(n, diameter_m, mass_est, temperature_K);
    } else {
        result->collision_frequency_per_s = 0.0;
    }

    return 0;
}

double critical_pressure_for_mfp(double target_mfp_m, double temperature_K,
                                 double diameter_m)
{
    /* p_crit = kT / (√2 π d² λ_target) */
    if (target_mfp_m <= 0.0 || temperature_K <= 0.0 || diameter_m <= 0.0)
        return INFINITY;

    double sigma = M_PI * diameter_m * diameter_m;
    return KINETIC_KB * temperature_K / (M_SQRT2 * sigma * target_mfp_m);
}

double deposition_throw_distance(double pressure_Pa, double temperature_K,
                                 double diameter_m, double utilization)
{
    /* L = λ · ln(1/utilization) — Beer-Lambert law
     * I/I₀ = exp(-L/λ) → L = λ · ln(I₀/I) */
    if (utilization <= 0.0 || utilization > 1.0) return -1.0;
    if (pressure_Pa <= 0.0 || temperature_K <= 0.0 || diameter_m <= 0.0)
        return -1.0;

    double lambda = mfp_from_pressure(pressure_Pa, temperature_K, diameter_m);
    return lambda * log(1.0 / utilization);
}
