/**
 * @file thin_film_kinetics.c
 * @brief Thin Film Deposition Kinetics — MFP-Limited Processes
 *
 * This file connects kinetic theory and MFP to practical thin film
 * deposition processes (PVD, evaporation, sputtering).
 *
 * Knowledge Points Covered:
 *   L5: Deposition uniformity modeling, throw distance
 *   L6: Step coverage, arrival ratio, critical pressure
 *   L7: Semiconductor PVD, optical coatings applications
 *   L8: Transition regime deposition, gas scattering effects
 *
 * References:
 *   - Ohring (2002) "Materials Science of Thin Films" Ch.3, Ch.5
 *   - Smith (1995) "Thin-Film Deposition" Ch.4
 *   - Rossnagel (1998) "Directional and preferential sputtering"
 */

#include <math.h>
#include <string.h>
#include <stdio.h>

#include "kinetic_theory.h"
#include "mean_free_path.h"
#include "molecular_flux.h"

/* =========================================================================
 * Deposition Geometry & Uniformity
 * ========================================================================= */

/**
 * @brief Point source deposition thickness profile (cosine emitter)
 *
 * For a point source with cosine emission at height h above substrate:
 * d(r) = d₀ · cosⁿ(θ) / (h² + r²)
 *
 * where θ = arctan(r/h), n = 1 for ideal cosine emitter.
 * d₀ is thickness directly under source (r = 0).
 *
 * @param r             Radial distance on substrate [m]
 * @param source_height Vertical distance from source to substrate [m]
 * @param cosine_power  n (1 = ideal cosine, higher = more directional)
 * @return Relative thickness d(r)/d₀ [dimensionless]
 */
double point_source_thickness_profile(double r, double source_height,
                                       double cosine_power)
{
    if (source_height <= 0.0) return 0.0;
    if (r < 0.0) r = 0.0;

    double cos_theta = source_height / sqrt(r * r + source_height * source_height);
    return pow(cos_theta, cosine_power + 2.0);  /* +2 from inverse square + cosine */
}

/**
 * @brief Thickness uniformity across substrate
 *
 * U = d_min / d_max for substrate radius r_sub.
 * 1.0 = perfectly uniform, < 1.0 = center thicker.
 *
 * @param source_height Source-substrate distance [m]
 * @param substrate_radius Substrate radius [m]
 * @param cosine_power Emission characteristic
 * @return Uniformity U ∈ (0, 1]
 */
double deposition_uniformity(double source_height, double substrate_radius,
                             double cosine_power)
{
    if (source_height <= 0.0 || substrate_radius < 0.0) return 0.0;

    double d_center = point_source_thickness_profile(0.0, source_height, cosine_power);
    double d_edge   = point_source_thickness_profile(substrate_radius,
                                                      source_height, cosine_power);

    if (d_center <= 0.0) return 0.0;
    return d_edge / d_center;
}

/**
 * @brief Required source-substrate distance for given uniformity
 *
 * h_req / r_sub for a given U.
 * For cosine emitter (n=1) on planar substrate:
 *   U = h⁴/(h²+r²)² → h/r = √(U/(1-√U))... 
 *   More precisely: U = (h²/(h²+r²))^((n+2)/2)
 *   → h/r = √(U^(2/(n+2)) / (1 - U^(2/(n+2))))
 *
 * @param uniformity     Target U ∈ (0, 1)
 * @param substrate_radius r_sub [m]
 * @param cosine_power   n
 * @return Required height [m]
 */
double required_source_height(double uniformity, double substrate_radius,
                              double cosine_power)
{
    if (uniformity <= 0.0 || uniformity >= 1.0 || substrate_radius <= 0.0)
        return -1.0;

    double exponent = 2.0 / (cosine_power + 2.0);
    double u_pow = pow(uniformity, exponent);

    if (u_pow >= 1.0) return INFINITY;

    double ratio = sqrt(u_pow / (1.0 - u_pow));
    return substrate_radius * ratio;
}

/* =========================================================================
 * MFP Effects on Deposition
 * ========================================================================= */

/**
 * @brief Fraction of particles arriving at substrate without gas-phase collision
 *
 * Based on Beer-Lambert law:
 * f = exp(-L/λ)
 *
 * where L = source-substrate distance (throw distance)
 *       λ = mean free path at chamber pressure
 *
 * @param throw_distance_m  Source-substrate distance L [m]
 * @param mfp_m             Mean free path λ [m]
 * @return Arrival fraction ∈ (0, 1]
 */
double arrival_fraction(double throw_distance_m, double mfp_m)
{
    if (throw_distance_m < 0.0 || mfp_m <= 0.0) return 0.0;
    return exp(-throw_distance_m / mfp_m);
}

/**
 * @brief Effective deposition rate accounting for gas scattering
 *
 * R_eff = R₀ · exp(-L/λ)  for line-of-sight transport
 *
 * @param rate_ideal    Deposition rate without scattering [nm/s]
 * @param throw_m       Source-substrate distance [m]
 * @param mfp_m         Mean free path [m]
 * @return Effective rate [nm/s]
 */
double effective_deposition_rate(double rate_ideal, double throw_m, double mfp_m)
{
    if (rate_ideal < 0.0) return 0.0;
    return rate_ideal * arrival_fraction(throw_m, mfp_m);
}

/**
 * @brief Scattering loss fraction
 *
 * Loss = 1 - exp(-L/λ) — fraction of particles that undergo ≥1 collision
 *
 * @param throw_distance_m, mfp_m
 * @return Scattering loss ∈ [0, 1]
 */
double scattering_loss(double throw_distance_m, double mfp_m)
{
    return 1.0 - arrival_fraction(throw_distance_m, mfp_m);
}

/* =========================================================================
 * Step Coverage — Trench/Via Fill
 * ========================================================================= */

/**
 * @brief Step coverage estimate based on Knudsen number and aspect ratio
 *
 * For trench/via with aspect ratio AR = depth/width:
 *
 * In continuum (Kn ≪ 1): SC ≈ 1 (conformal from diffusion)
 * In molecular flow (Kn ≫ 1): SC ≈ 1/AR (line-of-sight limited)
 * In transition: SC ≈ α / (1 + α·AR·Kn/(1+Kn))
 *
 * This is a semi-empirical model based on published PVD data.
 *
 * @param aspect_ratio   Depth/width ratio of feature
 * @param knudsen        Kn = λ/width
 * @return Step coverage ∈ (0, 1]  (1 = conformal)
 */
double step_coverage_estimate(double aspect_ratio, double knudsen)
{
    if (aspect_ratio <= 0.0) return 1.0;
    if (knudsen < 0.0) return 1.0;

    /* Empirical model bridging continuum and molecular limits */
    double AR = aspect_ratio;
    double Kn = knudsen;

    /* Line-of-sight limit (free molecular) */
    double SC_molecular = 1.0 / (1.0 + AR);

    /* Diffusive limit (continuum) */
    double SC_continuum = 1.0 / (1.0 + 0.01 * AR);  /* near-conformal */

    /* Transition interpolation via Kn */
    double weight = Kn / (1.0 + Kn);  /* 0 for continuum, 1 for molecular */
    return SC_continuum + weight * (SC_molecular - SC_continuum);
}

/**
 * @brief Bottom coverage for high aspect ratio via (empirical PVD model)
 *
 * BC = exp(-α · AR · Kn/(1+Kn))
 *
 * where α ≈ 3-5 depends on process (sputtering vs evaporation vs CVD).
 *
 * @param aspect_ratio  Via depth/diameter
 * @param knudsen       Kn = λ/diameter
 * @param alpha         Process-dependent parameter (3-5 typical for PVD)
 * @return Bottom coverage fraction ∈ (0, 1]
 */
double bottom_coverage_pvd(double aspect_ratio, double knudsen, double alpha)
{
    if (aspect_ratio <= 0.0) return 1.0;
    if (knudsen < 0.0 || alpha <= 0.0) return 0.0;

    double factor = alpha * aspect_ratio * knudsen / (1.0 + knudsen);
    return exp(-factor);
}

/* =========================================================================
 * Process Pressure Requirements
 * ========================================================================= */

/**
 * @brief Maximum allowable pressure for target MFP
 *
 * p_max = kT / (√2 π d² λ_target)
 *
 * @param target_mfp_m      Required λ [m] (e.g., source-substrate distance)
 * @param temperature_K     Gas temperature [K]
 * @param collision_diameter_m  Effective collision diameter [m]
 * @return Maximum pressure [Pa]
 */
double max_pressure_for_mfp(double target_mfp_m, double temperature_K,
                            double collision_diameter_m)
{
    return critical_pressure_for_mfp(target_mfp_m, temperature_K,
                                     collision_diameter_m);
}

/**
 * @brief Safety factor for process pressure
 *
 * Typically λ should be ≥ 3-5× source-substrate distance for
 * high-quality film with <5% gas scattering.
 *
 * @param throw_distance_m   Source-substrate distance [m]
 * @param safety_factor      λ/throw ratio required (e.g., 5.0)
 * @param temperature_K      Temperature [K]
 * @param collision_diameter_m Collision diameter [m]
 * @return Recommended operating pressure [Pa]
 */
double process_pressure_recommendation(double throw_distance_m,
                                       double safety_factor,
                                       double temperature_K,
                                       double collision_diameter_m)
{
    if (throw_distance_m <= 0.0 || safety_factor <= 0.0) return -1.0;

    double lambda_required = safety_factor * throw_distance_m;
    return critical_pressure_for_mfp(lambda_required, temperature_K,
                                     collision_diameter_m);
}

/* =========================================================================
 * Deposition Regime Analysis
 * ========================================================================= */

typedef enum {
    DEP_LINE_OF_SIGHT = 0,   /* Kn ≫ 1: collisionless transport */
    DEP_TRANSITIONAL = 1,     /* Kn ~ 1: some gas scattering */
    DEP_DIFFUSIVE = 2         /* Kn ≪ 1: gas-phase diffusion limited */
} DepositionRegime;

/**
 * @brief Classify deposition transport regime
 *
 * @param throw_distance_m  L [m]
 * @param mfp_m             λ [m]
 * @return DepositionRegime enum
 */
int deposition_regime_classify(double throw_distance_m, double mfp_m)
{
    if (throw_distance_m <= 0.0 || mfp_m <= 0.0) return DEP_DIFFUSIVE;

    double ratio = mfp_m / throw_distance_m;

    if (ratio > 10.0)      return DEP_LINE_OF_SIGHT;   /* <5% scattered */
    if (ratio > 0.1)       return DEP_TRANSITIONAL;
    return DEP_DIFFUSIVE;    /* >90% scattered */
}

/**
 * @brief Get regime name string
 */
const char *deposition_regime_name(int regime)
{
    switch (regime) {
        case DEP_LINE_OF_SIGHT: return "Line-of-Sight (Ballistic)";
        case DEP_TRANSITIONAL:  return "Transitional (Partial Scattering)";
        case DEP_DIFFUSIVE:     return "Diffusive (Gas-Phase Limited)";
        default:                return "Unknown";
    }
}

/* =========================================================================
 * Multi-Source Deposition Modeling
 * ========================================================================= */

/**
 * @brief Thickness from array of point sources (superposition)
 *
 * d(x,y) = Σᵢ d₀,ᵢ · (hᵢ/rᵢ)^(n+2) · exp(-rᵢ/λ)
 *
 * where rᵢ = distance from source i to substrate point (x,y).
 * The exponential term accounts for gas scattering.
 *
 * @param source_x, source_y  Source positions [m] (arrays, length n_sources)
 * @param source_z            Source heights above substrate [m] (array)
 * @param source_rate         Relative source rates (array)
 * @param n_sources           Number of sources
 * @param x, y                Substrate evaluation point [m]
 * @param mfp_m               Mean free path [m]
 * @param cosine_power        Emission characteristic n
 * @return Relative thickness at (x,y) [arb. units]
 */
double multi_source_thickness(const double *source_x, const double *source_y,
                              const double *source_z, const double *source_rate,
                              int n_sources,
                              double x, double y, double mfp_m,
                              double cosine_power)
{
    if (!source_x || !source_y || !source_z || !source_rate || n_sources <= 0)
        return 0.0;

    double total = 0.0;

    for (int i = 0; i < n_sources; i++) {
        double dx = x - source_x[i];
        double dy = y - source_y[i];
        double h  = source_z[i];
        if (h <= 0.0) continue;

        double r_planar = sqrt(dx * dx + dy * dy);
        double r_3d = sqrt(r_planar * r_planar + h * h);
        double cos_theta = h / r_3d;

        double geometric = pow(cos_theta, cosine_power + 1.0) / (r_3d * r_3d);
        double gas_attenuation = (mfp_m > 0.0) ? exp(-r_3d / mfp_m) : 1.0;

        total += source_rate[i] * geometric * gas_attenuation;
    }

    return total;
}

/* =========================================================================
 * Substrate Heating from Condensation — L6
 * ========================================================================= */

/**
 * @brief Power density from condensation of vapor on substrate
 *
 * P/A = J · ΔH_cond  [W/m²]
 *
 * where J = deposition flux [atoms/(m²·s)]
 *       ΔH_cond = heat of condensation (sublimation) [J/atom]
 *
 * @param deposition_rate_nm_s  Deposition rate [nm/s]
 * @param solid_density_kg_m3   Film density [kg/m³]
 * @param mass_per_atom_kg      Atomic/molecular mass [kg]
 * @param heat_of_condensation_J_kg  ΔH_cond [J/kg]
 * @return Power density [W/m²]
 */
double condensation_heat_flux(double deposition_rate_nm_s,
                              double solid_density_kg_m3,
                              double mass_per_atom_kg,
                              double heat_of_condensation_J_kg)
{
    (void)mass_per_atom_kg;  /* reserved for atom-by-atom energy release model */
    if (deposition_rate_nm_s <= 0.0 || solid_density_kg_m3 <= 0.0)
        return 0.0;

    double rate_m_s = deposition_rate_nm_s * 1.0e-9;
    double mass_flux = rate_m_s * solid_density_kg_m3;
    return mass_flux * heat_of_condensation_J_kg;
}

/**
 * @brief Substrate temperature rise from condensation (steady-state)
 *
 * ΔT = (P/A) / (4 ε σ T₀³)  — radiative cooling dominant in vacuum
 *
 * @param heat_flux_W_m2   Condensation heat flux [W/m²]
 * @param emissivity       Substrate emissivity ε (0-1)
 * @param base_temperature_K  Chamber wall temperature [K]
 * @return Temperature rise ΔT [K]
 */
double substrate_temperature_rise(double heat_flux_W_m2,
                                  double emissivity, double base_temperature_K)
{
    if (heat_flux_W_m2 <= 0.0 || emissivity <= 0.0 || base_temperature_K <= 0.0)
        return 0.0;

    const double SB = 5.670374419e-8;  /* Stefan-Boltzmann constant */

    double cooling = 4.0 * emissivity * SB * pow(base_temperature_K, 3.0);
    if (cooling <= 0.0) return INFINITY;

    return heat_flux_W_m2 / cooling;
}

/* =========================================================================
 * Sputtering Yield & Deposition Rate — L7 Applications
 * ========================================================================= */

/**
 * @brief Sigmund sputtering yield model (simplified)
 *
 * Y(E) = Y_max · (E/E_opt) · exp(1 - E/E_opt)
 *
 * @param ion_energy_eV  Incident ion energy [eV]
 * @param Y_max          Peak yield
 * @param E_opt_eV       Energy at peak yield [eV]
 * @return Sputtering yield [atoms/ion]
 */
double sputtering_yield_sigmund(double ion_energy_eV, double Y_max,
                                 double E_opt_eV)
{
    if (ion_energy_eV <= 0.0 || E_opt_eV <= 0.0) return 0.0;

    double ratio = ion_energy_eV / E_opt_eV;
    return Y_max * ratio * exp(1.0 - ratio);
}

/**
 * @brief Deposition rate from sputtering
 *
 * R_dep = Y · J_ion · m / ρ  [m/s]
 *
 * @param sputter_yield      Y [atoms/ion]
 * @param ion_current_A      Ion current [A]
 * @param target_area_m2     Sputtered area [m²]
 * @param mass_per_atom_kg   Mass of sputtered atom [kg]
 * @param film_density_kg_m3 Density of deposited film [kg/m³]
 * @param substrate_area_m2  Substrate area over which film spreads [m²]
 * @return Deposition rate [nm/s]
 */
double sputter_deposition_rate(double sputter_yield,
                               double ion_current_A,
                               double target_area_m2,
                               double mass_per_atom_kg,
                               double film_density_kg_m3,
                               double substrate_area_m2)
{
    if (target_area_m2 <= 0.0 || film_density_kg_m3 <= 0.0
        || substrate_area_m2 <= 0.0) return 0.0;

    const double e = 1.602176634e-19;  /* Elementary charge [C] */

    double ion_flux = ion_current_A / (e * target_area_m2);  /* ions/(m²·s) */
    double atom_flux = sputter_yield * ion_flux * target_area_m2 / substrate_area_m2;
    double rate_m_s = atom_flux * mass_per_atom_kg / film_density_kg_m3;

    return rate_m_s * 1.0e9;  /* nm/s */
}

/* =========================================================================
 * Evaporation Source Design — L7 Applications
 * ========================================================================= */

/**
 * @brief Knudsen cell (effusion cell) beam flux
 *
 * Ideal effusion source: molecular beam with cosine angular distribution.
 * Beam intensity on axis at distance L from orifice area A:
 * I = (A / πL²) · (p_eq / √(2πmkT)) · cos(θ)
 *
 * @param orifice_area_m2  Orifice area [m²]
 * @param distance_m       Source-substrate distance L [m]
 * @param p_eq_Pa          Equilibrium vapor pressure [Pa]
 * @param mass_kg          Molecular mass [kg]
 * @param temperature_K    Source temperature [K]
 * @return Beam flux at substrate center [molecules/(m²·s)]
 */
double knudsen_cell_beam_flux(double orifice_area_m2, double distance_m,
                              double p_eq_Pa, double mass_kg,
                              double temperature_K)
{
    if (orifice_area_m2 <= 0.0 || distance_m <= 0.0) return 0.0;

    double J_source = hertz_knudsen_flux(p_eq_Pa, mass_kg, temperature_K);
    double solid_angle_factor = orifice_area_m2 / (M_PI * distance_m * distance_m);

    return J_source * solid_angle_factor;
}

/**
 * @brief Crucible temperature for given vapor pressure (Antoine equation)
 *
 * log10(p[Pa]) = A - B/(T + C)  with T in [K]
 *
 * @param target_pressure_Pa  Desired vapor pressure [Pa]
 * @param A, B, C             Antoine coefficients
 * @return Required temperature [K], or -1 if unrealizable
 */
double antoine_temperature(double target_pressure_Pa,
                           double A, double B, double C)
{
    if (target_pressure_Pa <= 0.0) return -1.0;

    double log10_p = log10(target_pressure_Pa);
    double denominator = A - log10_p;

    if (denominator <= 0.0) return -1.0;

    return B / denominator - C;
}
