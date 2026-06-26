/**
 * @file transport_coefficients.c
 * @brief Transport Coefficients — Viscosity, Thermal Conductivity, Diffusion
 *
 * Knowledge Points Covered:
 *   L1: Viscosity, thermal conductivity, diffusion definitions
 *   L3: Prandtl, Schmidt, Lewis numbers
 *   L4: Momentum/energy/mass conservation in transport
 *   L5: Chapman-Enskog, Sutherland methods
 *   L6: Comprehensive transport property computation
 *   L8: Eucken correction, binary diffusion
 */

#include <math.h>
#include <string.h>
#include <stdio.h>

#include "kinetic_theory.h"
#include "mean_free_path.h"
#include "transport_coefficients.h"

/* Forward declarations for cross-source calls */
extern double omega22_collision_integral(double T_star);
extern double omega11_collision_integral(double T_star);

/* =========================================================================
 * Viscosity — Elementary & Chapman-Enskog
 * ========================================================================= */

double viscosity_elementary(double mass_kg, double temperature_K,
                            double collision_diameter_m)
{
    /* η = (1/3) ρ ⟨v⟩ λ = (1/3) n m ⟨v⟩ λ
     *
     * Using: n = number density doesn't matter (cancels with λ),
     * λ = 1/(√2 π d² n), ⟨v⟩ = √(8kT/πm)
     * → η = (1/3) m ⟨v⟩ / (√2 π d²) */
    if (mass_kg <= 0.0 || temperature_K <= 0.0 || collision_diameter_m <= 0.0)
        return 0.0;

    double v_mean = mean_thermal_speed(mass_kg, temperature_K);
    double sigma = M_PI * collision_diameter_m * collision_diameter_m;

    return (mass_kg * v_mean) / (3.0 * M_SQRT2 * sigma);
}

double viscosity_chapman_enskog(double mass_kg, double temperature_K,
                                double epsilon_K, double sigma_m)
{
    /* η = (5/16) √(π m kT) / (π σ² Ω^(2,2)*(T*)) */
    if (mass_kg <= 0.0 || temperature_K <= 0.0
        || epsilon_K <= 0.0 || sigma_m <= 0.0)
        return 0.0;

    double T_star = temperature_K / epsilon_K;
    double omega = omega22_collision_integral(T_star);
    if (omega <= 0.0) return 0.0;

    double numerator = (5.0 / 16.0) * sqrt(M_PI * mass_kg * KINETIC_KB * temperature_K);
    double denominator = M_PI * sigma_m * sigma_m * omega;

    return numerator / denominator;
}

double viscosity_sutherland(double temperature_K, const SutherlandParams *ref)
{
    /* η(T) = η_ref · (T/T_ref)^(3/2) · (T_ref + S) / (T + S) */
    if (!ref || temperature_K <= 0.0 || ref->T_ref_K <= 0.0) return 0.0;

    double ratio = temperature_K / ref->T_ref_K;
    return ref->eta_ref_Pa_s * pow(ratio, 1.5)
           * (ref->T_ref_K + ref->S_K) / (temperature_K + ref->S_K);
}

/* =========================================================================
 * Thermal Conductivity
 * ========================================================================= */

double thermal_conductivity_elementary(double mass_kg, double temperature_K,
                                       double collision_diameter_m,
                                       unsigned int degrees_of_freedom)
{
    /* κ = (1/3) ρ c_v ⟨v⟩ λ per unit mass
     * c_v per unit mass = (f/2) k/m
     * Substituting: κ = (1/3) n (f k / 2) ⟨v⟩ λ
     *                    = (f k / 6) ⟨v⟩ / (√2 π d²) */
    if (mass_kg <= 0.0 || temperature_K <= 0.0 || collision_diameter_m <= 0.0)
        return 0.0;

    unsigned int f = degrees_of_freedom;
    if (f < 3) f = 3;

    double v_mean = mean_thermal_speed(mass_kg, temperature_K);
    double sigma = M_PI * collision_diameter_m * collision_diameter_m;

    return (f * KINETIC_KB * v_mean) / (6.0 * M_SQRT2 * sigma);
}

double thermal_conductivity_chapman_enskog(double mass_kg, double temperature_K,
                                           double epsilon_K, double sigma_m)
{
    /* κ = (25/32) c_v √(π m k T) / (π σ² Ω^(2,2)*)
     * c_v per unit mass = (f/2)k/m. For monatomic f=3: c_v = (3/2)k/m.
     *
     * κ = (75/64) k √(π m k T) / (m π σ² Ω^(2,2)*)
     *   = (75/64) k √(π k T / m) / (π σ² Ω^(2,2)*)
     *
     * Reference: Bird, Stewart, Lightfoot (2007) Table 9.1 */
    if (mass_kg <= 0.0 || temperature_K <= 0.0
        || epsilon_K <= 0.0 || sigma_m <= 0.0)
        return 0.0;

    double T_star = temperature_K / epsilon_K;
    double omega = omega22_collision_integral(T_star);
    if (omega <= 0.0) return 0.0;

    return (75.0 / 64.0) * KINETIC_KB
           * sqrt(M_PI * KINETIC_KB * temperature_K / mass_kg)
           / (M_PI * sigma_m * sigma_m * omega);
}

double thermal_conductivity_eucken_correction(double k_mono, double gamma)
{
    /* Eucken correction:
     * κ_poly = κ_mono · [1 + (9/4 - 5/(2γ))·(γ-1)]
     *
     * For γ → 5/3 (monatomic): correction → 1.0 */
    if (gamma <= 1.0) return k_mono;

    double factor = 1.0 + (2.25 - 2.5 / gamma) * (gamma - 1.0);
    return k_mono * factor;
}

double thermal_conductivity_sutherland(double temperature_K,
                                       double k_ref_W_mK, double T_ref_K,
                                       double S_K)
{
    /* Same form as viscosity Sutherland */
    if (temperature_K <= 0.0 || T_ref_K <= 0.0) return 0.0;

    double ratio = temperature_K / T_ref_K;
    return k_ref_W_mK * pow(ratio, 1.5)
           * (T_ref_K + S_K) / (temperature_K + S_K);
}

/* =========================================================================
 * Diffusion
 * ========================================================================= */

double self_diffusion_elementary(double mass_kg, double temperature_K,
                                 double collision_diameter_m,
                                 double pressure_Pa)
{
    /* D = (1/3) ⟨v⟩ λ
     * λ = kT/(√2 π d² p)
     * → D = (1/3) √(8kT/πm) · kT/(√2 π d² p) */
    if (mass_kg <= 0.0 || temperature_K <= 0.0
        || collision_diameter_m <= 0.0 || pressure_Pa <= 0.0)
        return 0.0;

    double v_mean = mean_thermal_speed(mass_kg, temperature_K);
    double lambda = mfp_from_pressure(pressure_Pa, temperature_K, collision_diameter_m);

    return (1.0 / 3.0) * v_mean * lambda;
}

double self_diffusion_chapman_enskog(double mass_kg, double temperature_K,
                                     double epsilon_K, double sigma_m,
                                     double pressure_Pa)
{
    /* D = (3/8) √(π k³ T³ / m) / (π p σ² Ω^(1,1)*) */
    if (mass_kg <= 0.0 || temperature_K <= 0.0
        || epsilon_K <= 0.0 || sigma_m <= 0.0 || pressure_Pa <= 0.0)
        return 0.0;

    double T_star = temperature_K / epsilon_K;
    double omega = omega11_collision_integral(T_star);
    if (omega <= 0.0) return 0.0;

    double numerator = (3.0 / 8.0)
                       * sqrt(M_PI * pow(KINETIC_KB * temperature_K, 3.0) / mass_kg);
    double denominator = M_PI * pressure_Pa * sigma_m * sigma_m * omega;

    return numerator / denominator;
}

double binary_diffusion_chapman_enskog(double mass_A, double mass_B,
                                       double temperature_K,
                                       double epsilon_AB_K, double sigma_AB_m,
                                       double pressure_Pa)
{
    /* D_AB = (3/16) √(2π k³ T³ / μ_AB) / (π p σ_AB² Ω^(1,1)*_AB) */
    if (mass_A <= 0.0 || mass_B <= 0.0 || temperature_K <= 0.0
        || epsilon_AB_K <= 0.0 || sigma_AB_m <= 0.0 || pressure_Pa <= 0.0)
        return 0.0;

    double mu_AB = (mass_A * mass_B) / (mass_A + mass_B);
    double T_star = temperature_K / epsilon_AB_K;
    double omega = omega11_collision_integral(T_star);
    if (omega <= 0.0) return 0.0;

    double numerator = (3.0 / 16.0)
                       * sqrt(2.0 * M_PI * pow(KINETIC_KB * temperature_K, 3.0) / mu_AB);
    double denominator = M_PI * pressure_Pa * sigma_AB_m * sigma_AB_m * omega;

    return numerator / denominator;
}

/* =========================================================================
 * Dimensionless Numbers
 * ========================================================================= */

double prandtl_number(double viscosity_Pa_s, double cp_J_kgK,
                      double thermal_cond_W_mK)
{
    /* Pr = η·c_p / κ */
    if (thermal_cond_W_mK <= 0.0) return INFINITY;
    return viscosity_Pa_s * cp_J_kgK / thermal_cond_W_mK;
}

double schmidt_number(double viscosity_Pa_s, double density_kg_m3,
                      double diffusion_m2_s)
{
    /* Sc = η / (ρ·D) */
    if (density_kg_m3 <= 0.0 || diffusion_m2_s <= 0.0) return INFINITY;
    return viscosity_Pa_s / (density_kg_m3 * diffusion_m2_s);
}

double lewis_number(double thermal_diffusivity_m2_s, double diffusion_m2_s)
{
    /* Le = α / D */
    if (diffusion_m2_s <= 0.0) return INFINITY;
    return thermal_diffusivity_m2_s / diffusion_m2_s;
}

double thermal_diffusivity(double thermal_cond_W_mK, double density_kg_m3,
                           double cp_J_kgK)
{
    /* α = κ / (ρ·c_p) */
    if (density_kg_m3 <= 0.0 || cp_J_kgK <= 0.0) return 0.0;
    return thermal_cond_W_mK / (density_kg_m3 * cp_J_kgK);
}

double kinematic_viscosity(double viscosity_Pa_s, double density_kg_m3)
{
    /* ν = η / ρ */
    if (density_kg_m3 <= 0.0) return INFINITY;
    return viscosity_Pa_s / density_kg_m3;
}

/* =========================================================================
 * Comprehensive Transport Properties
 * ========================================================================= */

int transport_properties_compute(double mass_kg, double temperature_K,
                                 double pressure_Pa,
                                 double epsilon_K, double sigma_m,
                                 double gamma,
                                 TransportProperties *props)
{
    if (!props) return -1;
    if (mass_kg <= 0.0 || temperature_K <= 0.0 || pressure_Pa <= 0.0)
        return -1;

    memset(props, 0, sizeof(*props));

    props->mean_speed_m_s = mean_thermal_speed(mass_kg, temperature_K);

    /* Viscosity (Chapman-Enskog with LJ parameters) */
    props->viscosity_Pa_s = viscosity_chapman_enskog(mass_kg, temperature_K,
                                                      epsilon_K, sigma_m);

    /* Thermal conductivity (Chapman-Enskog + Eucken) */
    double k_mono = thermal_conductivity_chapman_enskog(mass_kg, temperature_K,
                                                        epsilon_K, sigma_m);
    props->thermal_conductivity_W_mK = thermal_conductivity_eucken_correction(k_mono, gamma);

    /* Self-diffusion */
    props->self_diffusion_m2_s = self_diffusion_chapman_enskog(mass_kg, temperature_K,
                                                                epsilon_K, sigma_m,
                                                                pressure_Pa);

    /* Density */
    double n = number_density(pressure_Pa, temperature_K);
    double rho = n * mass_kg;

    /* Derived properties */
    double cp = specific_heat_cv(3) / mass_kg * gamma;  /* per unit mass */
    props->kinematic_viscosity_m2_s = kinematic_viscosity(props->viscosity_Pa_s, rho);
    props->thermal_diffusivity_m2_s = thermal_diffusivity(
        props->thermal_conductivity_W_mK, rho, cp);

    /* Dimensionless numbers */
    props->prandtl_number = prandtl_number(props->viscosity_Pa_s, cp,
                                           props->thermal_conductivity_W_mK);
    props->schmidt_number = schmidt_number(props->viscosity_Pa_s, rho,
                                           props->self_diffusion_m2_s);
    props->lewis_number = lewis_number(props->thermal_diffusivity_m2_s,
                                       props->self_diffusion_m2_s);

    /* MFP */
    props->mean_free_path_m = mfp_from_pressure(pressure_Pa, temperature_K, sigma_m);

    return 0;
}

/* =========================================================================
 * Sutherland Parameters Preset Database
 * ========================================================================= */

typedef struct {
    const char *name;
    SutherlandParams p;
} SutherlandPreset;

static const SutherlandPreset g_sutherland_db[] = {
    {"N2",  {"N2",  1.781e-5, 300.0, 111.0,   0.0259,   0.71}},
    {"O2",  {"O2",  2.063e-5, 300.0, 127.0,   0.0263,   0.72}},
    {"Ar",  {"Ar",  2.264e-5, 300.0, 148.0,   0.0177,   0.67}},
    {"H2",  {"H2",  8.915e-6, 300.0,  72.0,   0.1815,   0.70}},
    {"He",  {"He",  1.995e-5, 300.0,  79.4,   0.1520,   0.68}},
    {"CO2", {"CO2", 1.493e-5, 300.0, 240.0,   0.0166,   0.77}},
    {"H2O", {"H2O", 1.002e-5, 400.0, 673.0,   0.0260,   0.85}},
    {"Air", {"Air", 1.849e-5, 300.0, 110.4,   0.0262,   0.71}},
    {"Xe",  {"Xe",  2.305e-5, 300.0, 252.0,   0.0055,   0.66}},
    {"CH4", {"CH4", 1.106e-5, 300.0, 164.0,   0.0340,   0.73}},
};

static const int g_sutherland_count = sizeof(g_sutherland_db) / sizeof(g_sutherland_db[0]);

int sutherland_params_init(SutherlandParams *out, const char *name)
{
    if (!out || !name) return -1;

    for (int i = 0; i < g_sutherland_count; i++) {
        if (strcmp(g_sutherland_db[i].name, name) == 0) {
            memcpy(out, &g_sutherland_db[i].p, sizeof(SutherlandParams));
            return 0;
        }
    }
    return -1;
}
