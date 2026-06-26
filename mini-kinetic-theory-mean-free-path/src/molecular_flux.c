/**
 * @file molecular_flux.c
 * @brief Molecular Flux — Hertz-Knudsen, Effusion, Evaporation, Conductance
 *
 * Knowledge Points Covered:
 *   L1: Hertz-Knudsen flux, effusion definitions
 *   L2: Cosine emission, molecular flow concepts
 *   L4: Particle conservation (flux balance)
 *   L5: Vacuum conductance, pumping speed
 *   L6: System design (effective speed, throughput)
 *   L7: Thin film evaporation rate, process gas flows
 */

#include <math.h>
#include <string.h>
#include <stdio.h>

#include "kinetic_theory.h"
#include "molecular_flux.h"

/* =========================================================================
 * Hertz-Knudsen Flux
 * ========================================================================= */

double hertz_knudsen_flux(double pressure_Pa, double mass_kg, double temperature_K)
{
    /* J = p / √(2π m kT) [molecules/(m²·s)] */
    if (pressure_Pa < 0.0 || mass_kg <= 0.0 || temperature_K <= 0.0)
        return 0.0;

    return pressure_Pa / sqrt(2.0 * M_PI * mass_kg * KINETIC_KB * temperature_K);
}

double impingement_rate_from_density(double n, double mass_kg, double temperature_K)
{
    /* J = (1/4) n ⟨v⟩ */
    if (n < 0.0 || mass_kg <= 0.0 || temperature_K <= 0.0)
        return 0.0;

    double v_mean = mean_thermal_speed(mass_kg, temperature_K);
    return 0.25 * n * v_mean;
}

double mass_flux_to_surface(double pressure_Pa, double mass_kg, double temperature_K)
{
    /* ṁ/A = p √(m/(2π k T)) = m · J */
    if (pressure_Pa < 0.0 || mass_kg <= 0.0 || temperature_K <= 0.0)
        return 0.0;

    return pressure_Pa * sqrt(mass_kg / (2.0 * M_PI * KINETIC_KB * temperature_K));
}

double volumetric_flux_equivalent(double mass_kg, double temperature_K)
{
    /* q = (1/4) ⟨v⟩ [m³/(m²·s)] = [m/s] */
    if (mass_kg <= 0.0 || temperature_K <= 0.0) return 0.0;
    return 0.25 * mean_thermal_speed(mass_kg, temperature_K);
}

int molecular_flux_state_init(MolecularFluxState *state,
                              double pressure_Pa, double mass_kg,
                              double temperature_K)
{
    if (!state) return -1;
    if (pressure_Pa < 0.0 || mass_kg <= 0.0 || temperature_K <= 0.0) {
        memset(state, 0, sizeof(*state));
        return -1;
    }

    state->pressure_Pa = pressure_Pa;
    state->temperature_K = temperature_K;
    state->mass_kg = mass_kg;
    state->mean_speed_m_s = mean_thermal_speed(mass_kg, temperature_K);
    state->number_density_m3 = number_density(pressure_Pa, temperature_K);
    state->impingement_rate_m2s = hertz_knudsen_flux(pressure_Pa, mass_kg, temperature_K);
    state->mass_flux_kg_m2s = mass_flux_to_surface(pressure_Pa, mass_kg, temperature_K);
    state->volumetric_flux_m_s = volumetric_flux_equivalent(mass_kg, temperature_K);

    return 0;
}

/* =========================================================================
 * Effusion
 * ========================================================================= */

double effusion_rate(double area_m2, double pressure_Pa,
                     double mass_kg, double temperature_K)
{
    /* Q = A · p / √(2π m kT) [molecules/s] */
    if (area_m2 <= 0.0 || pressure_Pa < 0.0) return 0.0;

    double J = hertz_knudsen_flux(pressure_Pa, mass_kg, temperature_K);
    return area_m2 * J;
}

double effusion_rate_net(double area_m2, double p1_Pa, double p2_Pa,
                         double mass_kg, double temperature_K)
{
    /* Q_net = A (p₁ - p₂) / √(2π m kT) */
    if (area_m2 <= 0.0) return 0.0;

    double p_net = p1_Pa - p2_Pa;
    return area_m2 * hertz_knudsen_flux(fabs(p_net), mass_kg, temperature_K)
           * ((p_net >= 0) ? 1.0 : -1.0);
}

/* =========================================================================
 * Evaporation (Knudsen-Langmuir)
 * ========================================================================= */

double knudsen_langmuir_evaporation(double p_eq_Pa, double p_ambient_Pa,
                                    double mass_kg, double temperature_K,
                                    double sticking_coeff)
{
    /* J_net = α (p_eq - p_amb) / √(2π m kT) */
    if (sticking_coeff <= 0.0 || sticking_coeff > 1.0) return 0.0;
    if (temperature_K <= 0.0 || mass_kg <= 0.0) return 0.0;

    double delta_p = p_eq_Pa - p_ambient_Pa;
    double J_max = hertz_knudsen_flux(fabs(delta_p), mass_kg, temperature_K);

    return sticking_coeff * J_max * ((delta_p >= 0.0) ? 1.0 : -1.0);
}

double evaporation_rate_nm_per_s(double p_eq_Pa, double p_ambient_Pa,
                                 double mass_kg, double temperature_K,
                                 double sticking_coeff,
                                 double solid_density_kg_m3)
{
    /* dh/dt = J_net · m / ρ [m/s] → converted to nm/s */
    if (solid_density_kg_m3 <= 0.0) return 0.0;

    double J_net = knudsen_langmuir_evaporation(p_eq_Pa, p_ambient_Pa,
                                                 mass_kg, temperature_K,
                                                 sticking_coeff);
    if (J_net <= 0.0) return 0.0;

    double rate_m_s = J_net * mass_kg / solid_density_kg_m3;
    return rate_m_s * 1.0e9;  /* convert to nm/s */
}

int evaporation_analyze(EvaporationState *result,
                        double p_eq_Pa, double p_ambient_Pa,
                        double mass_kg, double temperature_K,
                        double sticking_coeff, double solid_density_kg_m3)
{
    if (!result) return -1;

    result->pressure_eq_Pa = p_eq_Pa;
    result->sticking_coefficient = sticking_coeff;
    result->net_flux_m2s = knudsen_langmuir_evaporation(p_eq_Pa, p_ambient_Pa,
                                                         mass_kg, temperature_K,
                                                         sticking_coeff);
    result->net_mass_flux_kg_m2s = result->net_flux_m2s * mass_kg;
    result->evaporation_rate_nm_s = 0.0;

    if (solid_density_kg_m3 > 0.0 && result->net_flux_m2s > 0.0) {
        result->evaporation_rate_nm_s = result->net_flux_m2s * mass_kg
                                        / solid_density_kg_m3 * 1.0e9;
    }

    return 0;
}

/* =========================================================================
 * Cosine Emission Law
 * ========================================================================= */

double cosine_emission_angular_flux(double total_flux_m2s, double theta_rad)
{
    /* dJ/dΩ = (J/π) cos(θ) */
    if (total_flux_m2s < 0.0) return 0.0;
    return (total_flux_m2s / M_PI) * cos(theta_rad);
}

double cosine_emission_fraction(double theta_rad)
{
    /* F(θ) = sin²(θ) */
    double s = sin(theta_rad);
    return s * s;
}

/* =========================================================================
 * Vacuum Conductance — Molecular Flow
 * ========================================================================= */

double conductance_orifice(double area_m2, double mass_kg, double temperature_K)
{
    /* C = (1/4) ⟨v⟩ A = A · √(kT/(2π m)) */
    if (area_m2 <= 0.0 || mass_kg <= 0.0 || temperature_K <= 0.0) return 0.0;

    return area_m2 * sqrt(KINETIC_KB * temperature_K / (2.0 * M_PI * mass_kg));
}

double conductance_long_tube(double diameter_m, double length_m,
                             double mass_kg, double temperature_K)
{
    /* C_tube = (π d³ / 6L) ⟨v⟩  (long tube, Knudsen)
     *
     * More generally:
     * C = (4/3) (d/L) · C_orifice
     *   = (4/3) (d/L) · (1/4) ⟨v⟩ (π d²/4)
     *   = (π d³ / 12L) ⟨v⟩ * (4/3) corrected... 
     *
     * Actually, the correct Knudsen long tube formula is:
     * C = (4/3) (d/L) C_orifice = (4/3) (d/L) (π d²/16) ⟨v⟩ = (π d³ / 12L) ⟨v⟩
     * But some references use different prefactors.
     * Standard: C = (π/12) (d³/L) ⟨v⟩ */
    if (diameter_m <= 0.0 || length_m <= 0.0
        || mass_kg <= 0.0 || temperature_K <= 0.0) return 0.0;

    double v_mean = mean_thermal_speed(mass_kg, temperature_K);
    return (M_PI / 12.0) * (diameter_m * diameter_m * diameter_m / length_m) * v_mean;
}

double conductance_short_tube(double diameter_m, double length_m,
                              double mass_kg, double temperature_K)
{
    /* 1/C = 1/C_orifice + 1/C_tube
     * → C = C_orifice · α where α is transmission probability */
    if (diameter_m <= 0.0 || length_m <= 0.0
        || mass_kg <= 0.0 || temperature_K <= 0.0) return 0.0;

    double area = 0.25 * M_PI * diameter_m * diameter_m;
    double C_orifice = conductance_orifice(area, mass_kg, temperature_K);
    double C_tube = conductance_long_tube(diameter_m, length_m, mass_kg, temperature_K);

    if (C_orifice <= 0.0 || C_tube <= 0.0) return 0.0;

    return 1.0 / (1.0 / C_orifice + 1.0 / C_tube);
}

double clausing_factor(double aspect_ratio)
{
    /* α ≈ (1 + 0.75 L/d)^(-1)  approximate
     *
     * More accurate from Levenson et al. (1963):
     * For L/d < 0.1: α ≈ 1 - L/(2d)
     * For 0.1 ≤ L/d < 10: rational approximation
     * For L/d ≥ 10: α ≈ 4d/(3L)
     */
    if (aspect_ratio <= 0.0) return 1.0;

    double x = aspect_ratio;

    if (x < 0.1) {
        return 1.0 - 0.5 * x;
    } else if (x < 10.0) {
        /* Levenson formula: α = 1/(1 + 0.25·L/d + 0.5/(1+(L/d)²)) */
        return 1.0 / (1.0 + 0.25 * x + 0.5 / (1.0 + x * x));
    } else {
        /* Long tube limit */
        return 4.0 / (3.0 * x);
    }
}

double conductance_rectangular_slit(double width_m, double height_m,
                                    double length_m, double mass_kg,
                                    double temperature_K)
{
    /* C_slit = K · (a²b/(a+b)L) · ⟨v⟩
     * For a ≪ b (thin slit): K ≈ 2/3
     * For a = b (square): adjustments needed
     *
     * Actually, for rectangular duct with a×b ≪ L:
     * C = (8/3) (a²b²/((a+b)L)) √(kT/(2πm))
     * approximating the shape factor. */
    if (width_m <= 0.0 || height_m <= 0.0 || length_m <= 0.0
        || mass_kg <= 0.0 || temperature_K <= 0.0) return 0.0;

    double a = (width_m < height_m) ? width_m : height_m;
    double b = (width_m > height_m) ? width_m : height_m;

    double v_mean = mean_thermal_speed(mass_kg, temperature_K);
    double shape_factor = (a * b * b) / ((a + b) * length_m);

    return (2.0 / 3.0) * shape_factor * v_mean;
}

double conductance_annular_orifice(double d_outer_m, double d_inner_m,
                                   double mass_kg, double temperature_K)
{
    /* C_annulus = C_orifice(outer) - C_orifice(inner) */
    if (d_outer_m <= d_inner_m || d_inner_m < 0.0) return 0.0;

    double area_outer = 0.25 * M_PI * d_outer_m * d_outer_m;
    double area_inner = 0.25 * M_PI * d_inner_m * d_inner_m;
    double area_annulus = area_outer - area_inner;

    return conductance_orifice(area_annulus, mass_kg, temperature_K);
}

/* =========================================================================
 * Series & Parallel Conductance
 * ========================================================================= */

double conductance_series(const double *conductances, size_t n)
{
    if (!conductances || n == 0) return 0.0;

    double inv_total = 0.0;
    for (size_t i = 0; i < n; i++) {
        if (conductances[i] <= 0.0) return 0.0;  /* blockage */
        inv_total += 1.0 / conductances[i];
    }

    if (inv_total <= 0.0) return INFINITY;
    return 1.0 / inv_total;
}

double conductance_parallel(const double *conductances, size_t n)
{
    if (!conductances || n == 0) return 0.0;

    double total = 0.0;
    for (size_t i = 0; i < n; i++) {
        if (conductances[i] > 0.0) {
            total += conductances[i];
        }
    }

    return total;
}

/* =========================================================================
 * Effective Pumping Speed
 * ========================================================================= */

double effective_pumping_speed(double S_pump_m3_s, double C_connection_m3_s)
{
    /* 1/S_eff = 1/S_pump + 1/C_conn */
    if (S_pump_m3_s <= 0.0 || C_connection_m3_s <= 0.0) return 0.0;

    return 1.0 / (1.0 / S_pump_m3_s + 1.0 / C_connection_m3_s);
}

double throughput_molecular(double conductance_m3_s, double p1_Pa, double p2_Pa)
{
    /* Q = C · (p₁ - p₂) [Pa·m³/s] */
    if (conductance_m3_s <= 0.0) return 0.0;
    return conductance_m3_s * (p1_Pa - p2_Pa);
}

double required_pump_speed(double Q_gas_load_Pa_m3_s, double p_target_Pa)
{
    /* S_req = Q / p_target */
    if (p_target_Pa <= 0.0) return INFINITY;
    return Q_gas_load_Pa_m3_s / p_target_Pa;
}
