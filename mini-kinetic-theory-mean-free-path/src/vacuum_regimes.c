/**
 * @file vacuum_regimes.c
 * @brief Vacuum Regime Classification, Pump-Down, Outgassing, System Design
 *
 * Knowledge Points Covered:
 *   L1: Vacuum pressure ranges, unit conversions
 *   L3: Engineering pressure boundaries, MFP at vacuum levels
 *   L4: Conservation (mass balance for pump-down)
 *   L5: Pump-down equations, outgassing models
 *   L6: Leak detection, pressure rise test
 *   L7: Full vacuum system analysis, required pumping speed
 *
 * References:
 *   - O'Hanlon (2003) Vacuum Technology, Ch.3-6, 12
 *   - Roth (1994) Vacuum Technology, Ch.5-8
 *   - Hoffman, Singh, Thomas (1998) Handbook of Vacuum Science
 */

#include <math.h>
#include <string.h>
#include <stdio.h>

#include "kinetic_theory.h"
#include "mean_free_path.h"
#include "molecular_flux.h"
#include "vacuum_regimes.h"

/* =========================================================================
 * Unit Conversions
 * ========================================================================= */

double pa_to_torr(double pa)  { return pa / 101325.0 * 760.0; }
double torr_to_pa(double torr) { return torr * 101325.0 / 760.0; }
double pa_to_mbar(double pa)  { return pa / 100.0; }
double mbar_to_pa(double mbar) { return mbar * 100.0; }
double pa_to_atm(double pa)   { return pa / 101325.0; }
double atm_to_pa(double atm)   { return atm * 101325.0; }

/* =========================================================================
 * Vacuum Regime Classification
 * ========================================================================= */

int vacuum_regime_index(double pressure_Pa)
{
    if (pressure_Pa > 100.0)        return 0;  /* Low */
    if (pressure_Pa > 0.1)          return 1;  /* Medium */
    if (pressure_Pa > 1.0e-5)       return 2;  /* High */
    if (pressure_Pa > 1.0e-9)       return 3;  /* UHV */
    return 4;                                   /* XHV */
}

const char *vacuum_regime_name(double pressure_Pa)
{
    int idx = vacuum_regime_index(pressure_Pa);
    switch (idx) {
        case 0: return "Low Vacuum (Rough)";
        case 1: return "Medium Vacuum";
        case 2: return "High Vacuum (HV)";
        case 3: return "Ultra-High Vacuum (UHV)";
        case 4: return "Extreme High Vacuum (XHV)";
        default: return "Unknown";
    }
}

const char *typical_pump_type(double pressure_Pa)
{
    int idx = vacuum_regime_index(pressure_Pa);
    switch (idx) {
        case 0: return "Rotary vane / Scroll / Diaphragm pump";
        case 1: return "Roots blower + Rotary backing pump";
        case 2: return "Turbomolecular / Diffusion / Cryogenic pump";
        case 3: return "Ion + TSP + Cryopump / NEG + Ion pump";
        case 4: return "Cryopump / NEG + Ion pump with extreme bakeout";
        default: return "Unknown";
    }
}

/* =========================================================================
 * Pump-Down Kinetics
 * ========================================================================= */

double pumpdown_pressure(double p0_Pa, double S_eff_m3_s,
                         double volume_m3, double time_s)
{
    /* p(t) = p₀ exp(-S·t/V) */
    if (p0_Pa <= 0.0 || S_eff_m3_s <= 0.0 || volume_m3 <= 0.0 || time_s < 0.0)
        return p0_Pa;

    double tau = volume_m3 / S_eff_m3_s;  /* time constant */
    return p0_Pa * exp(-time_s / tau);
}

double pumpdown_with_gasload(double p0_Pa, double S_eff_m3_s,
                             double volume_m3, double time_s,
                             double Q_total_Pa_m3_s)
{
    /* p(t) = p₀ e^{-S·t/V} + (Q/S)(1 - e^{-S·t/V}) */
    if (p0_Pa < 0.0 || S_eff_m3_s <= 0.0 || volume_m3 <= 0.0 || time_s < 0.0)
        return p0_Pa;

    double p_base = Q_total_Pa_m3_s / S_eff_m3_s;
    double tau = volume_m3 / S_eff_m3_s;
    double exp_term = exp(-time_s / tau);

    return p0_Pa * exp_term + p_base * (1.0 - exp_term);
}

double pumpdown_time(double p0_Pa, double p_target_Pa,
                     double S_eff_m3_s, double volume_m3)
{
    /* t = (V/S) ln(p₀/p_target) */
    if (p_target_Pa <= 0.0 || p0_Pa <= p_target_Pa
        || S_eff_m3_s <= 0.0 || volume_m3 <= 0.0)
        return -1.0;

    return (volume_m3 / S_eff_m3_s) * log(p0_Pa / p_target_Pa);
}

double pumpdown_time_with_load(double p0_Pa, double p_target_Pa,
                               double S_eff_m3_s, double volume_m3,
                               double Q_total_Pa_m3_s)
{
    /* t = (V/S) ln((p₀ - Q/S)/(p_target - Q/S)) */
    double p_base = Q_total_Pa_m3_s / S_eff_m3_s;

    if (p_target_Pa <= p_base || p0_Pa <= p_base) return -1.0; /* unreachable */
    if (S_eff_m3_s <= 0.0 || volume_m3 <= 0.0) return -1.0;

    double numerator = p0_Pa - p_base;
    double denominator = p_target_Pa - p_base;

    if (numerator <= 0.0 || denominator <= 0.0) return -1.0;

    return (volume_m3 / S_eff_m3_s) * log(numerator / denominator);
}

double base_pressure(double Q_total_Pa_m3_s, double S_eff_m3_s)
{
    /* p_base = Q / S */
    if (S_eff_m3_s <= 0.0) return INFINITY;
    return Q_total_Pa_m3_s / S_eff_m3_s;
}

/* =========================================================================
 * Outgassing
 * ========================================================================= */

double outgassing_rate_time(double q1_Pa_m3_s_m2, double t1_s,
                            double time_s, double alpha)
{
    /* q(t) = q₁ (t/t₁)^{-α} */
    if (q1_Pa_m3_s_m2 < 0.0 || t1_s <= 0.0 || time_s <= 0.0) return 0.0;
    if (alpha < 0.0) alpha = 1.0;

    return q1_Pa_m3_s_m2 * pow(time_s / t1_s, -alpha);
}

double outgassing_load(double q_rate_Pa_m3_s_m2, double surface_area_m2)
{
    /* Q_out = q · A */
    return q_rate_Pa_m3_s_m2 * surface_area_m2;
}

double outgassing_total_volume(double q1_Pa_m3_s_m2, double t1_s,
                               double time_s, double alpha,
                               double surface_area_m2)
{
    /* ∫₀ᵗ q(τ) A dτ = ∫₀ᵗ q₁ (τ/t₁)^{-α} A dτ
     *
     * For α < 1:
     * Q_total = q₁ A t₁^α t^(1-α) / (1 - α)
     *
     * For α = 1:
     * Q_total = q₁ A t₁ ln(t/t₀)  (diverges, use cutoff t₀)
     *
     * For α > 1:
     * Q_total = q₁ A t₁^α (t₀^(1-α) - t^(1-α)) / (α - 1) */
    if (time_s <= 0.0 || t1_s <= 0.0 || surface_area_m2 <= 0.0) return 0.0;
    if (q1_Pa_m3_s_m2 <= 0.0) return 0.0;

    if (fabs(alpha - 1.0) < 1e-6) {
        /* α ≈ 1: Q = q₁ A t₁ ln(t/t₀), use t₀ = 1 s */
        double t0 = 1.0;
        if (time_s <= t0) return 0.0;
        return q1_Pa_m3_s_m2 * surface_area_m2 * t1_s * log(time_s / t0);
    } else if (alpha < 1.0) {
        return q1_Pa_m3_s_m2 * surface_area_m2 * pow(t1_s, alpha)
               * pow(time_s, 1.0 - alpha) / (1.0 - alpha);
    } else {
        /* α > 1: integral converges, use t₀ = 1 s as lower bound */
        double t0 = 1.0;
        double t0_term = pow(t0, 1.0 - alpha);
        double t_term = pow(time_s, 1.0 - alpha);
        return q1_Pa_m3_s_m2 * surface_area_m2 * pow(t1_s, alpha)
               * (t0_term - t_term) / (alpha - 1.0);
    }
}

/* =========================================================================
 * Leak Detection
 * ========================================================================= */

double leak_rate_rise(double volume_m3, double dp_Pa, double dt_s)
{
    /* Q_leak = V · dp/dt */
    if (volume_m3 <= 0.0 || dt_s <= 0.0) return 0.0;
    return volume_m3 * dp_Pa / dt_s;
}

double min_detectable_leak(double volume_m3, double dp_min_Pa, double dt_s)
{
    /* Q_min = V · dp_min / dt */
    if (volume_m3 <= 0.0 || dt_s <= 0.0) return 0.0;
    return volume_m3 * dp_min_Pa / dt_s;
}

/* =========================================================================
 * Material Outgassing Data
 * ========================================================================= */

typedef struct {
    const char *name;
    MaterialOutgassing data;
} MaterialPreset;

static const MaterialPreset g_materials[] = {
    /* Name, q_1hr [Pa·m³/(s·m²)], α */
    {"SS304",               {"SS304",                3.0e-7,  1.0,   5e-14, 1e-18}},
    {"SS304_electropolished", {"SS304 Electropolished", 1.0e-8, 1.1, 1e-14, 5e-19}},
    {"Aluminum",            {"Aluminum",             1.0e-6,  1.0,   2e-13, 2e-17}},
    {"Al_fresh",            {"Aluminum (fresh)",     2.0e-5,  0.8,   1e-12, 1e-16}},
    {"Cu",                  {"Copper",               2.0e-7,  1.0,   1e-14, 8e-19}},
    {"Viton",               {"Viton (elastomer)",    1.0e-5,  0.6,   5e-11, 1e-15}},
    {"Teflon",              {"Teflon (PTFE)",        5.0e-6,  0.5,   1e-11, 2e-15}},
    {"PTFE",                {"PTFE",                 5.0e-6,  0.5,   1e-11, 2e-15}},
    {"Buna_N",              {"Buna-N (Nitrile)",     1.0e-4,  0.5,   1e-10, 1e-14}},
    {"Epoxy",               {"Epoxy",                5.0e-5,  0.7,   5e-11, 5e-15}},
    {"Glass",               {"Borosilicate Glass",   1.0e-8,  1.2,   1e-16, 1e-20}},
    {"Ceramic_Al2O3",       {"Alumina Ceramic",      5.0e-9,  1.1,   1e-15, 1e-19}},
};

static const int g_material_count = sizeof(g_materials) / sizeof(g_materials[0]);

void material_outgassing_init(MaterialOutgassing *mat, const char *name)
{
    if (mat && name) {
        for (int i = 0; i < g_material_count; i++) {
            if (strcmp(g_materials[i].name, name) == 0) {
                memcpy(mat, &g_materials[i].data, sizeof(MaterialOutgassing));
                return;
            }
        }
    }
}

int material_data_init(MaterialOutgassing *mat, const char *name)
{
    if (!mat || !name) return -1;

    for (int i = 0; i < g_material_count; i++) {
        if (strcmp(g_materials[i].name, name) == 0) {
            memcpy(mat, &g_materials[i].data, sizeof(MaterialOutgassing));
            return 0;
        }
    }
    return -1;
}

/* =========================================================================
 * System Analysis
 * ========================================================================= */

int vacuum_system_analyze(VacuumSystem *sys)
{
    if (!sys) return -1;
    if (sys->pump_speed_m3_s <= 0.0) return -1;

    double Q_outgas = sys->outgassing_rate_Pa_m3_s_m2 * sys->surface_area_m2;
    double Q_total = Q_outgas + sys->leak_rate_Pa_m3_s;

    sys->base_pressure_Pa = base_pressure(Q_total, sys->pump_speed_m3_s);

    /* Pump-down time from atmosphere to target pressure */
    sys->pumpdown_time_s = pumpdown_time_with_load(
        VACUUM_PA_ATM, sys->pressure_Pa,
        sys->pump_speed_m3_s, sys->volume_m3,
        Q_total);

    return 0;
}

int pumpdown_trajectory(double p0_Pa, double S_eff_m3_s, double volume_m3,
                        double Q_total_Pa_m3_s,
                        double t_max_s, int n_points,
                        PumpdownPoint *points)
{
    if (!points || n_points <= 0 || t_max_s <= 0.0
        || S_eff_m3_s <= 0.0 || volume_m3 <= 0.0) return 0;

    for (int i = 0; i < n_points; i++) {
        double t = (double)i / (double)(n_points - 1) * t_max_s;
        double p = pumpdown_with_gasload(p0_Pa, S_eff_m3_s, volume_m3,
                                          t, Q_total_Pa_m3_s);
        double Q_outgas = Q_total_Pa_m3_s;  /* approximate, could be time-dependent */

        points[i].time_s = t;
        points[i].pressure_Pa = p;
        points[i].gas_load_total_Pa_m3_s = Q_total_Pa_m3_s;
        points[i].outgassing_load_Pa_m3_s = Q_outgas;
        points[i].effective_speed_m3_s = S_eff_m3_s;

        /* MFP for N2 at this pressure */
        double lambda = mfp_from_pressure(p, 300.0, KINETIC_D_N2);
        points[i].mfp_N2_m = lambda;
        points[i].knudsen_number = knudsen_number(lambda, 1.0);  /* per meter */
    }

    return n_points;
}

void pumpdown_trajectory_print(const PumpdownPoint *points, int n)
{
    if (!points || n <= 0) return;

    printf("\nPump-Down Trajectory\n");
    printf("====================\n");
    printf("Time(s)        Pressure(Pa)   Regime              MFP_N2(m)    Kn(1m)\n");
    printf("----------     ------------   ------------------  ----------   -------\n");

    for (int i = 0; i < n; i++) {
        const char *regime = vacuum_regime_name(points[i].pressure_Pa);
        printf("%10.3f     %12.3e   %-18s  %10.4e   %8.4f\n",
               points[i].time_s,
               points[i].pressure_Pa,
               regime,
               points[i].mfp_N2_m,
               points[i].knudsen_number);
    }

    printf("\nPump: S_eff = %.3f m³/s  (%.0f L/s)\n",
           points[0].effective_speed_m3_s,
           points[0].effective_speed_m3_s * 1000.0);
    printf("Gas load: Q_total = %.3e Pa·m³/s\n\n",
           points[0].gas_load_total_Pa_m3_s);
}

double required_pumping_speed_spec(double volume_m3, double p0_Pa,
                                   double p_target_Pa, double t_requirement_s,
                                   double Q_total_Pa_m3_s)
{
    /* Need S large enough for:
     * 1. Pump-down time: S_pumpdown = (V/t) ln(p₀/p_target)
     * 2. Base pressure:  S_base = Q / p_target
     * Return max(S_pumpdown, S_base) */

    if (p_target_Pa <= 0.0 || volume_m3 <= 0.0) return INFINITY;

    double S_pumpdown = 0.0;
    if (t_requirement_s > 0.0 && p0_Pa > p_target_Pa) {
        S_pumpdown = (volume_m3 / t_requirement_s) * log(p0_Pa / p_target_Pa);
    }

    double S_base = Q_total_Pa_m3_s / p_target_Pa;

    return (S_pumpdown > S_base) ? S_pumpdown : S_base;
}
