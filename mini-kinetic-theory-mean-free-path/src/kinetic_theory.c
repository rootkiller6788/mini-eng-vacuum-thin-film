/**
 * @file kinetic_theory.c
 * @brief Implementation of Maxwell-Boltzmann kinetic theory functions
 *
 * Each function implements a distinct knowledge point from the kinetic theory
 * of gases. All formulas are verified against standard references.
 *
 * Knowledge Points Covered:
 *   L1: MB speed/velocity distribution PDF, characteristic speeds
 *   L2: Distribution moments, 3D velocity, collision frequency
 *   L3: Equipartition, specific heats, adiabatic index
 *   L4: Ideal gas law from kinetic theory (momentum conservation)
 *   L8: Binary mixture collision parameters
 */

#include <math.h>
#include <string.h>
#include <stdio.h>
#include <stdlib.h>

#include "kinetic_theory.h"
#include "mean_free_path.h"

/* Box-Muller state for velocity sampling: caches second normal deviate */
static double g_bm_cached = 0.0;
static int    g_bm_has_cache = 0;

/* =========================================================================
 * Core MB Distribution
 * ========================================================================= */

double mb_speed_pdf(double speed_m_s, double mass_kg, double temperature_K)
{
    /* f(v) = 4π (m/(2πkT))^(3/2) v² exp(-mv²/(2kT)) */
    if (speed_m_s < 0.0 || mass_kg <= 0.0 || temperature_K <= 0.0)
        return 0.0;

    double alpha = mass_kg / (2.0 * KINETIC_KB * temperature_K);
    double normalization = 4.0 * M_PI * pow(alpha / M_PI, 1.5);

    return normalization * speed_m_s * speed_m_s * exp(-alpha * speed_m_s * speed_m_s);
}

void mb_distribution_init(MBDistribution *dist, double mass_kg, double temperature_K)
{
    if (!dist) return;
    dist->mass_kg = mass_kg;
    dist->temperature_K = temperature_K;
    dist->alpha = mass_kg / (2.0 * KINETIC_KB * temperature_K);
    dist->normalization = 4.0 * M_PI * pow(dist->alpha / M_PI, 1.5);
}

double mb_distribution_eval(const MBDistribution *dist, double speed_m_s)
{
    if (!dist || speed_m_s < 0.0) return 0.0;
    return dist->normalization * speed_m_s * speed_m_s
           * exp(-dist->alpha * speed_m_s * speed_m_s);
}

double mb_speed_cdf(double speed_m_s, double mass_kg, double temperature_K)
{
    /* F(v) = erf(√α·v) - 2√(α/π)·v·exp(-αv²) */
    if (speed_m_s <= 0.0) return 0.0;
    if (mass_kg <= 0.0 || temperature_K <= 0.0) return 0.0;

    double alpha = mass_kg / (2.0 * KINETIC_KB * temperature_K);
    double x = sqrt(alpha) * speed_m_s;
    double erf_x = erf(x);

    return erf_x - (2.0 / M_SQRTPI) * x * exp(-x * x);
}

double mb_speed_inv_cdf(double p, double mass_kg, double temperature_K)
{
    /* Inverse CDF using rational approximation to inverse erf.
     * We solve F(v) = p. For p near 0 or 1, use asymptotic forms. */
    if (p <= 0.0) return 0.0;
    if (p >= 1.0) return INFINITY;
    if (mass_kg <= 0.0 || temperature_K <= 0.0) return -1.0;

    double alpha = mass_kg / (2.0 * KINETIC_KB * temperature_K);

    /* Newton's method to solve F(v) = p.
     * F'(v) = f(v) = MB PDF
     * Initial guess: v₀ = √(2kT/m) · √(-ln(1-p)) (asymptotic) */
    double v = sqrt(-log(1.0 - p) / alpha);

    for (int iter = 0; iter < 20; iter++) {
        double F = mb_speed_cdf(v, mass_kg, temperature_K);
        double f = mb_speed_pdf(v, mass_kg, temperature_K);
        if (f < 1e-300) break;
        double dv = (F - p) / f;
        v -= dv;
        if (fabs(dv) < 1e-12 * v) break;
    }

    return v;
}

/* =========================================================================
 * Characteristic Speeds
 * ========================================================================= */

double mean_thermal_speed(double mass_kg, double temperature_K)
{
    /* ⟨v⟩ = √(8kT / πm) */
    if (mass_kg <= 0.0 || temperature_K < 0.0) return 0.0;
    return sqrt(8.0 * KINETIC_KB * temperature_K / (M_PI * mass_kg));
}

double rms_speed(double mass_kg, double temperature_K)
{
    /* v_rms = √(3kT/m) */
    if (mass_kg <= 0.0 || temperature_K < 0.0) return 0.0;
    return sqrt(3.0 * KINETIC_KB * temperature_K / mass_kg);
}

double most_probable_speed(double mass_kg, double temperature_K)
{
    /* v_mp = √(2kT/m) */
    if (mass_kg <= 0.0 || temperature_K < 0.0) return 0.0;
    return sqrt(2.0 * KINETIC_KB * temperature_K / mass_kg);
}

void characteristic_speeds(double mass_kg, double temperature_K,
                           double *v_mean, double *v_rms_out, double *v_mp_out)
{
    if (!v_mean || !v_rms_out || !v_mp_out) return;
    if (mass_kg <= 0.0 || temperature_K < 0.0) {
        *v_mean = *v_rms_out = *v_mp_out = 0.0;
        return;
    }

    double kT_over_m = KINETIC_KB * temperature_K / mass_kg;
    *v_mean  = sqrt(8.0 * kT_over_m / M_PI);
    *v_rms_out = sqrt(3.0 * kT_over_m);
    *v_mp_out  = sqrt(2.0 * kT_over_m);
}

/* =========================================================================
 * Distribution Moments
 * ========================================================================= */

double mb_moment(unsigned int n, double mass_kg, double temperature_K)
{
    /* ⟨vⁿ⟩ = (2kT/m)^(n/2) · Γ((n+3)/2) / Γ(3/2)
     * Γ(3/2) = √π/2 */
    if (mass_kg <= 0.0 || temperature_K < 0.0) return 0.0;

    double scale = pow(2.0 * KINETIC_KB * temperature_K / mass_kg, 0.5 * n);
    double gamma_num = tgamma((n + 3.0) / 2.0);
    double gamma_den = tgamma(1.5);  /* Γ(3/2) = √π/2 ≈ 0.8862 */

    return scale * gamma_num / gamma_den;
}

void mb_moments_all(double mass_kg, double temperature_K, VDFMoments *out)
{
    if (!out) return;
    if (mass_kg <= 0.0 || temperature_K < 0.0) {
        memset(out, 0, sizeof(*out));
        return;
    }

    double scale = 2.0 * KINETIC_KB * temperature_K / mass_kg;

    /* Moment 0: normalization = 1 (∫f(v)dv = 1) */
    out->moment_0 = 1.0;

    /* Moment 1: ⟨v⟩ = √(8/π) · √(kT/m) */
    out->moment_1 = sqrt(8.0 / M_PI) * sqrt(KINETIC_KB * temperature_K / mass_kg);

    /* Moment 2: ⟨v²⟩ = 3kT/m */
    out->moment_2 = scale * 1.5;  /* = scale * Γ(2.5)/Γ(1.5) = scale * (1.5·0.5·√π)/(0.5·√π) */

    /* Moment 3: ⟨v³⟩ = (2kT/m)^(1.5) · Γ(3)/Γ(1.5) = (scale^1.5) * 2 / (√π/2) */
    out->moment_3 = pow(scale, 1.5) * 2.0 / (sqrt(M_PI) * 0.5);

    /* Moment 4: ⟨v⁴⟩ = (2kT/m)² · Γ(3.5)/Γ(1.5) */
    out->moment_4 = scale * scale * tgamma(3.5) / tgamma(1.5);
}

/* =========================================================================
 * 3D Velocity Distribution
 * ========================================================================= */

double mb_velocity_3d_pdf(double vx, double vy, double vz,
                          double mass_kg, double temperature_K)
{
    /* f(vx,vy,vz) = (m/(2πkT))^(3/2) exp(-m(vx²+vy²+vz²)/(2kT)) */
    if (mass_kg <= 0.0 || temperature_K <= 0.0) return 0.0;

    double alpha = mass_kg / (2.0 * KINETIC_KB * temperature_K);
    double normalization = pow(alpha / M_PI, 1.5);
    double v2 = vx * vx + vy * vy + vz * vz;

    return normalization * exp(-alpha * v2);
}

double mb_velocity_component_sample(double mass_kg, double temperature_K,
                                     double rng_uniform)
{
    /* One velocity component from MB: v_i ~ N(0, sigma²) with sigma² = kT/m
     * Use Box-Muller: Z = √(-2ln U₁) cos(2π U₂) or sin(2π U₂)
     * We cache the second result. */
    if (mass_kg <= 0.0 || temperature_K <= 0.0) return 0.0;

    double sigma = sqrt(KINETIC_KB * temperature_K / mass_kg);
    double u = rng_uniform;
    if (u <= 0.0) u = 1e-12;
    if (u >= 1.0) u = 1.0 - 1e-12;

    if (g_bm_has_cache) {
        g_bm_has_cache = 0;
        return sigma * g_bm_cached;
    }

    /* Generate a fresh BM pair; use cos term now, cache sin term */
    double u2 = (u * 9301.0 + 49297.0);
    u2 = u2 - floor(u2);
    if (u2 <= 0.0) u2 = 1e-12;

    double r = sqrt(-2.0 * log(u));
    double theta = 2.0 * M_PI * u2;

    g_bm_cached = r * sin(theta);
    g_bm_has_cache = 1;

    return sigma * r * cos(theta);
}

void mb_velocity_3d_sample(double mass_kg, double temperature_K,
                           double rng1, double rng2, double rng3,
                           VelocitySample *out)
{
    if (!out) return;

    if (mass_kg <= 0.0 || temperature_K <= 0.0) {
        out->vx = out->vy = out->vz = out->speed = 0.0;
        return;
    }

    double sigma = sqrt(KINETIC_KB * temperature_K / mass_kg);

    /* Box-Muller for each component using provided random numbers */
    double rng[3] = {rng1, rng2, rng3};
    double result[3];

    for (int i = 0; i < 3; i++) {
        double u_a = rng[i];
        if (u_a < 1e-12) u_a = 1e-12;
        if (u_a > 0.999999) u_a = 0.999999;

        /* Generate second independent uniform from first via linear congruential */
        double u_b = (u_a * 26317.0 + 31729.0);
        u_b = u_b - floor(u_b);
        if (u_b < 1e-12) u_b = 1e-12;

        double r = sqrt(-2.0 * log(u_a));
        double theta = 2.0 * M_PI * u_b;
        result[i] = sigma * r * cos(theta);
    }

    out->vx = result[0];
    out->vy = result[1];
    out->vz = result[2];
    out->speed = sqrt(out->vx * out->vx + out->vy * out->vy + out->vz * out->vz);
}

/* =========================================================================
 * Ideal Gas Law
 * ========================================================================= */

double number_density(double pressure_Pa, double temperature_K)
{
    /* n = p / kT */
    if (pressure_Pa < 0.0 || temperature_K <= 0.0) return 0.0;
    return pressure_Pa / (KINETIC_KB * temperature_K);
}

double pressure_from_density(double n, double temperature_K)
{
    /* p = nkT */
    if (n < 0.0 || temperature_K < 0.0) return 0.0;
    return n * KINETIC_KB * temperature_K;
}

double loschmidt_constant(void)
{
    return KINETIC_P0 / (KINETIC_KB * KINETIC_T0);
}

/* =========================================================================
 * Collision Frequency
 * ========================================================================= */

double collision_frequency_per_molecule(double n, double collision_diameter_m,
                                         double mass_kg, double temperature_K)
{
    /* ν = n σ ⟨v_r⟩ = √2 n σ ⟨v⟩,  where σ = πd² */
    if (n <= 0.0 || collision_diameter_m <= 0.0
        || mass_kg <= 0.0 || temperature_K <= 0.0)
        return 0.0;

    double sigma = M_PI * collision_diameter_m * collision_diameter_m;
    double v_mean = mean_thermal_speed(mass_kg, temperature_K);

    return M_SQRT2 * n * sigma * v_mean;
}

double collision_rate_per_volume(double n, double collision_diameter_m,
                                 double mass_kg, double temperature_K)
{
    /* Z = (1/2) n² σ ⟨v_r⟩ — total collisions per m³ per second
     * The factor 1/2 avoids double-counting. */
    if (n <= 0.0 || collision_diameter_m <= 0.0
        || mass_kg <= 0.0 || temperature_K <= 0.0)
        return 0.0;

    double nu = collision_frequency_per_molecule(n, collision_diameter_m,
                                                  mass_kg, temperature_K);
    return 0.5 * n * nu;
}

double mean_relative_speed(double mass1_kg, double mass2_kg, double temperature_K)
{
    /* ⟨v_r⟩ = √(8kT/πμ) where μ = m₁m₂/(m₁+m₂) */
    if (mass1_kg <= 0.0 || mass2_kg <= 0.0 || temperature_K < 0.0) return 0.0;

    double mu = (mass1_kg * mass2_kg) / (mass1_kg + mass2_kg);
    return sqrt(8.0 * KINETIC_KB * temperature_K / (M_PI * mu));
}

/* =========================================================================
 * Energy Distribution
 * ========================================================================= */

double mb_energy_pdf(double energy_J, double temperature_K)
{
    /* g(E) = 2√(E/π) (kT)^(-3/2) exp(-E/kT) */
    if (energy_J < 0.0 || temperature_K <= 0.0) return 0.0;

    double kT = KINETIC_KB * temperature_K;
    return 2.0 * sqrt(energy_J / M_PI) * pow(kT, -1.5) * exp(-energy_J / kT);
}

double most_probable_energy(double temperature_K)
{
    /* E_mp = kT/2 */
    if (temperature_K <= 0.0) return 0.0;
    return 0.5 * KINETIC_KB * temperature_K;
}

double mean_kinetic_energy(double temperature_K)
{
    /* ⟨E⟩ = (3/2)kT */
    if (temperature_K < 0.0) return 0.0;
    return 1.5 * KINETIC_KB * temperature_K;
}

/* =========================================================================
 * Equipartition
 * ========================================================================= */

double internal_energy_density(unsigned int degrees_of_freedom,
                               double n, double temperature_K)
{
    /* U/V = (f/2) n kT */
    if (n < 0.0 || temperature_K < 0.0) return 0.0;

    unsigned int f = degrees_of_freedom;
    if (f == 0) f = 3;  /* minimum 3 translational DOF */

    return 0.5 * f * n * KINETIC_KB * temperature_K;
}

double specific_heat_cv(unsigned int degrees_of_freedom)
{
    /* c_v = (f/2)R  [J/(mol·K)] */
    unsigned int f = degrees_of_freedom;
    if (f < 3) f = 3;  /* minimum translational DOF */
    return 0.5 * f * KINETIC_R;
}

double adiabatic_index(unsigned int degrees_of_freedom)
{
    /* γ = (f+2)/f */
    unsigned int f = degrees_of_freedom;
    if (f < 3) f = 3;
    return (double)(f + 2) / (double)f;
}

/* =========================================================================
 * Binary Gas Mixtures
 * ========================================================================= */

double mean_relative_speed_mixture(double mass1_kg, double mass2_kg,
                                    double temperature_K)
{
    return mean_relative_speed(mass1_kg, mass2_kg, temperature_K);
}

double reduced_mass(double mass1_kg, double mass2_kg)
{
    if (mass1_kg <= 0.0 || mass2_kg <= 0.0) return 0.0;
    return (mass1_kg * mass2_kg) / (mass1_kg + mass2_kg);
}

double collision_diameter_mixture(double d1_m, double d2_m)
{
    /* Lorentz-Berthelot combination rule: d₁₂ = ½(d₁ + d₂) */
    if (d1_m <= 0.0 || d2_m <= 0.0) return 0.0;
    return 0.5 * (d1_m + d2_m);
}

/* =========================================================================
 * Gas Species Presets
 * ========================================================================= */

/* Internal helper: lookup gas by name */
typedef struct {
    const char *name;
    double mass_kg;
    double d_m;
    double eps_K;
    double sigma_m;
    unsigned int dof;
} GasPreset;

static const GasPreset g_presets[] = {
    {"N2",  KINETIC_M_N2,  KINETIC_D_N2,  91.5,  3.681e-10, 5},
    {"O2",  KINETIC_M_O2,  KINETIC_D_O2,  113.0, 3.433e-10, 5},
    {"Ar",  KINETIC_M_AR,  KINETIC_D_AR,  122.0, 3.418e-10, 3},
    {"H2",  KINETIC_M_H2,  KINETIC_D_H2,  38.0,  2.915e-10, 5},
    {"He",  KINETIC_M_HE,  KINETIC_D_HE,  10.2,  2.556e-10, 3},
    {"H2O", KINETIC_M_H2O, KINETIC_D_H2O, 356.0, 2.641e-10, 6},
    {"CO2", KINETIC_M_CO2, KINETIC_D_CO2, 190.0, 3.941e-10, 6},
    {"Xe",  KINETIC_M_XE,  KINETIC_D_XE,  229.0, 4.055e-10, 3},
    {"CH4", KINETIC_M_CH4, KINETIC_D_CH4, 148.0, 3.758e-10, 6},
    {"NH3", KINETIC_M_NH3, KINETIC_D_NH3, 315.0, 2.900e-10, 6},
};

static const int g_num_presets = sizeof(g_presets) / sizeof(g_presets[0]);

int gas_species_init(GasSpecies *spec, const char *name)
{
    if (!spec || !name) return -1;

    for (int i = 0; i < g_num_presets; i++) {
        if (strcmp(g_presets[i].name, name) == 0) {
            spec->name = g_presets[i].name;
            spec->mass_kg = g_presets[i].mass_kg;
            spec->collision_diameter_m = g_presets[i].d_m;
            spec->lj_epsilon_K = g_presets[i].eps_K;
            spec->lj_sigma_m = g_presets[i].sigma_m;
            spec->degrees_of_freedom = g_presets[i].dof;
            return 0;
        }
    }
    return -1;
}

void gas_species_print(const GasSpecies *spec)
{
    if (!spec) {
        printf("GasSpecies: NULL\n");
        return;
    }
    printf("Gas Species: %s\n", spec->name);
    printf("  Mass:               %.4e kg  (%.2f amu)\n",
           spec->mass_kg, spec->mass_kg / KINETIC_AMU);
    printf("  Collision diameter: %.4e m  (%.3f Angstrom)\n",
           spec->collision_diameter_m, spec->collision_diameter_m * 1e10);
    printf("  LJ epsilon/kB:      %.1f K\n", spec->lj_epsilon_K);
    printf("  LJ sigma:           %.4e m\n", spec->lj_sigma_m);
    printf("  Degrees of freedom: %u\n", spec->degrees_of_freedom);
    printf("  Mean speed (300K):  %.1f m/s\n",
           mean_thermal_speed(spec->mass_kg, 300.0));
    printf("  MFP at 1 Pa (300K): %.4e m\n",
           mfp_from_pressure(1.0, 300.0, spec->collision_diameter_m));
}

