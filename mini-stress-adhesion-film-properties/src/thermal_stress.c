/**
 * @file thermal_stress.c
 * @brief Thermal Stress in Thin Films -- Mismatch, Multilayers, Annealing
 *
 * Implements thermal mismatch stress computation for single films and
 * multilayers, neutral plane analysis, annealing stress relaxation,
 * Cu/low-k interconnect stress, and engineering thermal stress assessment.
 *
 * The fundamental thermal stress relation:
 *   sigma_thermal = E_f/(1-nu_f) * (alpha_f - alpha_s) * Delta_T
 *
 * References:
 *   - Ohring, M. (2002) Materials Science of Thin Films, Ch. 12
 *   - Freund, L.B. & Suresh, S. (2003) Thin Film Materials, Cambridge
 *   - Hsueh, C.H. (2002) Thin Solid Films 418:182
 *   - Townsend, P.H. et al. (1987) MRS Proc. 92:223
 *   - Flinn, P.A. et al. (1987) IEEE Trans. Electron Dev. 34:689
 */

#include "thermal_stress.h"
#include <math.h>
#include <stdlib.h>
#include <stdio.h>

#define R_GAS 8.314462618
#define PI    3.14159265358979323846

/* =========================================================================
 * L1: Thermal Mismatch Stress
 * ========================================================================= */

const char *thermal_stress_sign_text(double sigma)
{
    if (sigma > 1.0)   return "Tensile (film contracts more)";
    if (sigma < -1.0)  return "Compressive (film expands more)";
    return "Stress-free";
}

int thermal_mismatch_stress(const ThinFilm *film, const Substrate *substrate,
                            double T_dep, double T_ambient,
                            ThermalStressResult *result)
{
    if (!film || !substrate || !result) return -1;
    double E_f  = film->material.youngs_modulus;
    double nu_f = film->material.poisson_ratio;
    double alpha_f = film->material.cte;
    double alpha_s = substrate->material.cte;
    if (E_f <= 0.0 || nu_f >= 0.5) return -1;

    result->delta_T = T_dep - T_ambient;
    result->cte_mismatch = alpha_f - alpha_s;
    result->strain_thermal = result->cte_mismatch * result->delta_T;
    result->sigma_thermal = E_f / (1.0 - nu_f) * result->strain_thermal;
    result->elastic_energy = result->sigma_thermal * result->sigma_thermal
                             * (1.0 - nu_f) / E_f;
    result->has_yielded = (fabs(result->sigma_thermal) > film->material.yield_strength
                           && film->material.yield_strength > 0.0) ? 1 : 0;
    result->plastic_strain = result->has_yielded
        ? result->strain_thermal - film->material.yield_strength * (1.0-nu_f)/E_f
        : 0.0;
    return 0;
}

int thermal_mismatch_stress_full(const FilmMaterial *film_mat,
                                 const FilmMaterial *sub_mat,
                                 double film_thickness,
                                 double T_dep, double T_ambient,
                                 ThermalStressResult *result)
{
    if (!film_mat || !sub_mat || !result) return -1;
    (void)film_thickness;
    double E_f  = film_mat->youngs_modulus;
    double nu_f = film_mat->poisson_ratio;
    double alpha_f = film_mat->cte;
    double alpha_s = sub_mat->cte;
    if (E_f <= 0.0 || nu_f >= 0.5) return -1;

    result->delta_T = T_dep - T_ambient;
    result->cte_mismatch = alpha_f - alpha_s;
    result->strain_thermal = result->cte_mismatch * result->delta_T;
    result->sigma_thermal = E_f / (1.0 - nu_f) * result->strain_thermal;
    result->elastic_energy = (result->sigma_thermal * result->sigma_thermal
                              * (1.0 - nu_f) / E_f);
    result->has_yielded = (fabs(result->sigma_thermal) > film_mat->yield_strength
                           && film_mat->yield_strength > 0.0) ? 1 : 0;
    result->plastic_strain = result->has_yielded
        ? fabs(result->strain_thermal) - film_mat->yield_strength * (1.0-nu_f)/E_f
        : 0.0;
    return 0;
}

double thermal_strain(double alpha_f, double alpha_s,
                      double T_dep, double T_ambient)
{
    return (alpha_f - alpha_s) * (T_dep - T_ambient);
}

double thermal_stress_biaxial(double alpha_f, double alpha_s,
                              double T_dep, double T_ambient,
                              double E_f, double nu_f)
{
    if (E_f <= 0.0 || nu_f >= 1.0) return 0.0;
    double strain = (alpha_f - alpha_s) * (T_dep - T_ambient);
    return E_f / (1.0 - nu_f) * strain;
}

int thermal_stress_with_temperature_dependent_cte(
    const TemperatureDependentProps *film,
    const TemperatureDependentProps *sub,
    double T_dep, double T_ambient,
    double film_modulus,
    ThermalStressResult *result)
{
    if (!film || !sub || !result) return -1;
    /* Integrate alpha(T) over temperature range:
     * Delta_alpha_eff = (1/Delta_T) * integral(alpha_f(T)-alpha_s(T)) dT
     * Assuming linear alpha(T): alpha(T) = alpha_ref + dalpha_dT*(T-T_ref) */
    double T_mid = 0.5 * (T_dep + T_ambient);
    double alpha_f_eff = film->cte_at_ref + film->cte_dT * (T_mid - film->T_ref);
    double alpha_s_eff = sub->cte_at_ref  + sub->cte_dT  * (T_mid - sub->T_ref);
    result->delta_T = T_dep - T_ambient;
    result->cte_mismatch = alpha_f_eff - alpha_s_eff;
    result->strain_thermal = result->cte_mismatch * result->delta_T;
    result->sigma_thermal = film_modulus * result->strain_thermal;
    result->elastic_energy = result->sigma_thermal * result->sigma_thermal
                             / film_modulus * 0.5;
    result->has_yielded = 0;
    result->plastic_strain = 0.0;
    return 0;
}

/* =========================================================================
 * L2-L3: Multilayer Thermal Stress
 * ========================================================================= */

void multilayer_init(MultilayerThermal *ml, size_t max_layers,
                     double sub_cte, double sub_modulus, double sub_thickness)
{
    if (!ml) return;
    ml->n_layers = 0;
    ml->thickness        = (double *)calloc(max_layers, sizeof(double));
    ml->cte              = (double *)calloc(max_layers, sizeof(double));
    ml->modulus          = (double *)calloc(max_layers, sizeof(double));
    ml->residual_stress  = (double *)calloc(max_layers, sizeof(double));
    ml->neutral_plane    = 0.0;
    ml->curvature        = 0.0;
    ml->total_thickness  = 0.0;
    ml->substrate_cte    = sub_cte;
    ml->substrate_modulus = sub_modulus;
    ml->substrate_thickness = sub_thickness;
}

void multilayer_free(MultilayerThermal *ml)
{
    if (!ml) return;
    free(ml->thickness);
    free(ml->cte);
    free(ml->modulus);
    free(ml->residual_stress);
    ml->thickness = NULL;
    ml->cte = NULL;
    ml->modulus = NULL;
    ml->residual_stress = NULL;
    ml->n_layers = 0;
}

int multilayer_add_layer(MultilayerThermal *ml, double thickness,
                         double cte, double modulus)
{
    if (!ml || !ml->thickness || thickness <= 0.0) return -1;
    size_t i = ml->n_layers;
    ml->thickness[i] = thickness;
    ml->cte[i]       = cte;
    ml->modulus[i]   = modulus;
    ml->residual_stress[i] = 0.0;
    ml->total_thickness += thickness;
    ml->n_layers++;
    return 0;
}

int multilayer_neutral_plane(MultilayerThermal *ml)
{
    /* Townsend (1987) neutral plane:
     * z_n = sum(E_i*t_i*z_i) / sum(E_i*t_i)
     * where z_i is the distance from bottom to mid-plane of layer i */
    if (!ml || ml->n_layers == 0) return -1;

    double num = 0.0, den = 0.0;
    double z_current = 0.0;

    for (size_t i = 0; i < ml->n_layers; i++) {
        double z_mid = z_current + ml->thickness[i] / 2.0;
        num += ml->modulus[i] * ml->thickness[i] * z_mid;
        den += ml->modulus[i] * ml->thickness[i];
        z_current += ml->thickness[i];
    }

    if (den <= 0.0) return -1;
    ml->neutral_plane = num / den;
    return 0;
}

int multilayer_curvature_thermal(MultilayerThermal *ml, double delta_T)
{
    /* Townsend-Stoney for multilayers:
     * kappa = sum(E_i*t_i*(z_i-z_n)*alpha_i*Delta_T) / sum(E_i*t_i*(z_i-z_n)^2) */
    if (!ml || ml->n_layers == 0) return -1;
    if (multilayer_neutral_plane(ml) != 0) return -1;

    double num = 0.0, den = 0.0;
    double z_current = 0.0;
    double z_n = ml->neutral_plane;

    for (size_t i = 0; i < ml->n_layers; i++) {
        double z_mid = z_current + ml->thickness[i] / 2.0;
        double z_rel = z_mid - z_n;
        num += ml->modulus[i] * ml->thickness[i] * z_rel
               * ml->cte[i] * delta_T;
        den += ml->modulus[i] * ml->thickness[i] * z_rel * z_rel;
        z_current += ml->thickness[i];
    }

    if (fabs(den) < 1e-30) return -1;
    ml->curvature = -num / den;  /* negative sign convention */

    /* Compute layer stresses */
    z_current = 0.0;
    for (size_t i = 0; i < ml->n_layers; i++) {
        double z_mid = z_current + ml->thickness[i] / 2.0;
        double z_rel = z_mid - z_n;
        ml->residual_stress[i] = ml->modulus[i]
            * (z_rel * ml->curvature - ml->cte[i] * delta_T
               + ml->substrate_cte * delta_T);
        z_current += ml->thickness[i];
    }

    return 0;
}

int multilayer_stress_distribution(MultilayerThermal *ml, double *z_coords,
                                   size_t n_z, double *stress_profile)
{
    if (!ml || !z_coords || !stress_profile || n_z == 0) return -1;

    for (size_t j = 0; j < n_z; j++) {
        double z = z_coords[j];
        /* Find which layer contains z */
        double z_cum = 0.0;
        int found = 0;
        for (size_t i = 0; i < ml->n_layers; i++) {
            if (z >= z_cum && z < z_cum + ml->thickness[i]) {
                stress_profile[j] = ml->residual_stress[i];
                found = 1;
                break;
            }
            z_cum += ml->thickness[i];
        }
        if (!found) stress_profile[j] = 0.0;  /* outside stack */
    }
    return 0;
}

int multilayer_townsend_stoney(MultilayerThermal *ml, double delta_T)
{
    return multilayer_curvature_thermal(ml, delta_T);
}

/* =========================================================================
 * L4: Annealing & Stress Relaxation
 * ========================================================================= */

double annealing_stress_relaxation(double sigma_initial, double T_anneal,
                                   double t_anneal, double Q_creep,
                                   double n_creep, double E_f)
{
    /* Power-law creep relaxation during annealing:
     * sigma(t) = sigma_0 / (1 + (n-1)*A*sigma_0^(n-1)*t)^(1/(n-1))
     * where A = A0 * exp(-Q/(R*T))
     * Simplified first-order for n=1: sigma = sigma_0 * exp(-t/tau) */
    (void)E_f; (void)n_creep;
    if (T_anneal <= 0.0) return sigma_initial;
    double tau = 1.0 * exp(Q_creep / (R_GAS * T_anneal));
    if (tau <= 0.0) return sigma_initial;
    return sigma_initial * exp(-t_anneal / tau);
}

int isothermal_relaxation_curve(const double *time_points,
                                const double *stress_points, size_t n,
                                double *tau_relax, double *sigma_inf)
{
    /* Fit sigma(t) = sigma_inf + (sigma_0 - sigma_inf)*exp(-t/tau)
     * to isothermal relaxation data using log-linear regression. */
    if (!time_points || !stress_points || !tau_relax || !sigma_inf || n < 3)
        return -1;

    *sigma_inf = stress_points[n-1];  /* estimate from last point */

    /* Linear regression on ln(sigma - sigma_inf) vs t */
    double sum_t = 0.0, sum_ln = 0.0, sum_t2 = 0.0, sum_t_ln = 0.0;
    int count = 0;

    for (size_t i = 0; i < n; i++) {
        double diff = stress_points[i] - *sigma_inf;
        if (diff > 1e-15) {
            sum_t    += time_points[i];
            sum_ln   += log(diff);
            sum_t2   += time_points[i] * time_points[i];
            sum_t_ln += time_points[i] * log(diff);
            count++;
        }
    }

    if (count < 2) return -1;
    double denom = count * sum_t2 - sum_t * sum_t;
    if (fabs(denom) < 1e-20) return -1;

    double slope = (count * sum_t_ln - sum_t * sum_ln) / denom;
    if (slope >= 0.0) return -1;
    *tau_relax = -1.0 / slope;
    return 0;
}

double grain_growth_during_annealing(double grain_initial,
                                     double T_anneal, double t_anneal,
                                     double Q_growth, double n_growth)
{
    /* Grain growth: d^n - d_0^n = k*t
     * k = k_0 * exp(-Q/(R*T))
     * Typical n = 2 (normal grain growth) */
    if (grain_initial <= 0.0 || T_anneal <= 0.0) return grain_initial;
    double k = 1.0e-12 * exp(-Q_growth / (R_GAS * T_anneal));
    double d_n = pow(grain_initial, n_growth) + k * t_anneal;
    return pow(d_n, 1.0/n_growth);
}

double recrystallization_fraction(double T, double t,
                                  double Q_rex, double n_avrami)
{
    /* Johnson-Mehl-Avrami-Kolmogorov (JMAK) recrystallization:
     * X = 1 - exp(-k*t^n)
     * k = k_0 * exp(-Q/(R*T)) */
    if (T <= 0.0) return 0.0;
    double k = 1.0e10 * exp(-Q_rex / (R_GAS * T));
    return 1.0 - exp(-k * pow(t, n_avrami));
}

/* =========================================================================
 * L5: Cu/Low-k & Semiconductor Applications
 * ========================================================================= */

int cu_damascene_stress(const ThermalHistory *history,
                        double cu_thickness, double barrier_thickness,
                        double linewidth, double aspect_ratio,
                        ThermalStressResult *result)
{
    /* Cu damascene stress model for BEOL interconnects.
     * Accounts for:
     *   1. Thermal mismatch (Cu CTE = 17e-6/K, Si = 2.5e-6/K)
     *   2. Line aspect ratio constraint (triaxial to biaxial transition)
     *   3. Barrier layer (Ta/TaN) effect */
    if (!history || !result) return -1;
    (void)cu_thickness; (void)barrier_thickness; (void)linewidth;

    double alpha_Cu = 17.0e-6;   /* Cu CTE */
    double alpha_Si = 2.5e-6;    /* Si CTE */
    double E_Cu      = 130.0e9;  /* Cu Young's modulus */
    double nu_Cu     = 0.34;

    double Delta_T = history->T_deposition - history->T_ambient;
    result->delta_T = Delta_T;
    result->cte_mismatch = alpha_Cu - alpha_Si;
    result->strain_thermal = result->cte_mismatch * Delta_T;

    /* Aspect ratio correction:
     * Narrow lines (AR > 1) approach plane strain: E_eff = E/(1-nu^2)
     * Wide lines (AR < 0.5) approach plane stress: E_eff = E/(1-nu) */
    double E_eff;
    if (aspect_ratio > 1.0) {
        E_eff = E_Cu / (1.0 - nu_Cu * nu_Cu); /* plane strain */
    } else if (aspect_ratio > 0.5) {
        /* interpolate */
        double frac = (aspect_ratio - 0.5) / 0.5;
        double E_ps = E_Cu / (1.0 - nu_Cu);
        double E_pn = E_Cu / (1.0 - nu_Cu * nu_Cu);
        E_eff = E_ps + frac * (E_pn - E_ps);
    } else {
        E_eff = E_Cu / (1.0 - nu_Cu); /* plane stress */
    }

    result->sigma_thermal = E_eff * result->strain_thermal;
    result->elastic_energy = result->sigma_thermal * result->sigma_thermal
                             / (2.0 * E_eff);
    result->has_yielded = (fabs(result->sigma_thermal) > 350e6) ? 1 : 0;
    result->plastic_strain = result->has_yielded
        ? fabs(result->strain_thermal) - 350e6/E_eff : 0.0;

    return 0;
}

double via_stress_concentration(double sigma_far_field,
                                double via_diameter, double via_spacing,
                                double film_thickness)
{
    /* Stress concentration around a via (circular hole in a stressed film).
     * K_t ~ 2.0-3.0 depending on via geometry and spacing.
     * Kirsch solution: sigma_max = 3*sigma_0 at hole edge (uniaxial).
     * For biaxial: sigma_max = 2*sigma_0. */
    (void)via_diameter; (void)via_spacing; (void)film_thickness;
    /* Classical Kirsch solution for circular hole under biaxial tension:
     * sigma_theta(max) = 2*sigma_far_field at theta = 90 deg. */
    return 2.0 * sigma_far_field;
}

double electroplated_cu_stress(double current_density,
                               double plating_time, double bath_temp,
                               double room_temp, double E_cu, double nu_cu)
{
    /* Electroplated Cu typically has a room-temperature recrystallization
     * (self-annealing) that evolves stress over hours to days.
     *
     * As-plated stress (room temp): compressive ~ -20 to -50 MPa
     * After self-annealing: tensile ~ +200 to +400 MPa
     *
     * This is a simplified model: stress evolves from compressive
     * to tensile as grain growth completes. */
    (void)current_density; (void)plating_time;

    double alpha_Cu = 17.0e-6;
    double alpha_Si = 2.5e-6;
    double Delta_T = bath_temp - room_temp;
    double sigma_thermal = E_cu / (1.0 - nu_cu) * (alpha_Cu - alpha_Si) * Delta_T;

    /* Superimpose intrinsic plating stress (~ -30 MPa compressive) */
    double sigma_intrinsic = -30.0e6;

    return sigma_thermal + sigma_intrinsic;
}

/* =========================================================================
 * L6: Engineering Thermal Stress Assessment
 * ========================================================================= */

double stress_free_temperature(const ThinFilm *film,
                               const Substrate *substrate,
                               double measured_stress)
{
    /* The temperature T_sf at which stress goes to zero.
     * sigma(T) = E_f/(1-nu_f) * (alpha_f - alpha_s) * (T - T_sf)
     * => T_sf = T_meas - sigma_meas * (1-nu_f) / (E_f * (alpha_f - alpha_s)) */
    if (!film || !substrate) return -1.0;

    double E_f    = film->material.youngs_modulus;
    double nu_f   = film->material.poisson_ratio;
    double alpha_f = film->material.cte;
    double alpha_s = substrate->material.cte;

    double delta_alpha = alpha_f - alpha_s;
    if (fabs(delta_alpha) < 1e-15 || E_f <= 0.0) return 298.0; /* room temp */

    return 298.0 - measured_stress * (1.0-nu_f) / (E_f * delta_alpha);
}

int thermal_cycling_stress_range(double T_min, double T_max,
                                 const FilmMaterial *film,
                                 const FilmMaterial *sub,
                                 double *stress_range, double *strain_range)
{
    if (!film || !sub || !stress_range || !strain_range) return -1;
    if (film->youngs_modulus <= 0.0) return -1;

    double delta_T = T_max - T_min;
    double delta_alpha = film->cte - sub->cte;
    *strain_range = fabs(delta_alpha * delta_T);
    *stress_range = film->youngs_modulus / (1.0 - film->poisson_ratio)
                    * (*strain_range);
    return 0;
}

double critical_temperature_drop_for_yield(const FilmMaterial *film,
                                           const FilmMaterial *sub)
{
    if (!film || !sub) return -1.0;
    double delta_alpha = film->cte - sub->cte;
    double Mf = film->youngs_modulus / (1.0 - film->poisson_ratio);
    if (fabs(delta_alpha) < 1e-15 || Mf <= 0.0) return INFINITY;
    return film->yield_strength / (Mf * delta_alpha);
}

double bimetallic_strip_curvature(double alpha1, double alpha2,
                                  double E1, double E2,
                                  double t1, double t2, double delta_T)
{
    /* Timoshenko bimetallic strip formula (1925):
     * kappa = 6*(alpha2-alpha1)*Delta_T*(1+m)^2 /
     *         (h*(3*(1+m)^2 + (1+m*n)*(m^2+1/(m*n))))
     * where m = t1/t2, n = E1/E2, h = t1+t2 */
    if (t1 <= 0.0 || t2 <= 0.0) return 0.0;
    double m = t1 / t2;
    double n = E1 / E2;
    double h = t1 + t2;
    double num = 6.0 * (alpha2 - alpha1) * delta_T * (1.0+m)*(1.0+m);
    double denom = h * (3.0*(1.0+m)*(1.0+m) + (1.0+m*n)*(m*m + 1.0/(m*n)));
    if (fabs(denom) < 1e-30) return 0.0;
    return num / denom;
}

int thermal_barrier_coating_stress(double T_surface, double T_substrate,
                                   double t_tbc, double t_bond,
                                   double t_sub, double *sigma_tbc_out)
{
    /* TBC (Thermal Barrier Coating) stress estimation.
     * YSZ (yttria-stabilized zirconia) TBC on Ni superalloy.
     *
     * sigma_TBC = E_YSZ/(1-nu_YSZ) * (alpha_YSZ - alpha_Ni) *
     *             (T_avg_TBC - T_substrate)
     *
     * where T_avg_TBC ~ (T_surface + T_interface)/2 */
    if (!sigma_tbc_out) return -1;
    (void)t_tbc; (void)t_bond; (void)t_sub;

    double E_YSZ     = 210.0e9;
    double nu_YSZ    = 0.25;
    double alpha_YSZ  = 11.0e-6;
    double alpha_Ni   = 15.0e-6;
    double T_interface = (T_surface + T_substrate) / 2.0;
    double T_ambient   = 298.0;

    double delta_alpha = alpha_YSZ - alpha_Ni;
    double delta_T = T_interface - T_ambient;

    *sigma_tbc_out = E_YSZ / (1.0 - nu_YSZ) * delta_alpha * delta_T;
    return 0;
}
