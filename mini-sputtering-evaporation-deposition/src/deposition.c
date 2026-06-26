/**
 * @file deposition.c
 * @brief Thin Film Deposition Implementation
 *
 * Implements deposition rate calculations, QCM monitoring (Sauerbrey and
 * Z-match), thickness uniformity evaluation, sticking coefficients,
 * and film growth mode classification.
 *
 * References:
 *   - Sauerbrey, G. (1959) Z. Phys. 155, 206
 *   - Lu & Lewis (1972) J. Appl. Phys. 43, 4385
 *   - Movchan & Demchishin (1969) Fiz. Met. Metalloved. 28, 653
 */

#include "deposition.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#define DEP_NA 6.02214076e23
#define DEP_R  8.314462618

/* ============================================================================
 * L2: Basic Rate Computations
 * ===========================================================================*/

int dep_rate_from_mass_flux(double mass_flux, double rho_film, double *R_out)
{
    if (R_out == NULL) return -1;
    if (rho_film <= 0.0) return -1;
    if (mass_flux < 0.0) return -1;

    /* R = Phi_mass / rho_film   [m/s] */
    *R_out = mass_flux / rho_film;
    return 0;
}

int dep_rate_convert(double rate_ms, double *rate_As, double *rate_nm_min,
                      double *rate_um_hr)
{
    /* Conversion factors:
     * 1 m/s = 1e10 Angstrom/s
     * 1 m/s = 6e10 nm/min
     * 1 m/s = 3.6e9 um/hour
     */
    if (rate_As)     *rate_As     = rate_ms * 1.0e10;
    if (rate_nm_min) *rate_nm_min = rate_ms * 6.0e10;
    if (rate_um_hr)  *rate_um_hr  = rate_ms * 3.6e9;
    return 0;
}

int dep_time_for_thickness(double target_thickness, double rate,
                            double *t_out)
{
    if (t_out == NULL) return -1;
    if (target_thickness <= 0.0 || rate <= 0.0) return -1;

    /* t = d / R */
    *t_out = target_thickness / rate;
    return 0;
}

int dep_thickness_from_rate(double rate, double time, double *d_out)
{
    if (d_out == NULL) return -1;
    if (rate < 0.0 || time < 0.0) return -1;

    /* d = R * t */
    *d_out = rate * time;
    return 0;
}

int dep_arrival_rate(const DepositionParams *params, double dep_rate,
                      double *arrival_out)
{
    if (params == NULL || arrival_out == NULL) return -1;
    if (dep_rate <= 0.0) return -1;

    /* J = R * rho * N_A / M   [atoms/(m^2*s)]
     *
     * Derivation:
     *   atoms/(m^2*s) = (m/s) * (kg/m^3) * (atoms/mol) / (kg/mol)
     */
    *arrival_out = dep_rate * params->film_density * DEP_NA
                 / params->molar_mass;

    return 0;
}

int dep_monolayer_time(double arrival_flux, double site_density,
                        double *t_ML_out)
{
    if (t_ML_out == NULL) return -1;
    if (arrival_flux <= 0.0 || site_density <= 0.0) return -1;

    /* t_ML = N_sites / J
     *
     * N_sites ~ 1e19 atoms/m^2 for close-packed surfaces
     * At 1 Angstrom/s, t_ML ~ 1 second
     */
    *t_ML_out = site_density / arrival_flux;
    return 0;
}

/* ============================================================================
 * L3: Uniformity and Effective Rate
 * ===========================================================================*/

int dep_uniformity(const double *thickness, size_t n,
                    double *uniformity_out, double *non_uniformity_pct)
{
    if (thickness == NULL) return -1;
    if (n < 2) return -1;

    double t_min = thickness[0], t_max = thickness[0];
    double t_sum = 0.0;

    for (size_t i = 0; i < n; i++) {
        double t = thickness[i];
        if (t < t_min) t_min = t;
        if (t > t_max) t_max = t;
        t_sum += t;
    }

    double t_avg = t_sum / (double)n;

    /* Uniformity metric 1: t_min/t_max (industry standard) */
    if (uniformity_out) {
        *uniformity_out = (t_max > 0.0) ? (t_min / t_max) : 0.0;
    }

    /* Non-uniformity: (t_max - t_min)/t_avg * 100%
     * Semiconductor industry target: < 5% for most processes
     */
    if (non_uniformity_pct) {
        if (t_avg > 0.0) {
            *non_uniformity_pct = (t_max - t_min) / t_avg * 100.0;
        } else {
            *non_uniformity_pct = 0.0;
        }
    }

    return 0;
}

int dep_effective_rate(double incident_rate, double sticking_coeff,
                        double *R_eff_out)
{
    if (R_eff_out == NULL) return -1;
    if (incident_rate < 0.0 || sticking_coeff < 0.0
        || sticking_coeff > 1.0) return -1;

    /* R_eff = alpha * R_incident
     *
     * alpha = sticking coefficient (probability an incident atom sticks)
     * alpha ~ 1 for most metals on similar surfaces at low temperature
     * alpha < 1 for high-temperature substrates, dissimilar materials
     */
    *R_eff_out = incident_rate * sticking_coeff;
    return 0;
}

int dep_net_rate(double R_dep, double Y_resput, double J_ion,
                  double resput_fraction, double *R_net_out)
{
    if (R_net_out == NULL) return -1;
    if (R_dep < 0.0 || Y_resput < 0.0 || J_ion < 0.0) return -1;
    if (resput_fraction < 0.0 || resput_fraction > 1.0) return -1;

    /* Net deposition rate accounting for resputtering:
     * R_net = R_dep - R_resput
     * R_resput = Y_resput * J_ion * fraction / rho
     *
     * Resputtering occurs when energetic particles (reflected neutrals,
     * negative ions) bombard the growing film and remove atoms.
     */
    double R_resput = 0.0;
    /* Note: the exact R_resput requires film density. For this
     * simplified model, we assume the resputter yield and ion flux
     * already include density normalization.
     */
    R_resput = Y_resput * J_ion * resput_fraction / 1.0e28; /* approximate rho */

    *R_net_out = R_dep - R_resput;
    if (*R_net_out < 0.0) *R_net_out = 0.0;

    return 0;
}

/* ============================================================================
 * L4: Film Density Model — Movchan-Demchishin Zone Model
 * ===========================================================================*/

int dep_density_ratio(double T_sub, double T_melt, double *rho_ratio,
                       int *zone_out)
{
    if (rho_ratio == NULL) return -1;
    if (T_sub <= 0.0 || T_melt <= 0.0) return -1;

    double T_ratio = T_sub / T_melt;

    /* Movchan-Demchishin Structure Zone Model:
     *
     * Zone 1 (T/T_m < 0.3): Porous, tapered columns with domed tops.
     *   Low adatom mobility. rho/rho0 ~ 0.5-0.8
     *
     * Zone 2 (0.3 < T/T_m < 0.5): Dense columnar grains.
     *   Surface diffusion dominates. rho/rho0 ~ 0.9-1.0
     *
     * Zone 3 (T/T_m > 0.5): Recrystallized, equiaxed grains.
     *   Bulk diffusion dominates. rho/rho0 ~ 1.0
     *
     * Empirical density model (Thornton, 1974):
     *   rho/rho0 = 1 - (1 - rho_min) * exp(-k * T_ratio)
     */
    double rho_min = 0.6;
    double k = 5.0;

    *rho_ratio = 1.0 - (1.0 - rho_min) * exp(-k * T_ratio);

    if (*rho_ratio > 1.0) *rho_ratio = 1.0;
    if (*rho_ratio < rho_min) *rho_ratio = rho_min;

    if (zone_out) {
        if (T_ratio < 0.3)      *zone_out = 1;
        else if (T_ratio < 0.5) *zone_out = 2;
        else                     *zone_out = 3;
    }

    return 0;
}

int dep_surface_coverage(double arrival_flux, double atom_area,
                          double time, double *coverage_out)
{
    if (coverage_out == NULL) return -1;
    if (arrival_flux < 0.0 || atom_area <= 0.0 || time < 0.0) return -1;

    /* Poisson random deposition model:
     * coverage = 1 - exp(-J * A_atom * t)
     *
     * This is the fraction of surface covered by at least one atom.
     * Does not account for surface diffusion or nucleation.
     */
    double lambda = arrival_flux * atom_area * time;

    if (lambda > 700.0) {
        *coverage_out = 1.0;
    } else {
        *coverage_out = 1.0 - exp(-lambda);
    }

    return 0;
}

/* ============================================================================
 * L5: Quartz Crystal Microbalance (QCM)
 * ===========================================================================*/

int dep_qcm_frequency_shift(const QCMParams *qcm, double mass_per_area,
                             double *df_out)
{
    if (qcm == NULL || df_out == NULL) return -1;
    if (qcm->f0 <= 0.0 || qcm->active_area <= 0.0) return -1;

    /* Sauerbrey equation:
     * df = -2 * f0^2 * dm_A / sqrt(rho_q * mu_q)
     *
     * where dm_A = mass per unit area [kg/m^2]
     *       rho_q = 2648 kg/m^3 (AT-cut quartz)
     *       mu_q = 2.947e10 Pa
     *
     * Valid for df/f0 < 2% (elastic, thin film regime)
     */
    double Z_q = sqrt(qcm->density_quartz * qcm->shear_modulus);
    *df_out = -2.0 * qcm->f0 * qcm->f0 * mass_per_area / Z_q;

    return 0;
}

int dep_qcm_mass_from_shift(const QCMParams *qcm, double df,
                             double *mass_per_area_out)
{
    if (qcm == NULL || mass_per_area_out == NULL) return -1;
    if (qcm->f0 <= 0.0) return -1;

    /* Inverse Sauerbrey:
     * dm_A = -df * sqrt(rho_q * mu_q) / (2 * f0^2)
     */
    double Z_q = sqrt(qcm->density_quartz * qcm->shear_modulus);
    *mass_per_area_out = -df * Z_q / (2.0 * qcm->f0 * qcm->f0);

    return 0;
}

int dep_qcm_thickness_z_match(const QCMParams *qcm, double df,
                               double rho_film, double *thickness_out)
{
    if (qcm == NULL || thickness_out == NULL) return -1;
    if (qcm->f0 <= 0.0 || rho_film <= 0.0) return -1;

    /* Z-match equation (Lu & Lewis, 1972):
     *
     * d_film = (Z_q / (2*pi * f_c * Z_film * rho_film)) *
     *          atan(Z_film/Z_q * tan(pi * (f_q - f_c)/f_q))
     *
     * Simplified form (Miller & Bolef):
     * d = (N_q * rho_q / (pi * Z * rho_film * f_c)) *
     *     atan(Z * tan(pi * (f_q - f_c)/f_q))
     *
     * where:
     *   f_q = f0 = unloaded frequency
     *   f_c = f0 + df = loaded frequency
     *   Z = Z_film / Z_quartz = acoustic impedance ratio
     *   N_q = f_q * t_q = frequency constant (~1.668e5 Hz*cm for AT-cut)
     *
     * This is accurate for df/f0 up to ~40%.
     */
    double Z_q = qcm->Z_quartz;
    double Z_f = qcm->Z_film;
    if (Z_q <= 0.0 || Z_f <= 0.0) return -1;
    double Z_ratio = Z_f / Z_q;

    double f_c = qcm->f0 + df;
    if (f_c <= 0.0) return -1;

    double arg = Z_ratio * tan(M_PI * (qcm->f0 - f_c) / qcm->f0);

    /* Bound the argument to avoid singularities */
    if (arg > 1e10) arg = 1e10;
    if (arg < -1e10) arg = -1e10;

    double N_q = qcm->f0 * 0.5; /* approximate, more precisely:
                                   N_q = f0 * sqrt(rho_q/mu_q)/2 */
    double factor = N_q * qcm->density_quartz
                   / (M_PI * Z_ratio * rho_film * f_c);

    *thickness_out = factor * atan(arg);

    return 0;
}

int dep_tooling_factor(double thick_qcm, double thick_substrate,
                        double *tf_out)
{
    if (tf_out == NULL) return -1;
    if (thick_substrate <= 0.0 || thick_qcm <= 0.0) return -1;

    /* Tooling factor = thickness at QCM / thickness at substrate
     *
     * Accounts for:
     * 1. Different geometric positions
     * 2. Different angles of incidence
     * 3. Different sticking coefficients (if T_QCM != T_sub)
     *
     * TF > 1: QCM sees more flux than substrate (closer to source)
     * TF < 1: QCM sees less flux
     */
    *tf_out = thick_qcm / thick_substrate;
    return 0;
}

int dep_tooling_correct_rate(double R_qcm, double tooling_factor,
                              double *R_substrate_out)
{
    if (R_substrate_out == NULL) return -1;
    if (tooling_factor <= 0.0) return -1;

    /* R_substrate = R_QCM / TF */
    *R_substrate_out = R_qcm / tooling_factor;
    return 0;
}

/* ============================================================================
 * L6: Mass, Contamination, and Growth Mode
 * ===========================================================================*/

int dep_total_mass(double rho_film, double area, double thickness,
                    double *mass_out)
{
    if (mass_out == NULL) return -1;
    if (rho_film <= 0.0 || area <= 0.0 || thickness < 0.0) return -1;

    /* m = rho * A * d   [kg] */
    *mass_out = rho_film * area * thickness;
    return 0;
}

int dep_contamination_ratio(double P_gas, double T, double M_gas,
                              double dep_flux, double *ratio_out)
{
    if (ratio_out == NULL) return -1;
    if (T <= 0.0 || M_gas <= 0.0) return -1;

    if (P_gas <= 0.0 || dep_flux <= 0.0) {
        *ratio_out = 0.0;
        return 0;
    }

    /* Gas impingement rate: Z_gas = P * N_A / sqrt(2*pi*M*R*T) */
    double Z_gas = P_gas * DEP_NA
                  / sqrt(2.0 * M_PI * M_gas * DEP_R * T);

    /* Contamination ratio = Z_gas / J_dep
     *
     * Lower is better. For high-purity films, want ratio < 1e-3.
     * At P=1e-6 Pa with R_dep=1 nm/s: ratio ~ 1e-6 (very clean)
     * At P=1e-2 Pa with R_dep=1 nm/s: ratio ~ 0.01 (significant contamination)
     */
    *ratio_out = Z_gas / dep_flux;
    return 0;
}

int dep_optimal_distance(double substrate_radius, double U_min,
                          double *h_opt)
{
    if (h_opt == NULL) return -1;
    if (substrate_radius <= 0.0 || U_min <= 0.0 || U_min >= 1.0) return -1;

    /* Point source over stationary flat substrate:
     * d(r)/d(0) = 1 / (1 + (r/h)^2)^(3/2)
     *
     * At r = r_sub: d/d0 = U_min
     * => U_min = 1 / (1 + (r_sub/h)^2)^(3/2)
     * => (r_sub/h)^2 = U_min^(-2/3) - 1
     * => h = r_sub / sqrt(U_min^(-2/3) - 1)
     */
    double arg = pow(U_min, -2.0/3.0) - 1.0;
    if (arg <= 0.0) {
        *h_opt = INFINITY; /* requires infinite distance */
        return 0;
    }

    *h_opt = substrate_radius / sqrt(arg);
    return 0;
}

int dep_collection_efficiency(double substrate_area, double distance,
                               double cos_theta, double *eta_out)
{
    if (eta_out == NULL) return -1;
    if (distance <= 0.0 || substrate_area <= 0.0) return -1;

    /* Collection efficiency = fraction of evaporated material
     * that lands on the substrate.
     *
     * For a point source:
     *   eta = (A_sub * cos_theta) / (2 * pi * d^2)
     *
     * This is the solid angle fraction subtended by the substrate.
     *
     * Typical values: 1-10% for single substrate without focusing.
     */
    double solid_angle = substrate_area * cos_theta / (distance * distance);

    /* Total emission into hemisphere = 2*pi */
    *eta_out = solid_angle / (2.0 * M_PI);

    if (*eta_out > 1.0) *eta_out = 1.0;
    if (*eta_out < 0.0) *eta_out = 0.0;

    return 0;
}

int dep_growth_mode(double gamma_film, double gamma_interface,
                     double gamma_substrate, int *mode_out)
{
    if (mode_out == NULL) return -1;
    if (gamma_film <= 0.0 || gamma_substrate <= 0.0) return -1;

    /* Film growth modes from surface energy balance:
     *
     * Volmer-Weber (3D island growth):  gamma_f + gamma_i > gamma_s
     *   — Film atoms bond more strongly to each other than to substrate
     *   — Occurs when film and substrate are dissimilar
     *   — Examples: Au on SiO2, Ag on NaCl
     *
     * Frank-van der Merwe (2D layer-by-layer): gamma_f + gamma_i <= gamma_s
     *   — Film wets the substrate
     *   — Occurs for homoepitaxy or similar materials
     *   — Examples: Si on Si, GaAs on GaAs
     *
     * Stranski-Krastanov (mixed): initially layer-by-layer, then islands
     *   — Strain energy accumulates, eventually relieved by island formation
     *   — Examples: Ge on Si (4.2% lattice mismatch), InAs on GaAs (7%)
     *
     * Wetting condition: gamma_s - gamma_f - gamma_i > 0 => layer growth
     */
    double wetting = gamma_substrate - gamma_film - gamma_interface;

    if (wetting >= 0.0) {
        *mode_out = 2; /* Frank-van der Merwe (layer-by-layer) */
    } else if (wetting > -0.5 * gamma_film) {
        *mode_out = 3; /* Stranski-Krastanov (mixed) */
    } else {
        *mode_out = 1; /* Volmer-Weber (island) */
    }

    return 0;
}
