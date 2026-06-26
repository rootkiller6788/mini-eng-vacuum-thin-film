/**
 * @file evaporation.c
 * @brief Thermal and E-beam Evaporation Implementation
 *
 * Implements Hertz-Knudsen evaporation theory, Knudsen cell effusion,
 * vapor pressure correlations (Antoine, Clausius-Clapeyron),
 * thickness distribution from various source geometries,
 * and e-beam evaporation power calculations.
 *
 * References:
 *   - Ohring (2002) "Materials Science of Thin Films", Ch. 3
 *   - Knudsen, M. (1909) Ann. Phys. 29, 179
 *   - Holland, L. (1956) "Vacuum Deposition of Thin Films"
 */

#include "evaporation.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ============================================================================
 * L1: Material Database — Common Evaporants
 * ===========================================================================*/

Evaporant evap_material_Al(void)
{
    Evaporant m;
    m.molar_mass = 0.026982;
    m.density = 2700.0;
    m.A_antoine = 12.33;
    m.B_antoine = 16430.0;
    m.C_antoine = 0.0;  /* log10(P[Pa]) = A - B/T */
    m.H_vap = 294.0e3;       /* J/mol */
    m.T_melt = 933.47;
    m.T_boil = 2792.0;
    m.alpha_stick = 0.95;
    snprintf(m.name, sizeof(m.name), "Aluminum");
    return m;
}

Evaporant evap_material_Cu(void)
{
    Evaporant m;
    m.molar_mass = 0.063546;
    m.density = 8960.0;
    m.A_antoine = 12.43;
    m.B_antoine = 17600.0;
    m.C_antoine = 0.0;
    m.H_vap = 300.4e3;
    m.T_melt = 1357.77;
    m.T_boil = 2835.0;
    m.alpha_stick = 0.90;
    snprintf(m.name, sizeof(m.name), "Copper");
    return m;
}

Evaporant evap_material_Au(void)
{
    Evaporant m;
    m.molar_mass = 0.196967;
    m.density = 19300.0;
    m.A_antoine = 12.24;
    m.B_antoine = 19000.0;
    m.C_antoine = 0.0;
    m.H_vap = 324.0e3;
    m.T_melt = 1337.33;
    m.T_boil = 3129.0;
    m.alpha_stick = 0.98;
    snprintf(m.name, sizeof(m.name), "Gold");
    return m;
}

Evaporant evap_material_Ag(void)
{
    Evaporant m;
    m.molar_mass = 0.107868;
    m.density = 10490.0;
    m.A_antoine = 12.15;
    m.B_antoine = 14400.0;
    m.C_antoine = 0.0;
    m.H_vap = 258.0e3;
    m.T_melt = 1234.93;
    m.T_boil = 2435.0;
    m.alpha_stick = 0.92;
    snprintf(m.name, sizeof(m.name), "Silver");
    return m;
}

Evaporant evap_material_Cr(void)
{
    Evaporant m;
    m.molar_mass = 0.051996;
    m.density = 7190.0;
    m.A_antoine = 12.45;
    m.B_antoine = 19800.0;
    m.C_antoine = 0.0;
    m.H_vap = 339.5e3;
    m.T_melt = 2180.0;
    m.T_boil = 2944.0;
    m.alpha_stick = 0.85;
    snprintf(m.name, sizeof(m.name), "Chromium");
    return m;
}

Evaporant evap_material_SiO(void)
{
    Evaporant m;
    m.molar_mass = 0.044085;
    m.density = 2130.0;
    m.A_antoine = 12.80;
    m.B_antoine = 19200.0;
    m.C_antoine = 0.0;
    m.H_vap = 330.0e3;
    m.T_melt = 1700.0;
    m.T_boil = 2150.0;   /* sublimation */
    m.alpha_stick = 0.75;
    snprintf(m.name, sizeof(m.name), "SiO");
    return m;
}

/* ============================================================================
 * L2: Vapor Pressure — Antoine and Clausius-Clapeyron
 * ===========================================================================*/

int evap_vapor_pressure_antoine(const Evaporant *mat, double T,
                                 double *P_out)
{
    if (mat == NULL || P_out == NULL) return -1;
    if (T <= 0.0) return -1;

    /* Antoine equation (simplified form):
     * log10(P) = A - B/(T + C)   [P in Pa, T in K]
     *
     * When C=0, reduces to simplified log10(P) = A - B/T.
     * Valid only in the temperature range where parameters were fitted.
     */
    double log10_P = mat->A_antoine - mat->B_antoine / (T + mat->C_antoine);

    /* Result already in Pa */
    *P_out = pow(10.0, log10_P);

    return 0;
}

int evap_vapor_pressure_clausius(const Evaporant *mat, double T,
                                  double T_ref, double P_ref,
                                  double *P_out)
{
    if (mat == NULL || P_out == NULL) return -1;
    if (T <= 0.0 || T_ref <= 0.0 || P_ref <= 0.0) return -1;

    /* Clausius-Clapeyron integrated form (assuming constant H_vap):
     * ln(P2/P1) = -(H_vap/R) * (1/T2 - 1/T1)
     */
    double exponent = -(mat->H_vap / EVAP_R_GAS) * (1.0/T - 1.0/T_ref);

    if (exponent > 700.0) {
        *P_out = INFINITY;
    } else if (exponent < -700.0) {
        *P_out = 0.0;
    } else {
        *P_out = P_ref * exp(exponent);
    }

    return 0;
}

/* ============================================================================
 * L3: Hertz-Knudsen Evaporation Flux
 * ===========================================================================*/

int evap_hertz_knudsen_flux(const Evaporant *mat, double T,
                             double P_ambient, double alpha_v,
                             double *flux_mass, double *flux_molecular)
{
    if (mat == NULL) return -1;
    if (T <= 0.0) return -1;
    if (alpha_v < 0.0 || alpha_v > 1.0) alpha_v = 1.0;

    /* Equilibrium vapor pressure at source temperature */
    double P_eq;
    if (evap_vapor_pressure_antoine(mat, T, &P_eq) != 0) return -1;

    /* Hertz-Knudsen equation:
     * Phi_mass = alpha_v * (P_eq - P_ambient) * sqrt(M/(2*pi*R*T))
     *
     * This is the net mass flux [kg/(m^2*s)] from the evaporant surface.
     *
     * Derived from kinetic theory: the effusion rate of molecules
     * through a plane in a gas at equilibrium.
     */
    double P_net = P_eq - P_ambient;
    if (P_net <= 0.0) {
        /* No net evaporation (ambient pressure >= vapor pressure) */
        if (flux_mass) *flux_mass = 0.0;
        if (flux_molecular) *flux_molecular = 0.0;
        return 0;
    }

    double factor = sqrt(mat->molar_mass / (2.0 * M_PI * EVAP_R_GAS * T));

    if (flux_mass) {
        *flux_mass = alpha_v * P_net * factor;
    }

    if (flux_molecular) {
        /* Molecular flux = mass_flux / (mass_per_molecule)
         *                = mass_flux * N_A / molar_mass */
        if (flux_mass) {
            *flux_molecular = *flux_mass * EVAP_NA / mat->molar_mass;
        } else {
            double mf = alpha_v * P_net * factor;
            *flux_molecular = mf * EVAP_NA / mat->molar_mass;
        }
    }

    return 0;
}

int evap_knudsen_cell_flux(const Evaporant *mat, const EvapSource *src,
                            double T, double P_chamber, EvapResult *result)
{
    if (mat == NULL || src == NULL || result == NULL) return -1;
    if (T <= 0.0 || src->orifice_area <= 0.0) return -1;

    memset(result, 0, sizeof(EvapResult));
    result->source_temp = T;

    /* Vapor pressure inside Knudsen cell (equilibrium) */
    double P_eq;
    if (evap_vapor_pressure_antoine(mat, T, &P_eq) != 0) return -1;
    result->vapor_pressure = P_eq;

    /* Clausing factor for finite channel */
    double K_c = 1.0;
    if (src->cell_length > 0.0) {
        double r_orifice = sqrt(src->orifice_area / M_PI);
        if (r_orifice > 0.0) {
            evap_clausing_factor(src->cell_length, r_orifice, &K_c);
        }
    }

    /* Free molecular flow through orifice:
     * Q_mol = K_c * A_orifice * (P_eq - P_chamber) / sqrt(2*pi*M*R*T)
     *
     * This is the molecular flow rate [molecules/s] from the cell.
     */
    double dm = P_eq - P_chamber;
    if (dm <= 0.0) return 0;

    double denom = sqrt(2.0 * M_PI * mat->molar_mass * EVAP_R_GAS * T);
    double mol_flow = K_c * src->orifice_area * dm / denom;  /* [mol/s] */

    result->molecular_flux = mol_flow * EVAP_NA;  /* [molecules/s] */
    result->evaporation_flux = mol_flow / src->orifice_area; /* [mol/(m^2*s)] */
    result->arrival_rate = 0.0;  /* computed separately with geometry */
    result->deposition_rate = 0.0;

    return 0;
}

int evap_clausing_factor(double length, double radius, double *K_c)
{
    if (K_c == NULL) return -1;
    if (radius <= 0.0) return -1;

    if (length <= 0.0) {
        *K_c = 1.0; /* thin orifice */
        return 0;
    }

    /* Clausing factor for cylindrical tube:
     * K_c = (1 + 0.375 * L/r)^(-1)  for L/r < 10
     *
     * More accurate (Dushman):
     * K_c = 1 - 0.5*(L/r) / (1 + (L/r)^2)^(1/2) for short tubes
     *
     * Universal (Cole, 1976):
     * K_c = 20 + 8*(L/r) / (20 + 19*(L/r) + 3*(L/r)^2)  for L/r < 20
     */
    double lr = length / radius;

    if (lr < 10.0) {
        *K_c = 1.0 / (1.0 + 0.375 * lr);
    } else {
        /* Long tube approximation (fully developed molecular flow) */
        *K_c = (8.0 * radius) / (3.0 * length);
    }

    if (*K_c > 1.0) *K_c = 1.0;
    if (*K_c < 0.0) *K_c = 0.0;

    return 0;
}

/* ============================================================================
 * L4: Geometric Deposition Rate — Point and Small Area Sources
 * ===========================================================================*/

int evap_point_source_rate(const EvapSource *src, const Evaporant *mat,
                            double T, double x, double y, double z,
                            double *rate_out)
{
    if (src == NULL || mat == NULL || rate_out == NULL) return -1;
    if (z <= 0.0 || T <= 0.0) return -1;

    /* Point source:
     * d = (m_e * cos(theta)) / (pi * rho_film * r^2)
     *
     * where:
     *   m_e = total mass evaporation rate [kg/s]
     *   r = distance from source to (x,y,z)
     *   theta = angle between substrate normal and line-of-sight
     *
     * For a flat horizontal substrate at z, source at origin:
     *   r^2 = x^2 + y^2 + z^2
     *   cos(theta) = z / r
     */

    /* First compute the total evaporation rate */
    double P_eq, flux_mass;
    if (evap_vapor_pressure_antoine(mat, T, &P_eq) != 0) return -1;

    double factor = sqrt(mat->molar_mass / (2.0 * M_PI * EVAP_R_GAS * T));
    flux_mass = P_eq * factor;  /* free evaporation into vacuum */

    /* Total mass rate from source area */
    double m_dot = flux_mass * src->area;

    /* Geometry */
    double r2 = x*x + y*y + z*z;
    double r = sqrt(r2);
    double cos_theta = z / r;

    /* Deposition rate at (x,y,z):
     * R = (m_dot * cos_theta) / (pi * rho_film * r^2)  [m/s]
     */
    double rho_film = mat->density; /* assuming bulk density for film */
    *rate_out = (m_dot * cos_theta) / (M_PI * rho_film * r2);

    return 0;
}

int evap_small_area_rate(const EvapSource *src, const Evaporant *mat,
                          double T, double x, double y, double z,
                          double *rate_out)
{
    if (src == NULL || mat == NULL || rate_out == NULL) return -1;
    if (z <= 0.0 || T <= 0.0) return -1;

    /* Small area source (cosine emitter):
     * d = (m_e * cos(phi) * cos(theta)) / (pi * rho_film * r^2)
     *
     * where:
     *   cos(phi) = z / r (emission angle from source normal)
     *   cos(theta) = z / r (incidence angle on substrate)
     *
     * For centered geometry (source at (0,0,0), substrate parallel to xy):
     *   cos(phi) = cos(theta) = z / r
     *
     * This gives d ~ z^2 / r^4 for small area source,
     * vs d ~ z / r^3 for point source.
     */

    double P_eq, flux_mass;
    if (evap_vapor_pressure_antoine(mat, T, &P_eq) != 0) return -1;

    double factor = sqrt(mat->molar_mass / (2.0 * M_PI * EVAP_R_GAS * T));
    flux_mass = P_eq * factor;

    double m_dot = flux_mass * src->area;

    double r2 = x*x + y*y + z*z;
    double r = sqrt(r2);
    double cos_phi = z / r;
    double cos_theta = z / r;

    double rho_film = mat->density;
    *rate_out = (m_dot * cos_phi * cos_theta) / (M_PI * rho_film * r2);

    return 0;
}

int evap_center_rate(const Evaporant *mat, const EvapSource *src,
                      double T, EvapResult *result)
{
    if (mat == NULL || src == NULL || result == NULL) return -1;
    if (T <= 0.0) return -1;

    memset(result, 0, sizeof(EvapResult));
    result->source_temp = T;

    /* Vapor pressure */
    if (evap_vapor_pressure_antoine(mat, T, &result->vapor_pressure) != 0) {
        return -1;
    }

    /* Evaporation flux */
    double P_eq = result->vapor_pressure;
    double factor = sqrt(mat->molar_mass / (2.0 * M_PI * EVAP_R_GAS * T));
    result->evaporation_flux = P_eq * factor;

    /* Molecular flux */
    result->molecular_flux = result->evaporation_flux * EVAP_NA
                           / mat->molar_mass;

    /* Deposition rate at center (x=0, y=0, z=height):
     * Point source: R = m_dot / (pi * rho * h^2)
     * Small area:   R = m_dot / (pi * rho * h^2)
     *
     * where m_dot = flux_mass * A_src
     */
    double m_dot = result->evaporation_flux * src->area;
    double h = src->height;
    if (h <= 0.0) h = 0.3; /* typical distance */

    double rho_film = mat->density;
    result->deposition_rate = m_dot / (M_PI * rho_film * h * h);

    return 0;
}

/* ============================================================================
 * L5: Thickness Profiles — Stationary, Planetary, Extended
 * ===========================================================================*/

int evap_thickness_profile(const Evaporant *mat, const EvapSource *src,
                            const SubstrateConfig *sub, double T,
                            size_t n, ThicknessProfile *profile)
{
    if (mat == NULL || src == NULL || sub == NULL || profile == NULL) return -1;
    if (n < 2 || T <= 0.0) return -1;

    profile->radius_pos = (double *)calloc(n, sizeof(double));
    profile->thickness = (double *)calloc(n, sizeof(double));
    if (profile->radius_pos == NULL || profile->thickness == NULL) {
        free(profile->radius_pos);
        free(profile->thickness);
        return -1;
    }
    profile->n_points = n;

    double h = src->height;
    if (h <= 0.0) h = 0.3;

    /* Compute thickness at each radial position */
    profile->uniformity = 1.0;
    profile->avg_thickness = 0.0;
    double t_min = 1e100, t_max = -1e100;

    for (size_t i = 0; i < n; i++) {
        double r = sub->radius * (double)i / (double)(n - 1);
        profile->radius_pos[i] = r;

        /* For point source: t(r) = t0 / (1 + (r/h)^2)^(3/2) */
        double rr = r / h;
        double d_ratio;
        if (src->source_type == 0) {
            /* Point source */
            d_ratio = 1.0 / pow(1.0 + rr * rr, 1.5);
        } else {
            /* Small area source (cosine emitter) */
            d_ratio = 1.0 / ((1.0 + rr * rr) * (1.0 + rr * rr));
        }

        profile->thickness[i] = d_ratio;

        if (d_ratio < t_min) t_min = d_ratio;
        if (d_ratio > t_max) t_max = d_ratio;
        profile->avg_thickness += d_ratio;
    }

    profile->avg_thickness /= (double)n;
    if (t_max > 0.0) {
        profile->uniformity = t_min / t_max;
    }

    return 0;
}

int evap_planetary_profile(const Evaporant *mat, const EvapSource *src,
                            const SubstrateConfig *sub, double T,
                            size_t n_steps, ThicknessProfile *profile)
{
    if (mat == NULL || src == NULL || sub == NULL || profile == NULL) return -1;
    if (n_steps < 10 || T <= 0.0) return -1;

    /* For planetary rotation, the substrate rotates around its own axis
     * (omega_self) while revolving around the chamber center (omega_rev).
     *
     * Time-averaged thickness at radius r on substrate:
     *   <t(r)> = (1/2*pi) * integral_0^(2*pi) t(r, theta) d(theta)
     *
     * For a point source on the central axis:
     *   t(r)/t0 = (1 + (r/h)^2*(1 + cos(2*phi))) /
     *             (1 + (r/h)^2)^(5/2)
     */

    size_t n_sub_pts = 20;
    profile->radius_pos = (double *)calloc(n_sub_pts, sizeof(double));
    profile->thickness = (double *)calloc(n_sub_pts, sizeof(double));
    if (profile->radius_pos == NULL || profile->thickness == NULL) {
        free(profile->radius_pos);
        free(profile->thickness);
        return -1;
    }
    profile->n_points = n_sub_pts;

    double h = src->height;
    if (h <= 0.0) h = 0.3;

    for (size_t i = 0; i < n_sub_pts; i++) {
        double r = sub->radius * (double)i / (double)(n_sub_pts - 1);
        profile->radius_pos[i] = r;
        profile->thickness[i] = 0.0;

        /* Integrate over substrate revolution angle */
        for (size_t j = 0; j < n_steps; j++) {
            double phi = 2.0 * M_PI * (double)j / (double)n_steps;

            /* Position of point on substrate in chamber coordinates */
            double x_sub = r * cos(phi);
            double y_sub = r * sin(phi);

            double rr2 = x_sub*x_sub + y_sub*y_sub;
            double rr = sqrt(rr2) / h;

            double d_contrib;
            if (src->source_type == 0) {
                d_contrib = 1.0 / pow(1.0 + rr * rr, 1.5);
            } else {
                d_contrib = 1.0 / ((1.0 + rr * rr) * (1.0 + rr * rr));
            }

            profile->thickness[i] += d_contrib;
        }

        profile->thickness[i] /= (double)n_steps;
    }

    /* Compute uniformity */
    double t_min = 1e100, t_max = -1e100;
    profile->avg_thickness = 0.0;
    for (size_t i = 0; i < n_sub_pts; i++) {
        double t = profile->thickness[i];
        profile->avg_thickness += t;
        if (t < t_min) t_min = t;
        if (t > t_max) t_max = t;
    }
    profile->avg_thickness /= (double)n_sub_pts;
    profile->uniformity = (t_max > 0.0) ? (t_min / t_max) : 0.0;

    return 0;
}

/* ============================================================================
 * L6: E-beam and Transport
 * ===========================================================================*/

int evap_ebeam_power(const Evaporant *mat, double T, double rate_mass,
                      const EBeamParams *beam, double *P_required)
{
    if (mat == NULL || beam == NULL || P_required == NULL) return -1;
    if (T <= 0.0 || rate_mass < 0.0) return -1;

    /* Power balance for e-beam evaporation:
     *
     * P_total = P_heat + P_vaporize + P_radiation + P_conduction
     *
     * P_heat  = m_dot * Cp * (T - T_ambient)   [W]
     * P_vaporize = m_dot * H_vap                [W]
     * P_radiation = epsilon * sigma * A * (T^4 - T_amb^4)  [W]
     * P_conduction ~ 0 for water-cooled hearth
     *
     * where:
     *   m_dot = rate_mass [kg/s]
     *   sigma = 5.67e-8 W/(m^2*K^4) (Stefan-Boltzmann)
     *   epsilon ~ 0.2-0.4 for metals
     */

    double Cp = 900.0;  /* approximate specific heat [J/(kg*K)] */
    double T_amb = 293.0;
    double sigma = 5.670374419e-8;
    double epsilon = 0.3;
    double A_source = beam->beam_area;

    /* Specific power terms */
    double P_heat = rate_mass * Cp * (T - T_amb);
    double P_vap  = rate_mass * mat->H_vap;
    double P_rad  = epsilon * sigma * A_source * (pow(T, 4.0) - pow(T_amb, 4.0));

    *P_required = (P_heat + P_vap + P_rad) / beam->efficiency;

    return 0;
}

int evap_mean_free_path(double T, double P, double mol_diameter,
                         double *lambda_out)
{
    if (lambda_out == NULL) return -1;
    if (T <= 0.0 || P <= 0.0 || mol_diameter <= 0.0) return -1;

    /* Mean free path from kinetic theory:
     * lambda = k_B * T / (sqrt(2) * pi * d^2 * P)
     *
     * where d is the molecular collision diameter.
     *
     * Typical values for air at 300K, 1e-3 Pa:
     *   lambda ~ 7 cm (molecular flow regime)
     */
    double sqrt2 = 1.4142135623730951;
    *lambda_out = EVAP_KB * T / (sqrt2 * M_PI * mol_diameter
                                  * mol_diameter * P);

    return 0;
}

int evap_transmission_fraction(double distance, double lambda,
                                double *fraction_out)
{
    if (fraction_out == NULL) return -1;
    if (distance < 0.0 || lambda <= 0.0) return -1;

    /* Beer-Lambert-like transmission through residual gas:
     * f = exp(-d / lambda)
     *
     * Fraction of evaporated atoms that reach the substrate
     * without undergoing a gas-phase collision.
     *
     * When d/lambda << 1 (high vacuum): f ~ 1 (line-of-sight)
     * When d/lambda >> 1 (poor vacuum): f ~ 0 (diffusive transport)
     */
    *fraction_out = exp(-distance / lambda);

    return 0;
}

int evap_impingement_rate(double P, double T, double M_gas,
                           double *Z_out)
{
    if (Z_out == NULL) return -1;
    if (P <= 0.0 || T <= 0.0 || M_gas <= 0.0) {
        *Z_out = 0.0;
        return 0;
    }

    /* Impingement rate from kinetic theory:
     * Z = P / sqrt(2 * pi * M_gas * k_B * T / N_A^2)
     *
     * Simplified: Z = P * N_A / sqrt(2 * pi * M * R * T)
     *
     * This is the number of gas molecules striking unit area
     * per unit time. Each impinging molecule can be incorporated
     * as an impurity in the growing film.
     */
    double denom = sqrt(2.0 * M_PI * M_gas * EVAP_R_GAS * T);
    *Z_out = P * EVAP_NA / denom;

    return 0;
}

int evap_source_temperature(const Evaporant *mat, double target_rate,
                             double distance, double P_chamber,
                             double *T_out)
{
    if (mat == NULL || T_out == NULL) return -1;
    if (target_rate <= 0.0 || distance <= 0.0) return -1;
    (void)P_chamber;

    /* Inverse problem: find T such that deposition rate equals target.
     *
     * For a point source at distance d above substrate center:
     *   R_dep = (m_dot) / (pi * rho * d^2)
     *   m_dot = P_vap(T) * A_src * sqrt(M/(2*pi*R*T))
     *
     * We solve iteratively using bisection on T.
     */

    double T_low = mat->T_melt;
    double T_high = mat->T_boil;
    double rho = mat->density;
    double A_eff = 1.0e-4;  /* ~1 cm^2 source area */

    for (int iter = 0; iter < 100; iter++) {
        double T_mid = 0.5 * (T_low + T_high);
        double P_vap;
        if (evap_vapor_pressure_antoine(mat, T_mid, &P_vap) != 0) return -1;

        double factor = sqrt(mat->molar_mass / (2.0 * M_PI * EVAP_R_GAS * T_mid));
        double flux = P_vap * factor;
        double m_dot = flux * A_eff;
        double R_est = m_dot / (M_PI * rho * distance * distance);

        if (fabs(R_est - target_rate) / target_rate < 1e-6) {
            *T_out = T_mid;
            return 0;
        }

        if (R_est < target_rate) {
            T_low = T_mid;
        } else {
            T_high = T_mid;
        }

        if (T_high - T_low < 0.1) {
            *T_out = T_mid;
            return 0;
        }
    }

    *T_out = 0.5 * (T_low + T_high);
    return 0;
}

int evap_cosine_emission(double phi, double I0, double *I_out)
{
    if (I_out == NULL) return -1;

    /* Knudsen cosine law of emission:
     * I(phi) = I0 * cos(phi)
     *
     * where I0 is the intensity normal to the surface,
     * phi is the angle from the surface normal.
     *
     * This is the fundamental angular distribution for
     * free molecular effusion and thermal evaporation.
     */
    if (fabs(phi) >= M_PI / 2.0) {
        *I_out = 0.0;
        return 0;
    }

    *I_out = I0 * cos(phi);
    return 0;
}

int evap_extended_source_profile(const Evaporant *mat, const EvapSource *src,
                                  const SubstrateConfig *sub, double T,
                                  size_t n_radial, size_t n_angular,
                                  ThicknessProfile *profile)
{
    if (mat == NULL || src == NULL || sub == NULL || profile == NULL) return -1;
    if (n_radial < 2 || n_angular < 4 || T <= 0.0) return -1;

    profile->radius_pos = (double *)calloc(n_radial, sizeof(double));
    profile->thickness = (double *)calloc(n_radial, sizeof(double));
    if (profile->radius_pos == NULL || profile->thickness == NULL) {
        free(profile->radius_pos);
        free(profile->thickness);
        return -1;
    }
    profile->n_points = n_radial;

    double h = src->height;
    if (h <= 0.0) h = 0.3;

    /* Integrate over source area using midpoint rule in polar coordinates */
    double R_src = sqrt(src->area / M_PI);

    for (size_t i = 0; i < n_radial; i++) {
        double r_sub = sub->radius * (double)i / (double)(n_radial - 1);
        profile->radius_pos[i] = r_sub;
        profile->thickness[i] = 0.0;

        /* Integrate over source */
        double dr = R_src / (double)n_radial;
        double dtheta = 2.0 * M_PI / (double)n_angular;
        double total_weight = 0.0;

        for (size_t ir = 0; ir < n_radial; ir++) {
            double r_src = (ir + 0.5) * dr;
            for (size_t it = 0; it < n_angular; it++) {
                double theta_src = (it + 0.5) * dtheta;

                double xs = r_src * cos(theta_src);
                double ys = r_src * sin(theta_src);

                /* Distance from source element to substrate point */
                double dx = xs - r_sub;
                double dy = ys;
                double dz = h;
                double dist2 = dx*dx + dy*dy + dz*dz;
                double dist = sqrt(dist2);

                /* Cosine factors */
                double cos_phi = h / dist; /* emission angle */
                double cos_theta = h / dist; /* incidence angle */

                /* Contribution from this source element (small area source) */
                double dA = r_src * dr * dtheta;
                double contrib = (cos_phi * cos_theta / (M_PI * dist2)) * dA;
                profile->thickness[i] += contrib;
                total_weight += dA;
            }
        }

        if (total_weight > 0.0) {
            profile->thickness[i] /= total_weight;
        }
    }

    /* Normalize and compute uniformity */
    double t0 = profile->thickness[0];
    double t_min = 1e100, t_max = -1e100;
    profile->avg_thickness = 0.0;

    for (size_t i = 0; i < n_radial; i++) {
        if (t0 > 0.0) profile->thickness[i] /= t0;
        double t = profile->thickness[i];
        profile->avg_thickness += t;
        if (t < t_min) t_min = t;
        if (t > t_max) t_max = t;
    }
    profile->avg_thickness /= (double)n_radial;
    profile->uniformity = (t_max > 0.0) ? (t_min / t_max) : 0.0;

    return 0;
}

void evap_thickness_profile_free(ThicknessProfile *profile)
{
    if (profile == NULL) return;
    free(profile->radius_pos);
    free(profile->thickness);
    profile->radius_pos = NULL;
    profile->thickness = NULL;
    profile->n_points = 0;
}
