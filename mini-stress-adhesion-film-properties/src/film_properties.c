/**
 * @file film_properties.c
 * @brief Thin Film Mechanical Properties - Nanoindentation, Hardness, Modulus
 *
 * Implements the Oliver-Pharr nanoindentation method, substrate effect
 * corrections (King, Saha-Nix), Hall-Petch grain size strengthening,
 * Nix-Gao GND hardness model, and engineering property estimation.
 *
 * The Oliver-Pharr method is the gold standard for measuring hardness H
 * and elastic modulus E of thin films using instrumented indentation:
 *
 *   H = P_max / A_c          (hardness from projected contact area)
 *   E_r = sqrt(pi)/(2*beta*sqrt(A_c)) * S    (reduced modulus from stiffness)
 *   1/E_r = (1-nu^2)/E + (1-nu_i^2)/E_i       (specimen + indenter)
 *
 * References:
 *   - Oliver, W.C. & Pharr, G.M. (1992) J. Mater. Res. 7:1564
 *   - Nix, W.D. & Gao, H. (1998) J. Mech. Phys. Solids 46:411
 *   - Saha, R. & Nix, W.D. (2002) Acta Mater. 50:23
 *   - Hall, E.O. (1951) Proc. Phys. Soc. B 64:747
 *   - Petch, N.J. (1953) J. Iron Steel Inst. 174:25
 *   - Tabor, D. (1951) The Hardness of Metals, Oxford
 *   - Fischer-Cripps, A.C. (2004) Nanoindentation, 2nd Ed, Springer
 */

#include "film_properties.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

#define PI 3.14159265358979323846

/* =========================================================================
 * Material property reference database
 * ========================================================================= */

static const FilmPropertyReference material_db[] = {
    {"Al (thin film)",      70.0, 0.33, 1.2,  150.0,  23.0, 25.0, 237.0,  2.7,  2.7,
     "Sputtering / Evaporation", "Si (100)"},
    {"Cu (thin film)",     130.0, 0.34, 2.5,  350.0,  17.0, 5.0,  400.0,  1.67, 8.96,
     "Electroplating / Sputtering", "Si / SiO2"},
    {"W (thin film)",      410.0, 0.28, 8.0,  800.0,   4.5, 3.0,  174.0,  5.6, 19.3,
     "CVD / Sputtering", "Si (100)"},
    {"TiN (hard coating)", 450.0, 0.25, 22.0, 2500.0,  9.4, 4.0,  29.0,  25.0,  5.4,
     "Reactive Sputtering", "Steel / Si"},
    {"DLC (diamond-like)", 200.0, 0.20, 30.0, 5000.0,  2.5, 2.0,  5.0,  1000.0, 2.0,
     "PECVD / PVD", "Steel / Si"},
    {"SiO2 (thermal)",      70.0, 0.17, 8.5,  6000.0,  0.5, 0.7,  1.4,  1e18,  2.2,
     "Thermal Oxidation", "Si (100)"},
    {"Si3N4 (LPCVD)",      300.0, 0.25, 20.0, 3000.0,  3.0, 5.0,  30.0,  1e16,  3.2,
     "LPCVD", "Si (100)"},
    {"ITO (transparent)",  120.0, 0.30, 6.0,  600.0,   8.0, 20.0, 10.0,  200.0,  7.1,
     "Sputtering", "Glass"},
    {"Au (thin film)",      78.0, 0.42, 0.8,  100.0,  14.0, 80.0, 318.0,  2.2, 19.3,
     "Evaporation / Sputtering", "Si / Glass"},
    {"Pt (thin film)",     168.0, 0.38, 3.5,  400.0,   9.0, 60.0, 72.0,  10.6, 21.4,
     "Sputtering", "Si / Al2O3"},
    {"Cr (thin film)",     280.0, 0.21, 8.0,  900.0,   6.2, 20.0, 94.0,  12.9,  7.2,
     "Sputtering / Evaporation", "Glass / Si"},
    {"Ni (thin film)",     200.0, 0.31, 5.0,  600.0,  13.0, 70.0, 91.0,  6.8,  8.9,
     "Electroplating / Sputtering", "Cu / Si"},
    {"Ta (barrier)",       186.0, 0.34, 6.0,  700.0,   6.5, 200.0, 57.0, 13.0, 16.6,
     "Sputtering", "Si / SiO2"},
    {"Ti (adhesion layer)", 116.0, 0.32, 3.0,  400.0,  8.6, 55.0, 22.0, 43.0,  4.5,
     "Sputtering", "Si / SiO2"},
    {"Al2O3 (sapphire)",   400.0, 0.23, 25.0, 5000.0,  8.0, 3.5,  35.0,  1e16,  3.9,
     "ALD / Sputtering", "Si / Metal"},
    {"ZnO (piezoelectric)", 140.0, 0.30, 5.0,  500.0,   4.0, 1.0,  50.0,  100.0,  5.6,
     "Sputtering", "Si / Sapphire"},
    {"Mo (refractory)",    330.0, 0.31, 6.0,  800.0,   5.0, 20.0, 138.0,  5.2, 10.2,
     "Sputtering", "Glass / Si"},
    {"Ru (electrode)",     450.0, 0.25, 12.0, 1500.0,  6.5, 30.0, 117.0,  7.1, 12.4,
     "ALD / Sputtering", "Si / SiO2"},
    {NULL, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, NULL, NULL}
};

/* =========================================================================
 * L1: Naming Utilities
 * ========================================================================= */

const char *indenter_type_name(IndenterType tip)
{
    switch (tip) {
        case INDENTER_BERKOVICH:   return "Berkovich (triangular pyramid)";
        case INDENTER_VICKERS:     return "Vickers (square pyramid)";
        case INDENTER_CUBE_CORNER: return "Cube Corner";
        case INDENTER_CONICAL:     return "Conical (70.3 deg half-angle)";
        case INDENTER_SPHERICAL:   return "Spherical";
        default:                    return "Unknown";
    }
}

/* =========================================================================
 * L2: Oliver-Pharr Nanoindentation Analysis
 * ========================================================================= */

/** Contact depth by Oliver-Pharr method:
 *  h_c = h_max - epsilon * P_max / S
 *  where epsilon = 0.75 for Berkovich (paraboloid of revolution)
 *        epsilon = 0.72 for conical
 *        epsilon = 1.0  for flat punch */
double contact_depth_oliver_pharr(double h_max, double P_max, double S,
                                  double epsilon)
{
    if (S <= 0.0) return h_max;
    double h_c = h_max - epsilon * P_max / S;
    return (h_c > 0.0) ? h_c : 0.0;
}

/** Projected contact area for ideal Berkovich indenter.
 *  A_c = 24.56 * h_c^2  (theoretical, no tip rounding)
 *  With tip rounding: A_c = 24.56*h_c^2 + C1*h_c + C2*h_c^{1/2} + ... */
double projected_area_berkovich(double h_c)
{
    if (h_c <= 0.0) return 0.0;
    return 24.56 * h_c * h_c;
}

double projected_area_vickers(double h_c)
{
    if (h_c <= 0.0) return 0.0;
    return 24.504 * h_c * h_c;
}

double projected_area_cube_corner(double h_c)
{
    if (h_c <= 0.0) return 0.0;
    return 2.598 * h_c * h_c;
}

double projected_area_conical(double h_c, double half_angle)
{
    if (h_c <= 0.0 || half_angle <= 0.0) return 0.0;
    double tan_alpha = tan(half_angle);
    return PI * h_c * h_c * tan_alpha * tan_alpha;
}

double projected_area_spherical(double h_c, double R)
{
    if (h_c <= 0.0 || R <= 0.0) return 0.0;
    if (h_c >= 2.0 * R) return PI * R * R; /* fully penetrated */
    return PI * (2.0 * R * h_c - h_c * h_c);
}

/** Reduced modulus from unloading stiffness:
 *  E_r = sqrt(pi) / (2 * beta * sqrt(A_c)) * S
 *  beta = 1.034 for Berkovich, 1.012 for Vickers, 1.0 for conical */
double reduced_modulus_from_stiffness(double S, double A_c, double beta)
{
    if (A_c <= 0.0 || beta <= 0.0) return -1.0;
    return sqrt(PI) / (2.0 * beta * sqrt(A_c)) * S;
}

/** Extract specimen modulus from reduced modulus:
 *  1/E_r = (1-nu_s^2)/E_s + (1-nu_i^2)/E_i
 *  => E_s = (1-nu_s^2) / (1/E_r - (1-nu_i^2)/E_i) */
double specimen_modulus_from_reduced(double E_r, double nu_specimen,
                                     double E_i, double nu_i)
{
    if (E_r <= 0.0 || E_i <= 0.0) return -1.0;
    double term = 1.0/E_r - (1.0 - nu_i*nu_i)/E_i;
    if (term <= 0.0) return -1.0;  /* indenter is softer than specimen */
    return (1.0 - nu_specimen * nu_specimen) / term;
}

int oliver_pharr_analysis(const IndentationData *data,
                          double indenter_modulus, double indenter_poisson,
                          IndenterType tip, OliverPharrResult *result)
{
    if (!data || !result || data->n_points < 2) return -1;
    if (indenter_modulus <= 0.0) return -1;

    result->indenter_modulus = indenter_modulus;
    result->indenter_poisson = indenter_poisson;
    result->tip_type = tip;

    /* Tip shape factor beta */
    switch (tip) {
        case INDENTER_BERKOVICH:  result->tip_beta = 1.034; break;
        case INDENTER_VICKERS:    result->tip_beta = 1.012; break;
        case INDENTER_CUBE_CORNER:
        case INDENTER_CONICAL:
        default:                  result->tip_beta = 1.000; break;
    }

    /* Contact depth (epsilon = 0.75 for Berkovich) */
    double epsilon = 0.75;
    double S = data->contact_stiffness;
    double P_max = data->max_load;
    double h_max = data->max_displacement;

    result->contact_depth = contact_depth_oliver_pharr(h_max, P_max, S, epsilon);

    /* Projected contact area */
    switch (tip) {
        case INDENTER_BERKOVICH:
            result->contact_area = projected_area_berkovich(result->contact_depth);
            break;
        case INDENTER_VICKERS:
            result->contact_area = projected_area_vickers(result->contact_depth);
            break;
        case INDENTER_CUBE_CORNER:
            result->contact_area = projected_area_cube_corner(result->contact_depth);
            break;
        case INDENTER_CONICAL:
            result->contact_area = projected_area_conical(result->contact_depth,
                                                          70.3 * PI/180.0);
            break;
        case INDENTER_SPHERICAL:
            result->contact_area = projected_area_spherical(result->contact_depth, 1e-6);
            break;
        default:
            return -1;
    }

    if (result->contact_area <= 0.0) return -1;

    /* Hardness: H = P_max / A_c */
    result->hardness = P_max / result->contact_area;

    /* Reduced modulus */
    result->reduced_modulus = reduced_modulus_from_stiffness(
        S, result->contact_area, result->tip_beta);

    /* Specimen modulus */
    result->specimen_modulus = specimen_modulus_from_reduced(
        result->reduced_modulus, 0.25, /* assume nu=0.25 for unknown */
        result->indenter_modulus, result->indenter_poisson);

    /* Energy ratio: elastic work / total work */
    result->elastic_work = 0.5 * P_max * (h_max - data->residual_depth);
    result->plastic_work = 0.5 * P_max * data->residual_depth;
    double total_work = result->elastic_work + result->plastic_work;
    result->elastic_recovery_ratio = (total_work > 0.0)
        ? result->elastic_work / total_work : 0.0;

    /* H/E_r: wear resistance indicator (Leyland-Matthews, 2000) */
    result->hardness_to_modulus = (result->reduced_modulus > 0.0)
        ? result->hardness / result->reduced_modulus : 0.0;

    return 0;
}

/* =========================================================================
 * L3: Substrate Effect Correction
 * ========================================================================= */

/** King (1987) substrate correction factor for film-only hardness.
 *
 *  H_f = H_c + (H_c - H_s) * exp(-(a/t_f)^2 / chi)
 *
 * where a = contact radius, t_f = film thickness,
 * chi is an empirical factor ~ 2-4 depending on material pair.
 *
 * Reference: King, R.B. (1987) Int. J. Solids Struct. 23:1657 */
double king_substrate_correction(double a, double t_f, double E_f,
                                 double E_s, double nu_f, double nu_s)
{
    (void)E_f; (void)E_s; (void)nu_f; (void)nu_s;
    if (t_f <= 0.0 || a <= 0.0) return 1.0;
    double ratio = a / t_f;
    double chi = 3.0;  /* empirical, depends on E_f/E_s */
    return exp(-ratio * ratio / chi);
}

/** Saha-Nix weighting function for film-only modulus extraction.
 *  E_eff = E_s + (E_f - E_s) * Phi(xi)
 *  where xi = a/t_f (contact radius / film thickness).
 *
 *  Phi(xi) = 2/pi * arctan(xi) + xi/(2*pi*(1-nu)^2)*[(1-2*nu)*xi*arctan(xi)
 *            - (1-2*nu)*ln(1+xi^2) - nu*(1+nu)*xi^2/(1+xi^2)]
 *
 *  We provide a simplified empirical fit.
 *
 *  Reference: Saha, R. & Nix, W.D. (2002) Acta Mater. 50:23 */
double saha_nix_weight_function(double xi, int for_modulus)
{
    if (xi <= 0.0) return 0.0;
    (void)for_modulus;
    /* Empirical Saha-Nix weighting for modulus (for_modulus=1) */
    double xi2 = xi * xi;
    double phi = 2.0/PI * atan(xi)
        + 0.5 * xi2 / (PI * (1.0 + xi2) * (1.0 + xi2))
        * (1.0 - 2.0*0.25) * (1.0 - log(1.0 + xi2)/(1.0 + xi2));
    return phi;
}

int film_only_properties(const OliverPharrResult *composite,
                         double film_thickness, double contact_depth,
                         double substrate_modulus, double substrate_hardness,
                         FilmOnlyProperties *film_only)
{
    if (!composite || !film_only || film_thickness <= 0.0) return -1;

    /* contact radius (used implicitly via xi ratio) */
    double xi = contact_depth / film_thickness;

    /* Saha-Nix weighting */
    double phi_E = saha_nix_weight_function(xi, 1);
    double phi_H = saha_nix_weight_function(xi, 0);

    film_only->substrate_modulus  = substrate_modulus;
    film_only->substrate_hardness = substrate_hardness;
    film_only->hardness_depth_ratio = contact_depth / film_thickness;

    /* Extract film properties from composite measurement */
    if (fabs(1.0 - phi_E) < 1e-10) {
        film_only->film_modulus = composite->specimen_modulus;
    } else {
        film_only->film_modulus = substrate_modulus +
            (composite->specimen_modulus - substrate_modulus) / phi_E;
    }

    if (fabs(1.0 - phi_H) < 1e-10) {
        film_only->film_hardness = composite->hardness;
    } else {
        film_only->film_hardness = substrate_hardness +
            (composite->hardness - substrate_hardness) / phi_H;
    }

    /* Tabor relation: H ~ 3*sigma_y for metals */
    film_only->film_yield_strength = film_only->film_hardness / 3.0;

    return 0;
}

/* =========================================================================
 * L4: Intrinsic Film Properties (Hall-Petch, Nix-Gao)
 * ========================================================================= */

/** Hall-Petch grain size strengthening:
 *  sigma_y = sigma_0 + k_HP / sqrt(d)
 *
 *  where sigma_0 is the lattice friction stress (single crystal yield),
 *  k_HP is the Hall-Petch coefficient, and d is the average grain size.
 *
 *  Reference: Hall (1951), Petch (1953) */
double hall_petch_yield(double sigma_0, double k_HP, double grain_size)
{
    if (grain_size <= 0.0) return -1.0;
    return sigma_0 + k_HP / sqrt(grain_size);
}

double hall_petch_hardness(double H_0, double k_H, double grain_size)
{
    if (grain_size <= 0.0) return -1.0;
    return H_0 + k_H / sqrt(grain_size);
}

/** Nix-Gao model for indentation size effect (ISE).
 *
 *  (H/H0)^2 = 1 + h_star/h
 *
 *  where H0 is the macroscopic (depth-independent) hardness,
 *  h_star is the characteristic material length scale:
 *    h* = (81/2) * b * alpha^2 * tan^2(theta) * (G/H_0)^2
 *
 *  Reference: Nix, W.D. & Gao, H. (1998) J. Mech. Phys. Solids 46:411 */
int nix_gao_hardness_depth(const NixGaoParams *params, double indent_depth,
                           double *H_out)
{
    if (!params || !H_out || indent_depth <= 0.0) return -1;
    if (params->macroscopic_hardness <= 0.0) return -1;

    double h_star = params->characteristic_length;
    if (h_star <= 0.0) {
        /* Compute h* from material parameters:
         * h* = (81/2) * b * alpha^2 * tan^2(theta) * (G/H_0)^2 */
        double b  = params->burgers_vector;
        double alpha = params->alpha_factor;
        double G  = params->shear_modulus;
        double H0 = params->macroscopic_hardness;
        double tan_theta = tan(70.3 * PI / 180.0); /* Berkovich half-angle */

        if (b <= 0.0 || G <= 0.0 || H0 <= 0.0) return -1;
        h_star = 40.5 * b * alpha * alpha * tan_theta * tan_theta
                 * (G / H0) * (G / H0);
    }

    double ratio = 1.0 + h_star / indent_depth;
    *H_out = params->macroscopic_hardness * sqrt(ratio);
    return 0;
}

/** Tabor empirical relation: H ~ C * sigma_y
 *  C = 2.8-3.0 for metals (Vickers), ~2.5 for glasses,
 *  > 3 for heavily work-hardened metals.
 *  Reference: Tabor, D. (1951) The Hardness of Metals, Oxford */
double tabor_hardness_yield(double hardness, double constraint_factor)
{
    if (constraint_factor <= 0.0) return -1.0;
    return hardness / constraint_factor;
}

/** Elastic recovery parameter: (1 - h_f/h_max) related to H/E.
 *  A high H/E ratio (> 0.1) is characteristic of hard,
 *  wear-resistant coatings such as DLC and TiN.
 *
 *  Reference: Leyland, A. & Matthews, A. (2000) Wear 246:1 */
double elastic_recovery_parameter(double E, double H, double nu)
{
    (void)nu;
    if (E <= 0.0) return -1.0;
    return H / E;
}

/* =========================================================================
 * L5: Engineering Property Estimation
 * ========================================================================= */

double film_density_ratio(double film_density, double bulk_density)
{
    if (bulk_density <= 0.0) return -1.0;
    return film_density / bulk_density;
}

double porosity_from_density(double measured_density, double theoretical_density)
{
    if (theoretical_density <= 0.0) return -1.0;
    double p = 1.0 - measured_density / theoretical_density;
    return (p >= 0.0 && p <= 1.0) ? p : -1.0;
}

double elastic_modulus_porosity_correction(double E_bulk, double porosity,
                                           double empirical_factor)
{
    /* E = E_bulk * (1 - p)^n where n ~ 2-4 (empirical)
     * Nielsen (1984) model: E = E_bulk * (1-p)^2 / (1 + p*(2-3*nu)) */
    if (E_bulk <= 0.0 || porosity < 0.0 || porosity >= 1.0) return -1.0;
    double n = (empirical_factor > 0.0) ? empirical_factor : 2.5;
    return E_bulk * pow(1.0 - porosity, n);
}

/** Residual stress effect on hardness:
 *  Tensile stress reduces apparent hardness,
 *  Compressive stress increases apparent hardness.
 *  Delta_H ~ -sigma_residual / C (Tabor constraint factor)
 *
 *  Reference: Suresh, S. & Giannakopoulos, A.E. (1998) Acta Mater. 46:5755 */
double residual_stress_hardness_effect(double hardness_measured,
                                       double residual_stress,
                                       double constraint_factor)
{
    if (constraint_factor <= 0.0) return hardness_measured;
    return hardness_measured - residual_stress / constraint_factor;
}

double wear_resistance_index(double H, double E)
{
    /* H/E ratio correlates with elastic strain to failure
     * and wear resistance. H/E > 0.1 implies excellent wear resistance.
     * Reference: Leyland & Matthews (2000) Wear 246:1 */
    if (E <= 0.0) return -1.0;
    return H / E;
}

double plasticity_index(double E, double H, double R_tip, double sigma_y)
{
    /* Plasticity index (Greenwood-Williamson):
     * psi = (E/H) * sqrt(sigma_y/(E*R_tip))
     * psi < 0.6: elastic contact; psi > 1: plastic contact
     * Reference: Greenwood, J.A. & Williamson, J.B.P. (1966) Proc. R. Soc. A 295:300 */
    if (H <= 0.0 || R_tip <= 0.0 || E <= 0.0 || sigma_y <= 0.0) return -1.0;
    return (E / H) * sqrt(sigma_y / (E * R_tip));
}

/* =========================================================================
 * L6-L7: Property Reference & Database
 * ========================================================================= */

const FilmPropertyReference *lookup_film_properties(const char *material_name)
{
    if (!material_name) return NULL;
    for (int i = 0; material_db[i].material_name != NULL; i++) {
        if (strstr(material_db[i].material_name, material_name))
            return &material_db[i];
    }
    return NULL;
}

int list_all_film_materials(FilmPropertyReference *buffer, size_t buffer_size)
{
    if (!buffer || buffer_size == 0) return -1;
    size_t count = 0;
    for (int i = 0; material_db[i].material_name != NULL && count < buffer_size; i++) {
        buffer[count] = material_db[i];
        count++;
    }
    return (int)count;
}

void print_film_properties(const FilmPropertyReference *ref)
{
    if (!ref) { printf("NULL reference\n"); return; }
    printf("Material: %s\n", ref->material_name);
    printf("  E = %.1f GPa, nu = %.2f, H = %.1f GPa\n",
           ref->E, ref->nu, ref->H);
    printf("  sigma_y = %.0f MPa, CTE = %.1e /K\n",
           ref->yield_stress, ref->cte * 1e-6);
    printf("  K_IC = %.1f MPa.sqrt(m), k = %.1f W/(m.K)\n",
           ref->fracture_toughness, ref->thermal_conductivity);
    printf("  rho = %.2f g/cm3, rho_elec = %.0f uOhm.cm\n",
           ref->density, ref->electrical_resistivity);
    printf("  Deposition: %s\n", ref->deposition_method);
    printf("  Substrate:  %s\n", ref->typical_substrate);
}

double estimate_fracture_toughness_from_E_H(double E, double H, double nu)
{
    /* Empirical estimate: K_IC ~ sqrt(2*E*Gamma)
     * with Gamma ~ 0.05*E*a0*(H/E)^2 from Lawn (1993)
     * Simplified: K_IC ~ E * sqrt(a0 * H/E) */
    (void)nu;
    if (E <= 0.0 || H <= 0.0) return -1.0;
    double a0 = 2.5e-10;  /* atomic spacing ~0.25 nm */
    return sqrt(2.0 * E * 0.05 * E * a0 * (H/E) * (H/E));
}

double elastic_anisotropy_ratio(double C11, double C12, double C44)
{
    /* A = 2*C44/(C11-C12) is the Zener anisotropy ratio.
     * A = 1 for isotropic material (e.g. W)
     * A = 3.2 for Cu (very anisotropic)
     * A = 1.6 for Si
     * A = 1.2 for Al
     * Reference: Zener, C. (1948) Elasticity and Anelasticity of Metals */
    double denom = C11 - C12;
    if (denom <= 0.0) return -1.0;
    return 2.0 * C44 / denom;
}

double zener_anisotropy_factor(double C44, double C11, double C12)
{
    return elastic_anisotropy_ratio(C11, C12, C44);
}
