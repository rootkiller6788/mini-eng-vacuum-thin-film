/**
 * @file thin_film_stress.c
 * @brief Implementation of thin film stress analysis
 *
 * This file implements the fundamental models of stress in thin films:
 *   - Stoney equation (classical and generalized variants)
 *   - Intrinsic stress origins (grain coalescence, atomic peening)
 *   - Stress tensor analysis (von Mises, principal, deviatoric)
 *   - Failure criteria and critical thickness
 *   - Stress relaxation and energy storage
 *
 * Each function implements an independent physical concept from the
 * thin film mechanics literature.
 *
 * References:
 *   - Stoney, G.G. (1909) Proc. R. Soc. Lond. A 82:172
 *   - Nix, W.D. & Clemens, B.M. (1999) J. Mater. Res. 14:3467
 *   - Freund, L.B. & Suresh, S. (2003) Thin Film Materials, Cambridge
 *   - Ohring, M. (2002) Materials Science of Thin Films, 2nd Ed
 *   - Eshelby, J.D. (1957) Proc. R. Soc. Lond. A 241:376
 *   - Matthews, J.W. & Blakeslee, A.E. (1974) J. Cryst. Growth 27:118
 */

#include "thin_film_stress.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <stdio.h>

#define R_GAS             8.314462618
#define PI                3.14159265358979323846
#define MAX_ITER_CRIT_THK 100
#define TOL_CRIT_THK      1e-9

/* =========================================================================
 * L1: Initialize/Create Stress Structures
 * ========================================================================= */

void film_stress_init(FilmStress *s)
{
    if (!s) return;
    s->sigma_xx     = 0.0;
    s->sigma_yy     = 0.0;
    s->sigma_xy     = 0.0;
    s->sigma_eq     = 0.0;
    s->sigma_hydro  = 0.0;
    s->principal_1  = 0.0;
    s->principal_2  = 0.0;
    s->max_shear    = 0.0;
    s->sign         = STRESS_ZERO;
}

void film_stress_from_biaxial(double sigma_xx, double sigma_yy, FilmStress *s)
{
    if (!s) return;
    s->sigma_xx = sigma_xx;
    s->sigma_yy = sigma_yy;
    s->sigma_xy = 0.0;
    double vm2 = sigma_xx*sigma_xx - sigma_xx*sigma_yy + sigma_yy*sigma_yy;
    s->sigma_eq = sqrt(vm2 > 0.0 ? vm2 : 0.0);
    s->sigma_hydro = (sigma_xx + sigma_yy) / 3.0;
    double avg  = (sigma_xx + sigma_yy) / 2.0;
    double diff = (sigma_xx - sigma_yy) / 2.0;
    double R    = sqrt(diff*diff);
    s->principal_1 = avg + R;
    s->principal_2 = avg - R;
    s->max_shear   = R;
    if (sigma_xx < -1e-12 && sigma_yy < -1e-12)
        s->sign = STRESS_COMPRESSIVE;
    else if (sigma_xx > 1e-12 && sigma_yy > 1e-12)
        s->sign = STRESS_TENSILE;
    else if (fabs(sigma_xx) < 1e-12 && fabs(sigma_yy) < 1e-12)
        s->sign = STRESS_ZERO;
    else if (sigma_xx * sigma_yy < 0.0) {
        if (fabs(sigma_xx) >= fabs(sigma_yy))
            s->sign = (sigma_xx > 0.0) ? STRESS_TENSILE : STRESS_COMPRESSIVE;
        else
            s->sign = (sigma_yy > 0.0) ? STRESS_TENSILE : STRESS_COMPRESSIVE;
    }
}

const char *stress_sign_name(StressSign sign)
{
    switch (sign) {
        case STRESS_TENSILE:     return "Tensile (+)";
        case STRESS_COMPRESSIVE: return "Compressive (-)";
        case STRESS_ZERO:        return "Stress-free (0)";
        default:                 return "Unknown";
    }
}

/* =========================================================================
 * L2: Stoney Equation -- Classical & Generalized
 * ========================================================================= */

int stoney_stress(const ThinFilm *film, const Substrate *substrate,
                  double *sigma_out)
{
    if (!film || !substrate || !sigma_out) return -1;
    if (film->thickness <= 0.0) return -1;

    double E_s_val = substrate->material.youngs_modulus;
    double nu_s_val = substrate->material.poisson_ratio;
    double t_sub    = substrate->material.density; /* convention: density stores thickness */

    if (E_s_val <= 0.0 || nu_s_val <= -1.0 || nu_s_val >= 0.5 || t_sub <= 0.0)
        return -1;

    double delta_kappa = substrate->curvature_final - substrate->curvature_initial;
    double denominator = 6.0 * (1.0 - nu_s_val) * film->thickness;
    if (fabs(denominator) < 1e-30) return -1;

    *sigma_out = (E_s_val * t_sub * t_sub) / denominator * delta_kappa;
    return 0;
}

int stoney_generalized(const ThinFilm *film, const Substrate *substrate,
                       double *sigma_out, double *correction_factor)
{
    if (!film || !substrate || !sigma_out) return -1;

    double E_f  = film->material.youngs_modulus;
    double nu_f = film->material.poisson_ratio;
    double t_f  = film->thickness;
    double E_s  = substrate->material.youngs_modulus;
    double nu_s = substrate->material.poisson_ratio;
    double t_s  = substrate->material.density;

    if (E_f <= 0.0 || E_s <= 0.0 || t_f <= 0.0 || t_s <= 0.0) return -1;
    if (nu_f <= -1.0 || nu_f >= 0.5 || nu_s <= -1.0 || nu_s >= 0.5) return -1;

    double M_f = E_f / (1.0 - nu_f);
    double M_s = E_s / (1.0 - nu_s);

    double delta_kappa = substrate->curvature_final - substrate->curvature_initial;
    double sigma_classical = (E_s * t_s * t_s) / (6.0 * (1.0 - nu_s) * t_f) * delta_kappa;
    double delta = (M_f * t_f) / (M_s * t_s);
    double denom = 1.0 + 4.0 * delta;
    if (fabs(denom) < 1e-30) return -1;

    *sigma_out = sigma_classical / denom;
    if (correction_factor) *correction_factor = delta;
    return 0;
}

int wafer_bow_to_curvature(double bow_delta, double wafer_diam, double *curvature)
{
    if (!curvature || wafer_diam <= 0.0) return -1;
    if (fabs(bow_delta) < 1e-15) { *curvature = 0.0; return 0; }
    double D2 = wafer_diam * wafer_diam;
    double R  = (D2 + 4.0 * bow_delta * bow_delta) / (8.0 * fabs(bow_delta));
    *curvature = (bow_delta > 0.0 ? 1.0 : -1.0) / R;
    return 0;
}

/* =========================================================================
 * L3: Stress Components & Tensor Analysis
 * ========================================================================= */

double von_mises_stress(double s1, double s2, double s3)
{
    double d12 = s1 - s2, d23 = s2 - s3, d31 = s3 - s1;
    return sqrt(0.5 * (d12*d12 + d23*d23 + d31*d31));
}

double strain_energy_density(double stress, double E, double nu, int biaxial)
{
    if (E <= 0.0) return -1.0;
    return biaxial ? stress*stress*(1.0-nu)/E : 0.5*stress*stress/E;
}

double stress_relaxation(double sigma_0, double t, double T,
                         double Q_activation, double tau_0)
{
    if (tau_0 <= 0.0 || T <= 0.0) return sigma_0;
    double tau = tau_0 * exp(Q_activation / (R_GAS * T));
    return sigma_0 * exp(-t / tau);
}

double biaxial_modulus(double E, double nu)
{
    if (nu >= 1.0 || nu <= -1.0) return -1.0;
    return E / (1.0 - nu);
}

double plane_strain_modulus(double E, double nu)
{
    if (nu >= 1.0 || nu <= -1.0) return -1.0;
    return E / (1.0 - nu * nu);
}
/* =========================================================================
 * L4: Intrinsic Stress Origins
 * ========================================================================= */

double intrinsic_stress_grain_coalescence(double delta_gamma, double grain_size,
                                          double E, double nu)
{
    (void)E;
    if (grain_size <= 0.0 || nu >= 1.0 || nu <= -1.0) return 0.0;
    return 2.0 * delta_gamma / (grain_size * (1.0 - nu));
}

double intrinsic_stress_atomic_peening(double defect_fraction,
                                       double particle_energy,
                                       double E_threshold,
                                       double E, double nu)
{
    if (defect_fraction <= 0.0 || particle_energy <= 0.0 ||
        E_threshold <= 0.0 || E <= 0.0 || nu >= 1.0) return 0.0;
    double k = 0.015;
    double Mf = E / (1.0 - nu);
    double energy_ratio = particle_energy / E_threshold;
    return -k * Mf * sqrt(energy_ratio) * defect_fraction;
}

int incremental_stress(const double *thickness_array,
                       const double *stress_array, size_t n,
                       double *sigma_thk_grad)
{
    if (!thickness_array || !stress_array || !sigma_thk_grad || n < 2)
        return -1;

    double *sigma_thk = (double *)malloc(n * sizeof(double));
    if (!sigma_thk) return -1;

    for (size_t i = 0; i < n; i++)
        sigma_thk[i] = stress_array[i] * thickness_array[i];

    double sum_t = 0.0, sum_st = 0.0, sum_t2 = 0.0, sum_st_t = 0.0;
    for (size_t i = 0; i < n; i++) {
        double ti = thickness_array[i], si = sigma_thk[i];
        sum_t += ti; sum_st += si; sum_t2 += ti*ti; sum_st_t += ti*si;
    }

    double denom = (double)n * sum_t2 - sum_t * sum_t;
    if (fabs(denom) < 1e-30) { free(sigma_thk); return -1; }

    *sigma_thk_grad = ((double)n * sum_st_t - sum_t * sum_st) / denom;
    free(sigma_thk);
    return 0;
}

double eshelby_inclusion_stress(double misfit_strain, double aspect_ratio,
                                double E, double nu)
{
    (void)nu;
    if (E <= 0.0 || aspect_ratio <= 0.0 || aspect_ratio > 1.0) return 0.0;
    return E * misfit_strain * aspect_ratio;
}

/* =========================================================================
 * L5: Failure Criteria & Yield
 * ========================================================================= */

int stress_yield_check(double stress, const FilmMaterial *material,
                       int criterion)
{
    if (!material || material->yield_strength <= 0.0) return -1;
    double sigma_eff = fabs(stress);
    double sigma_y   = material->yield_strength;
    if (criterion == 0) return (sigma_eff >= sigma_y) ? 1 : 0;
    else return (sigma_eff >= sigma_y) ? 1 : 0;
}

double critical_thickness_misfit(double misfit_strain, double burgers_vector,
                                 double nu)
{
    if (misfit_strain <= 0.0 || burgers_vector <= 0.0 || nu >= 0.5 || nu <= -1.0)
        return -1.0;

    double prefactor = burgers_vector / (4.0 * PI * misfit_strain);
    double factor = (1.0 - nu * 0.25) / (1.0 + nu);
    double h_c = burgers_vector / misfit_strain;

    for (int iter = 0; iter < MAX_ITER_CRIT_THK; iter++) {
        double h_new = prefactor * factor * log(h_c / burgers_vector + 1.0);
        if (h_new <= 0.0) break;
        double rel_change = fabs(h_new - h_c) / h_c;
        h_c = h_new;
        if (rel_change < TOL_CRIT_THK) break;
    }
    return h_c;
}

double stress_intensity_factor(double stress, double crack_length,
                               double geometry_Y)
{
    if (crack_length < 0.0 || geometry_Y <= 0.0) return -1.0;
    if (crack_length == 0.0) return 0.0;
    return geometry_Y * stress * sqrt(PI * crack_length);
}

double critical_stress_for_crack(double fracture_toughness,
                                 double crack_length, double geometry_Y)
{
    if (fracture_toughness <= 0.0 || crack_length <= 0.0 || geometry_Y <= 0.0)
        return -1.0;
    return fracture_toughness / (geometry_Y * sqrt(PI * crack_length));
}
/* =========================================================================
 * L6-L7: Engineering Utilities
 * ========================================================================= */

int wafer_bow_from_stress(double film_stress, double film_thickness,
                          const Substrate *substrate, double wafer_diameter,
                          double *bow_out)
{
    if (!substrate || !bow_out || film_thickness <= 0.0) return -1;

    double E_s = substrate->material.youngs_modulus;
    double nu_s = substrate->material.poisson_ratio;
    double t_s  = substrate->material.density;

    if (E_s <= 0.0 || t_s <= 0.0) return -1;

    double kappa = film_stress * 6.0 * (1.0 - nu_s) * film_thickness
                   / (E_s * t_s * t_s);
    *bow_out = wafer_diameter * wafer_diameter * kappa / 8.0;
    return 0;
}

double curvature_radius_from_stress(double sigma_f, double t_f,
                                    double E_s, double nu_s, double t_s)
{
    if (t_f <= 0.0 || E_s <= 0.0 || t_s <= 0.0 || fabs(sigma_f) < 1e-15)
        return INFINITY;
    double kappa = sigma_f * 6.0 * (1.0 - nu_s) * t_f / (E_s * t_s * t_s);
    if (fabs(kappa) < 1e-20) return INFINITY;
    return 1.0 / kappa;
}

double coherent_epitaxial_stress(double a_film, double a_substrate,
                                 double E_f, double nu_f)
{
    if (a_film <= 0.0 || a_substrate <= 0.0 || E_f <= 0.0) return 0.0;
    double misfit = (a_substrate - a_film) / a_film;
    return E_f / (1.0 - nu_f) * misfit;
}

double stored_elastic_energy(double stress, double E, double nu,
                             double area, double thickness)
{
    if (E <= 0.0 || area <= 0.0 || thickness <= 0.0) return -1.0;
    return stress * stress * (1.0 - nu) / E * area * thickness;
}

int stress_depth_profile(const double *etch_depth, const double *curvature,
                         size_t n, double *stress_profile,
                         double E_s, double nu_s, double t_s)
{
    if (!etch_depth || !curvature || !stress_profile || n < 2) return -1;
    if (E_s <= 0.0 || t_s <= 0.0) return -1;

    double *sigma_thk = (double *)malloc(n * sizeof(double));
    if (!sigma_thk) return -1;

    double coeff = E_s / (6.0 * (1.0 - nu_s));
    for (size_t i = 0; i < n; i++) {
        double t_rem = t_s - etch_depth[i];
        sigma_thk[i] = (t_rem > 0.0) ? coeff * t_rem * t_rem * curvature[i] : 0.0;
    }

    for (size_t i = 0; i < n; i++) {
        if (i == 0) {
            double dz = etch_depth[1] - etch_depth[0];
            stress_profile[i] = (fabs(dz) > 1e-15)
                                ? (sigma_thk[1] - sigma_thk[0]) / dz : 0.0;
        } else if (i == n-1) {
            double dz = etch_depth[i] - etch_depth[i-1];
            stress_profile[i] = (fabs(dz) > 1e-15)
                                ? (sigma_thk[i] - sigma_thk[i-1]) / dz : 0.0;
        } else {
            double dz = etch_depth[i+1] - etch_depth[i-1];
            stress_profile[i] = (fabs(dz) > 1e-15)
                                ? (sigma_thk[i+1] - sigma_thk[i-1]) / dz : 0.0;
        }
    }

    free(sigma_thk);
    return 0;
}

double hydrostatic_stress(const FilmStress *sigma)
{
    if (!sigma) return 0.0;
    return (sigma->sigma_xx + sigma->sigma_yy) / 3.0;
}

int deviatoric_stress(const FilmStress *sigma, FilmStress *dev)
{
    if (!sigma || !dev) return -1;

    double sigma_h = hydrostatic_stress(sigma);
    dev->sigma_xx = sigma->sigma_xx - sigma_h;
    dev->sigma_yy = sigma->sigma_yy - sigma_h;
    double dev_zz  = -sigma_h;
    dev->sigma_xy = sigma->sigma_xy;
    dev->sigma_hydro = 0.0;

    double s_xx = dev->sigma_xx, s_yy = dev->sigma_yy,
           s_zz = dev_zz, s_xy = dev->sigma_xy;
    double J2 = 0.5 * (s_xx*s_xx + s_yy*s_yy + s_zz*s_zz) + s_xy*s_xy;
    dev->sigma_eq = sqrt(3.0 * J2);

    double avg  = (s_xx + s_yy) / 2.0;
    double diff = (s_xx - s_yy) / 2.0;
    double R    = sqrt(diff*diff + s_xy*s_xy);
    dev->principal_1 = avg + R;
    dev->principal_2 = avg - R;
    dev->max_shear   = R;
    dev->sign = sigma->sign;
    return 0;
}
