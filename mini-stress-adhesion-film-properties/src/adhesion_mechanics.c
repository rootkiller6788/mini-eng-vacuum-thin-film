/**
 * @file adhesion_mechanics.c
 * @brief Implementation of thin film adhesion mechanics
 */

#include "adhesion_mechanics.h"
#include <math.h>
#include <stdlib.h>
#include <stdio.h>

#define R_GAS  8.314462618
#define PI     3.14159265358979323846

/* =========================================================================
 * L1: Naming Utilities
 * ========================================================================= */

const char *adhesion_failure_mode_name(AdhesionFailureMode mode)
{
    switch (mode) {
        case ADHESION_COHESIVE_FILM:      return "Cohesive in Film";
        case ADHESION_COHESIVE_SUBSTRATE: return "Cohesive in Substrate";
        case ADHESION_INTERFACIAL:        return "Interfacial (Adhesive)";
        case ADHESION_MIXED:              return "Mixed Mode";
        default:                           return "Unknown";
    }
}

const char *adhesion_test_method_name(AdhesionTestMethod method)
{
    switch (method) {
        case ADHESION_TEST_SCRATCH:          return "Scratch Test";
        case ADHESION_TEST_PEEL:             return "Peel Test";
        case ADHESION_TEST_INDENTATION:      return "Indentation (Superlayer)";
        case ADHESION_TEST_FOUR_POINT:       return "4-Point Bend (Maszara)";
        case ADHESION_TEST_BLISTER:          return "Blister Test";
        case ADHESION_TEST_PULL_OFF:         return "Pull-Off Test";
        case ADHESION_TEST_SCRATCH_ACOUSTIC: return "Scratch with AE";
        default:                              return "Unknown";
    }
}

/* =========================================================================
 * L2: Work of Adhesion & Surface Energy
 * ========================================================================= */

double work_of_adhesion_dupre(double gamma_f, double gamma_s, double gamma_fs)
{
    return gamma_f + gamma_s - gamma_fs;
}

double interface_energy_from_contact_angle(double gamma_s, double gamma_f,
                                           double contact_angle)
{
    double cos_theta = cos(contact_angle);
    if (cos_theta > 1.0) cos_theta = 1.0;
    if (cos_theta < -1.0) cos_theta = -1.0;
    return gamma_s - gamma_f * cos_theta;
}

double energy_release_rate_from_K(double K_I, double K_II, double E_eff)
{
    if (E_eff <= 0.0) return -1.0;
    return (K_I * K_I + K_II * K_II) / E_eff;
}

double mode_mixity_phase_angle(double K_I, double K_II)
{
    if (fabs(K_I) < 1e-20) return (K_II >= 0.0 ? PI/2.0 : -PI/2.0);
    return atan2(K_II, K_I);
}

double critical_buckle_stress(double E_f, double nu_f,
                              double film_thickness,
                              double blister_half_width)
{
    if (E_f <= 0.0 || film_thickness <= 0.0 || blister_half_width <= 0.0)
        return -1.0;
    double coeff = PI * PI / 12.0;
    double ps_mod = E_f / (1.0 - nu_f * nu_f);
    double ratio = film_thickness / blister_half_width;
    return coeff * ps_mod * ratio * ratio;
}

double buckle_delamination_G(double stress, double sigma_c,
                             double E_f, double nu_f,
                             double film_thickness)
{
    if (E_f <= 0.0 || film_thickness <= 0.0) return -1.0;
    double pf = (1.0 - nu_f * nu_f) * film_thickness / (6.0 * E_f);
    return pf * (stress - sigma_c) * (stress + 3.0 * sigma_c);
}

/* =========================================================================
 * L3: Adhesion Measurement Methods
 * ========================================================================= */

double adhesion_from_scratch(double L_c, double E_f,
                             double film_thickness, double scratch_width)
{
    if (E_f <= 0.0 || film_thickness <= 0.0 || scratch_width <= 0.0)
        return -1.0;
    return (L_c * L_c) / (2.0 * E_f * film_thickness
                          * scratch_width * scratch_width);
}

int adhesion_scratch_analysis(ScratchResult *result, const FilmMaterial *film)
{
    if (!result || !film) return -1;
    if (film->youngs_modulus <= 0.0 || result->tip_radius <= 0.0) return -1;

    double mu    = result->friction_coefficient;
    double Lc    = result->critical_load;
    double R     = result->tip_radius;
    double E_eff = film->youngs_modulus
                   / (1.0 - film->poisson_ratio * film->poisson_ratio);
    double t_f   = film->density;
    if (t_f <= 0.0) return -1;

    result->adhesion_energy = (mu * Lc) * (mu * Lc)
        / (2.0 * PI * PI * R * R * E_eff * t_f);
    return 0;
}

double adhesion_from_peel(double peel_force, double peel_angle)
{
    return peel_force * (1.0 - cos(peel_angle));
}

int adhesion_indentation_delam(IndentationDelamResult *result)
{
    if (!result || result->film_thickness <= 0.0) return -1;

    double sigma_r = result->residual_stress;
    double t_f     = result->film_thickness;
    double nu_f    = 0.25;
    double E_f     = result->indenter_radius;
    if (E_f <= 0.0) return -1;

    result->adhesion_energy = (1.0 - nu_f * nu_f)
        * sigma_r * sigma_r * t_f / (2.0 * E_f);
    return 0;
}

int adhesion_four_point_bend(FourPointBendResult *result, double E, double nu)
{
    if (!result || E <= 0.0) return -1;
    if (result->beam_width <= 0.0 || result->beam_thickness <= 0.0) return -1;

    double P = result->critical_load;
    double L = result->load_span;
    double b = result->beam_width;
    double h = result->beam_thickness;

    double numerator = 21.0 * P * P * L * L * (1.0 - nu * nu);
    double denominator = 16.0 * E * b * b * h * h * h;

    if (denominator <= 0.0) return -1;
    result->adhesion_energy = numerator / denominator;
    result->phase_angle = atan(1.0 / 0.8) * 180.0 / PI;

    return 0;
}

int adhesion_blister_test(BlisterResult *blister)
{
    if (!blister || blister->blister_radius <= 0.0
        || blister->film_thickness <= 0.0) return -1;

    double a = blister->blister_radius;

    if (blister->is_pressure_loaded) {
        double p = blister->blister_pressure;
        double delta = blister->blister_height;
        blister->adhesion_energy = 0.625 * p * delta;
    } else {
        double F = blister->blister_pressure;
        double delta = blister->blister_height;
        blister->adhesion_energy = 0.375 * F * delta / (PI * a * a);
    }
    return 0;
}

/* =========================================================================
 * L4-L5: Fracture Mechanics of Interfaces
 * ========================================================================= */

double residual_stress_driving_force(double stress, double film_thickness,
                                     double E_f, double nu_f)
{
    (void)nu_f;
    if (E_f <= 0.0 || film_thickness <= 0.0) return -1.0;
    return 0.5 * stress * stress * film_thickness / E_f;
}

double mode_adjusted_toughness(double Gamma_Ic, double psi, double lambda)
{
    double effective_psi = (1.0 - lambda) * psi;
    double tan_val = tan(effective_psi);
    return Gamma_Ic * (1.0 + tan_val * tan_val);
}

int dundurs_parameters(double mu1, double nu1, double mu2, double nu2,
                       double *alpha, double *beta, int plane_strain)
{
    if (!alpha || !beta || mu1 <= 0.0 || mu2 <= 0.0) return -1;

    double kappa1, kappa2;
    if (plane_strain) {
        kappa1 = 3.0 - 4.0 * nu1;
        kappa2 = 3.0 - 4.0 * nu2;
    } else {
        kappa1 = (3.0 - nu1) / (1.0 + nu1);
        kappa2 = (3.0 - nu2) / (1.0 + nu2);
    }

    double denom = mu1 * (kappa2 + 1.0) + mu2 * (kappa1 + 1.0);
    if (fabs(denom) < 1e-30) return -1;

    *alpha = (mu1*(kappa2+1.0) - mu2*(kappa1+1.0)) / denom;
    *beta  = (mu1*(kappa2-1.0) - mu2*(kappa1-1.0)) / denom;

    return 0;
}

/* =========================================================================
 * L6-L7: Engineering Adhesion Assessment
 * ========================================================================= */

int delamination_risk(double stress, double film_thickness,
                      double E_f, double nu_f, double interface_toughness)
{
    if (film_thickness <= 0.0 || E_f <= 0.0 || interface_toughness <= 0.0)
        return -1;
    (void)nu_f;
    double G = 0.5 * stress * stress * film_thickness / E_f;
    return (G >= interface_toughness) ? 1 : 0;
}

double critical_thickness_delamination(double stress, double E_f,
                                       double nu_f,
                                       double interface_toughness)
{
    if (E_f <= 0.0 || interface_toughness <= 0.0 || fabs(stress) < 1e-15)
        return -1.0;
    return 2.0 * interface_toughness * E_f
           / (stress * stress * (1.0 - nu_f));
}

double adhesion_degradation(double Gamma_0, double t_exposure,
                            double tau_degrad)
{
    if (tau_degrad <= 0.0) return Gamma_0;
    return Gamma_0 * exp(-t_exposure / tau_degrad);
}

double adhesion_thermal_degradation(double Gamma_0, double T, double t,
                                    double k0, double Ea)
{
    if (T <= 0.0 || k0 <= 0.0) return Gamma_0;
    double rate = k0 * exp(-Ea / (R_GAS * T));
    double degraded = Gamma_0 * (1.0 - rate * t);
    return (degraded > 0.0) ? degraded : 0.0;
}

int surface_energy_owens_wendt(double gamma_L_d, double gamma_L_p,
                               double contact_angle, double gamma_L,
                               double *gamma_S_d, double *gamma_S_p)
{
    if (!gamma_S_d || !gamma_S_p || gamma_L <= 0.0) return -1;

    double cos_theta = cos(contact_angle);
    double rhs = gamma_L * (1.0 + cos_theta) / 2.0;
    double denom = sqrt(gamma_L_d) + sqrt(gamma_L_p);

    if (fabs(denom) < 1e-15) return -1;

    double sqrt_gamma = rhs / denom;
    double gamma_S = sqrt_gamma * sqrt_gamma;

    *gamma_S_d = gamma_S * 0.5;
    *gamma_S_p = gamma_S * 0.5;

    return 0;
}

double spreading_parameter(double gamma_s, double gamma_f, double gamma_fs)
{
    return gamma_s - (gamma_f + gamma_fs);
}
