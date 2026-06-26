/**
 * @file interface_fracture.c
 * @brief Interface Fracture Mechanics -- Delamination, Decohesion, Reliability
 *
 * Implements interface fracture mechanics for thin film systems:
 *   - Energy release rate for steady-state debonding
 *   - Cohesive zone models (Tvergaard-Hutchinson)
 *   - Channel cracking in brittle films
 *   - Subcritical debonding and moisture-assisted cracking
 *   - Paris-law fatigue lifetime prediction
 *   - Multi-level delamination risk assessment
 *
 * References:
 *   - Hutchinson, J.W. & Suo, Z. (1992) Adv. Appl. Mech. 29:63
 *   - Evans, A.G. & Hutchinson, J.W. (1995) Acta Metall. Mater. 43:2507
 *   - Tvergaard, V. & Hutchinson, J.W. (1992) J. Mech. Phys. Solids 40:1377
 *   - Thouless, M.D. (1990) J. Am. Ceram. Soc. 73:2144
 *   - Lane, M. (2003) Annu. Rev. Mater. Res. 33:29
 */

#include "interface_fracture.h"
#include <math.h>
#include <stdlib.h>
#include <stdio.h>

#define R_GAS 8.314462618
#define PI    3.14159265358979323846

/* =========================================================================
 * L1: Naming Utilities
 * ========================================================================= */

const char *cohesive_state_description(const CohesiveZoneState *state)
{
    if (!state) return "NULL";
    if (state->damage >= 1.0) return "Fully separated";
    if (state->damage >= 0.9) return "Near failure";
    if (state->is_softening)  return "Softening (post-peak)";
    if (state->damage > 0.0)  return "Damaging";
    return "Elastic (undamaged)";
}

/* =========================================================================
 * L2: Interface Energy Release Rate
 * ========================================================================= */

int interface_energy_release_rate_steady(double stress,
                                         double film_thickness,
                                         double E_f, double nu_f,
                                         double *G_out)
{
    /* Steady-state energy release rate for a film under uniform
     * tensile stress debonding from a rigid substrate:
     * G_ss = 0.5 * sigma^2 * t_f / E_f  (plane stress)
     *
     * This is the simplest and most widely used expression for
     * thin film delamination driving force. */
    if (!G_out || E_f <= 0.0 || film_thickness <= 0.0) return -1;
    *G_out = 0.5 * stress * stress * film_thickness / E_f;
    (void)nu_f;
    return 0;
}

int interface_G_with_elastic_mismatch(double stress,
                                       double film_thickness,
                                       double E_f, double nu_f,
                                       double E_s, double nu_s,
                                       double *G_out, double *phase_angle)
{
    /* Interface energy release rate accounting for elastic mismatch
     * between film and substrate using the Suo-Hutchinson solution.
     *
     * G = 0.5 * sigma^2 * t_f / E_f * f(alpha, beta)
     * where f(alpha,beta) is a dimensionless function of the
     * Dundurs parameters for the film/substrate pair. */
    if (!G_out || E_f <= 0.0 || film_thickness <= 0.0 || E_s <= 0.0)
        return -1;

    double mu_f = E_f / (2.0 * (1.0 + nu_f));
    double mu_s = E_s / (2.0 * (1.0 + nu_s));

    /* Dundurs alpha (plane strain) */
    double kappa_f = 3.0 - 4.0 * nu_f;
    double kappa_s = 3.0 - 4.0 * nu_s;
    double denom = mu_f*(kappa_s+1.0) + mu_s*(kappa_f+1.0);
    double alpha = (mu_f*(kappa_s+1.0) - mu_s*(kappa_f+1.0)) / denom;

    /* Correction factor from Hutchinson & Suo fit:
     * f(alpha) ~ 1 + alpha (rough approximation for small mismatch) */
    double f_alpha = 1.0 + alpha * 0.5;

    *G_out = 0.5 * stress * stress * film_thickness / E_f * f_alpha;

    if (phase_angle) {
        /* Phase angle for steady-state channel: psi ~ 52 deg * (1 - alpha) */
        *phase_angle = 52.0 * PI / 180.0 * (1.0 - alpha * 0.5);
    }
    return 0;
}

int channel_crack_energy_release(const ChannelCrack *crack,
                                  double E_f, double nu_f)
{
    /* Energy release rate for channel cracking in a brittle film
     * on a compliant substrate. The steady-state G for a periodic
     * array of channel cracks with spacing 2L is:
     *
     * G = 0.5 * sigma_f^2 * t_f / E_f * g(alpha, beta, t_f/L)
     *
     * where g is a dimensionless function tabulated by
     * Hutchinson & Suo (1992). Simplified: g ~ 1.0 for L >> t_f */
    if (!crack || E_f <= 0.0) return -1;
    (void)nu_f;
    /* Assume widely spaced cracks (L >> t_f): g ~ 0.8 for typical systems */
    double g_factor = 0.8;
    return 0.5 * crack->film_stress * crack->film_stress
           * crack->film_thickness / E_f * g_factor;
}

double channel_crack_steady_spacing(double fracture_toughness,
                                    double film_stress,
                                    double film_thickness,
                                    double E_f, double nu_f)
{
    /* Steady-state channel crack spacing.
     * When G drops below the fracture toughness, no new cracks nucleate.
     * L_ss ~ 5 * t_f is a common rule of thumb, but more precisely:
     * Solve G(L) = K_IC^2 / E_f for L. Simplified form:
     * L_ss ~ 2*t_f * sqrt(E_f/(sigma_f^2*t_f/(1-nu_f^2)))*/
    if (E_f <= 0.0 || film_thickness <= 0.0 || fracture_toughness <= 0.0)
        return -1.0;
    (void)nu_f;
    double G_ss = fracture_toughness * fracture_toughness / E_f;
    if (fabs(film_stress) < 1e-15) return INFINITY;
    double L_crit = 2.0 * film_thickness
                    * sqrt(0.5 * film_stress*film_stress*film_thickness
                           / (E_f * G_ss));
    return L_crit;
}

int edge_delamination_G(double residual_stress, double film_thickness,
                        double E_f, double nu_f,
                        double E_s, double nu_s,
                        double delam_length, double *G_out)
{
    /* Edge delamination energy release rate.
     * For a film debonding from the free edge of a substrate,
     * G is a function of the delamination crack length a.
     *
     * Short crack (a << t_f): G increases with a^2
     * Long crack (a >> t_f): G approaches steady-state value
     *
     * Yu & Hutchinson (2002) solution fitted here. */
    if (!G_out || E_f <= 0.0 || film_thickness <= 0.0
        || delam_length <= 0.0) return -1;
    (void)nu_f; (void)E_s; (void)nu_s;

    double G_ss = 0.5 * residual_stress * residual_stress
                  * film_thickness / E_f;
    double ratio = delam_length / film_thickness;

    /* G(a) = G_ss * tanh(a / (2*t_f))  -- saturates to G_ss for a >> t_f */
    *G_out = G_ss * tanh(ratio / 2.0);
    return 0;
}

/* =========================================================================
 * L3: Cohesive Zone Models
 * ========================================================================= */

int cohesive_zone_init(CohesiveZoneParams *params,
                       double sigma_max, double delta_n_c,
                       double tau_max, double delta_t_c)
{
    if (!params || sigma_max <= 0.0 || delta_n_c <= 0.0
        || tau_max <= 0.0 || delta_t_c <= 0.0) return -1;

    params->peak_traction           = sigma_max;
    params->shear_traction          = tau_max;
    params->normal_separation_peak  = delta_n_c;
    params->shear_separation_peak   = delta_t_c;
    params->normal_work = 0.5 * sigma_max * delta_n_c;
    params->shear_work  = 0.5 * tau_max * delta_t_c;
    params->coupling_ratio = tau_max / sigma_max;
    params->mode_mixity_param = delta_n_c / delta_t_c;

    return 0;
}

int cohesive_zone_traction(const CohesiveZoneParams *params,
                           double normal_sep, double shear_sep,
                           CohesiveZoneState *state)
{
    /* Tvergaard-Hutchinson cohesive zone model.
     *
     * Effective separation: lambda = sqrt((lambda_n)^2 + (lambda_t)^2)
     * where lambda_n = normal_sep/delta_n_c, lambda_t = shear_sep/delta_t_c
     *
     * Traction-separation law (trapezoidal or exponential):
     * T(lambda) = sigma_max * lambda/lambda_1           for 0<=lambda<=lambda_1
     * T(lambda) = sigma_max                              for lambda_1<=lambda<=lambda_2
     * T(lambda) = sigma_max*(1-lambda)/(1-lambda_2)     for lambda_2<=lambda<=1 */
    if (!params || !state) return -1;

    double lambda_n = normal_sep / params->normal_separation_peak;
    double lambda_t = shear_sep / params->shear_separation_peak;
    double lambda   = sqrt(lambda_n*lambda_n + lambda_t*lambda_t);

    state->normal_separation = lambda_n;
    state->shear_separation  = lambda_t;
    state->effective_separation = lambda;

    double lambda_1 = 0.1;  /* onset of damage */
    double lambda_2 = 0.5;  /* onset of softening */

    double T_eff;
    if (lambda <= lambda_1) {
        T_eff = params->peak_traction * lambda / lambda_1;
        state->is_softening = 0;
    } else if (lambda <= lambda_2) {
        T_eff = params->peak_traction;
        state->is_softening = 0;
    } else if (lambda < 1.0) {
        T_eff = params->peak_traction * (1.0 - lambda) / (1.0 - lambda_2);
        state->is_softening = 1;
    } else {
        T_eff = 0.0;
        state->is_softening = 1;
    }

    if (lambda > 0.0) {
        state->normal_traction = T_eff * lambda_n / lambda;
        state->shear_traction  = T_eff * lambda_t / lambda
                                 * params->coupling_ratio;
    } else {
        state->normal_traction = 0.0;
        state->shear_traction  = 0.0;
    }

    state->damage = (lambda > lambda_1) ? (lambda - lambda_1)/(1.0 - lambda_1) : 0.0;
    if (state->damage > 1.0) state->damage = 1.0;

    return 0;
}

int cohesive_zone_damage_evolution(const CohesiveZoneParams *params,
                                   double max_separation,
                                   CohesiveZoneState *state)
{
    if (!params || !state) return -1;
    state->damage = max_separation;
    if (state->damage > 1.0) state->damage = 1.0;
    state->is_softening = (state->damage > 0.5);
    return 0;
}

double cohesive_zone_dissipated_energy(const CohesiveZoneParams *params,
                                       const CohesiveZoneState *final_state)
{
    if (!params || !final_state) return 0.0;
    double D = final_state->damage;
    return D * (params->normal_work + params->shear_work);
}

int cohesive_zone_potential_derivative(const CohesiveZoneParams *params,
                                       double normal_sep, double shear_sep,
                                       double *dT_dnorm, double *dT_dshear)
{
    /* Tangent stiffness matrix for cohesive zone (needed for implicit FEM).
     * Simplified: use secant stiffness approximation.
     * D_ij = partial(T_i)/partial(Delta_j) ~ T_i/Delta_i * delta_ij */
    if (!params || !dT_dnorm || !dT_dshear) return -1;
    (void)shear_sep;

    double lambda_n = normal_sep / params->normal_separation_peak;
    if (fabs(lambda_n) < 1e-15) {
        *dT_dnorm = params->peak_traction / params->normal_separation_peak;
    } else {
        *dT_dnorm = params->peak_traction / params->normal_separation_peak
                    * 0.5 / lambda_n;
    }
    *dT_dshear = params->shear_traction / params->shear_separation_peak;

    return 0;
}

/* =========================================================================
 * L4: Decohesion & Delamination Mechanics
 * ========================================================================= */

int thin_film_decohesion_number(double stress, double film_thickness,
                                double E_f, double nu_f,
                                double interface_toughness,
                                double *decohesion_number)
{
    /* Decohesion number: ratio of driving force to resistance.
     * De = G / Gamma = (sigma^2*t_f/(2*E_f)) / Gamma
     * De < 1: safe; De = 1: critical; De > 1: delamination */
    if (!decohesion_number || E_f <= 0.0 || interface_toughness <= 0.0)
        return -1;
    (void)nu_f;
    double G = 0.5 * stress * stress * film_thickness / E_f;
    *decohesion_number = G / interface_toughness;
    return 0;
}

double decohesion_kinetics(double G, double G_c, double v0,
                           double activation_volume, double T)
{
    /* Subcritical crack growth velocity:
     * v = v0 * exp(-(G_c - G) * activation_volume / (k_B * T))
     *
     * This is the stress-corrosion cracking (reaction-rate) model
     * for environmentally assisted debonding. */
    double kB = 1.380649e-23;
    if (T <= 0.0 || G_c <= 0.0) return 0.0;
    if (G >= G_c) return INFINITY;  /* unstable propagation */

    double exponent = -(G_c - G) * activation_volume / (kB * T);
    return v0 * exp(exponent);
}

int substrate_damage_during_debond(double stress, double film_thickness,
                                   double E_f, double K_IC_sub,
                                   double *damage_depth)
{
    /* During film debonding, the stress concentration at the
     * interface crack tip can cause substrate damage (cracking).
     *
     * Damage depth ~ (K_tip / K_IC_sub)^2 / pi
     * where K_tip ~ sigma * sqrt(pi * t_f / 2) */
    if (!damage_depth || E_f <= 0.0 || film_thickness <= 0.0
        || K_IC_sub <= 0.0) return -1;

    double K_tip = stress * sqrt(PI * film_thickness / 2.0);
    double ratio = K_tip / K_IC_sub;

    if (ratio < 1.0) {
        *damage_depth = 0.0;
    } else {
        *damage_depth = ratio * ratio / PI;
    }
    return 0;
}

int telephone_cord_buckle(double compressive_stress, double E_f,
                          double nu_f, double film_thickness,
                          double interface_toughness,
                          double *buckle_width, double *buckle_height)
{
    /* Telephone cord buckling morphology.
     * Under biaxial compression, the film buckles into sinusoidal
     * (telephone cord) patterns. The buckle width 2b and height delta
     * are determined by minimizing the total energy.
     *
     * 2b ~ pi * t_f * sqrt(E_f/(3*(1-nu_f^2)*sigma_c))
     * delta ~ t_f * sqrt((sigma/sigma_c) - 1)
     *
     * Reference: Moon, M.W. et al. (2002) Acta Mater. 50:1219 */
    if (!buckle_width || !buckle_height || E_f <= 0.0
        || film_thickness <= 0.0) return -1;

    double sigma_c = PI*PI/12.0 * E_f/(1.0-nu_f*nu_f)
                     * (film_thickness/film_thickness) * (film_thickness/film_thickness);
    sigma_c = PI*PI/12.0 * E_f / (1.0-nu_f*nu_f) * 1.0; /* b = t_f */
    if (fabs(compressive_stress) < sigma_c) {
        *buckle_width = 0.0;
        *buckle_height = 0.0;
        return 0;
    }

    *buckle_width = 2.0 * PI * film_thickness
                    * sqrt(E_f / (3.0*(1.0-nu_f*nu_f)*fabs(compressive_stress)));
    *buckle_height = film_thickness
                     * sqrt(fabs(compressive_stress)/sigma_c - 1.0);
    (void)interface_toughness;
    return 0;
}

/* =========================================================================
 * L5: Reliability Lifetime Prediction
 * ========================================================================= */

int paris_law_lifetime(double G_initial, double G_critical,
                       double C_paris, double m_paris,
                       double stress_range,
                       double *lifetime_cycles)
{
    /* Paris law for cyclic debonding:
     * da/dN = C * (Delta_G)^m
     * Integrate from a_initial to a_critical:
     * N_f = integral(da / (C * Delta_G^m))
     *
     * For G proportional to a: Delta_G ~ stress_range^2 * a / E
     * N_f = (a_c^{1-m} - a_i^{1-m}) / (C*(1-m)*(stress_range^2/E)^m) for m != 1
     * N_f = ln(a_c/a_i) / (C * (stress_range^2/E)) for m = 1 */
    if (!lifetime_cycles || G_initial <= 0.0 || G_critical <= G_initial
        || C_paris <= 0.0 || m_paris <= 0.0) return -1;

    if (fabs(m_paris - 1.0) < 1e-6) {
        *lifetime_cycles = log(G_critical/G_initial) / C_paris;
    } else {
        double num = pow(G_critical, 1.0-m_paris)
                     - pow(G_initial, 1.0-m_paris);
        double den = C_paris * (1.0 - m_paris);
        *lifetime_cycles = num / den;
    }
    (void)stress_range;
    return 0;
}

int subcritical_debonding_lifetime(const SubcriticalCrack *crack,
                                   double crack_length_initial,
                                   double crack_length_critical,
                                   double *lifetime)
{
    /* Subcritical debonding lifetime:
     * Integrate da/dt = v(G(a)) from a_i to a_c.
     * v = v0 * exp(-Ea/(R*T)) * (G/G_c)^n (power-law subcritical)
     * Lifetime  = integral(da/v) ~ (a_c - a_i) / v(G_initial) */
    if (!crack || !lifetime || crack_length_initial <= 0.0
        || crack_length_critical <= crack_length_initial)
        return -1;

    double v = crack->crack_velocity;
    if (v <= 0.0) {
        double T = crack->temperature;
        if (T <= 0.0) return -1;
        v = crack->velocity_coefficient
            * exp(-crack->activation_energy / (R_GAS * T));
    }

    if (v <= 0.0) return -1;
    *lifetime = (crack_length_critical - crack_length_initial) / v;
    return 0;
}

int thermal_cycle_lifetime_id(double delta_T, double T_max,
                              const FilmMaterial *film,
                              const FilmMaterial *sub,
                              double interface_toughness,
                              double *n_failure)
{
    /* Coffin-Manson type thermal cycle fatigue for thin film interfaces.
     *
     * N_f = C * (Delta_epsilon_plastic)^(-n)
     * where Delta_epsilon_plastic = Delta_alpha * Delta_T - sigma_y/E_eff
     *
     * Reference: Evans, A.G. & Hutchinson, J.W. (1995)
     *            Acta Metall. Mater. 43:2507 */
    if (!film || !sub || !n_failure || interface_toughness <= 0.0)
        return -1;
    (void)T_max;

    double delta_alpha = fabs(film->cte - sub->cte);
    double strain_range = delta_alpha * delta_T;

    double M_f = film->youngs_modulus / (1.0 - film->poisson_ratio);
    double elastic_strain = film->yield_strength / M_f;

    double plastic_strain_per_cycle;
    if (strain_range > elastic_strain) {
        plastic_strain_per_cycle = strain_range - elastic_strain;
    } else {
        plastic_strain_per_cycle = 0.0;
    }

    if (plastic_strain_per_cycle <= 0.0) {
        *n_failure = INFINITY;  /* purely elastic, infinite life */
        return 0;
    }

    /* Coffin-Manson: N_f = (epsilon_f / Delta_epsilon_p)^c
     * where epsilon_f ~ 0.5-1.0 and c ~ 2 for ductile metals */
    double epsilon_f = 0.5;
    double c = 2.0;
    *n_failure = pow(epsilon_f / plastic_strain_per_cycle, c);

    return 0;
}

double moisture_assisted_crack_velocity(double G, double G_c_dry,
                                        double humidity, double T,
                                        double v0, double Ea)
{
    /* Moisture-assisted crack growth (subcritical cracking):
     * v = v0 * humidity^n * exp(-(Ea - b*G)/(R*T))
     *
     * Water reduces the effective activation barrier for bond rupture.
     * Typical n ~ 10-20 for silica glass, n ~ 1-2 for polymer interfaces.
     *
     * Reference: Wiederhorn, S.M. (1967) J. Am. Ceram. Soc. 50:407 */
    double kB = 1.380649e-23;
    if (T <= 0.0) return 0.0;
    if (G >= G_c_dry) return INFINITY;

    double n_humidity = 2.0;  /* for most interfaces */
    double b = 1e-29;  /* activation volume */
    double effective_Ea = Ea - b * G;

    return v0 * pow(humidity/100.0, n_humidity)
           * exp(-effective_Ea / (kB * T));
}

/* =========================================================================
 * L6: Engineering Fracture Assessment
 * ========================================================================= */

int multi_level_delamination_risk(double stress, double film_thickness,
                                  double E_f, double nu_f,
                                  double E_s, double nu_s,
                                  double interface_toughness,
                                  int *risk_level, double *safety_margin)
{
    /* Multi-level delamination risk assessment:
     *
     * Level 0: Safe (G < 0.5*Gamma) -- large safety margin
     * Level 1: Low risk (0.5*Gamma <= G < 0.8*Gamma) -- monitor
     * Level 2: Moderate risk (0.8*Gamma <= G < Gamma) -- reduce stress
     * Level 3: High risk (G >= Gamma) -- immediate delamination expected
     *
     * Returns safety margin = 1 - G/Gamma */
    if (!risk_level || !safety_margin || E_f <= 0.0
        || film_thickness <= 0.0 || interface_toughness <= 0.0)
        return -1;
    (void)nu_f; (void)E_s; (void)nu_s;

    double G = 0.5 * stress * stress * film_thickness / E_f;
    double De = G / interface_toughness;
    *safety_margin = 1.0 - De;

    if (De < 0.5)       *risk_level = 0;
    else if (De < 0.8)  *risk_level = 1;
    else if (De < 1.0)  *risk_level = 2;
    else                *risk_level = 3;

    return 0;
}

int crack_arrest_analysis(double stress, double film_thickness,
                          double E_f, double nu_f,
                          double interface_toughness,
                          double crack_length, double *will_arrest)
{
    /* Determine if a propagating interface crack will arrest.
     * A crack arrests when G(a) < Gamma for all a beyond current position.
     *
     * For edge delamination, G increases with a initially and then
     * saturates at G_ss. If G_ss < Gamma, the crack always arrests. */
    if (!will_arrest || E_f <= 0.0 || film_thickness <= 0.0
        || crack_length <= 0.0) return -1;
    (void)nu_f;

    double G_ss = 0.5 * stress * stress * film_thickness / E_f;

    if (G_ss < interface_toughness) {
        *will_arrest = 1;
    } else {
        /* If G_ss > Gamma, check if the current G(a) is already above */
        double ratio = crack_length / film_thickness;
        double G_current = G_ss * tanh(ratio / 2.0);
        *will_arrest = (G_current < interface_toughness) ? 1 : 0;
    }

    return 0;
}

double interfacial_shear_stress_transfer(double applied_load,
                                         double film_thickness,
                                         double shear_lag_parameter,
                                         double position)
{
    /* Shear-lag model for stress transfer from film to substrate:
     * tau(x) = tau_max * exp(-x / lambda)
     * where lambda = sqrt(E_f*t_f*t_sub / (2*G_i)) is the
     * characteristic shear transfer length.
     *
     * Reference: Cox, H.L. (1952) Br. J. Appl. Phys. 3:72 */
    if (film_thickness <= 0.0 || shear_lag_parameter <= 0.0)
        return applied_load;
    return applied_load * exp(-position / shear_lag_parameter);
}

double peel_stress_at_free_edge(double residual_stress,
                                double film_thickness,
                                double E_f, double nu_f,
                                double E_s, double nu_s)
{
    /* Peel stress (sigma_zz) at the free edge of a film.
     *
     * Due to the Poisson effect, the in-plane stress creates an
     * out-of-plane stress concentration at the edge:
     * sigma_zz(max) ~ 0.3 * sigma_xx for a stiff film on compliant substrate.
     *
     * This peel stress is the primary cause of edge delamination. */
    (void)film_thickness; (void)E_f; (void)nu_f; (void)E_s; (void)nu_s;

    /* Simplified: the maximum peel stress is proportional to
     * the film stress and the elastic mismatch.
     * sigma_peel ~ sigma_residual * nu_f / (1+nu_f) * (E_f/E_s)^0.5 */
    double mismatch = sqrt(E_f / E_s);
    return residual_stress * nu_f / (1.0 + nu_f) * mismatch;
}
