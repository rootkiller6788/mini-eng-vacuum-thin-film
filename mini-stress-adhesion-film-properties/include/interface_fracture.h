/**
 * @file interface_fracture.h
 * @brief Interface Fracture Mechanics — Delamination, Decohesion, Reliability
 *
 * Interface fracture mechanics extends conventional fracture mechanics to
 * bimaterial interfaces where the elastic mismatch creates oscillatory
 * singularities. The key concepts are:
 *
 *   - Energy release rate G and mode mixity ψ for interface cracks
 *   - Cohesive zone models (Tvergaard-Hutchinson, Xu-Needleman)
 *   - Channel cracking in brittle films on ductile substrates
 *   - Subcritical debonding (stress corrosion, moisture-assisted)
 *   - Reliability lifetime prediction under cyclic/thermal loading
 *
 * The interfacial fracture toughness Γ(ψ) is mode-dependent:
 *   Γ(ψ) = G_IC [1 + tan²((1-λ)·ψ)]
 *
 * where λ characterizes the interface sensitivity to shear.
 *
 * References:
 *   - Hutchinson, J.W. & Suo, Z. (1992) Adv. Appl. Mech. 29:63
 *   - Evans, A.G. & Hutchinson, J.W. (1995) Acta Metall. Mater. 43:2507
 *   - Tvergaard, V. & Hutchinson, J.W. (1992) J. Mech. Phys. Solids 40:1377
 *   - Thouless, M.D. (1990) J. Am. Ceram. Soc. 73:2144
 *   - Lane, M. (2003) Annu. Rev. Mater. Res. 33:29 (low-k dielectric)
 */

#ifndef INTERFACE_FRACTURE_H
#define INTERFACE_FRACTURE_H

#include "thin_film_stress.h"
#include "adhesion_mechanics.h"
#include <stddef.h>

/* =========================================================================
 * L1: Interface Fracture Definitions
 * ========================================================================= */

/** Cohesive zone model parameters (Tvergaard-Hutchinson) */
typedef struct {
    double peak_traction;        /* σ_max: peak normal traction [Pa] */
    double shear_traction;       /* τ_max: peak shear traction [Pa] */
    double normal_separation_peak; /* δ_n^c: characteristic normal separation [m] */
    double shear_separation_peak;  /* δ_t^c: characteristic shear separation [m] */
    double normal_work;          /* Γ_n = σ_max*δ_n^c/2: work of normal separation */
    double shear_work;           /* Γ_t = τ_max*δ_t^c/2: work of shear separation */
    double coupling_ratio;       /* q = τ_max/σ_max */
    double mode_mixity_param;    /* r = δ_n^c/δ_t^c */
} CohesiveZoneParams;

/** Cohesive zone state tracker */
typedef struct {
    double normal_separation;    /* λ_n: current normal separation [m] */
    double shear_separation;     /* λ_t: current shear separation [m] */
    double effective_separation; /* λ: effective separation [m] */
    double damage;               /* D: damage variable [0=no damage, 1=fully separated] */
    double normal_traction;      /* T_n [Pa] */
    double shear_traction;       /* T_t [Pa] */
    int    is_softening;         /* 1 if past peak traction */
} CohesiveZoneState;

/** Channel crack (through-thickness crack in brittle film) */
typedef struct {
    double crack_spacing;        /* 2L: spacing between parallel cracks [m] */
    double crack_opening;        /* δ: crack opening displacement [m] */
    double film_thickness;       /* t_f [m] */
    double film_stress;          /* σ_f: far-field stress [Pa] */
    double energy_release_rate;  /* G [J/m^2] */
    double steady_state_spacing; /* L_ss: steady-state crack spacing [m] */
} ChannelCrack;

/** Cyclic debonding parameters for fatigue analysis */
typedef struct {
    double stress_amplitude;     /* Δσ [Pa] */
    double stress_mean;          /* σ_mean [Pa] */
    double R_ratio;              /* σ_min/σ_max */
    int    n_cycles;             /* N: number of applied cycles */
    double crack_growth_rate;    /* da/dN [m/cycle] */
    double paris_coefficient;    /* C: Paris law coefficient */
    double paris_exponent;       /* m: Paris law exponent */
    double threshold_G;          /* G_th: threshold below which no growth */
} CyclicDebonding;

/** Subcritical cracking parameters (environmentally assisted) */
typedef struct {
    double G_applied;            /* applied energy release rate [J/m^2] */
    double G_c;                  /* critical toughness in inert environment */
    double velocity_coefficient; /* v_0: pre-factor for crack velocity [m/s] */
    double activation_energy;    /* Ea: for temperature dependence [J/mol] */
    double crack_velocity;       /* da/dt or da/dN [m/s or m/cycle] */
    double humidity;             /* %RH, for moisture-assisted cracking */
    double temperature;          /* [K] */
} SubcriticalCrack;

/* =========================================================================
 * L2: Interface Energy Release Rate
 * ========================================================================= */

int interface_energy_release_rate_steady(double stress, double film_thickness,
                                          double E_f, double nu_f,
                                          double *G_out);

int interface_G_with_elastic_mismatch(double stress, double film_thickness,
                                       double E_f, double nu_f,
                                       double E_s, double nu_s,
                                       double *G_out, double *phase_angle);

int channel_crack_energy_release(const ChannelCrack *crack,
                                  double E_f, double nu_f);

double channel_crack_steady_spacing(double fracture_toughness,
                                    double film_stress,
                                    double film_thickness,
                                    double E_f, double nu_f);

int edge_delamination_G(double residual_stress, double film_thickness,
                        double E_f, double nu_f,
                        double E_s, double nu_s,
                        double delam_length, double *G_out);

/* =========================================================================
 * L3: Cohesive Zone Models
 * ========================================================================= */

int cohesive_zone_init(CohesiveZoneParams *params,
                       double sigma_max, double delta_n_c,
                       double tau_max, double delta_t_c);

int cohesive_zone_traction(const CohesiveZoneParams *params,
                           double normal_sep, double shear_sep,
                           CohesiveZoneState *state);

int cohesive_zone_damage_evolution(const CohesiveZoneParams *params,
                                   double max_separation,
                                   CohesiveZoneState *state);

double cohesive_zone_dissipated_energy(const CohesiveZoneParams *params,
                                       const CohesiveZoneState *final_state);

int cohesive_zone_potential_derivative(const CohesiveZoneParams *params,
                                       double normal_sep, double shear_sep,
                                       double *dT_dnorm, double *dT_dshear);

/* =========================================================================
 * L4: Decohesion & Delamination Mechanics
 * ========================================================================= */

int thin_film_decohesion_number(double stress, double film_thickness,
                                double E_f, double nu_f,
                                double interface_toughness,
                                double *decohesion_number);

double decohesion_kinetics(double G, double G_c, double v0,
                           double activation_volume, double T);

int substrate_damage_during_debond(double stress, double film_thickness,
                                   double E_f, double K_IC_sub,
                                   double *damage_depth);

int telephone_cord_buckle(double compressive_stress, double E_f, double nu_f,
                          double film_thickness, double interface_toughness,
                          double *buckle_width, double *buckle_height);

/* =========================================================================
 * L5: Reliability Lifetime Prediction
 * ========================================================================= */

int paris_law_lifetime(double G_initial, double G_critical,
                       double C_paris, double m_paris,
                       double stress_range,
                       double *lifetime_cycles);

int subcritical_debonding_lifetime(const SubcriticalCrack *crack,
                                   double crack_length_initial,
                                   double crack_length_critical,
                                   double *lifetime);

int thermal_cycle_lifetime_id(double delta_T, double T_max,
                              const FilmMaterial *film,
                              const FilmMaterial *sub,
                              double interface_toughness,
                              double *n_failure);

double moisture_assisted_crack_velocity(double G, double G_c_dry,
                                        double humidity, double T,
                                        double v0, double Ea);

/* =========================================================================
 * L6: Engineering Fracture Assessment
 * ========================================================================= */

int multi_level_delamination_risk(double stress, double film_thickness,
                                  double E_f, double nu_f,
                                  double E_s, double nu_s,
                                  double interface_toughness,
                                  int *risk_level, double *safety_margin);

int crack_arrest_analysis(double stress, double film_thickness,
                          double E_f, double nu_f,
                          double interface_toughness,
                          double crack_length, double *will_arrest);

double interfacial_shear_stress_transfer(double applied_load,
                                         double film_thickness,
                                         double shear_lag_parameter,
                                         double position);

double peel_stress_at_free_edge(double residual_stress,
                                double film_thickness,
                                double E_f, double nu_f,
                                double E_s, double nu_s);

const char *cohesive_state_description(const CohesiveZoneState *state);

#endif /* INTERFACE_FRACTURE_H */
