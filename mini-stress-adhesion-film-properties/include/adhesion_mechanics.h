/**
 * @file adhesion_mechanics.h
 * @brief Thin Film Adhesion Mechanics — Interface Energy, Delamination, Testing
 *
 * Adhesion determines whether a thin film remains attached to its substrate
 * under mechanical, thermal, and environmental loads. This module covers:
 *
 *   - Thermodynamic work of adhesion (Dupré equation)
 *   - Practical adhesion measurement methods (scratch, peel, indentation)
 *   - Fracture mechanics of interfaces (energy release rate G, phase angle ψ)
 *   - Delamination and buckling mechanics
 *   - Adhesion reliability under environmental exposure
 *
 * The fundamental adhesion energy Γ (sometimes denoted G_c or J_c) is the
 * energy required to separate a unit area of interface:
 *   Γ = γ_f + γ_s - γ_fs
 * where γ_f, γ_s are surface energies and γ_fs is interface energy.
 *
 * References:
 *   - Mittal, K.L. (ed.) Adhesion Measurement of Films and Coatings, VSP
 *   - Hutchinson, J.W. & Suo, Z. (1992) Adv. Appl. Mech. 29:63
 *   - Volinsky, A.A. et al. (2002) Acta Mater. 50:441
 *   - Evans, A.G. et al. (1990) Prog. Mater. Sci. 30:177
 *   - Ohring, M. (2002) Materials Science of Thin Films, Ch. 12
 */

#ifndef ADHESION_MECHANICS_H
#define ADHESION_MECHANICS_H

#include "thin_film_stress.h"
#include <stddef.h>

/* =========================================================================
 * L1: Adhesion Definitions
 * ========================================================================= */

/** Adhesion failure mode classification */
typedef enum {
    ADHESION_COHESIVE_FILM     = 0,
    ADHESION_COHESIVE_SUBSTRATE = 1,
    ADHESION_INTERFACIAL       = 2,
    ADHESION_MIXED             = 3
} AdhesionFailureMode;

/** Adhesion measurement geometry */
typedef enum {
    ADHESION_TEST_SCRATCH       = 0,
    ADHESION_TEST_PEEL          = 1,
    ADHESION_TEST_INDENTATION   = 2,
    ADHESION_TEST_FOUR_POINT    = 3,
    ADHESION_TEST_BLISTER       = 4,
    ADHESION_TEST_PULL_OFF      = 5,
    ADHESION_TEST_SCRATCH_ACOUSTIC = 6
} AdhesionTestMethod;

/** Adhesion energy parameters */
typedef struct {
    double work_of_adhesion;
    double practical_adhesion;
    double surface_energy_film;
    double surface_energy_sub;
    double interface_energy;
    double mode_mixity_angle;
    AdhesionFailureMode failure_mode;
} AdhesionEnergy;

/** Scratch test result */
typedef struct {
    double critical_load;
    double scratch_width;
    double tip_radius;
    double adhesion_energy;
    double friction_coefficient;
    int    acoustic_emission_count;
} ScratchResult;

/** Peel test configuration and result */
typedef struct {
    double peel_force;
    double peel_angle;
    double peel_rate;
    double adhesion_energy;
    double film_thickness;
    double film_modulus;
} PeelResult;

/** Indentation-induced delamination parameters */
typedef struct {
    double indentation_load;
    double delamination_radius;
    double indenter_radius;
    double adhesion_energy;
    double residual_stress;
    double film_thickness;
} IndentationDelamResult;

/** Blister test result */
typedef struct {
    double blister_pressure;
    double blister_radius;
    double blister_height;
    double adhesion_energy;
    double film_modulus;
    double film_thickness;
    int    is_pressure_loaded;
} BlisterResult;

/** Four-point bend test result for interface toughness */
typedef struct {
    double critical_load;
    double load_span;
    double support_span;
    double beam_width;
    double beam_thickness;
    double crack_length;
    double adhesion_energy;
    double phase_angle;
} FourPointBendResult;

/* =========================================================================
 * L2: Work of Adhesion & Surface Energy
 * ========================================================================= */

double work_of_adhesion_dupre(double gamma_f, double gamma_s, double gamma_fs);

double interface_energy_from_contact_angle(double gamma_s, double gamma_f,
                                           double contact_angle);

double energy_release_rate_from_K(double K_I, double K_II, double E_eff);

double mode_mixity_phase_angle(double K_I, double K_II);

double critical_buckle_stress(double E_f, double nu_f, double film_thickness,
                              double blister_half_width);

double buckle_delamination_G(double stress, double sigma_c,
                             double E_f, double nu_f, double film_thickness);

/* =========================================================================
 * L3: Adhesion Measurement Methods
 * ========================================================================= */

double adhesion_from_scratch(double L_c, double E_f, double film_thickness,
                             double scratch_width);

int adhesion_scratch_analysis(ScratchResult *result, const FilmMaterial *film);

double adhesion_from_peel(double peel_force, double peel_angle);

int adhesion_indentation_delam(IndentationDelamResult *result);

int adhesion_four_point_bend(FourPointBendResult *result, double E, double nu);

int adhesion_blister_test(BlisterResult *blister);

/* =========================================================================
 * L4-L5: Fracture Mechanics of Interfaces
 * ========================================================================= */

double residual_stress_driving_force(double stress, double film_thickness,
                                     double E_f, double nu_f);

double mode_adjusted_toughness(double Gamma_Ic, double psi, double lambda);

int dundurs_parameters(double mu1, double nu1, double mu2, double nu2,
                       double *alpha, double *beta, int plane_strain);

/* =========================================================================
 * L6-L7: Engineering Adhesion Assessment
 * ========================================================================= */

int delamination_risk(double stress, double film_thickness,
                      double E_f, double nu_f, double interface_toughness);

double critical_thickness_delamination(double stress, double E_f, double nu_f,
                                       double interface_toughness);

double adhesion_degradation(double Gamma_0, double t_exposure, double tau_degrad);

double adhesion_thermal_degradation(double Gamma_0, double T, double t,
                                    double k0, double Ea);

int surface_energy_owens_wendt(double gamma_L_d, double gamma_L_p,
                               double contact_angle, double gamma_L,
                               double *gamma_S_d, double *gamma_S_p);

double spreading_parameter(double gamma_s, double gamma_f, double gamma_fs);

const char *adhesion_failure_mode_name(AdhesionFailureMode mode);

const char *adhesion_test_method_name(AdhesionTestMethod method);

#endif /* ADHESION_MECHANICS_H */
