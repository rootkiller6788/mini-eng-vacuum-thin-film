/**
 * @file film_properties.h
 * @brief Thin Film Mechanical Properties — Hardness, Modulus, Nanoindentation
 *
 * Mechanical properties of thin films differ substantially from their bulk
 * counterparts due to size effects, microstructure (grain size, texture),
 * and the constraint imposed by the substrate. This module covers:
 *
 *   - Nanoindentation (Oliver-Pharr method): H and E measurement
 *   - Substrate effect correction for thin film property extraction
 *   - Hardness size effects (Nix-Gao model, geometrically necessary dislocations)
 *   - Hall-Petch grain size strengthening
 *   - Residual stress effect on measured hardness
 *   - Elastic modulus from surface acoustic wave spectroscopy
 *
 * The Oliver-Pharr method determines:
 *   H = P_max / A_c    (hardness)
 *   E_r = √π / (2β·√A_c) · S    (reduced modulus)
 *   1/E_r = (1-ν²)/E + (1-ν_i²)/E_i    (specimen + indenter)
 *
 * where P_max = peak load, A_c = projected contact area,
 * S = contact stiffness (unloading slope), β = tip shape factor.
 *
 * References:
 *   - Oliver, W.C. & Pharr, G.M. (1992) J. Mater. Res. 7:1564
 *   - Pharr, G.M. (1998) Mater. Sci. Eng. A253:151
 *   - Nix, W.D. & Gao, H. (1998) J. Mech. Phys. Solids 46:411
 *   - Saha, R. & Nix, W.D. (2002) Acta Mater. 50:23
 *   - Fischer-Cripps, A.C. (2004) Nanoindentation, 2nd Ed, Springer
 */

#ifndef FILM_PROPERTIES_H
#define FILM_PROPERTIES_H

#include "thin_film_stress.h"
#include <stddef.h>

/* =========================================================================
 * L1: Nanoindentation Data Structures
 * ========================================================================= */

/** Indenter tip geometries */
typedef enum {
    INDENTER_BERKOVICH  = 0,  /* triangular pyramid, A=24.5*h^2 */
    INDENTER_VICKERS    = 1,  /* square pyramid, A=24.504*h^2 */
    INDENTER_CUBE_CORNER = 2, /* cube corner, A=2.598*h^2 */
    INDENTER_CONICAL    = 3,  /* cone, half-angle 70.3°, matches Berkovich */
    INDENTER_SPHERICAL  = 4   /* sphere, radius R */
} IndenterType;

/** Nanoindentation load-displacement data */
typedef struct {
    double *displacement;     /* h array [m] */
    double *load;             /* P array [N] */
    size_t  n_points;
    double  max_load;         /* P_max [N] */
    double  max_displacement; /* h_max [m] */
    double  residual_depth;   /* h_f [m], after unloading */
    double  contact_stiffness; /* S = dP/dh at unload [N/m] */
    double  loading_rate;     /* dP/dt [N/s] */
    int     is_continuous_stiffness; /* CSM mode */
} IndentationData;

/** Oliver-Pharr analysis result */
typedef struct {
    double hardness;                 /* H [Pa] */
    double reduced_modulus;          /* E_r [Pa] */
    double specimen_modulus;         /* E [Pa], after indenter correction */
    double contact_depth;            /* h_c [m] */
    double contact_area;             /* A_c [m^2] */
    double indenter_modulus;         /* E_i [Pa] */
    double indenter_poisson;         /* ν_i */
    double tip_beta;                 /* β: 1.034 for Berkovich */
    double plastic_work;             /* W_p [J] */
    double elastic_work;             /* W_e [J] */
    double elastic_recovery_ratio;   /* W_e/(W_p+W_e) */
    double hardness_to_modulus;      /* H/E_r, wear resistance indicator */
    IndenterType tip_type;
} OliverPharrResult;

/** Film-only properties extracted after substrate correction */
typedef struct {
    double film_hardness;           /* H_f [Pa] */
    double film_modulus;            /* E_f [Pa] */
    double film_yield_strength;     /* σ_y_f [Pa], from Tabor: H ≈ 3σ_y */
    double interface_hardness;      /* hardness at film-substrate interface */
    double hardness_depth_ratio;    /* h_c/t_f at transition */
    double substrate_hardness;      /* H_s [Pa] */
    double substrate_modulus;       /* E_s [Pa] */
} FilmOnlyProperties;

/** Hall-Petch grain size strengthening parameters */
typedef struct {
    double grain_size;              /* d: average grain diameter [m] */
    double hall_petch_slope;        /* k_HP [Pa·√m] */
    double lattice_friction_stress; /* σ_0 [Pa], single crystal strength */
    double yield_strength;          /* σ_y = σ_0 + k_HP/√d [Pa] */
} HallPetchParams;

/** Nix-Gao geometrically necessary dislocation (GND) model */
typedef struct {
    double macroscopic_hardness;    /* H_0: depth-independent hardness [Pa] */
    double characteristic_length;   /* h*: material length scale [m] */
    double burgers_vector;          /* b [m] */
    double shear_modulus;           /* G [Pa] */
    double taylor_factor;           /* M: ~3.06 for FCC */
    double alpha_factor;            /* α: ~0.3-0.5 */
} NixGaoParams;

/** Film property data for engineering reference */
typedef struct {
    const char *material_name;
    double E;                       /* Young's modulus [GPa] */
    double nu;                      /* Poisson ratio */
    double H;                       /* Hardness [GPa] */
    double yield_stress;            /* σ_y [MPa] */
    double cte;                     /* CTE [10^-6/K] */
    double fracture_toughness;      /* K_IC [MPa·√m] */
    double thermal_conductivity;    /* k [W/(m·K)] */
    double electrical_resistivity;  /* ρ [μΩ·cm] */
    double density;                 /* [g/cm^3] */
    const char *deposition_method;
    const char *typical_substrate;
} FilmPropertyReference;

/* =========================================================================
 * L2: Oliver-Pharr Nanoindentation Method
 * ========================================================================= */

int oliver_pharr_analysis(const IndentationData *data,
                          double indenter_modulus, double indenter_poisson,
                          IndenterType tip, OliverPharrResult *result);

double contact_depth_oliver_pharr(double h_max, double P_max, double S,
                                  double epsilon);

double projected_area_berkovich(double h_c);

double projected_area_vickers(double h_c);

double projected_area_cube_corner(double h_c);

double projected_area_conical(double h_c, double half_angle);

double projected_area_spherical(double h_c, double R);

double reduced_modulus_from_stiffness(double S, double A_c, double beta);

double specimen_modulus_from_reduced(double E_r, double nu_specimen,
                                     double E_i, double nu_i);

/* =========================================================================
 * L3: Substrate Effect Correction
 * ========================================================================= */

int film_only_properties(const OliverPharrResult *composite,
                         double film_thickness, double contact_depth,
                         double substrate_modulus, double substrate_hardness,
                         FilmOnlyProperties *film_only);

double king_substrate_correction(double a, double t_f, double E_f, double E_s,
                                 double nu_f, double nu_s);

double saha_nix_weight_function(double xi, int for_modulus);

/* =========================================================================
 * L4: Intrinsic Film Properties
 * ========================================================================= */

double hall_petch_yield(double sigma_0, double k_HP, double grain_size);

double hall_petch_hardness(double H_0, double k_H, double grain_size);

int nix_gao_hardness_depth(const NixGaoParams *params, double indent_depth,
                           double *H_out);

double tabor_hardness_yield(double hardness, double constraint_factor);

double elastic_recovery_parameter(double E, double H, double nu);

/* =========================================================================
 * L5: Engineering Property Estimation
 * ========================================================================= */

double film_density_ratio(double film_density, double bulk_density);

double porosity_from_density(double measured_density, double theoretical_density);

double elastic_modulus_porosity_correction(double E_bulk, double porosity,
                                           double empirical_factor);

double residual_stress_hardness_effect(double hardness_measured,
                                       double residual_stress,
                                       double constraint_factor);

double wear_resistance_index(double H, double E);

double plasticity_index(double E, double H, double R_tip, double sigma_y);

/* =========================================================================
 * L6-L7: Property Reference & Database
 * ========================================================================= */

const FilmPropertyReference *lookup_film_properties(const char *material_name);

int list_all_film_materials(FilmPropertyReference *buffer, size_t buffer_size);

void print_film_properties(const FilmPropertyReference *ref);

double estimate_fracture_toughness_from_E_H(double E, double H, double nu);

double elastic_anisotropy_ratio(double C11, double C12, double C44);

double zener_anisotropy_factor(double C44, double C11, double C12);

const char *indenter_type_name(IndenterType tip);

#endif /* FILM_PROPERTIES_H */
