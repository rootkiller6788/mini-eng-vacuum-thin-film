/**
 * tfn_core.h — Thin Film Nucleation: Core Definitions
 *
 * Knowledge coverage:
 *   L1: Adatom, nucleus, critical nucleus, growth modes, island, supersaturation
 *   L2: Classical nucleation theory (CNT), atomistic theory, wetting
 *   L3: Engineering quantities: adatom density (cm⁻²), diffusion coeff, island density
 *
 * References:
 *   - Ohring, "Materials Science of Thin Films", 2nd ed. (2002), Ch. 5-7
 *   - Venables, "Introduction to Surface and Thin Film Processes" (2000)
 *   - Markov, "Crystal Growth for Beginners" (2003)
 *   - Venables, Spiller, Hanbucken, Rep. Prog. Phys. 47:399 (1984)
 */

#ifndef TFN_CORE_H
#define TFN_CORE_H

#include <stddef.h>
#include <stdint.h>

/* M_PI is not guaranteed in strict C99 */
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

/* ── L3 Engineering Constants ─────────────────────────────────────── */

/** Boltzmann constant (J/K) */
#define TFN_KB 1.380649e-23

/** Electron charge (C) — for eV conversion */
#define TFN_EV_J 1.602176634e-19

/** Universal gas constant (J/(mol·K)) */
#define TFN_R 8.314462618

/** Typical adatom attempt frequency for surface diffusion (s⁻¹) */
#define TFN_NU0_SURFACE 1.0e13

/** Monolayer areal density for typical FCC(111) surface (atoms/cm²) */
#define TFN_N0_FCC111 1.5e15

/** Monolayer areal density for typical FCC(100) surface (atoms/cm²) */
#define TFN_N0_FCC100 1.2e15

/** Monolayer areal density for BCC(110) surface (atoms/cm²) */
#define TFN_N0_BCC110 1.7e15

/** Monolayer areal density for Si(001) surface (atoms/cm²) */
#define TFN_N0_SI001 6.78e14

/** Typical surface energy of metals (J/m²) — Au, Ag, Cu */
#define TFN_GAMMA_SURFACE_AU 1.50
#define TFN_GAMMA_SURFACE_AG 1.25
#define TFN_GAMMA_SURFACE_CU 1.79
#define TFN_GAMMA_SURFACE_PT 2.49

/** Typical film-substrate interfacial energy range (J/m²) */
#define TFN_GAMMA_INTERFACE_LOW 0.1
#define TFN_GAMMA_INTERFACE_MID 0.5
#define TFN_GAMMA_INTERFACE_HIGH 1.0

/* ── L1: Growth Mode Enumeration ──────────────────────────────────── */

/**
 * tfn_growth_mode_t — Classification of thin film growth modes
 *
 * Frank-van der Merwe (FM): Layer-by-layer, γ_f + γ_i ≤ γ_s, complete wetting
 * Volmer-Weber (VW): 3D islands, γ_f + γ_i > γ_s, partial wetting
 * Stranski-Krastanov (SK): Layer-plus-island, starts FM, transitions to VW
 *
 * L1 Definition: Growth mode determines film morphology at atomic scale.
 * L2: Dictated by surface/interface energy balance and lattice mismatch.
 */
typedef enum {
    TFN_GROWTH_FRANK_VAN_DER_MERWE = 0,
    TFN_GROWTH_VOLMER_WEBER       = 1,
    TFN_GROWTH_STRANSKI_KRASTANOV = 2
} tfn_growth_mode_t;

/* ── L1: Nucleus Type Enumeration ─────────────────────────────────── */

/**
 * tfn_nucleus_type_t — Classification of surface nuclei
 *
 * Subcritical: n < i* (critical size), unstable, likely to decay
 * Critical: n = i*, ΔG reaches maximum, equal probability of growth/decay
 * Supercritical: n > i*, stable, likely to grow
 */
typedef enum {
    TFN_NUCLEUS_SUBCRITICAL    = 0,
    TFN_NUCLEUS_CRITICAL       = 1,
    TFN_NUCLEUS_SUPERCRITICAL  = 2
} tfn_nucleus_type_t;

/* ── L1: Deposition Source Type ───────────────────────────────────── */

/**
 * tfn_source_type_t — Classification of deposition sources
 *
 * Thermal evaporation: resistive or e-beam heating, line-of-sight
 * Sputtering: ion bombardment, energetic atoms, broader angular distribution
 * CVD: chemical precursor decomposition at surface
 * MBE: ultra-high vacuum, precise flux control, epitaxial growth
 * ALD: self-limiting surface reactions, atomic layer control
 * PLD: pulsed laser ablation, stoichiometric transfer
 */
typedef enum {
    TFN_SOURCE_THERMAL_EVAPORATION = 0,
    TFN_SOURCE_SPUTTERING          = 1,
    TFN_SOURCE_CVD                 = 2,
    TFN_SOURCE_MBE                 = 3,
    TFN_SOURCE_ALD                 = 4,
    TFN_SOURCE_PLD                 = 5
} tfn_source_type_t;

/* ── L1: Film Material ────────────────────────────────────────────── */

/**
 * tfn_material_t — Thin film material properties
 *
 * L1 Definition: A film material is characterized by its atomic volume,
 * surface energy, and elastic properties that govern nucleation behavior.
 */
typedef struct {
    char     name[32];
    double   atomic_volume_m3;
    double   surface_energy_Jpm2;
    double   cohesive_energy_eV;
    double   youngs_modulus_GPa;
    double   poisson_ratio;
    double   lattice_constant_nm;
    double   molar_mass_gpmol;
    double   melting_point_K;
    double   density_gpcm3;
} tfn_material_t;

/* ── L1: Substrate ────────────────────────────────────────────────── */

/**
 * tfn_substrate_t — Substrate properties for thin film deposition
 *
 * L1 Definition: The substrate provides the template surface for nucleation,
 * its surface energy, lattice constant, and orientation determine growth mode.
 *
 * L2: Lattice mismatch ε = (a_f - a_s)/a_s determines epitaxial strain.
 * L3: Typical mismatch range 0-7% coherent, >7% incoherent (dislocated).
 */
typedef struct {
    char     name[32];
    double   surface_energy_Jpm2;
    double   lattice_constant_nm;
    double   thermal_expansion_K1;
    double   temperature_K;
    char     orientation[16];
    double   step_density_cm1;
    double   miscut_angle_deg;
    double   rms_roughness_nm;
} tfn_substrate_t;

/* ── L1: Adatom ───────────────────────────────────────────────────── */

/**
 * tfn_adatom_t — Single adatom on a surface
 *
 * L1 Definition: An adatom is a single adsorbed atom on a surface,
 * mobile via thermally activated hopping between adsorption sites.
 *
 * L2: Adatoms are the fundamental "monomers" for nucleation.
 * L3: Typical adatom density during deposition: 10⁶-10¹² cm⁻².
 */
typedef struct {
    double   diffusion_barrier_eV;
    double   attempt_frequency_s1;
    double   hop_distance_nm;
    double   binding_energy_to_step_eV;
    double   binding_energy_to_kink_eV;
    double   ehrlich_schwoebel_barrier_eV;
} tfn_adatom_t;

/* ── L1: Surface Nucleus ──────────────────────────────────────────── */

/**
 * tfn_nucleus_t — A surface nucleus (cluster of adatoms)
 *
 * L1 Definition: A nucleus is an aggregate of adatoms on a surface.
 *
 * The critical nucleus size i* is determined by the maximum of ΔG(n):
 *   ΔG(n) = -n·Δμ + γ_perimeter·√n
 * where Δμ = kT·ln(S) is the chemical potential driving force
 * and S = R/Re is the supersaturation ratio.
 *
 * L3: Critical size i* ~ 1-10 atoms at high supersaturation,
 *     i* ~ 10-100 at low supersaturation.
 */
typedef struct {
    int      n_atoms;
    double   radius_nm;
    double   contact_angle_deg;
    double   formation_energy_eV;
    double   edge_energy_eV_per_atom;
    tfn_nucleus_type_t type;
    int      is_epitaxial;
    double   strain_energy_eV;
} tfn_nucleus_t;

/* ── L1: Island ───────────────────────────────────────────────────── */

/**
 * tfn_island_t — A 3D island on a surface
 *
 * L1 Definition: An island is a macroscopic surface cluster, typically
 * post-coalescence or in VW/SK growth mode.
 *
 * L2: Island shape is determined by Wulff construction for equilibrium,
 *     kinetics (DLA) for growth shape.
 * L3: Island density at saturation: 10⁸-10¹² cm⁻².
 */
typedef struct {
    int      island_id;
    double   radius_nm;
    double   height_nm;
    double   aspect_ratio;
    double   contact_angle_deg;
    double   volume_nm3;
    int      n_atoms_island;
    double   center_x_nm;
    double   center_y_nm;
    double   strain_Jpm3;
    int      has_coalesced;
} tfn_island_t;

/* ── L1: Island Ensemble ──────────────────────────────────────────── */

/**
 * tfn_island_ensemble_t — Collection of islands on a surface
 *
 * Represents the state of the growing film at a given time.
 */
typedef struct {
    tfn_island_t *islands;
    int           n_islands;
    int           capacity;
    double        total_coverage;
    double        mean_radius_nm;
    double        mean_height_nm;
    double        island_density_cm2;
    double        time_s;
    double        deposited_thickness_nm;
} tfn_island_ensemble_t;

/* ── L1: Nucleation Event ─────────────────────────────────────────── */

/**
 * tfn_nucleation_event_t — A single nucleation event
 *
 * L1 Definition: Critical nucleus formation, after which the cluster
 * becomes stable and grows.
 */
typedef struct {
    double   time_s;
    double   x_nm;
    double   y_nm;
    int      critical_size;
    double   energy_barrier_eV;
    double   nucleation_rate_cm2s1;
} tfn_nucleation_event_t;

/* ── Function Declarations ──────────────────────────────────────── */

void tfn_material_init(tfn_material_t *mat,
                       const char *name,
                       double atomic_volume_m3,
                       double surface_energy_Jpm2,
                       double cohesive_energy_eV,
                       double youngs_modulus_GPa,
                       double poisson_ratio,
                       double lattice_constant_nm,
                       double molar_mass_gpmol,
                       double melting_point_K,
                       double density_gpcm3);

void tfn_substrate_init(tfn_substrate_t *sub,
                        const char *name,
                        double surface_energy_Jpm2,
                        double lattice_constant_nm,
                        double temperature_K,
                        const char *orientation);

void tfn_adatom_init(tfn_adatom_t *ad,
                     double diffusion_barrier_eV,
                     double attempt_frequency_s1,
                     double hop_distance_nm);

void tfn_nucleus_init(tfn_nucleus_t *nuc, int n_atoms);

void tfn_island_init(tfn_island_t *island, int island_id,
                     double radius_nm, double height_nm);

/* Ensemble management */
void tfn_island_ensemble_init(tfn_island_ensemble_t *ens, int capacity);

void tfn_island_ensemble_free(tfn_island_ensemble_t *ens);

int  tfn_island_ensemble_add(tfn_island_ensemble_t *ens,
                              const tfn_island_t *island);

void tfn_island_ensemble_compute_stats(tfn_island_ensemble_t *ens);

/* Core physical quantities */
double tfn_binding_energy_per_atom(int n_atoms,
                                   double bulk_cohesive_energy_eV,
                                   double surface_energy_Jpm2,
                                   double atomic_volume_m3);

double tfn_total_formation_energy(const tfn_nucleus_t *nuc,
                                   double supersaturation,
                                   double temperature_K,
                                   double edge_energy_per_unit_length_eV_pm);

double tfn_critical_nucleus_size(double edge_energy_per_unit_eV_pm,
                                  double supersaturation,
                                  double temperature_K,
                                  double atomic_volume_m3);

double tfn_critical_free_energy(double edge_energy_per_unit_eV_pm,
                                 double supersaturation,
                                 double temperature_K,
                                 double atomic_volume_m3);

double tfn_supersaturation(double deposition_rate_nmps,
                            double equilibrium_vapor_pressure_Pa,
                            double temperature_K,
                            double atomic_volume_m3);

double tfn_wetting_angle(double film_surface_energy_Jpm2,
                          double substrate_surface_energy_Jpm2,
                          double interface_energy_Jpm2);

tfn_growth_mode_t tfn_determine_growth_mode(
    double film_surface_energy_Jpm2,
    double substrate_surface_energy_Jpm2,
    double interface_energy_Jpm2,
    double lattice_mismatch);

double tfn_lattice_mismatch(double a_film_nm, double a_substrate_nm);

const char* tfn_growth_mode_name(tfn_growth_mode_t mode);

const char* tfn_nucleus_type_name(tfn_nucleus_type_t type);

const char* tfn_source_type_name(tfn_source_type_t type);

/* Additional core utility functions */
double tfn_surface_site_density_fcc111(double a_nm);
double tfn_surface_site_density_fcc100(double a_nm);
double tfn_atomic_volume_fcc(double a_nm);
double tfn_atomic_volume_bcc(double a_nm);
double tfn_deposition_time_to_coverage(double target_coverage,
                                        double flux_cm2s1, double n0_cm2);
double tfn_island_spacing_average(double island_density_cm2);
double tfn_coverage_from_islands(double mean_radius_cm, double island_density_cm2);
double tfn_contact_angle_volume_factor(double contact_angle_rad);
double tfn_contact_angle_area_factor(double contact_angle_rad);
double tfn_nucleus_equilibrium_aspect_ratio(double gamma_top_Jpm2,
                                             double gamma_side_Jpm2);
double tfn_thermal_accommodation(double mass_film_amu, double mass_substrate_amu);
double tfn_effective_deposition_rate(double nominal_rate_nmps,
                                      double thermal_accommodation,
                                      double desorption_barrier_eV,
                                      double temperature_K,
                                      double attempt_frequency_s1,
                                      double n0_cm2);
double tfn_nucleation_density_saturation(double deposition_rate_cm2s1,
                                          double diffusion_coeff_cm2ps,
                                          int i_star, double n0_cm2,
                                          double dimensionality);

#endif /* TFN_CORE_H */
