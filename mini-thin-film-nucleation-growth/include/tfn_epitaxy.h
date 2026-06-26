/**
 * tfn_epitaxy.h — Epitaxial Growth and Strain Engineering
 *
 * Knowledge coverage:
 *   L1: Homoepitaxy, heteroepitaxy, lattice mismatch, misfit dislocations
 *   L2: Matthews-Blakeslee critical thickness, strain relaxation
 *   L3: Critical thickness (nm), dislocation density (cm⁻¹), strain (%)
 *   L4: Elastic strain energy, interfacial energy balance
 *   L5: Critical thickness calculation, strain relaxation kinetics
 *   L8: Dislocation dynamics, strain engineering, self-assembly
 *
 * References:
 *   - Matthews & Blakeslee, J. Cryst. Growth 27:118 (1974)
 *   - Freund & Suresh, "Thin Film Materials" (2003)
 *   - Pohl, "Epitaxy of Semiconductors" (2013)
 *   - Tsao, "Materials Fundamentals of Molecular Beam Epitaxy" (1993)
 */

#ifndef TFN_EPITAXY_H
#define TFN_EPITAXY_H

#include "tfn_core.h"

/* ── L1: Epitaxial Relation ───────────────────────────────────────── */

/**
 * tfn_epitaxial_state_t — State of epitaxial strain in a film
 *
 * L1: Epitaxy implies a crystallographic orientation relationship
 * between film and substrate, typically with a defined lattice mismatch.
 */
typedef struct {
    double   lattice_mismatch;
    double   in_plane_strain;
    double   out_of_plane_strain;
    double   residual_stress_GPa;
    double   film_thickness_nm;
    double   critical_thickness_nm;
    double   dislocation_density_cm1;
    int      is_pseudomorphic;
    int      has_relaxed;
    double   relaxation_fraction;
} tfn_epitaxial_state_t;

/* ── L1: Misfit Dislocation ──────────────────────────────────────── */

/**
 * tfn_misfit_dislocation_t — A misfit dislocation at film-substrate interface
 *
 * L1: Misfit dislocations relieve lattice mismatch strain.
 * Burgers vector b, line direction ξ, glide plane, spacing λ.
 */
typedef struct {
    double   burgers_vector_nm;
    double   line_direction[3];
    double   glide_plane_normal[3];
    double   spacing_nm;
    double   energy_per_length_Jpm;
    int      is_threading;
    int      is_edge_type;
} tfn_misfit_dislocation_t;

/* ── L5: Critical Thickness ──────────────────────────────────────── */

/**
 * tfn_critical_thickness_matthews — Matthews-Blakeslee critical thickness
 *
 * L5: h_c = (b/(4πε(1+ν)))·ln(α·h_c/b)
 *
 * The thickness above which it becomes energetically favorable to
 * introduce misfit dislocations. The equation is implicit in h_c.
 *
 * Uses iterative solution (Newton's method).
 *
 * Ref: Matthews & Blakeslee (1974)
 */
double tfn_critical_thickness_matthews(double burgers_vector_nm,
                                        double lattice_mismatch,
                                        double poisson_ratio,
                                        double core_parameter_alpha);

/**
 * tfn_critical_thickness_people_bean — People-Bean equilibrium model
 *
 * L5: h_c = (b/(2π·ε))·(1-ν·cos²β)/((1+ν)·cosλ)·(ln(h_c/b)+1)
 *
 * Alternative critical thickness criterion accounting for
 * dislocation geometry (angle between Burgers vector and line).
 *
 * Ref: People & Bean, Appl. Phys. Lett. 47:322 (1985)
 */
double tfn_critical_thickness_people_bean(double burgers_vector_nm,
                                           double lattice_mismatch,
                                           double poisson_ratio,
                                           double angle_beta_rad,
                                           double angle_lambda_rad);

/**
 * tfn_critical_thickness_fischer — Energy balance method (Fischer)
 *
 * L5: h_c based on total energy minimization including
 * dislocation interaction energies.
 */
double tfn_critical_thickness_energy_balance(double burgers_vector_nm,
                                              double lattice_mismatch,
                                              double shear_modulus_GPa,
                                              double poisson_ratio);

/* ── L4: Strain Energy ───────────────────────────────────────────── */

/**
 * tfn_strain_energy_density — Elastic strain energy per unit volume
 *
 * L4: U_elastic = 2G·ε²·(1+ν)/(1-ν)  (biaxial strain)
 *
 * For a biaxially strained film (ε_xx = ε_yy = ε, ε_zz = -2ν/(1-ν)·ε):
 * The strain energy increases quadratically with mismatch.
 */
double tfn_strain_energy_density(double lattice_mismatch,
                                  double shear_modulus_GPa,
                                  double poisson_ratio);

/**
 * tfn_strain_energy_per_area — Stored elastic energy per unit area
 *
 * L4: E_strain/A = U_elastic · h_film
 *
 * When E_strain/A exceeds the dislocation formation energy,
 * the film relaxes plastically.
 */
double tfn_strain_energy_per_area(double lattice_mismatch,
                                   double shear_modulus_GPa,
                                   double poisson_ratio,
                                   double film_thickness_nm);

/* ── L5: Misfit Dislocation Spacing ─────────────────────────────── */

/**
 * tfn_equilibrium_dislocation_spacing — Equilibrium spacing of misfit dislocations
 *
 * L5: λ_eq = b/ε for fully relaxed film
 *     λ = b/(ε - ε_residual) for partially relaxed
 *
 * A fully relaxed film has one dislocation per b/ε.
 */
double tfn_equilibrium_dislocation_spacing(double burgers_vector_nm,
                                            double lattice_mismatch,
                                            double relaxation_fraction);

/**
 * tfn_dislocation_energy_per_length — Self-energy of a misfit dislocation
 *
 * L5: E_dis = (Gb²/(4π(1-ν)))·ln(R/b)
 *
 * Dislocation energy determines the thermodynamic driving force
 * for strain relaxation.
 */
double tfn_dislocation_line_energy(double shear_modulus_GPa,
                                    double burgers_vector_nm,
                                    double poisson_ratio,
                                    double screening_radius_nm);

/* ── L5: Strain Relaxation ───────────────────────────────────────── */

/**
 * tfn_residual_strain — Residual strain in partially relaxed film
 *
 * L5: ε_res = ε_misfit - b·ρ_dis where ρ_dis = dislocation density
 *
 * Plastic relaxation reduces but does not eliminate strain.
 * Residual strain persists due to kinetic barriers to
 * dislocation nucleation and glide.
 */
double tfn_residual_strain(double lattice_mismatch,
                            double burgers_vector_nm,
                            double dislocation_density_cm1);

/**
 * tfn_dislocation_density_dodson_tsao — Dodson-Tsao kinetic model
 *
 * L5: dρ/dt = C·σ_eff^n·exp(-E_glide/kT)
 *
 * Dislocation density evolution during growth or annealing.
 * This is a kinetic (not equilibrium) model.
 *
 * Ref: Dodson & Tsao, Appl. Phys. Lett. 51:1325 (1987)
 */
double tfn_dislocation_density_kinetic(double time_s,
                                        double effective_stress_GPa,
                                        double glide_barrier_eV,
                                        double temperature_K,
                                        double prefactor);

/* ── L5: Pseudomorphic Limit ──────────────────────────────────────── */

/**
 * tfn_pseudomorphic_thickness — Maximum thickness for coherent growth
 *
 * L5: h_pseudo ≈ b/(2ε)  (rough estimate for strong pinning)
 *
 * Below this thickness the film grows coherently (pseudomorphic)
 * without introducing dislocations.
 */
double tfn_pseudomorphic_thickness(double burgers_vector_nm,
                                    double lattice_mismatch);

/* ── L8: Dislocation Dynamics ────────────────────────────────────── */

/**
 * tfn_dislocation_glide_velocity — Dislocation glide velocity
 *
 * L8: v_glide = v₀·(τ_eff/τ₀)^m·exp(-E_glide/kT)
 *
 * Dislocation motion is thermally activated and stress-dependent.
 * m = 1 for linear viscous glide, m = 2-5 for power-law creep.
 */
double tfn_dislocation_glide_velocity(double effective_stress_GPa,
                                       double glide_barrier_eV,
                                       double temperature_K,
                                       double prefactor_nmps,
                                       double stress_exponent);

/**
 * tfn_threading_dislocation_density — TDD evolution with thickness
 *
 * L8: TDD ∝ 1/h (annihilation of threading dislocations)
 *
 * Threading dislocation density decreases with film thickness
 * due to annihilation and fusion reactions.
 */
double tfn_threading_dislocation_density(double film_thickness_nm,
                                          double initial_tdd_cm2,
                                          double annihilation_radius_nm);

/* ── L8: Self-Assembly ───────────────────────────────────────────── */

/**
 * tfn_quantum_dot_nucleation_site — SK quantum dot formation
 *
 * L8: After the SK transition, 3D islands (quantum dots) nucleate
 * on the wetting layer. Island positions are influenced by
 * elastic strain fields of existing islands.
 */
double tfn_dot_dot_interaction_energy(double separation_nm,
                                       double island_volume_nm3,
                                       double lattice_mismatch,
                                       double youngs_modulus_GPa,
                                       double poisson_ratio);

/**
 * tfn_dot_size_uniformity — Island size distribution width
 *
 * L8: σ_R/⟨R⟩ ~ 0.1-0.2 under optimal conditions.
 *
 * Narrow size distributions are critical for optoelectronic
 * applications of quantum dots.
 */
double tfn_dot_size_distribution_width(const tfn_island_ensemble_t *ens);

void tfn_epitaxial_state_evaluate(tfn_epitaxial_state_t *state,
                                   double a_film_nm, double a_substrate_nm,
                                   double film_thickness_nm,
                                   double shear_modulus_GPa,
                                   double poisson_ratio,
                                   double burgers_vector_nm);

const char* tfn_epitaxial_orientation_name(int orientation_id);

void tfn_bain_orientation(double a_fcc_nm,
                          double *a_bcc_nm_out,
                          double *rotation_deg_out);

#endif /* TFN_EPITAXY_H */
