/**
 * tfn_growth.h — Thin Film Growth Kinetics and Modes
 *
 * Knowledge coverage:
 *   L1: Layer-by-layer, 3D island growth, step-flow growth
 *   L2: RHEED oscillations, growth rate anisotropy, Ehrlich-Schwoebel effect
 *   L3: Growth rate (ML/s), step velocity, island aspect ratio
 *   L4: Rate equations for island growth, mass conservation on surface
 *   L5: Kinetic Monte Carlo foundation, rate equation models
 *   L8: Mound formation, instability analysis
 *
 * References:
 *   - Ohring (2002), Ch. 5-7
 *   - Markov (2003), Ch. 4
 *   - Michely & Krug, "Islands, Mounds and Atoms" (2004)
 *   - Evans, Thiel, Bartelt, Surf. Sci. Rep. 61:1 (2006)
 */

#ifndef TFN_GROWTH_H
#define TFN_GROWTH_H

#include "tfn_core.h"

/* ── L3: Growth Rate Definitions ─────────────────────────────────── */

/**
 * tfn_deposition_rate_from_flux — Convert atomic flux to ML/s rate
 *
 * L3: R [ML/s] = F [atoms/(cm²·s)] / N₀ [atoms/cm²]
 *
 * Typical MBE fluxes: 10¹³-10¹⁵ atoms/(cm²·s)
 * Typical evaporation: 10¹⁴-10¹⁶ atoms/(cm²·s)
 */
double tfn_deposition_rate_MLps(double flux_cm2s1, double n0_cm2);

/**
 * tfn_flux_from_pressure — Hertz-Knudsen impingement flux
 *
 * L3: F = P/√(2πmkT) [molecules/(m²·s)]
 *
 * For growth from vapor phase, the incident flux is determined by
 * the partial pressure of the depositing species.
 */
double tfn_flux_from_pressure(double pressure_Pa,
                               double molecular_mass_kg,
                               double temperature_K);

/* ── L4: Island Growth Rate ──────────────────────────────────────── */

/**
 * tfn_island_growth_rate_dr_dt — Growth rate of a single island (dR/dt)
 *
 * L4: dR/dt = (D·n₁·σ)/(2πR·N₀) for a 2D disk island
 *     dR/dt ∝ capture_number · adatom_density / island_perimeter
 *
 * The growth rate depends on the diffusion field around the island.
 */
double tfn_island_growth_rate_2d_disk(double diffusion_coeff_cm2ps,
                                       double adatom_density_cm2,
                                       double capture_number,
                                       double island_radius_cm,
                                       double n0_cm2);

/**
 * tfn_island_growth_rate_3d_cap — dR/dt for a 3D spherical cap island
 *
 * L4: Growth rate accounting for the 3D shape.
 * For a spherical cap with contact angle θ, volume V = π/3·R³·f(θ).
 */
double tfn_island_growth_rate_3d_cap(double diffusion_coeff_cm2ps,
                                      double adatom_density_cm2,
                                      double capture_number,
                                      double island_radius_cm,
                                      double contact_angle_rad,
                                      double n0_cm2);

/**
 * tfn_island_growth_by_direct_impingement — Growth from direct flux
 *
 * L4: dV/dt = F·A_projected / N₀  (atoms captured directly)
 *
 * Direct impingement on the island surface contributes to growth
 * in addition to adatom capture from the surrounding terrace.
 */
double tfn_island_growth_direct_impingement(double flux_cm2s1,
                                             double projected_area_cm2,
                                             double n0_cm2);

/* ── L5: Rate Equation Model ─────────────────────────────────────── */

/**
 * tfn_rate_equation_island_density — Solve rate equation for N(t)
 *
 * L5: dN/dt = J - 2·N·(dZ/dt)_coalescence
 *
 * The island density evolves due to nucleation (increase) and
 * coalescence (decrease). This is the fundamental rate equation
 * of thin film nucleation.
 *
 * Ref: Venables (1984)
 */
double tfn_rate_eq_island_density_step(double N_current,
                                        double nucleation_rate,
                                        double coalescence_rate,
                                        double dt);

/**
 * tfn_rate_eq_coverage_step — Rate equation for coverage
 *
 * L5: dθ/dt = F/N₀ + (D·n₁·σ·N)/N₀ - θ·F/N₀ (shadowing)
 *
 * Coverage evolves due to deposition, island growth, and shadowing.
 */
double tfn_rate_eq_coverage_step(double theta_current,
                                  double flux_cm2s1,
                                  double n0_cm2,
                                  double D_cm2ps,
                                  double n1_cm2,
                                  double capture_number,
                                  double island_density_cm2,
                                  double dt);

/* ── L5: Step-Flow Growth ────────────────────────────────────────── */

/**
 * tfn_step_velocity — Velocity of an atomic step
 *
 * L5: v_step = D·(n₁_up - n₁_down)/n₀ · 1/a
 *
 * Step velocity is driven by the gradient in adatom density
 * between the upper and lower terrace.
 *
 * The Ehrlich-Schwoebel barrier creates asymmetry:
 * n₁_up ≠ n₁_down, leading to step bunching or meandering.
 */
double tfn_step_velocity(double diffusion_coeff_cm2ps,
                          double n1_upstream_cm2,
                          double n1_downstream_cm2,
                          double hop_distance_cm,
                          double n0_cm2);

/**
 * tfn_step_spacing_equilibrium — Equilibrium step spacing (Gibbs-Wulff)
 *
 * L5: λ_eq ∝ β/Δμ, where β is step stiffness
 *
 * For a vicinal surface, the equilibrium step train spacing
 * is determined by the balance of step-step repulsion and
 * the chemical potential driving force.
 */
double tfn_step_spacing_equilibrium(double step_stiffness_eVpnm,
                                     double chemical_potential_diff_eV,
                                     double temperature_K);

/**
 * tfn_ehrlich_schwoebel_asymmetry — Adatom density ratio up/down
 *
 * L5: n_up/n_down = exp(ΔE_ES/kT)
 *
 * The Ehrlich-Schwoebel barrier ΔE_ES is the extra energy for
 * an adatom to hop down a step edge.
 *
 * L8: ES barrier causes kinetic roughening and mound formation.
 */
double tfn_es_asymmetry_ratio(double ehrlich_schwoebel_barrier_eV,
                               double temperature_K);

/* ── L5: Layer-by-Layer Growth ───────────────────────────────────── */

/**
 * tfn_rheed_oscillation_period — Period of RHEED intensity oscillation
 *
 * L5: T_osc = 1 / R [s/ML]
 *
 * RHEED oscillations are the signature of layer-by-layer (FM) growth.
 * Each period corresponds to the completion of one monolayer.
 *
 * The damping of oscillations indicates the transition from
 * layer-by-layer to step-flow or 3D growth.
 */
double tfn_rheed_oscillation_period(double deposition_rate_MLps);

/**
 * tfn_rheed_oscillation_damping — Normalized oscillation amplitude
 *
 * L5: I(t)/I₀ = exp(-t/τ_damp) where τ_damp depends on step density.
 *
 * Damping time constant increases with temperature (larger diffusion
 * length → more perfect layer-by-layer growth).
 */
double tfn_rheed_damping_envelope(double t_s,
                                   double damping_time_constant_s);

/* ── L5: Island Shape ────────────────────────────────────────────── */

/**
 * tfn_island_aspect_ratio_kinetic — Kinetic aspect ratio of an island
 *
 * L5: h/R ∝ (D_terrace/D_step) · ES_barrier_factor
 *
 * Island shape depends on the competition between terrace and step-edge
 * diffusion. Strong ES barriers produce taller islands (larger h/R).
 */
double tfn_island_aspect_ratio_kinetic(double D_terrace_cm2ps,
                                        double D_step_edge_cm2ps,
                                        double es_barrier_eV,
                                        double temperature_K,
                                        double deposition_rate_MLps);

/**
 * tfn_island_shape_wulff — Wulff construction for equilibrium shape
 *
 * L5: The equilibrium crystal shape minimizes surface energy:
 *     γ_i / h_i = constant for all facets i.
 *
 * This gives the equilibrium island aspect ratio.
 */
double tfn_wulff_aspect_ratio(double gamma_top_Jpm2,
                               double gamma_side_Jpm2);

/* ── L8: Growth Instability ──────────────────────────────────────── */

/**
 * tfn_mound_slope — Mound slope from kinetic roughening
 *
 * L8: tan(φ) ∝ (R/a²·D)^(1/4) · exp(ΔE_ES/4kT)
 *
 * Mound formation during homoepitaxial growth is driven by
 * the Ehrlich-Schwoebel barrier. The mound slope increases
 * with deposition rate and ES barrier height.
 *
 * Ref: Krug, Adv. Phys. 46:139 (1997)
 */
double tfn_mound_slope_rad(double deposition_rate_MLps,
                            double diffusion_coeff_cm2ps,
                            double es_barrier_eV,
                            double hop_distance_cm,
                            double temperature_K);

/**
 * tfn_growth_roughness — Surface roughness from stochastic growth
 *
 * L8: σ² ∝ t^(2β) with growth exponent β = 0 for random deposition,
 *     β = 1/3 for KPZ, β = 0 for Edwards-Wilkinson.
 *
 * RMS roughness as function of deposited thickness.
 */
double tfn_growth_roughness_random_deposition(double thickness_nm,
                                               double monolayer_thickness_nm);

double tfn_growth_roughness_surface_diffusion(double thickness_nm,
                                               double monolayer_thickness_nm,
                                               double diffusion_length_cm);

/* ── L8: SK Transition ───────────────────────────────────────────── */

/**
 * tfn_sk_critical_thickness — Critical thickness for SK transition
 *
 * L8: h_c = (b/4πε(1+ν))·ln(4h_c/b) — Matthews-Blakeslee criterion
 *
 * For lattice-mismatched epitaxy, the layer-by-layer growth becomes
 * unstable above a critical thickness. Misfit dislocations form.
 */
double tfn_sk_critical_thickness(double burgers_vector_nm,
                                  double lattice_mismatch,
                                  double poisson_ratio);

/* ── Additional Growth Utilities ─────────────────────────────────── */

double tfn_rheed_intensity(double t_s, double I0, double period_s,
                            double damping_tau_s, double oscillation_amplitude);

double tfn_island_density_prefactor(int dimensionality, double capture_number);

double tfn_growth_rate_diffusion_limited(double D_cm2ps, double n1_cm2,
                                          double island_density_cm2,
                                          double capture_number, double n0_cm2);

double tfn_growth_rate_attachment_limited(double hop_rate_s1, double n1_cm2,
                                           double step_density_cm1,
                                           double attachment_barrier_eV,
                                           double temperature_K);

double tfn_dynamic_growth_exponent(double regime_param);

double tfn_amar_family_distribution(double u, int i_star);

double tfn_growth_regime_parameter(double diffusion_coeff_cm2ps,
                                    double deposition_rate_MLps,
                                    double hop_distance_cm);

#endif /* TFN_GROWTH_H */
