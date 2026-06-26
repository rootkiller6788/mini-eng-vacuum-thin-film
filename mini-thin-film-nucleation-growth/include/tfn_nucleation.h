/**
 * tfn_nucleation.h — Thin Film Nucleation Theory
 *
 * Knowledge coverage:
 *   L1: Classical nucleation theory (CNT), atomistic nucleation, Zeldovich factor
 *   L2: Heterogeneous vs homogeneous nucleation on surfaces
 *   L3: Nucleation rate (cm⁻²·s⁻¹), critical size, nucleation barrier
 *   L4: Walton relation, rate equations, adatom density balance
 *   L5: Nucleation rate calculation methods
 *   L8: Coverage-dependent nucleation, multi-species nucleation
 *
 * References:
 *   - Venables et al., Rep. Prog. Phys. 47:399 (1984) — Rate equation approach
 *   - Walton, J. Chem. Phys. 37:2182 (1962) — Atomistic nucleation
 *   - Zinsmeister, Vacuum 16:529 (1966) — Rate equations
 *   - Kashchiev, "Nucleation: Basic Theory with Applications" (2000)
 */

#ifndef TFN_NUCLEATION_H
#define TFN_NUCLEATION_H

#include "tfn_core.h"

/* ── L5: Zeldovich factor ───────────────────────────────────────── */

/**
 * tfn_zeldovich_factor — Zeldovich non-equilibrium factor Z
 *
 * L4: Z = sqrt(DeltaG* / (3*pi*kT*(i_star)^2))
 *
 * Z accounts for the probability that a critical nucleus grows
 * rather than decays. Z ~ 0.01-0.1 typically.
 *
 * Ref: Kashchiev (2000), Eq. 7.41
 */
double tfn_zeldovich_factor(double delta_G_star_eV,
                             double temperature_K,
                             double i_star);

/* ── L5: CNT Nucleation Rate ────────────────────────────────────── */

/**
 * tfn_cnt_nucleation_rate — Classical nucleation theory rate
 *
 * L4: J = omega* * Z * N0 * exp(-DeltaG* / (kT))
 *
 * where:
 *   ω* = attachment frequency (adatom impingement rate on critical nucleus)
 *   Z  = Zeldovich factor
 *   N₀ = areal density of adsorption sites (cm⁻²)
 *   ΔG* = critical free energy barrier (eV)
 *
 * Units: nuclei/(cm²·s)
 *
 * Ref: Venables (1984), Eq. 3.10
 */
double tfn_cnt_nucleation_rate(double omega_star_s1,
                                double zeldovich_factor,
                                double n0_cm2,
                                double delta_G_star_eV,
                                double temperature_K);

/* ── L5: Attachment frequency ───────────────────────────────────── */

/**
 * tfn_attachment_frequency — Adatom attachment rate to critical nucleus
 *
 * L5: ω* = 2πr* · D · n₁ / a²
 *
 * where r* = critical radius (cm), D = adatom diffusion coefficient (cm²/s),
 * n₁ = adatom density (cm⁻²), a = hop distance (cm).
 *
 * This represents the rate at which diffusing adatoms encounter
 * the perimeter of a critical nucleus.
 */
double tfn_attachment_frequency(double r_star_cm,
                                 double D_cm2ps,
                                 double n1_cm2,
                                 double hop_distance_cm);

/* ── L5: Critical Radius (Capillarity) ──────────────────────────── */

/**
 * tfn_critical_radius_capillarity — Gibbs-Thomson critical radius
 *
 * L4: r* = 2γ·Ω / (kT·ln S)
 *
 * where γ = surface energy (J/m²), Ω = atomic volume (m³),
 * S = supersaturation, T = temperature.
 *
 * For disk-shaped nuclei (2D): r* = γ_edge·Ω / (kT·ln S)
 * For spherical caps (3D): r* = 2γ·sinθ·Ω / (kT·ln S)
 *
 * Ref: Markov (2003), Ch. 3.2
 */
double tfn_critical_radius_3d_cap(double surface_energy_Jpm2,
                                   double contact_angle_rad,
                                   double supersaturation,
                                   double temperature_K,
                                   double atomic_volume_m3);

double tfn_critical_radius_2d_disk(double edge_energy_Jpm,
                                    double supersaturation,
                                    double temperature_K,
                                    double atomic_volume_m3);

/* ── L5: Atomistic Nucleation Rate (Walton) ─────────────────────── */

/**
 * tfn_atomistic_nucleation_rate — Walton relation
 *
 * L4: J = R · N₀ · (R/ν·N₀)^{i*} · exp((i*+1)E_a + E_i*)/(kT)
 *
 * where R = deposition rate, ν = attempt frequency,
 * E_a = adatom adsorption energy, E_i* = critical nucleus binding energy.
 *
 * This form is valid when i* ≤ 10 and the critical nucleus
 * is too small for continuum capillarity theory.
 *
 * Ref: Walton, J. Chem. Phys. 37:2182 (1962)
 */
double tfn_atomistic_nucleation_rate(double deposition_rate_cm2s1,
                                      double attempt_frequency_s1,
                                      double n0_cm2,
                                      int i_star,
                                      double E_a_eV,
                                      double E_i_star_eV,
                                      double temperature_K);

/* ── L5: Adatom Density (Rate Equation) ─────────────────────────── */

/**
 * tfn_steady_adatom_density — Steady-state adatom density
 *
 * L4: n₁ = R·τ_a where τ_a = (1/ν₀)·exp(E_d/kT) is adatom lifetime.
 *
 * At steady state, the balance between deposition (source) and
 * desorption + capture (sinks) determines n₁.
 *
 * With capture: n₁ = R / (ν₀·exp(-E_d/kT) + σ·D·n_x)
 */
double tfn_steady_adatom_density(double deposition_rate_cm2s1,
                                  double desorption_barrier_eV,
                                  double attempt_frequency_s1,
                                  double temperature_K);

/**
 * tfn_adatom_density_with_capture — Adatom density including island capture
 *
 * L4: dn₁/dt = R - n₁/τ_des - 2σ₁D·n₁² - σ_xD·n₁·n_x
 *
 * Steady state solution accounting for desorption and capture.
 */
double tfn_adatom_density_with_capture(double deposition_rate_cm2s1,
                                        double desorption_barrier_eV,
                                        double diffusion_barrier_eV,
                                        double attempt_frequency_s1,
                                        double hop_distance_cm,
                                        double capture_number,
                                        double island_density_cm2,
                                        double temperature_K);

/* ── L5: Adatom Lifetime ─────────────────────────────────────────── */

/**
 * tfn_adatom_lifetime — Mean residence time of an adatom on the surface
 *
 * L3: τ_des = (1/ν₀)·exp(E_des/kT)
 *
 * Before desorbing, an adatom visits N_diff = τ_des/τ_hop sites.
 * The diffusion length λ_diff = a·√(N_diff) = a·√(ν₀·exp(-E_diff/kT)·τ_des).
 */
double tfn_adatom_lifetime_desorption(double desorption_barrier_eV,
                                       double attempt_frequency_s1,
                                       double temperature_K);

double tfn_adatom_diffusion_length(double diffusion_barrier_eV,
                                    double desorption_barrier_eV,
                                    double hop_distance_cm,
                                    double temperature_K);

/* ── L5: Capture Number ──────────────────────────────────────────── */

/**
 * tfn_capture_number — Capture number for diffusing adatoms
 *
 * L5: σ ≈ 2π / ln(L/r_avg) for 2D diffusion field (BKL theory)
 *
 * The capture number relates the adatom density to the island growth rate.
 * It depends on the island size distribution and surface coverage.
 *
 * Ref: Bales & Chrzan, Phys. Rev. B 50:6057 (1994)
 */
double tfn_capture_number_bkl(double diffusion_length_cm,
                               double mean_island_radius_cm);

/**
 * tfn_capture_number_uniform_depletion — Lattice approximation
 *
 * σ = 2π / ln(1/√Z) where Z = island coverage fraction.
 *
 * Simple geometric approximation for the diffusion capture zone.
 */
double tfn_capture_number_geometric(double island_coverage);

/* ── L5: Nucleation Rate Power Laws ─────────────────────────────── */

/**
 * tfn_nucleation_rate_power_law — Power-law scaling with deposition rate
 *
 * L5: J ~ R^chi where chi = i_star / (i_star + 2.5) for complete condensation
 *     (from rate equation analysis)
 *
 * This scaling relation is used experimentally to determine i*
 * from the slope of log(J) vs log(R).
 */
double tfn_nucleation_power_exponent(int i_star, int dimensionality);

/**
 * tfn_maximum_island_density — Saturation island density
 *
 * L5: N_sat ~ (R/D)^{i_star / (i_star + 2.5)}
 *
 * The island density saturates when nucleation ceases due to
 * adatom capture by existing islands.
 */
double tfn_maximum_island_density(double deposition_rate_cm2s1,
                                   double diffusion_coeff_cm2ps,
                                   int i_star,
                                   double n0_cm2);

/* ── L8: Coverage-Dependent Nucleation ──────────────────────────── */

/**
 * tfn_coverage_dependent_barrier — ΔG* as a function of coverage
 *
 * L8: As coverage increases, the effective supersaturation decreases
 * because the adatom density decreases due to capture. This modifies
 * the nucleation barrier.
 */
double tfn_effective_supersaturation(double nominal_supersaturation,
                                      double coverage,
                                      double n1_initial,
                                      double n1_current);

/**
 * tfn_nucleation_rate_coverage — Coverage-dependent nucleation rate
 *
 * L8: J(θ) = J₀ · (1-θ)·exp(-(ΔG*(θ)-ΔG*₀)/kT)
 *
 * The factor (1-θ) accounts for reduced available area for nucleation.
 */
double tfn_nucleation_rate_coverage_dependent(double J0,
                                               double coverage,
                                               double delta_G_star_shift_eV,
                                               double temperature_K);

/* ── L8: Multi-Species Nucleation ───────────────────────────────── */

/**
 * tfn_binary_nucleation_free_energy — ΔG for two-component nucleus
 *
 * L8: ΔG(n_A, n_B) = -n_A·Δμ_A - n_B·Δμ_B + edge_energy + strain
 *
 * Binary alloy nucleation in thin films.
 */
double tfn_binary_nucleation_free_energy(int n_A, int n_B,
                                          double delta_mu_A_eV,
                                          double delta_mu_B_eV,
                                          double edge_energy_per_atom_eV,
                                          double mixing_energy_eV);

void tfn_zinsmeister_step(double *n1, double *N, double *Z,
                          double R_cm2s1, double tau_des_s,
                          double D_cm2ps, double sigma_1, double sigma,
                          double N0_cm2, double dt_s, int i_star);

double tfn_nucleation_barrier_from_rate(double J_measured_cm2s1,
                                         double omega_star_s1,
                                         double zeldovich_factor,
                                         double n0_cm2,
                                         double temperature_K);

double tfn_2d_nucleation_rate(double D_cm2ps, double n1_cm2,
                               double delta_G_star_2D_eV, double temperature_K);

double tfn_incubation_time(double zeldovich_factor, double omega_star_s1);

#endif /* TFN_NUCLEATION_H */
