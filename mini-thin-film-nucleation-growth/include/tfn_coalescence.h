/**
 * tfn_coalescence.h — Island Coalescence and Ostwald Ripening
 *
 * Knowledge coverage:
 *   L1: Coalescence, sintering, Ostwald ripening, Smoluchowski ripening
 *   L2: Gibbs-Thomson effect, Lifshitz-Slyozov-Wagner (LSW) theory
 *   L3: Ripening exponent, rate constant, cluster mobility
 *   L4: Mass conservation in ripening, size distribution evolution
 *   L5: LSW asymptotic distribution, mean-field ripening models
 *   L8: Anomalous ripening, cluster diffusion coalescence
 *
 * References:
 *   - Lifshitz & Slyozov, J. Phys. Chem. Solids 19:35 (1961)
 *   - Wagner, Z. Elektrochem. 65:581 (1961)
 *   - Zinke-Allmang, Feldman, Grabow, Surf. Sci. Rep. 16:377 (1992)
 *   - Wynblatt & Gjostein, Prog. Solid State Chem. 9:21 (1975)
 */

#ifndef TFN_COALESCENCE_H
#define TFN_COALESCENCE_H

#include "tfn_core.h"

/* ── L1: Coalescence Event ───────────────────────────────────────── */

/**
 * tfn_coalescence_event_t — Two islands merging into one
 *
 * L1 Definition: Coalescence is the merging of two contacting islands,
 * driven by the reduction of total surface energy.
 */
typedef struct {
    int      island_id_A;
    int      island_id_B;
    double   time_s;
    double   radius_before_A_nm;
    double   radius_before_B_nm;
    double   radius_after_nm;
    double   energy_released_eV;
    double   characteristic_time_s;
} tfn_coalescence_event_t;

/* ── L2: Gibbs-Thomson Effect ────────────────────────────────────── */

/**
 * tfn_gibbs_thomson_concentration — Equilibrium adatom concentration
 *                                   at a curved island surface
 *
 * L4: n_eq(R) = n_eq(∞) · exp(2γΩ/(RkT))  (3D)
 *     n_eq(R) = n_eq(∞) · exp(γ_edge·Ω/(RkT))  (2D perimeter)
 *
 * Smaller islands have higher equilibrium adatom concentrations,
 * driving mass transport from small to large islands (ripening).
 *
 * Ref: Zinke-Allmang (1992), Eq. 2.1
 */
double tfn_gibbs_thomson_density_3d(double n_eq_inf_cm2,
                                     double surface_energy_Jpm2,
                                     double atomic_volume_m3,
                                     double radius_nm,
                                     double temperature_K);

double tfn_gibbs_thomson_density_2d(double n_eq_inf_cm2,
                                     double edge_energy_Jpm,
                                     double atomic_area_m2,
                                     double radius_nm,
                                     double temperature_K);

/* ── L5: LSW Ripening ────────────────────────────────────────────── */

/**
 * tfn_lsw_mean_radius_evolution — LSW ripening: ⟨R⟩³ ∝ t
 *
 * L5: ⟨R⟩³ - ⟨R₀⟩³ = K_LSW · t
 *
 * where K_LSW = (8γΩ²D·n_eq_inf)/(9kT) for diffusion-limited ripening
 *     or K_LSW = (8γΩ²·β)/(9kT) for interface-limited ripening
 *
 * The LSW theory predicts a universal asymptotic size distribution:
 * f(ρ) where ρ = R/⟨R⟩, with maximum at ρ = 1.5 and ρ_max = 1.5.
 *
 * Ref: Lifshitz & Slyozov (1961)
 */
double tfn_lsw_ripening_rate_constant(double surface_energy_Jpm2,
                                       double atomic_volume_m3,
                                       double diffusion_coeff_cm2ps,
                                       double n_eq_inf_cm2,
                                       double temperature_K);

double tfn_lsw_mean_radius(double initial_mean_radius_nm,
                            double ripening_rate_K,
                            double time_s,
                            double time_zero_s);

/**
 * tfn_lsw_size_distribution — LSW asymptotic normalized distribution
 *
 * L5: f(ρ) = (81/2^(5/3))·ρ²·exp(-1/(1-2ρ/3)) / ((3+ρ)^(7/3)·(3/2-ρ)^(11/3))
 *     for ρ = R/⟨R⟩, 0 ≤ ρ ≤ 3/2
 *
 * Returns the probability density at normalized radius ρ.
 */
double tfn_lsw_size_distribution(double rho);

/**
 * tfn_lsw_cumulative_distribution — Cumulative distribution F(ρ)
 *
 * Integrates the LSW distribution numerically from 0 to ρ.
 */
double tfn_lsw_cumulative_distribution(double rho, int n_steps);

/* ── L5: Cluster Diffusion Coalescence ───────────────────────────── */

/**
 * tfn_cluster_diffusion_coefficient — Diffusion coefficient of an island
 *
 * L5: D_N ∝ R^{-γ}, where γ = 1, 2, or 3 depending on mechanism:
 *     γ = 1: evaporation-condensation
 *     γ = 2: terrace diffusion (periphery diffusion)
 *     γ = 3: interface diffusion
 *
 * Ref: Wen, Evans, Bartelt, Burnett, Thiel, Phys. Rev. Lett. 76:652 (1996)
 */
double tfn_cluster_diffusion_coeff(double D0_cm2ps,
                                    double radius_nm,
                                    double exponent_gamma);

/**
 * tfn_smoluchowski_coalescence_rate — Rate of coalescence by cluster diffusion
 *
 * L5: K_coal = 4π·(D_A + D_B)·(R_A + R_B) for diffusion-limited coalescence
 *
 * Smoluchowski rate equation for irreversible cluster-cluster aggregation.
 */
double tfn_smoluchowski_coalescence_rate(double DA_cm2ps,
                                          double DB_cm2ps,
                                          double RA_nm,
                                          double RB_nm);

/**
 * tfn_coalescence_characteristic_time — Characteristic time for two-island coalescence
 *
 * L5: τ_coal ∝ R⁴/(D·Ω) for surface-diffusion-driven sintering
 *
 * Ref: Nichols & Mullins, J. Appl. Phys. 36:1826 (1965)
 */
double tfn_coalescence_characteristic_time(double mean_radius_nm,
                                            double surface_diffusion_coeff_cm2ps,
                                            double surface_energy_Jpm2,
                                            double atomic_volume_m3,
                                            double temperature_K);

/* ── L4: Mass Conservation ───────────────────────────────────────── */

/**
 * tfn_ripening_mass_conservation_check — Check mass conservation
 *
 * L4: Σ V_i = constant (total island volume conserved during ripening)
 *
 * Returns relative deviation from the initial total volume.
 */
double tfn_ripening_mass_check(const tfn_island_ensemble_t *ens,
                                double initial_total_volume_nm3);

/* ── L5: Size Distribution Evolution ─────────────────────────────── */

/**
 * tfn_size_distribution_histogram — Bin island ensemble by radius
 *
 * Creates a histogram of island sizes for comparison with
 * theoretical distributions (LSW, log-normal, etc.).
 */
int tfn_size_histogram(const tfn_island_ensemble_t *ens,
                        double *bins_lower_nm,
                        int n_bins,
                        int *counts);

double tfn_log_normal_size_distribution(double radius_nm,
                                         double mu_ln,
                                         double sigma_ln);

/**
 * tfn_ripening_step — One timestep of Ostwald ripening
 *
 * L5: dR_i/dt = (K/R_i²)·(R_i/R_c - 1)
 *
 * Islands with R > R_c grow, R < R_c shrink.
 * R_c is the critical radius = mean radius in LSW.
 */
void tfn_ripening_step(tfn_island_ensemble_t *ens,
                       double ripening_rate_K,
                       double dt_s);

/**
 * tfn_find_critical_radius_ripening — Instantaneous critical radius
 *
 * L5: R_c = ⟨R²⟩/⟨R⟩ for diffusion-limited ripening
 *
 * Islands with R_i > R_c are stable and grow.
 * Islands with R_i < R_c are unstable and shrink.
 */
double tfn_critical_radius_ripening(const tfn_island_ensemble_t *ens);

/* ── L8: Anomalous Ripening ──────────────────────────────────────── */

/**
 * tfn_ripening_with_stress — Ripening with elastic stress effects
 *
 * L8: dR/dt = (K/R²)·((1/R_c - 1/R) + ξ·Δσ²/(R·E))
 *
 * Elastic interactions between islands modify the ripening kinetics.
 * Compressive/tensile stress fields alter local chemical potentials.
 */
double tfn_ripening_rate_with_stress(double radius_nm,
                                      double critical_radius_nm,
                                      double ripening_rate_K,
                                      double stress_Jpm3,
                                      double youngs_modulus_Pa);

/**
 * tfn_ripening_anisotropic — Anisotropic ripening on patterned surfaces
 *
 * L8: dR/dt modified by anisotropic diffusion field.
 * On vicinal surfaces, ripening is faster along steps than across.
 */
double tfn_ripening_anisotropic_rate(double radius_nm,
                                      double critical_radius_nm,
                                      double K_parallel,
                                      double K_perpendicular,
                                      double angle_rad);

/* ── Coalescence Event Simulation ────────────────────────────────── */

int tfn_check_coalescence(tfn_island_t *island_A, tfn_island_t *island_B);

double tfn_island_number_decay(double N0_cm2,
                                double coalescence_rate_constant_cm2ps,
                                double time_s);

double tfn_coalescence_rate_estimate(double dtheta_dt,
                                      double island_density_cm2,
                                      double coverage);

double tfn_percolation_threshold_2d(void);

int  tfn_check_percolation(const tfn_island_ensemble_t *ens);

#endif /* TFN_COALESCENCE_H */
