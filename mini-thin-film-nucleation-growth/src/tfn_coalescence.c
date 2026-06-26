/**
 * tfn_coalescence.c — Island Coalescence and Ostwald Ripening
 *
 * Implements: Gibbs-Thomson effect, LSW ripening theory,
 * cluster diffusion coalescence, Smoluchowski rate,
 * size distribution evolution, stress effects.
 *
 * References:
 *   - Lifshitz & Slyozov, J. Phys. Chem. Solids 19:35 (1961)
 *   - Wagner, Z. Elektrochem. 65:581 (1961)
 *   - Zinke-Allmang et al., Surf. Sci. Rep. 16:377 (1992)
 *   - Nichols & Mullins, J. Appl. Phys. 36:1826 (1965)
 */

#include "tfn_coalescence.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

/* ── Gibbs-Thomson Effect ────────────────────────────────────────── */

double tfn_gibbs_thomson_density_3d(double n_eq_inf_cm2,
                                     double surface_energy_Jpm2,
                                     double atomic_volume_m3,
                                     double radius_nm,
                                     double temperature_K)
{
    /*
     * L4: n_eq(R) = n_eq(∞)·exp(2γΩ/(RkT))
     *
     * The Gibbs-Thomson (Kelvin) effect: small particles have higher
     * equilibrium vapor pressure / adatom concentration due to the
     * Laplace pressure ΔP = 2γ/R.
     *
     * This drives Ostwald ripening: atoms evaporate from small islands
     * and condense on large ones.
     */
    if (radius_nm <= 0.0 || temperature_K <= 0.0) return n_eq_inf_cm2;
    if (surface_energy_Jpm2 <= 0.0) return n_eq_inf_cm2;
    if (n_eq_inf_cm2 <= 0.0) return 0.0;

    double kT_J = TFN_KB * temperature_K;
    double R_m = radius_nm * 1e-9;
    double exponent = 2.0 * surface_energy_Jpm2 * atomic_volume_m3 / (R_m * kT_J);

    /* Guard overflow/underflow */
    if (exponent > 50.0) return n_eq_inf_cm2 * exp(50.0);
    if (exponent < -50.0) return n_eq_inf_cm2 * exp(-50.0);

    return n_eq_inf_cm2 * exp(exponent);
}

double tfn_gibbs_thomson_density_2d(double n_eq_inf_cm2,
                                     double edge_energy_Jpm,
                                     double atomic_area_m2,
                                     double radius_nm,
                                     double temperature_K)
{
    /*
     * L4: n_eq(R) = n_eq(∞)·exp(γ_edge·a²/(RkT))
     *
     * For 2D islands, the chemical potential shift is driven by
     * the edge energy (line tension) rather than surface energy.
     */
    if (radius_nm <= 0.0 || temperature_K <= 0.0) return n_eq_inf_cm2;
    if (edge_energy_Jpm <= 0.0) return n_eq_inf_cm2;
    if (n_eq_inf_cm2 <= 0.0) return 0.0;

    double kT_J = TFN_KB * temperature_K;
    double R_m = radius_nm * 1e-9;
    double exponent = edge_energy_Jpm * atomic_area_m2 / (R_m * kT_J);

    if (exponent > 50.0) return n_eq_inf_cm2 * exp(50.0);
    if (exponent < -50.0) return n_eq_inf_cm2 * exp(-50.0);

    return n_eq_inf_cm2 * exp(exponent);
}

/* ── LSW Ripening ────────────────────────────────────────────────── */

double tfn_lsw_ripening_rate_constant(double surface_energy_Jpm2,
                                       double atomic_volume_m3,
                                       double diffusion_coeff_cm2ps,
                                       double n_eq_inf_cm2,
                                       double temperature_K)
{
    /*
     * L5: K_LSW = (8γΩ²·D·n_eq_inf) / (9kT)
     *
     * For diffusion-limited Ostwald ripening.
     *
     * ⟨R⟩³ - ⟨R₀⟩³ = K_LSW·t
     *
     * Units: K [nm³/s]
     */
    if (temperature_K <= 0.0 || diffusion_coeff_cm2ps <= 0.0 ||
        n_eq_inf_cm2 <= 0.0) {
        return 0.0;
    }

    double kT_J = TFN_KB * temperature_K;

    /* Convert to consistent units (cm → nm) */
    double D_nm2ps = diffusion_coeff_cm2ps * 1e14;
    double n_eq_nm2 = n_eq_inf_cm2 * 1e-14;

    double K = (8.0 / 9.0) * surface_energy_Jpm2 * atomic_volume_m3 * atomic_volume_m3
               * D_nm2ps * n_eq_nm2 / kT_J;

    return K;
}

double tfn_lsw_mean_radius(double initial_mean_radius_nm,
                            double ripening_rate_K,
                            double time_s,
                            double time_zero_s)
{
    /*
     * L5: ⟨R⟩³ = ⟨R₀⟩³ + K·(t - t₀)
     *
     * ⇒ ⟨R⟩ = (⟨R₀⟩³ + K·Δt)^(1/3)
     */
    if (initial_mean_radius_nm <= 0.0 || ripening_rate_K <= 0.0) {
        return initial_mean_radius_nm;
    }

    double dt = time_s - time_zero_s;
    if (dt < 0.0) dt = 0.0;

    double R0_cubed = initial_mean_radius_nm * initial_mean_radius_nm
                      * initial_mean_radius_nm;
    double R_cubed = R0_cubed + ripening_rate_K * dt;

    if (R_cubed <= 0.0) return 0.0;
    return pow(R_cubed, 1.0 / 3.0);
}

double tfn_lsw_size_distribution(double rho)
{
    /*
     * L5: LSW asymptotic cluster size distribution:
     *
     * f(ρ) = (81/2^(5/3))·ρ²·exp(-1/(1-2ρ/3))
     *        / ((3+ρ)^(7/3)·(3/2-ρ)^(11/3))
     *
     * for 0 ≤ ρ = R/⟨R⟩ ≤ 3/2
     *
     * This is the universal asymptotic size distribution for
     * diffusion-limited Ostwald ripening (LSW theory).
     *
     * Key features:
     * - Maximum at ρ ≈ 1.135
     * - Cutoff at ρ_max = 3/2
     * - ⟨ρ⟩ = 1 by definition
     * - Skewed toward larger sizes
     */
    if (rho <= 0.0 || rho >= 1.5) return 0.0;

    double epsilon = 1e-10;
    if (rho > 1.5 - epsilon) rho = 1.5 - epsilon;

    double factor1 = 81.0 / pow(2.0, 5.0 / 3.0);
    double numerator = rho * rho * exp(-1.0 / (1.0 - 2.0 * rho / 3.0));
    double denom1 = pow(3.0 + rho, 7.0 / 3.0);
    double denom2 = pow(1.5 - rho, 11.0 / 3.0);

    double f = factor1 * numerator / (denom1 * denom2);
    return f;
}

double tfn_lsw_cumulative_distribution(double rho, int n_steps)
{
    /*
     * L5: Numerical integration of LSW distribution using
     * Simpson's rule.
     *
     * F(ρ) = ∫₀^ρ f(u) du / ∫₀^(3/2) f(u) du
     */
    if (rho <= 0.0) return 0.0;
    if (rho >= 1.5) return 1.0;
    if (n_steps < 10) n_steps = 100;
    if (n_steps > 10000) n_steps = 10000;

    double dx = rho / (double)n_steps;
    double integral = 0.0;

    /* Simpson integration */
    for (int i = 0; i < n_steps; i++) {
        double x0 = (double)i * dx;
        double x1 = x0 + dx / 2.0;
        double x2 = x0 + dx;
        double f0 = tfn_lsw_size_distribution(x0);
        double f1 = tfn_lsw_size_distribution(x1);
        double f2 = tfn_lsw_size_distribution(x2);
        integral += (dx / 6.0) * (f0 + 4.0 * f1 + f2);
    }

    /* Normalize by total integral */
    double total_integral = tfn_lsw_cumulative_distribution(1.5, n_steps);
    if (total_integral <= 0.0) return 0.0;

    return integral / total_integral;
}

/* ── Cluster Diffusion Coalescence ───────────────────────────────── */

double tfn_cluster_diffusion_coeff(double D0_cm2ps,
                                    double radius_nm,
                                    double exponent_gamma)
{
    /*
     * L5: D_N ∝ R^{−γ}
     *
     * γ = 1: evaporation-condensation (cluster moves by atom exchange)
     * γ = 2: terrace diffusion (periphery diffusion)
     * γ = 3: interface diffusion (cluster slides on substrate)
     *
     * Ref: Wen et al., Phys. Rev. Lett. 76:652 (1996)
     */
    if (radius_nm <= 0.0) return D0_cm2ps;
    if (D0_cm2ps <= 0.0) return 0.0;

    double factor = pow(radius_nm, -exponent_gamma);

    /* Guard against huge values for very small R */
    if (factor > 1e20) factor = 1e20;

    return D0_cm2ps * factor;
}

double tfn_smoluchowski_coalescence_rate(double DA_cm2ps,
                                          double DB_cm2ps,
                                          double RA_nm,
                                          double RB_nm)
{
    /*
     * L5: K_coal = 4π·(D_A + D_B)·(R_A + R_B)
     *
     * Smoluchowski coagulation rate for diffusion-limited
     * cluster-cluster aggregation.
     *
     * Units: cm²/s (bimolecular rate constant)
     */
    if (RA_nm <= 0.0 || RB_nm <= 0.0) return 0.0;

    double R_sum_cm = (RA_nm + RB_nm) * 1e-7;
    double D_sum = DA_cm2ps + DB_cm2ps;

    return 4.0 * M_PI * D_sum * R_sum_cm;
}

double tfn_coalescence_characteristic_time(double mean_radius_nm,
                                            double surface_diffusion_coeff_cm2ps,
                                            double surface_energy_Jpm2,
                                            double atomic_volume_m3,
                                            double temperature_K)
{
    /*
     * L5: τ_coal ∝ R⁴/(D_s·Ω)  (surface diffusion sintering)
     *
     * This is the time required for two touching islands to
     * coalesce into a single larger island.
     *
     * The R⁴ dependence means that coalescence is much faster
     * for small islands than large ones.
     *
     * Ref: Nichols & Mullins (1965)
     */
    if (mean_radius_nm <= 0.0 || surface_diffusion_coeff_cm2ps <= 0.0 ||
        temperature_K <= 0.0) {
        return 1e9;
    }

    double kT_J = TFN_KB * temperature_K;
    double R_cm = mean_radius_nm * 1e-7;

    /* Nichols-Mullins formula: τ ∝ R⁴·kT/(D_s·γ·Ω) */
    double numerator = R_cm * R_cm * R_cm * R_cm * kT_J;
    double denominator = surface_diffusion_coeff_cm2ps * surface_energy_Jpm2
                         * atomic_volume_m3;

    if (denominator <= 0.0) return 1e9;
    return numerator / denominator;
}

/* ── Mass Conservation Check ─────────────────────────────────────── */

double tfn_ripening_mass_check(const tfn_island_ensemble_t *ens,
                                double initial_total_volume_nm3)
{
    /*
     * L4: Σ V_i = constant (mass conservation during ripening)
     *
     * Returns relative deviation from initial total volume.
     */
    if (!ens || initial_total_volume_nm3 <= 0.0) return -1.0;

    double current_volume = 0.0;
    for (int i = 0; i < ens->n_islands; i++) {
        /* Approximate volume from radius and aspect ratio */
        double R = ens->islands[i].radius_nm;
        double H = ens->islands[i].height_nm;
        current_volume += M_PI * R * R * H;
    }

    return (current_volume - initial_total_volume_nm3) / initial_total_volume_nm3;
}

/* ── Size Distribution ───────────────────────────────────────────── */

int tfn_size_histogram(const tfn_island_ensemble_t *ens,
                        double *bins_lower_nm,
                        int n_bins,
                        int *counts)
{
    /*
     * L5: Create histogram of island sizes by radius.
     *
     * Returns total number of islands binned.
     */
    if (!ens || !bins_lower_nm || !counts || n_bins <= 0) return 0;

    for (int i = 0; i < n_bins; i++) counts[i] = 0;

    int total = 0;
    for (int i = 0; i < ens->n_islands; i++) {
        double R = ens->islands[i].radius_nm;
        for (int b = 0; b < n_bins - 1; b++) {
            if (R >= bins_lower_nm[b] && R < bins_lower_nm[b + 1]) {
                counts[b]++;
                total++;
                break;
            }
        }
        /* Last bin: >= last boundary */
        if (R >= bins_lower_nm[n_bins - 1]) {
            counts[n_bins - 1]++;
            total++;
        }
    }
    return total;
}

double tfn_log_normal_size_distribution(double radius_nm,
                                         double mu_ln,
                                         double sigma_ln)
{
    /*
     * L5: Log-normal distribution common for island sizes:
     *
     * f(R) = (1/(R·σ·√(2π)))·exp(-(ln R - μ)²/(2σ²))
     *
     * where μ = ln(⟨R⟩) - σ²/2.
     */
    if (radius_nm <= 0.0 || sigma_ln <= 0.0) return 0.0;

    double ln_R = log(radius_nm);
    double arg = -(ln_R - mu_ln) * (ln_R - mu_ln) / (2.0 * sigma_ln * sigma_ln);

    return exp(arg) / (radius_nm * sigma_ln * sqrt(2.0 * M_PI));
}

/* ── Ripening Step ───────────────────────────────────────────────── */

void tfn_ripening_step(tfn_island_ensemble_t *ens,
                       double ripening_rate_K,
                       double dt_s)
{
    /*
     * L5: dR_i/dt = (K/R_i²)·(R_i/R_c - 1)
     *
     * Islands with R > R_c grow, those with R < R_c shrink.
     *
     * When R_i < R_c, dR/dt < 0 (island dissolves)
     * When R_i > R_c, dR/dt > 0 (island grows)
     * The mean radius increases with time.
     */
    if (!ens || dt_s <= 0.0) return;

    double R_c = tfn_critical_radius_ripening(ens);
    if (R_c <= 0.0) return;

    for (int i = 0; i < ens->n_islands; i++) {
        double R = ens->islands[i].radius_nm;
        if (R <= 0.0) continue;

        double R_ratio = R / R_c;
        double dR_dt = (ripening_rate_K / (R * R)) * (R_ratio - 1.0);

        ens->islands[i].radius_nm += dR_dt * dt_s;

        /* Remove islands that shrink below threshold */
        if (ens->islands[i].radius_nm < 0.05) {
            /* Mark as coalesced/removed */
            ens->islands[i].radius_nm = 0.0;
        }
    }
}

double tfn_critical_radius_ripening(const tfn_island_ensemble_t *ens)
{
    /*
     * L5: R_c = ⟨R²⟩/⟨R⟩  (for diffusion-limited ripening)
     *
     * This is the threshold radius: islands larger than R_c grow,
     * smaller ones shrink.
     *
     * For the LSW asymptotic distribution, R_c = ⟨R⟩.
     */
    if (!ens || ens->n_islands == 0) return 0.0;

    double sum_R = 0.0, sum_R2 = 0.0;
    int count = 0;
    for (int i = 0; i < ens->n_islands; i++) {
        double R = ens->islands[i].radius_nm;
        if (R <= 0.0) continue;
        sum_R += R;
        sum_R2 += R * R;
        count++;
    }
    if (count == 0 || sum_R <= 0.0) return 0.0;

    return sum_R2 / sum_R;
}

/* ── Ripening with Stress ────────────────────────────────────────── */

double tfn_ripening_rate_with_stress(double radius_nm,
                                      double critical_radius_nm,
                                      double ripening_rate_K,
                                      double stress_Jpm3,
                                      double youngs_modulus_Pa)
{
    /*
     * L8: Elastic stress modifies ripening kinetics:
     *
     * dR/dt = (K/R²)·((1/R_c - 1/R) + ξ·σ²/(E·R))
     *
     * Compressive stress in film enhances ripening.
     * Tensile stress retards ripening.
     *
     * The stress term arises from the strain energy
     * contribution to the chemical potential:
     * μ_strain = Ω·σ²/(2E)
     */
    if (radius_nm <= 0.0 || critical_radius_nm <= 0.0 ||
        youngs_modulus_Pa <= 0.0) {
        return 0.0;
    }

    double delta_curvature = (1.0 / critical_radius_nm) - (1.0 / radius_nm);

    /* Stress contribution */
    double stress_term = 0.0;
    if (youngs_modulus_Pa > 0.0 && stress_Jpm3 != 0.0) {
        /* ξ ≈ 1/(2E) for isotropic elasticity */
        double E_Pa = youngs_modulus_Pa * 1e9; /* GPa → Pa */
        stress_term = stress_Jpm3 * stress_Jpm3 / (2.0 * E_Pa * radius_nm * 1e-9);
    }

    return (ripening_rate_K / (radius_nm * radius_nm)) * (delta_curvature + stress_term);
}

double tfn_ripening_anisotropic_rate(double radius_nm,
                                      double critical_radius_nm,
                                      double K_parallel,
                                      double K_perpendicular,
                                      double angle_rad)
{
    /*
     * L8: Anisotropic ripening on vicinal surfaces:
     *
     * K_eff = K_parallel·cos²(angle) + K_perp·sin²(angle)
     *
     * Diffusion is faster along step edges (parallel to steps)
     * than across them, leading to anisotropic ripening.
     * Islands elongate in the fast-diffusion direction.
     */
    if (radius_nm <= 0.0 || critical_radius_nm <= 0.0) return 0.0;

    double cos_a = cos(angle_rad);
    double sin_a = sin(angle_rad);
    double K_eff = K_parallel * cos_a * cos_a
                   + K_perpendicular * sin_a * sin_a;

    if (K_eff <= 0.0) return 0.0;

    double delta_curvature = (1.0 / critical_radius_nm) - (1.0 / radius_nm);
    return (K_eff / (radius_nm * radius_nm)) * delta_curvature;
}

/* ── Coalescence Event Simulation ────────────────────────────────── */

/**
 * tfn_check_coalescence — Check if two islands overlap and merge
 *
 * Returns 1 if coalescence occurred, 0 otherwise.
 * If coalescence happens, island B is merged into island A
 * (mass-conserving), and B is marked as removed.
 */
int tfn_check_coalescence(tfn_island_t *island_A,
                           tfn_island_t *island_B)
{
    if (!island_A || !island_B) return 0;
    if (island_A->radius_nm <= 0.0 || island_B->radius_nm <= 0.0) return 0;
    if (island_A->has_coalesced || island_B->has_coalesced) return 0;

    /* Distance between centers */
    double dx = island_A->center_x_nm - island_B->center_x_nm;
    double dy = island_A->center_y_nm - island_B->center_y_nm;
    double dist = sqrt(dx * dx + dy * dy);

    double contact_dist = island_A->radius_nm + island_B->radius_nm;

    if (dist <= contact_dist) {
        /* Coalescence: merge B into A (conserving volume) */
        double vol_A = M_PI * island_A->radius_nm * island_A->radius_nm
                       * island_A->height_nm;
        double vol_B = M_PI * island_B->radius_nm * island_B->radius_nm
                       * island_B->height_nm;
        double vol_total = vol_A + vol_B;

        /* New radius assuming height unchanged (or averaging) */
        double new_height = (island_A->height_nm + island_B->height_nm) / 2.0;
        double new_radius = sqrt(vol_total / (M_PI * new_height));

        island_A->radius_nm = new_radius;
        island_A->height_nm = new_height;
        island_A->aspect_ratio = new_height / (new_radius > 0.0 ? new_radius : 1.0);
        island_A->n_atoms_island += island_B->n_atoms_island;
        island_A->volume_nm3 = vol_total;

        /* Mark B as coalesced */
        island_B->has_coalesced = 1;
        island_B->radius_nm = 0.0;
        island_B->height_nm = 0.0;

        return 1;
    }
    return 0;
}

/* ── Island Number Decay by Coalescence ──────────────────────────── */

/**
 * tfn_island_number_decay — Island density decay by coalescence
 *
 * L5: dN/dt = -κ·N² (Smoluchowski rate for monodisperse size)
 *
 * N(t) = N₀/(1 + κ·N₀·t)
 */
double tfn_island_number_decay(double N0_cm2,
                                double coalescence_rate_constant_cm2ps,
                                double time_s)
{
    if (N0_cm2 <= 0.0 || coalescence_rate_constant_cm2ps <= 0.0) return N0_cm2;
    if (time_s < 0.0) time_s = 0.0;

    double denom = 1.0 + coalescence_rate_constant_cm2ps * N0_cm2 * time_s;
    if (denom <= 0.0) return 0.0;
    return N0_cm2 / denom;
}

/**
 * tfn_coalescence_rate_from_coverage — Estimate coalescence rate from coverage rate
 *
 * L5: κ ≈ (dθ/dt)/(N·(1-θ))
 *
 * Each coalescence event increases coverage while reducing N.
 */
double tfn_coalescence_rate_estimate(double dtheta_dt,
                                      double island_density_cm2,
                                      double coverage)
{
    if (island_density_cm2 <= 0.0 || coverage >= 1.0) return 0.0;
    double free_area = 1.0 - coverage;
    if (free_area <= 0.0) return 0.0;
    return dtheta_dt / (island_density_cm2 * free_area);
}

/* ── Percolation Threshold ───────────────────────────────────────── */

/**
 * tfn_percolation_threshold_2d — Critical coverage for percolation
 *
 * L5: θ_c ≈ 0.676 for 2D continuum percolation of overlapping disks.
 *
 * At θ_c, the island network becomes fully connected (electrical
 * continuity). Relevant for conductive thin film formation.
 */
double tfn_percolation_threshold_2d(void)
{
    return 0.676;
}

/**
 * tfn_is_percolated — Check if island ensemble has reached percolation
 *
 * Simple criterion: coverage > θ_c.
 * More rigorous: check for connected component spanning the system.
 */
int tfn_check_percolation(const tfn_island_ensemble_t *ens)
{
    if (!ens) return 0;
    return (ens->total_coverage >= tfn_percolation_threshold_2d()) ? 1 : 0;
}
