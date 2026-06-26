/**
 * tfn_nucleation.c — Nucleation Theory Implementations
 *
 * Implements: Zeldovich factor, CNT rate, Walton atomistic theory,
 * adatom density rate equations, capture numbers, power law scaling,
 * coverage-dependent nucleation, binary nucleation.
 *
 * References:
 *   - Venables et al., Rep. Prog. Phys. 47:399 (1984)
 *   - Walton, J. Chem. Phys. 37:2182 (1962)
 *   - Kashchiev, "Nucleation: Basic Theory with Applications" (2000)
 *   - Bales & Chrzan, Phys. Rev. B 50:6057 (1994)
 */

#include "tfn_nucleation.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

/* ── Zeldovich Factor ────────────────────────────────────────────── */

double tfn_zeldovich_factor(double delta_G_star_eV,
                             double temperature_K,
                             double i_star)
{
    /*
     * L5: Z = √(ΔG* / (3π·kT·(i*)²))
     *
     * Z ~ 0.01 - 0.1 for typical nucleation conditions.
     *
     * Z corrects the equilibrium nucleation rate for the
     * non-equilibrium depletion of subcritical clusters.
     *
     * Ref: Kashchiev (2000), Eq. 7.41
     */
    if (delta_G_star_eV <= 0.0 || temperature_K <= 0.0 || i_star <= 0.0) {
        return 0.0;
    }
    double kT_eV = TFN_KB * temperature_K / TFN_EV_J;
    double denom = 3.0 * M_PI * kT_eV * i_star * i_star;
    if (denom <= 0.0) return 0.0;
    double Z = sqrt(delta_G_star_eV / denom);
    /* Z is typically 0.001 to 0.5 */
    if (Z > 0.5) Z = 0.5;
    if (Z < 1e-10) Z = 1e-10;
    return Z;
}

/* ── CNT Nucleation Rate ─────────────────────────────────────────── */

double tfn_cnt_nucleation_rate(double omega_star_s1,
                                double zeldovich_factor,
                                double n0_cm2,
                                double delta_G_star_eV,
                                double temperature_K)
{
    /*
     * L4: J = omega* * Z * N0 * exp(-DeltaG* / (kT))
     *
     * J [nuclei/(cm²·s)]: steady-state nucleation rate on a surface.
     *
     * The exponential term dominates: a 0.1 eV change in ΔG*
     * changes the rate by about 50× at 300 K.
     *
     * Ref: Venables (1984), Eq. 3.10
     */
    if (temperature_K <= 0.0 || n0_cm2 <= 0.0) return 0.0;
    if (delta_G_star_eV < 0.0) delta_G_star_eV = 0.0;

    double kT_eV = TFN_KB * temperature_K / TFN_EV_J;
    double exp_term = exp(-delta_G_star_eV / kT_eV);

    /* Guard against numerical overflow */
    if (exp_term < 1e-300) return 0.0;

    double J = omega_star_s1 * zeldovich_factor * n0_cm2 * exp_term;

    return J;
}

/* ── Attachment Frequency ────────────────────────────────────────── */

double tfn_attachment_frequency(double r_star_cm,
                                 double D_cm2ps,
                                 double n1_cm2,
                                 double hop_distance_cm)
{
    /*
     * L5: ω* = 2πr*·D·n₁/a²
     *
     * Adatoms within a capture zone of width ~a around the
     * critical nucleus perimeter contribute to growth.
     *
     * Alternative formulation:
     * ω* = 2πr*·Γ·n₁·a where Γ = hop rate
     */
    if (r_star_cm <= 0.0 || D_cm2ps <= 0.0 ||
        n1_cm2 <= 0.0 || hop_distance_cm <= 0.0) {
        return 0.0;
    }

    double omega = 2.0 * M_PI * r_star_cm * D_cm2ps * n1_cm2
                   / (hop_distance_cm * hop_distance_cm);

    if (omega < 0.0) omega = 0.0;
    return omega;
}

/* ── Critical Radius 3D Cap ──────────────────────────────────────── */

double tfn_critical_radius_3d_cap(double surface_energy_Jpm2,
                                   double contact_angle_rad,
                                   double supersaturation,
                                   double temperature_K,
                                   double atomic_volume_m3)
{
    /*
     * L4: r* = 2γ·sinθ·Ω / (kT·ln S)
     *
     * For a spherical cap nucleus, the critical radius depends on
     * the wetting angle θ. Better wetting (smaller θ) reduces r*
     * and ΔG*, promoting nucleation.
     */
    if (supersaturation <= 1.0 || temperature_K <= 0.0) return 1e-6; /* large */
    if (surface_energy_Jpm2 <= 0.0 || atomic_volume_m3 <= 0.0) return 1e-6;

    double kT_J = TFN_KB * temperature_K;
    double ln_S = log(supersaturation);
    if (ln_S <= 0.0) return 1e-6;

    double sin_theta = sin(contact_angle_rad);
    if (sin_theta < 1e-10) sin_theta = 1e-10;

    double numerator = 2.0 * surface_energy_Jpm2 * sin_theta * atomic_volume_m3;
    double denominator = kT_J * ln_S;

    double r_star_m = numerator / denominator;
    double r_star_nm = r_star_m * 1e9;

    /* Physical range: 0.1 to 100 nm */
    if (r_star_nm < 0.1) r_star_nm = 0.1;
    if (r_star_nm > 100.0) r_star_nm = 100.0;

    return r_star_nm;
}

double tfn_critical_radius_2d_disk(double edge_energy_Jpm,
                                    double supersaturation,
                                    double temperature_K,
                                    double atomic_volume_m3)
{
    /*
     * L4: r* = γ_edge·a / (kT·ln S)
     *
     * where a = Ω^(1/3) is the atomic dimension.
     *
     * For 2D nucleation in layer-by-layer growth:
     * The disk edge energy replaces the 3D surface energy.
     */
    if (supersaturation <= 1.0 || temperature_K <= 0.0) return 1e-6;
    if (edge_energy_Jpm <= 0.0) return 1e-6;

    double kT_J = TFN_KB * temperature_K;
    double ln_S = log(supersaturation);
    if (ln_S <= 0.0) return 1e-6;

    double a_m = pow(atomic_volume_m3, 1.0 / 3.0);
    double r_star_m = edge_energy_Jpm * a_m / (kT_J * ln_S);

    double r_star_nm = r_star_m * 1e9;
    if (r_star_nm < 0.1) r_star_nm = 0.1;
    if (r_star_nm > 1000.0) r_star_nm = 1000.0;

    return r_star_nm;
}

/* ── Atomistic Nucleation Rate (Walton) ──────────────────────────── */

double tfn_atomistic_nucleation_rate(double deposition_rate_cm2s1,
                                      double attempt_frequency_s1,
                                      double n0_cm2,
                                      int i_star,
                                      double E_a_eV,
                                      double E_i_star_eV,
                                      double temperature_K)
{
    /*
     * L4: Walton relation (atomistic nucleation theory):
     *
     * J = R · N₀ · (R/(ν·N₀))^i* · exp(((i*+1)E_a + E_i*)/(kT))
     *
     * This theory is appropriate when i* ≤ 10 and continuum
     * capillarity theory fails because the critical nucleus is
     * too small for macroscopic concepts (surface tension, etc.).
     *
     * The exponential argument contains:
     *   - (i*+1)·E_a: total adsorption energy of (i*+1) adatoms
     *   - E_i*: binding energy of the critical cluster
     *
     * Ref: Walton (1962), Venables (1984) Eq. 3.19
     */
    if (deposition_rate_cm2s1 <= 0.0 || attempt_frequency_s1 <= 0.0 ||
        n0_cm2 <= 0.0 || i_star < 1 || temperature_K <= 0.0) {
        return 0.0;
    }

    double kT_eV = TFN_KB * temperature_K / TFN_EV_J;

    double factor1 = deposition_rate_cm2s1 * n0_cm2;
    double ratio = deposition_rate_cm2s1 / (attempt_frequency_s1 * n0_cm2);
    double factor2 = pow(ratio, (double)i_star);
    double energy_arg = ((double)(i_star + 1)) * E_a_eV + E_i_star_eV;
    double exp_term = exp(energy_arg / kT_eV);

    /* Guard against overflow */
    if (exp_term > 1e100) exp_term = 1e100;

    double J = factor1 * factor2 * exp_term;

    return J;
}

/* ── Steady Adatom Density ───────────────────────────────────────── */

double tfn_steady_adatom_density(double deposition_rate_cm2s1,
                                  double desorption_barrier_eV,
                                  double attempt_frequency_s1,
                                  double temperature_K)
{
    /*
     * L4: n₁ = R·τ_des where τ_des = ν₀⁻¹·exp(E_des/kT)
     *
     * In the absence of capture (very early stage of nucleation):
     *   n₁_ss = R/(ν₀·exp(-E_des/kT))
     *
     * At low T (E_des >> kT), τ_des is long and n₁ is large.
     * At high T, desorption dominates and n₁ is small.
     *
     * Ref: Venables (1984), Eq. 2.10
     */
    if (deposition_rate_cm2s1 <= 0.0 || attempt_frequency_s1 <= 0.0 ||
        temperature_K <= 0.0) {
        return 0.0;
    }

    double kT_eV = TFN_KB * temperature_K / TFN_EV_J;
    double desorption_rate_s1 = attempt_frequency_s1 * exp(-desorption_barrier_eV / kT_eV);

    if (desorption_rate_s1 <= 0.0) {
        /* Complete condensation: no desorption */
        return deposition_rate_cm2s1 * 1e-3; /* limited by nucleation */
    }

    double n1 = deposition_rate_cm2s1 / desorption_rate_s1;

    /* Clamp to physically reasonable range */
    if (n1 > 1e16) n1 = 1e16; /* ~1 ML max */
    if (n1 < 0.0) n1 = 0.0;

    return n1;
}

/* ── Adatom Density with Capture ─────────────────────────────────── */

double tfn_adatom_density_with_capture(double deposition_rate_cm2s1,
                                        double desorption_barrier_eV,
                                        double diffusion_barrier_eV,
                                        double attempt_frequency_s1,
                                        double hop_distance_cm,
                                        double capture_number,
                                        double island_density_cm2,
                                        double temperature_K)
{
    /*
     * L4: Steady state rate equation:
     *     dn₁/dt = R - n₁·ν₀·exp(-E_des/kT) - σ·D·n₁·n_x = 0
     *
     * → n₁ = R / (ν₀·exp(-E_des/kT) + σ·D·n_x)
     *
     * where D = (ν₀·a²/4)·exp(-E_diff/kT) for 2D
     * σ = capture number
     * n_x = island density
     *
     * When capture dominates (σ·D·n_x >> ν_des):
     *   n₁ = R / (σ·D·n_x) — nucleation regime
     * When desorption dominates:
     *   n₁ = R/ν_des — growth regime
     */
    if (deposition_rate_cm2s1 <= 0.0 || attempt_frequency_s1 <= 0.0 ||
        temperature_K <= 0.0 || hop_distance_cm <= 0.0) {
        return 0.0;
    }

    double kT_eV = TFN_KB * temperature_K / TFN_EV_J;

    /* Desorption loss term */
    double nu_des = attempt_frequency_s1 * exp(-desorption_barrier_eV / kT_eV);

    /* Diffusion coefficient */
    double D_cm2ps = (attempt_frequency_s1 * hop_distance_cm * hop_distance_cm / 4.0)
                     * exp(-diffusion_barrier_eV / kT_eV);

    /* Capture loss term */
    double capture_loss = capture_number * D_cm2ps * island_density_cm2;

    double total_loss = nu_des + capture_loss;
    if (total_loss <= 0.0) return deposition_rate_cm2s1 * 1e-3;

    double n1 = deposition_rate_cm2s1 / total_loss;

    if (n1 > 1e16) n1 = 1e16;
    if (n1 < 0.0) n1 = 0.0;

    return n1;
}

/* ── Adatom Lifetime ─────────────────────────────────────────────── */

double tfn_adatom_lifetime_desorption(double desorption_barrier_eV,
                                       double attempt_frequency_s1,
                                       double temperature_K)
{
    /*
     * L3: τ_des = ν₀⁻¹·exp(E_des/kT)
     *
     * Typical values:
     *   Ag/Ag(111): τ_des ~ 1 s at 500 K, ~1 μs at 700 K
     *   Au/Au(111): τ_des ~ 10 s at 600 K
     */
    if (attempt_frequency_s1 <= 0.0 || temperature_K <= 0.0) return 0.0;
    double kT_eV = TFN_KB * temperature_K / TFN_EV_J;
    double tau = (1.0 / attempt_frequency_s1) * exp(desorption_barrier_eV / kT_eV);
    if (tau > 1e9) tau = 1e9; /* clamp */
    return tau;
}

double tfn_adatom_diffusion_length(double diffusion_barrier_eV,
                                    double desorption_barrier_eV,
                                    double hop_distance_cm,
                                    double temperature_K)
{
    /*
     * L5: λ_diff = a·√(ν₀·τ_des) = a·√(ν₀/ν_des)
     *
     * = a·exp((E_des - E_diff)/(2kT))
     *
     * This is the characteristic distance an adatom diffuses
     * before desorbing. λ_diff determines the island spacing.
     *
     * L3: Typical values range from 10 nm to >100 μm.
     */
    if (diffusion_barrier_eV < 0.0 || desorption_barrier_eV < 0.0 ||
        hop_distance_cm <= 0.0 || temperature_K <= 0.0) {
        return 0.0;
    }

    double kT_eV = TFN_KB * temperature_K / TFN_EV_J;

    /* τ_des / τ_hop = exp((E_des - E_diff)/(kT)) */
    double exponent = (desorption_barrier_eV - diffusion_barrier_eV) / (2.0 * kT_eV);

    if (exponent > 50.0) return hop_distance_cm * exp(50.0);
    if (exponent < -50.0) return hop_distance_cm * exp(-50.0);

    return hop_distance_cm * exp(exponent);
}

/* ── Capture Number BKL ──────────────────────────────────────────── */

double tfn_capture_number_bkl(double diffusion_length_cm,
                               double mean_island_radius_cm)
{
    /*
     * L5: Bales-Chrzan capture number for 2D diffusion:
     *
     * σ = 2π / ln(λ_diff / r)
     *
     * where λ_diff is the adatom diffusion length and r is the
     * mean island radius. This comes from solving the 2D diffusion
     * equation with a circular sink boundary condition.
     *
     * Ref: Bales & Chrzan, Phys. Rev. B 50:6057 (1994)
     */
    if (mean_island_radius_cm <= 0.0) return 0.0;
    if (diffusion_length_cm <= mean_island_radius_cm) {
        return 2.0 * M_PI / log(1.0 + 1e-6); /* degenerate limit */
    }

    double ratio = diffusion_length_cm / mean_island_radius_cm;
    if (ratio < 1.0) ratio = 1.0 + 1e-6;

    double sigma = 2.0 * M_PI / log(ratio);
    return sigma;
}

double tfn_capture_number_geometric(double island_coverage)
{
    /*
     * L5: Simple geometric approximation:
     *
     * σ ≈ 2π / ln(1/√θ)
     *
     * As coverage increases, each island's capture zone shrinks.
     */
    if (island_coverage <= 0.0 || island_coverage >= 1.0) return 0.0;
    double arg = 2.0 * M_PI / log(1.0 / sqrt(island_coverage));
    if (arg < 0.0) arg = 0.0;
    return arg;
}

/* ── Nucleation Power Law ────────────────────────────────────────── */

double tfn_nucleation_power_exponent(int i_star, int dimensionality)
{
    /*
     * L5: From Venables rate equation analysis:
     *
     * J ∝ R^χ where χ = i* / (i* + d + 0.5)
     *
     * for complete condensation regime (d = dimensionality = 2 for surface).
     *
     * χ ≈ 0.2-0.3 for i*=1, χ ≈ 0.5-0.7 for i*=3, χ → 1 as i* → ∞.
     *
     * Experimentally, measuring χ vs T is a standard method
     * to determine the critical nucleus size.
     */
    if (i_star < 1) i_star = 1;
    double d = (double)dimensionality;
    return (double)i_star / ((double)i_star + d + 0.5);
}

double tfn_maximum_island_density(double deposition_rate_cm2s1,
                                   double diffusion_coeff_cm2ps,
                                   int i_star,
                                   double n0_cm2)
{
    /*
     * L5: N_sat ~ (R/D)^{i_star / (i_star + 2.5)}
     *
     * This scaling relation is the primary experimental signature
     * used to determine i* from island density measurements.
     *
     * Ref: Venables (1984), Evans et al. (2006)
     */
    if (diffusion_coeff_cm2ps <= 0.0 || n0_cm2 <= 0.0 ||
        deposition_rate_cm2s1 <= 0.0) {
        return 0.0;
    }

    if (i_star < 1) i_star = 1;

    double ratio = deposition_rate_cm2s1 / diffusion_coeff_cm2ps;
    double exponent = (double)i_star / ((double)i_star + 2.5);
    double eta = 0.25; /* geometric factor from rate equations */

    double N_sat = eta * pow(ratio, exponent) * n0_cm2;

    /* Clamp */
    if (N_sat > n0_cm2) N_sat = n0_cm2;
    if (N_sat < 1e4) N_sat = 1e4;

    return N_sat;
}

/* ── Coverage-Dependent Nucleation ───────────────────────────────── */

double tfn_effective_supersaturation(double nominal_supersaturation,
                                      double coverage,
                                      double n1_initial,
                                      double n1_current)
{
    /*
     * L8: As islands grow and cover the surface, the adatom density
     * decreases because islands act as sinks. This reduces the
     * effective supersaturation for further nucleation.
     *
     * S_eff = S_nominal · n1_current / n1_initial
     *
     * At θ → 1, n₁ → 0 and nucleation ceases.
     */
    if (n1_initial <= 0.0) return nominal_supersaturation;
    if (nominal_supersaturation < 1.0) nominal_supersaturation = 1.0;
    if (coverage < 0.0) coverage = 0.0;
    if (coverage > 1.0) coverage = 1.0;

    double ratio = n1_current / n1_initial;
    if (ratio < 0.0) ratio = 0.0;
    if (ratio > 1.0) ratio = 1.0;

    return nominal_supersaturation * ratio;
}

double tfn_nucleation_rate_coverage_dependent(double J0,
                                               double coverage,
                                               double delta_G_star_shift_eV,
                                               double temperature_K)
{
    /*
     * L8: J(θ) = J₀ · (1-θ) · exp(-Δ(ΔG*)/kT)
     *
     * where Δ(ΔG*) is the change in nucleation barrier due to
     * coverage-dependent supersaturation changes.
     *
     * The factor (1-θ) accounts for the reduced area available
     * for new nuclei to form.
     */
    if (J0 <= 0.0 || temperature_K <= 0.0) return 0.0;
    if (coverage < 0.0) coverage = 0.0;
    if (coverage > 1.0) coverage = 1.0;

    double kT_eV = TFN_KB * temperature_K / TFN_EV_J;
    double area_factor = 1.0 - coverage;
    double barrier_factor = exp(-delta_G_star_shift_eV / kT_eV);

    double J = J0 * area_factor * barrier_factor;
    if (J < 0.0) J = 0.0;
    return J;
}

/* ── Binary Nucleation ───────────────────────────────────────────── */

double tfn_binary_nucleation_free_energy(int n_A, int n_B,
                                          double delta_mu_A_eV,
                                          double delta_mu_B_eV,
                                          double edge_energy_per_atom_eV,
                                          double mixing_energy_eV)
{
    /*
     * L8: ΔG(n_A, n_B) = -n_A·Δμ_A - n_B·Δμ_B + γ_edge·(n_A+n_B)^(1/2)
     *                     + ΔG_mix(n_A, n_B)
     *
     * Regular solution model for mixing:
     * ΔG_mix = Ω_mix·n_A·n_B/(n_A+n_B) + kT·(n_A·ln(x_A) + n_B·ln(x_B))
     *
     * Binary nucleation is relevant for alloy thin films,
     * compound semiconductors (GaAs, InP), and oxides.
     */
    if (n_A < 0 || n_B < 0) return 0.0;
    int n_total = n_A + n_B;
    if (n_total == 0) return 0.0;

    double n = (double)n_total;

    /* Chemical driving force */
    double chem_driving = -(double)n_A * delta_mu_A_eV - (double)n_B * delta_mu_B_eV;

    /* Surface/edge term */
    double sqrt_n = sqrt(n);
    double edge_term = edge_energy_per_atom_eV * sqrt_n;

    /* Mixing term (regular solution) */
    double mix_term = 0.0;
    if (n_A > 0 && n_B > 0) {
        double x_A = (double)n_A / n;
        double x_B = (double)n_B / n;
        mix_term = mixing_energy_eV * n_A * n_B / n
                   + TFN_KB * 300.0 / TFN_EV_J * n * (x_A * log(x_A) + x_B * log(x_B));
    }

    return chem_driving + edge_term + mix_term;
}

/* ── Zinsmeister Rate Equation Integration ───────────────────────── */

/**
 * tfn_zinsmeister_rate_equations — One step of Zinsmeister rate equations
 *
 * L5: The coupled ODEs for adatom density n₁, island density N,
 * and total coverage Z:
 *
 * dn₁/dt = R - n₁/τ_des - 2σ₁·D·n₁² - σ·D·n₁·N
 * dN/dt  = σ₁·D·n₁²  (nucleation: 2 adatoms → stable dimer)
 * dZ/dt  = n₁/τ_des + D·n₁·(σ₁·n₁ + σ·N)/N₀
 *
 * Ref: Zinsmeister, Vacuum 16:529 (1966)
 */
void tfn_zinsmeister_step(double *n1, double *N, double *Z,
                          double R_cm2s1,
                          double tau_des_s,
                          double D_cm2ps,
                          double sigma_1,
                          double sigma,
                          double N0_cm2,
                          double dt_s,
                          int i_star)
{
    if (!n1 || !N || !Z || dt_s <= 0.0) return;

    double n1_cur = *n1;
    double N_cur = *N;
    double Z_cur = *Z;

    if (n1_cur < 0.0) n1_cur = 0.0;
    if (N_cur < 0.0) N_cur = 0.0;
    if (Z_cur < 0.0) Z_cur = 0.0;
    if (Z_cur > 1.0) Z_cur = 1.0;

    double desorption_rate = (tau_des_s > 0.0) ? 1.0 / tau_des_s : 0.0;
    double n1_loss_des = n1_cur * desorption_rate;

    /* Nucleation: i*+1 adatoms needed */
    double n1_loss_nucleation = 0.0;
    if (i_star >= 1) {
        /* For i*=1 (dimer nucleation): rate ∝ D·n₁² */
        n1_loss_nucleation = sigma_1 * D_cm2ps * pow(n1_cur, (double)(i_star + 1));
    }

    /* Capture by existing islands */
    double n1_loss_capture = sigma * D_cm2ps * n1_cur * N_cur;

    /* dn1/dt */
    double dn1_dt = R_cm2s1 - n1_loss_des - n1_loss_nucleation - n1_loss_capture;
    *n1 = n1_cur + dn1_dt * dt_s;
    if (*n1 < 0.0) *n1 = 0.0;
    if (*n1 > 1e16) *n1 = 1e16;

    /* dN/dt: nucleation creates new islands */
    double dN_dt = 0.0;
    if (n1_loss_nucleation > 0.0 && (i_star + 1) > 0) {
        dN_dt = n1_loss_nucleation / (double)(i_star + 1);
    }
    *N = N_cur + dN_dt * dt_s;
    if (*N < 0.0) *N = 0.0;

    /* dZ/dt: coverage grows by atom incorporation */
    double dZ_dt = (n1_loss_des + n1_loss_nucleation + n1_loss_capture) / N0_cm2;
    *Z = Z_cur + dZ_dt * dt_s;
    if (*Z > 1.0) *Z = 1.0;
    if (*Z < 0.0) *Z = 0.0;
}

/* ── Nucleation Barrier from Experiment ──────────────────────────── */

/**
 * tfn_nucleation_barrier_from_rate — Extract ΔG* from nucleation rate
 *
 * L5: ΔG* = -kT·ln(J/(ω*·Z·N₀))
 *
 * Used to analyze experimental nucleation rate data.
 */
double tfn_nucleation_barrier_from_rate(double J_measured_cm2s1,
                                         double omega_star_s1,
                                         double zeldovich_factor,
                                         double n0_cm2,
                                         double temperature_K)
{
    if (J_measured_cm2s1 <= 0.0 || omega_star_s1 <= 0.0 ||
        zeldovich_factor <= 0.0 || n0_cm2 <= 0.0 || temperature_K <= 0.0) {
        return 1e9;
    }

    double kT_eV = TFN_KB * temperature_K / TFN_EV_J;
    double prefactor = omega_star_s1 * zeldovich_factor * n0_cm2;

    if (prefactor <= 0.0) return 1e9;

    double ratio = J_measured_cm2s1 / prefactor;
    if (ratio <= 0.0 || ratio >= 1.0) return 0.0;

    double delta_G_star = -kT_eV * log(ratio);
    if (delta_G_star < 0.0) delta_G_star = 0.0;
    return delta_G_star;
}

/* ── 2D Nucleation Rate (Layer-by-Layer) ─────────────────────────── */

/**
 * tfn_2d_nucleation_rate — Rate of 2D island nucleation on a terrace
 *
 * L5: J_2D = (D·n₁²)·exp(-ΔG*_2D/kT)
 *
 * 2D nucleation is the rate-limiting step in layer-by-layer growth.
 * Each new layer must nucleate on a completed terrace.
 */
double tfn_2d_nucleation_rate(double D_cm2ps,
                               double n1_cm2,
                               double delta_G_star_2D_eV,
                               double temperature_K)
{
    if (D_cm2ps <= 0.0 || n1_cm2 <= 0.0 || temperature_K <= 0.0) return 0.0;

    double kT_eV = TFN_KB * temperature_K / TFN_EV_J;
    double attempt = D_cm2ps * n1_cm2 * n1_cm2;
    double barrier = exp(-delta_G_star_2D_eV / kT_eV);

    if (barrier < 1e-300) return 0.0;
    return attempt * barrier;
}

/* ── Nucleation Incubation Time ──────────────────────────────────── */

/**
 * tfn_incubation_time — Incubation time for steady-state nucleation
 *
 * L5: τ_inc = (Z²·ω*)⁻¹
 *
 * The time required to establish the steady-state cluster
 * size distribution. Important for pulsed deposition.
 *
 * Ref: Kashchiev (2000), Eq. 12.35
 */
double tfn_incubation_time(double zeldovich_factor,
                            double omega_star_s1)
{
    if (zeldovich_factor <= 0.0 || omega_star_s1 <= 0.0) return 1e9;
    return 1.0 / (zeldovich_factor * zeldovich_factor * omega_star_s1);
}
