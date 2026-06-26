/**
 * tfn_growth.c — Thin Film Growth Kinetics and Modes
 *
 * Implements: growth rates, rate equations, step-flow, RHEED,
 * island shapes, instabilities, SK transition.
 *
 * References:
 *   - Michely & Krug, "Islands, Mounds and Atoms" (2004)
 *   - Evans, Thiel, Bartelt, Surf. Sci. Rep. 61:1 (2006)
 *   - Krug, Adv. Phys. 46:139 (1997)
 *   - Matthews & Blakeslee, J. Cryst. Growth 27:118 (1974)
 */

#include "tfn_growth.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

/* ── Deposition Rate Conversion ──────────────────────────────────── */

double tfn_deposition_rate_MLps(double flux_cm2s1, double n0_cm2)
{
    /*
     * L3: R [ML/s] = F [atoms/(cm²·s)] / N₀ [atoms/cm²]
     *
     * 1 ML/s means one complete atomic layer per second.
     * Typical MBE: 0.01-1 ML/s
     * Typical sputtering: 0.1-10 ML/s
     */
    if (flux_cm2s1 <= 0.0 || n0_cm2 <= 0.0) return 0.0;
    return flux_cm2s1 / n0_cm2;
}

double tfn_flux_from_pressure(double pressure_Pa,
                               double molecular_mass_kg,
                               double temperature_K)
{
    /*
     * L3: Hertz-Knudsen: F = P/√(2πmkT) [atoms/(m²·s)]
     *
     * For Au (M=197 g/mol) at 1500 K, P=1 Pa:
     *   F ≈ 1/(√(2π·197·1.66e-27·1.38e-23·1500))
     *     ≈ 1e18 atoms/(m²·s) = 1e14 atoms/(cm²·s)
     */
    if (pressure_Pa <= 0.0 || molecular_mass_kg <= 0.0 || temperature_K <= 0.0) {
        return 0.0;
    }
    double denom = sqrt(2.0 * M_PI * molecular_mass_kg * TFN_KB * temperature_K);
    if (denom <= 0.0) return 0.0;
    /* Return in atoms/(cm²·s) */
    return pressure_Pa / denom * 1e-4;
}

/* ── Island Growth Rate 2D Disk ──────────────────────────────────── */

double tfn_island_growth_rate_2d_disk(double diffusion_coeff_cm2ps,
                                       double adatom_density_cm2,
                                       double capture_number,
                                       double island_radius_cm,
                                       double n0_cm2)
{
    /*
     * L4: dR/dt = (σ·D·n₁)/(2π·R·N₀)
     *
     * For a 2D disk island, the growth rate is proportional to the
     * adatom flux to the island perimeter divided by the perimeter length.
     *
     * Larger islands grow faster (more perimeter), but the per-atom
     * growth rate decreases as 1/R.
     */
    if (island_radius_cm <= 0.0 || n0_cm2 <= 0.0 ||
        diffusion_coeff_cm2ps <= 0.0) {
        return 0.0;
    }

    double perimeter = 2.0 * M_PI * island_radius_cm;
    if (perimeter <= 0.0) return 0.0;

    double atom_flux_to_island = capture_number * diffusion_coeff_cm2ps * adatom_density_cm2;

    /* dR/dt in cm/s */
    return atom_flux_to_island / (perimeter * n0_cm2);
}

double tfn_island_growth_rate_3d_cap(double diffusion_coeff_cm2ps,
                                      double adatom_density_cm2,
                                      double capture_number,
                                      double island_radius_cm,
                                      double contact_angle_rad,
                                      double n0_cm2)
{
    /*
     * L4: For 3D spherical cap: V = (π/3)·R³·(2-3cosθ+cos³θ)
     *
     * dV/dt = atom flux × Ω (atomic volume)
     * dR/dt = (dV/dt) / (dV/dR)
     *
     * With dV/dR = π·R²·(2-3cosθ+cos³θ)
     */
    if (island_radius_cm <= 0.0 || n0_cm2 <= 0.0 ||
        diffusion_coeff_cm2ps <= 0.0) {
        return 0.0;
    }

    double cos_t = cos(contact_angle_rad);
    double shape_factor = 2.0 - 3.0 * cos_t + cos_t * cos_t * cos_t;
    if (shape_factor <= 0.0) return 0.0;

    double atom_flux_to_island = capture_number * diffusion_coeff_cm2ps * adatom_density_cm2;

    /* dV/dR = π·R²·shape_factor */
    double dV_dR = M_PI * island_radius_cm * island_radius_cm * shape_factor;
    if (dV_dR <= 0.0) return 0.0;

    /* dV/dt = atom_flux × (1/N₀) [cm³/s] */
    /* Approximate: 1/N₀ ~ Ω^(2/3) */

    /* More precisely: atoms→volume using areal density */
    double dV_dt = atom_flux_to_island / n0_cm2 * 1e-7; /* convert */

    return dV_dt / dV_dR;
}

double tfn_island_growth_direct_impingement(double flux_cm2s1,
                                             double projected_area_cm2,
                                             double n0_cm2)
{
    /*
     * L4: dV/dt_direct = F·A_proj / N₀
     *
     * Direct impingement contributes to island growth in addition
     * to adatom capture. In 3D growth (VW mode), direct impingement
     * can be dominant.
     */
    if (flux_cm2s1 <= 0.0 || projected_area_cm2 <= 0.0 || n0_cm2 <= 0.0) {
        return 0.0;
    }
    return flux_cm2s1 * projected_area_cm2 / n0_cm2;
}

/* ── Rate Equation Steps ─────────────────────────────────────────── */

double tfn_rate_eq_island_density_step(double N_current,
                                        double nucleation_rate,
                                        double coalescence_rate,
                                        double dt)
{
    /*
     * L5: dN/dt = J - 2·N·(dZ/dt)_coalescence
     *
     * Simplified Euler step for island density evolution.
     *
     * The factor 2 accounts for two islands becoming one.
     */
    if (N_current < 0.0) N_current = 0.0;
    if (nucleation_rate < 0.0) nucleation_rate = 0.0;
    if (coalescence_rate < 0.0) coalescence_rate = 0.0;
    if (dt <= 0.0) return N_current;

    double dN_dt = nucleation_rate - 2.0 * N_current * coalescence_rate;
    double N_new = N_current + dN_dt * dt;
    return (N_new > 0.0) ? N_new : 0.0;
}

double tfn_rate_eq_coverage_step(double theta_current,
                                  double flux_cm2s1,
                                  double n0_cm2,
                                  double D_cm2ps,
                                  double n1_cm2,
                                  double capture_number,
                                  double island_density_cm2,
                                  double dt)
{
    /*
     * L5: dθ/dt = F/N₀ + σ·D·n₁·N/N₀ - θ·F/N₀
     *
     * Terms: direct deposition + island growth - shadowing
     *
     * Shadowing: as coverage increases, some of the incident flux
     * lands on existing islands rather than creating new area.
     */
    if (theta_current < 0.0) theta_current = 0.0;
    if (theta_current > 1.0) theta_current = 1.0;
    if (dt <= 0.0) return theta_current;

    double direct = flux_cm2s1 / n0_cm2;
    double growth = capture_number * D_cm2ps * n1_cm2 * island_density_cm2 / n0_cm2;
    double shadowing = theta_current * flux_cm2s1 / n0_cm2;

    double dtheta_dt = direct + growth - shadowing;
    double theta_new = theta_current + dtheta_dt * dt;

    if (theta_new > 1.0) theta_new = 1.0;
    if (theta_new < 0.0) theta_new = 0.0;
    return theta_new;
}

/* ── Step Flow Growth ────────────────────────────────────────────── */

double tfn_step_velocity(double diffusion_coeff_cm2ps,
                          double n1_upstream_cm2,
                          double n1_downstream_cm2,
                          double hop_distance_cm,
                          double n0_cm2)
{
    /*
     * L5: v_step = (D/(a·N₀))·(n₁⁺ - n₁⁻)
     *
     * where n₁⁺ and n₁⁻ are adatom densities on the upper
     * and lower terraces adjacent to the step.
     *
     * In step-flow growth, adatoms attach to existing steps
     * rather than nucleating new islands.
     */
    if (hop_distance_cm <= 0.0 || n0_cm2 <= 0.0) return 0.0;

    double delta_n1 = n1_upstream_cm2 - n1_downstream_cm2;
    return diffusion_coeff_cm2ps * delta_n1 / (hop_distance_cm * n0_cm2);
}

double tfn_step_spacing_equilibrium(double step_stiffness_eVpnm,
                                     double chemical_potential_diff_eV,
                                     double temperature_K)
{
    /*
     * L5: λ_eq ∝ β̃/Δμ
     *
     * Step stiffness β̃ determines how straight a step remains
     * against thermal fluctuations. Higher stiffness → larger
     * equilibrium spacing.
     *
     * This is the 1D analog of the Gibbs-Thomson relation.
     */
    if (chemical_potential_diff_eV <= 0.0 || temperature_K <= 0.0 ||
        step_stiffness_eVpnm <= 0.0) {
        return 1e9; /* infinite spacing */
    }

    /* λ_eq ≈ π·β̃·a/(Δμ) with a ≈ 0.3 nm */
    double a_nm = 0.3;
    double lambda_nm = M_PI * step_stiffness_eVpnm * a_nm / chemical_potential_diff_eV;

    if (lambda_nm < 1.0) lambda_nm = 1.0;
    if (lambda_nm > 1e6) lambda_nm = 1e6;

    return lambda_nm;
}

double tfn_es_asymmetry_ratio(double ehrlich_schwoebel_barrier_eV,
                               double temperature_K)
{
    /*
     * L5: n_up/n_down ≈ exp(ΔE_ES/kT)
     *
     * The Ehrlich-Schwoebel barrier creates an asymmetry in
     * adatom attachment at steps. ES barrier → higher adatom
     * density on upper terrace → 3D mound formation.
     *
     * ΔE_ES = 0 → symmetric attachment → layer-by-layer
     * ΔE_ES > 0 → kinetic roughening
     */
    if (temperature_K <= 0.0) return 1.0;
    double kT_eV = TFN_KB * temperature_K / TFN_EV_J;
    return exp(ehrlich_schwoebel_barrier_eV / kT_eV);
}

/* ── RHEED Oscillations ──────────────────────────────────────────── */

double tfn_rheed_oscillation_period(double deposition_rate_MLps)
{
    /*
     * L5: T_osc = 1/R [seconds]
     *
     * RHEED intensity oscillates with period corresponding to
     * the time to deposit one monolayer.
     */
    if (deposition_rate_MLps <= 0.0) return 1e9;
    return 1.0 / deposition_rate_MLps;
}

double tfn_rheed_damping_envelope(double t_s,
                                   double damping_time_constant_s)
{
    /*
     * L5: I(t)/I₀ = exp(-t/τ_damp)
     *
     * Damping occurs due to:
     * - Step density accumulation (transition to step-flow)
     * - Kinetic roughening
     * - Nucleation on incomplete layers
     *
     * Longer τ_damp → better layer-by-layer growth
     */
    if (damping_time_constant_s <= 0.0) return 0.0;
    if (t_s < 0.0) t_s = 0.0;
    double envelope = exp(-t_s / damping_time_constant_s);
    return (envelope > 0.0) ? envelope : 0.0;
}

/**
 * tfn_rheed_intensity — Simulated RHEED intensity with oscillations
 *
 * L5: I(t) = I₀·exp(-t/τ)·(1 + A·cos(2π·t/T_osc))
 */
double tfn_rheed_intensity(double t_s,
                            double I0,
                            double period_s,
                            double damping_tau_s,
                            double oscillation_amplitude)
{
    if (period_s <= 0.0 || damping_tau_s <= 0.0) return I0;
    double envelope = exp(-t_s / damping_tau_s);
    double oscillation = oscillation_amplitude * cos(2.0 * M_PI * t_s / period_s);
    return I0 * envelope * (1.0 + oscillation);
}

/* ── Island Shape ────────────────────────────────────────────────── */

double tfn_island_aspect_ratio_kinetic(double D_terrace_cm2ps,
                                        double D_step_edge_cm2ps,
                                        double es_barrier_eV,
                                        double temperature_K,
                                        double deposition_rate_MLps)
{
    /*
     * L5: h/R ∝ (D_terrace/D_edge)·exp(ΔE_ES/kT)·R_dep
     *
     * Kinetic control of island shape:
     * - Fast terrace diffusion → flatter islands
     * - Slow step-edge diffusion → taller islands
     * - Large ES barrier → taller islands (adatom pile-up)
     */
    if (D_step_edge_cm2ps <= 0.0 || temperature_K <= 0.0 || deposition_rate_MLps <= 0.0) {
        return 1.0;
    }

    double kT_eV = TFN_KB * temperature_K / TFN_EV_J;
    double ratio = D_terrace_cm2ps / D_step_edge_cm2ps;
    double es_factor = exp(es_barrier_eV / kT_eV);
    double rate_factor = pow(deposition_rate_MLps, 0.25); /* weak dependence */

    double aspect = ratio * es_factor * rate_factor;

    /* Aspect ratios typically 0.01-10 */
    if (aspect > 10.0) aspect = 10.0;
    if (aspect < 0.01) aspect = 0.01;

    return aspect;
}

double tfn_wulff_aspect_ratio(double gamma_top_Jpm2,
                               double gamma_side_Jpm2)
{
    /*
     * L5: Equilibrium Wulff shape: γ_i/h_i = constant
     *
     * For a cylindrical island: γ_top / h = γ_side / R
     * → h/R = γ_top / γ_side
     *
     * The Wulff construction gives the shape that minimizes
     * total surface energy for a given volume.
     */
    if (gamma_side_Jpm2 <= 0.0) return 10.0;
    return gamma_top_Jpm2 / gamma_side_Jpm2;
}

/* ── Mound Slope ─────────────────────────────────────────────────── */

double tfn_mound_slope_rad(double deposition_rate_MLps,
                            double diffusion_coeff_cm2ps,
                            double es_barrier_eV,
                            double hop_distance_cm,
                            double temperature_K)
{
    /*
     * L8: Mound slope from ES instability:
     *
     * tan(φ) ∝ (R·a²/D)^(1/4) · exp(ΔE_ES/(4kT))
     *
     * Mounds are self-organized 3D structures that form during
     * homoepitaxial growth due to the ES barrier.
     *
     * Ref: Krug, Adv. Phys. 46:139 (1997)
     */
    if (diffusion_coeff_cm2ps <= 0.0 || temperature_K <= 0.0 ||
        hop_distance_cm <= 0.0 || deposition_rate_MLps <= 0.0) {
        return 0.0;
    }

    double kT_eV = TFN_KB * temperature_K / TFN_EV_J;

    /* Convert R (ML/s) to flux equivalent */
    double R_factor = deposition_rate_MLps * hop_distance_cm * hop_distance_cm
                      / diffusion_coeff_cm2ps;

    double slope = pow(R_factor, 0.25) * exp(es_barrier_eV / (4.0 * kT_eV));

    if (slope > M_PI / 2.0) slope = M_PI / 2.0;
    if (slope < 0.0) slope = 0.0;

    return slope;
}

/* ── Surface Roughness ───────────────────────────────────────────── */

double tfn_growth_roughness_random_deposition(double thickness_nm,
                                               double monolayer_thickness_nm)
{
    /*
     * L8: Random deposition (Poisson growth):
     * σ² = θ·h₀² (for uncorrelated deposition)
     * σ = h₀·√θ  where θ = thickness/h₀
     *
     * Growth exponent β = 1/2 for random deposition.
     */
    if (monolayer_thickness_nm <= 0.0) return 0.0;
    if (thickness_nm < 0.0) thickness_nm = 0.0;

    double theta = thickness_nm / monolayer_thickness_nm;
    return monolayer_thickness_nm * sqrt(theta);
}

double tfn_growth_roughness_surface_diffusion(double thickness_nm,
                                               double monolayer_thickness_nm,
                                               double diffusion_length_cm)
{
    /*
     * L8: With surface diffusion (Edwards-Wilkinson / Mullins):
     * σ² ∝ t^(2β) with β = 0 (logarithmic) for EW
     *
     * Surface diffusion smooths the growing interface.
     * Effective roughness is reduced compared to random deposition.
     *
     * σ_diff = σ_random / √(1 + λ_diff²/⟨R⟩²)
     */
    double sigma_random = tfn_growth_roughness_random_deposition(
        thickness_nm, monolayer_thickness_nm);

    if (diffusion_length_cm <= 0.0) return sigma_random;

    /* Convert diffusion length to nm */
    double lambda_nm = diffusion_length_cm * 1e7;

    /* Characteristic lateral feature size ~ deposition-dependent */
    double mean_feature_nm = monolayer_thickness_nm * 10.0;

    if (mean_feature_nm <= 0.0) return sigma_random;

    double smoothing_factor = sqrt(1.0 + lambda_nm * lambda_nm
                                   / (mean_feature_nm * mean_feature_nm));

    double sigma_diff = sigma_random / smoothing_factor;
    return sigma_diff;
}

/* ── SK Critical Thickness ───────────────────────────────────────── */

double tfn_sk_critical_thickness(double burgers_vector_nm,
                                  double lattice_mismatch,
                                  double poisson_ratio)
{
    /*
     * L8: Matthews-Blakeslee mechanical equilibrium:
     *
     * h_c = (b/(4π·ε·(1+ν)))·ln(α·h_c/b)
     *
     * This is an implicit equation solved iteratively.
     *
     * For Si₁₋ₓGeₓ/Si(001), h_c ≈ 10 nm for x=0.3 (ε≈1.2%).
     * For InAs/GaAs(001), h_c ≈ 1.7 ML (ε≈7.2%).
     */
    if (burgers_vector_nm <= 0.0 || lattice_mismatch <= 0.0) return 1e9;

    double abs_mismatch = fabs(lattice_mismatch);
    if (abs_mismatch < 1e-10) return 1e9; /* no mismatch → no critical thickness */

    double nu = poisson_ratio;
    double b = burgers_vector_nm;
    double alpha = 4.0; /* core parameter */

    /* Initial guess */
    double h_c = b / (2.0 * abs_mismatch);

    /* Newton iteration to solve implicit equation */
    for (int iter = 0; iter < 50; iter++) {
        double ln_term = log(alpha * h_c / b);
        if (ln_term <= 0.0) ln_term = 1.0;

        double prefactor = b / (4.0 * M_PI * abs_mismatch * (1.0 + nu));
        double h_new = prefactor * ln_term;

        if (fabs(h_new - h_c) < 1e-6) {
            h_c = h_new;
            break;
        }
        h_c = h_new;
    }

    if (h_c < 0.1) h_c = 0.1; /* minimum ~1 ML */
    if (h_c > 10000.0) h_c = 10000.0;

    return h_c;
}

/* ── Growth Mode Phase Diagram ───────────────────────────────────── */

/**
 * tfn_growth_mode_diagram_point — Determine (T, R) operating point
 *
 * L5: The growth mode depends on T/T_m and R. At low T and high R,
 * kinetic roughening dominates. At high T and low R, step-flow
 * or layer-by-layer growth is favored.
 *
 * Returns a normalized parameter φ = D/(R·a²).
 * φ >> 1 → step-flow
 * φ << 1 → kinetic roughening / 3D growth
 */
double tfn_growth_regime_parameter(double diffusion_coeff_cm2ps,
                                    double deposition_rate_MLps,
                                    double hop_distance_cm)
{
    if (deposition_rate_MLps <= 0.0 || hop_distance_cm <= 0.0) return 0.0;
    double R_cm2ps = deposition_rate_MLps; /* approximate */
    return diffusion_coeff_cm2ps / (R_cm2ps * hop_distance_cm * hop_distance_cm);
}

/**
 * tfn_island_density_scaling_prefactor — η from rate equation analysis
 *
 * L5: The prefactor η in N_sat = η·(R/D)^(χ)·N₀ depends on
 * the capture number σ and dimensionality.
 *
 * For 2D: η ≈ 0.25-0.5 (compact islands)
 * For 1D: η ≈ 0.5-1.0 (linear chains)
 */
double tfn_island_density_prefactor(int dimensionality, double capture_number)
{
    double d = (double)dimensionality;
    /* η = (σ·(d+1)/d)^(−d/(d+2)) · (d+2)⁻¹ */
    if (capture_number <= 0.0) return 0.25;
    double sigma = capture_number;
    double exponent = -d / (d + 2.0);
    double eta = pow(sigma * (d + 1.0) / d, exponent) / (d + 2.0);
    return eta;
}

/* ── Growth Rate in Different Regimes ────────────────────────────── */

/**
 * tfn_growth_rate_diffusion_limited — Growth rate in diffusion-limited regime
 *
 * L5: dθ/dt ∝ D·n₁ (adatoms reach islands by surface diffusion)
 *
 * This regime applies at moderate temperatures where surface
 * diffusion is active but desorption is negligible.
 */
double tfn_growth_rate_diffusion_limited(double D_cm2ps,
                                          double n1_cm2,
                                          double island_density_cm2,
                                          double capture_number,
                                          double n0_cm2)
{
    if (n0_cm2 <= 0.0) return 0.0;
    return capture_number * D_cm2ps * n1_cm2 * island_density_cm2 / n0_cm2;
}

/**
 * tfn_growth_rate_attachment_limited — Growth rate in attachment-limited regime
 *
 * L5: dθ/dt ∝ Γ·n₁ (limited by step-edge attachment kinetics)
 *
 * This regime applies when the ES barrier or step-edge barrier
 * slows attachment relative to diffusion.
 */
double tfn_growth_rate_attachment_limited(double hop_rate_s1,
                                           double n1_cm2,
                                           double step_density_cm1,
                                           double attachment_barrier_eV,
                                           double temperature_K)
{
    if (temperature_K <= 0.0) return 0.0;
    double kT_eV = TFN_KB * temperature_K / TFN_EV_J;
    double attachment_probability = exp(-attachment_barrier_eV / kT_eV);
    return hop_rate_s1 * n1_cm2 * step_density_cm1 * attachment_probability;
}

/* ── Coarsening During Growth ────────────────────────────────────── */

/**
 * tfn_dynamic_coarsening_exponent — Dynamic scaling exponent for island growth
 *
 * L8: During growth, island size evolves as ⟨R⟩ ∝ t^n
 * n = 1/3 for diffusion-limited growth (classical)
 * n = 1/2 for attachment-limited growth
 */
double tfn_dynamic_growth_exponent(double regime_param)
{
    /*
     * Interpolate between diffusion-limited (1/3) and
     * attachment-limited (1/2) growth exponents.
     */
    if (regime_param > 10.0) return 1.0 / 3.0;  /* diffusion-limited */
    if (regime_param < 0.1) return 0.5;          /* attachment-limited */
    /* Interpolation */
    double w = (log10(regime_param) + 1.0) / 2.0;
    if (w < 0.0) w = 0.0;
    if (w > 1.0) w = 1.0;
    return (1.0 / 3.0) * w + 0.5 * (1.0 - w);
}

/* ── Submonolayer Island Size Distribution ───────────────────────── */

/**
 * tfn_island_size_distribution_amar — Amar-Family scaling function
 *
 * L5: For i*=1 (compact islands) in submonolayer regime:
 * f(s/⟨s⟩) follows a scaling form independent of R and T.
 *
 * Normalized island size distribution (Amar-Family):
 * f(u) = C·u·exp(-a·u) where u = s/⟨s⟩, C and a depend on i*.
 *
 * Ref: Amar & Family, Phys. Rev. Lett. 74:2066 (1995)
 */
double tfn_amar_family_distribution(double u, int i_star)
{
    /*
     * Approximate scaling function for submonolayer island sizes.
     *
     * f(u) = C_i · u^a_i · exp(-b_i·u)
     *
     * For i* = 1: a = 1, b ≈ 2
     * For i* = 3: a ≈ 3, b ≈ 3.14
     */
    if (u <= 0.0) return 0.0;
    if (i_star < 1) i_star = 1;
    if (i_star > 10) i_star = 10;

    double a = (double)i_star;
    double b = (double)(i_star + 1);
    /* Normalization C = b^(a+1)/Γ(a+1) ≈ b^(a+1)/a! */
    double C = pow(b, a + 1.0);
    double fact = 1.0;
    for (int k = 2; k <= i_star; k++) fact *= (double)k;
    C /= fact;

    double f = C * pow(u, a) * exp(-b * u);
    return f;
}
