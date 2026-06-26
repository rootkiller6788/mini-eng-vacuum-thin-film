/**
 * tfn_surface_diff.c — Surface Diffusion Implementations
 *
 * Implements: Arrhenius diffusion, hop rates, random walk statistics,
 * diffusion length, tracer diffusion, correlated hops.
 *
 * References:
 *   - Gomer, Rep. Prog. Phys. 53:917 (1990)
 *   - Antczak & Ehrlich, "Surface Diffusion" (2010)
 *   - Ala-Nissila et al., Adv. Phys. 51:949 (2002)
 */

#include "tfn_surface_diff.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

/* ── Arrhenius Diffusion Coefficient ─────────────────────────────── */

double tfn_arrhenius_D(double prefactor_cm2ps,
                        double diffusion_barrier_eV,
                        double temperature_K)
{
    /*
     * L4: D(T) = D₀·exp(-E_diff/kT)
     *
     * L3: Typical values:
     *   Cu/Cu(111): D₀ ~ 10⁻³ cm²/s, E_diff ~ 0.04 eV
     *   → D(300K) ~ 2×10⁻⁴ cm²/s (very fast)
     *   Pt/Pt(111): D₀ ~ 10⁻³ cm²/s, E_diff ~ 0.26 eV
     *   → D(300K) ~ 1×10⁻⁷ cm²/s
     *   Ag/Ag(100): D₀ ~ 10⁻² cm²/s, E_diff ~ 0.45 eV
     *   → D(300K) ~ 2×10⁻¹⁰ cm²/s
     */
    if (temperature_K <= 0.0 || prefactor_cm2ps <= 0.0) return 0.0;
    if (diffusion_barrier_eV < 0.0) diffusion_barrier_eV = 0.0;

    double kT_eV = TFN_KB * temperature_K / TFN_EV_J;
    double exp_term = exp(-diffusion_barrier_eV / kT_eV);

    if (exp_term < 1e-300) return 0.0;
    return prefactor_cm2ps * exp_term;
}

/* ── Diffusion Prefactor ─────────────────────────────────────────── */

double tfn_diffusion_prefactor(double attempt_frequency_s1,
                                double hop_distance_cm,
                                int dimensionality)
{
    /*
     * L5: D₀ = ν₀·a²/(2d)  for d-dimensional random walk
     *
     * 2D surface: D₀ = ν₀·a²/4
     * 1D channel: D₀ = ν₀·a²/2
     * 3D bulk:    D₀ = ν₀·a²/6
     *
     * With ν₀ ~ 10¹³ s⁻¹, a ~ 0.3 nm:
     * D₀(2D) ≈ 10¹³·(3×10⁻⁸)²/4 ≈ 2×10⁻³ cm²/s
     */
    if (attempt_frequency_s1 <= 0.0 || hop_distance_cm <= 0.0 ||
        dimensionality < 1 || dimensionality > 3) {
        return 0.0;
    }

    double a2 = hop_distance_cm * hop_distance_cm;
    double d2 = 2.0 * (double)dimensionality;

    return attempt_frequency_s1 * a2 / d2;
}

/* ── Hop Rate ────────────────────────────────────────────────────── */

double tfn_hop_rate(double attempt_frequency_s1,
                     double diffusion_barrier_eV,
                     double temperature_K)
{
    /*
     * L4: Γ = ν₀·exp(-E_diff/kT)
     *
     * L3: At 300 K with E_diff = 0.5 eV:
     *   Γ = 10¹³·exp(-0.5/0.0258) ≈ 2×10⁵ hops/s
     *
     * At 600 K with same E_diff:
     *   Γ = 10¹³·exp(-0.5/0.0516) ≈ 5×10⁹ hops/s
     */
    if (attempt_frequency_s1 <= 0.0 || temperature_K <= 0.0) return 0.0;
    if (diffusion_barrier_eV < 0.0) diffusion_barrier_eV = 0.0;

    double kT_eV = TFN_KB * temperature_K / TFN_EV_J;
    double exp_term = exp(-diffusion_barrier_eV / kT_eV);

    if (exp_term < 1e-300) return 0.0;
    return attempt_frequency_s1 * exp_term;
}

/* ── Mean Square Displacement ────────────────────────────────────── */

double tfn_mean_square_displacement_2d(double diffusion_coeff_cm2ps,
                                        double time_s)
{
    /*
     * L4: ⟨Δr²⟩ = 4·D·t  (2D random walk)
     *
     * For N hops: ⟨Δr²⟩ = N·a²
     *
     * Einstein relation: D = ⟨Δr²⟩/(4t) for 2D
     */
    if (diffusion_coeff_cm2ps <= 0.0 || time_s < 0.0) return 0.0;
    return 4.0 * diffusion_coeff_cm2ps * time_s;
}

double tfn_mean_number_of_hops(double hop_rate_s1, double time_s)
{
    /*
     * L4: N_hops = Γ·t
     */
    if (hop_rate_s1 <= 0.0 || time_s < 0.0) return 0.0;
    return hop_rate_s1 * time_s;
}

/* ── Sites Visited (Montroll-Weiss) ──────────────────────────────── */

double tfn_sites_visited_2d(int n_hops, double gamma_euler)
{
    /*
     * L5: S_N ≈ π·N / ln(γ·N)  for 2D random walk on square lattice
     *
     * where γ ≈ e^{γ_Euler} ≈ 1.781 (Euler-Mascheroni constant ~0.5772)
     *
     * This gives the average number of distinct sites visited,
     * which determines the encounter probability for nucleation.
     *
     * For N = 1000: S_N ≈ π·1000/ln(1781) ≈ 3140/7.49 ≈ 419
     * A single adatom visits ~40% of the sites within the walk extent.
     *
     * Ref: Montroll & Weiss, J. Math. Phys. 6:167 (1965)
     */
    if (n_hops <= 0) return 0.0;
    if (n_hops == 1) return 1.0;

    double N = (double)n_hops;
    double log_arg = gamma_euler * N;
    if (log_arg < 1.0) log_arg = 1.0;

    double S = M_PI * N / log(log_arg);

    /* Cannot visit more sites than number of hops */
    if (S > N) S = N;

    return S;
}

/* ── Diffusion Length ────────────────────────────────────────────── */

double tfn_diffusion_length_from_time(double diffusion_coeff_cm2ps,
                                       double lifetime_s)
{
    /*
     * L5: λ_diff = √(D·τ)
     *
     * Characteristic distance an adatom travels in time τ.
     */
    if (diffusion_coeff_cm2ps <= 0.0 || lifetime_s <= 0.0) return 0.0;
    return sqrt(diffusion_coeff_cm2ps * lifetime_s);
}

double tfn_diffusion_length_before_desorption(double diffusion_barrier_eV,
                                               double desorption_barrier_eV,
                                               double hop_distance_cm)
{
    /*
     * L5: λ_des = a·exp((E_des - E_diff)/(2kT))
     *
     * Independent of attempt frequency!
     * Ratio of time scales: τ_des/τ_hop = exp((E_des - E_diff)/kT)
     *
     * The number of hops before desorption: N = exp((E_des - E_diff)/kT)
     * The distance: λ_des = a·√N = a·exp((E_des - E_diff)/(2kT))
     *
     * L3: For E_des - E_diff = 0.5 eV at 300 K:
     *   λ_des ≈ 0.3·exp(0.5/0.0516) ≈ 0.3·e^9.7 ≈ 4 μm
     */
    if (hop_distance_cm <= 0.0) return 0.0;
    if (diffusion_barrier_eV < 0.0) diffusion_barrier_eV = 0.0;
    if (desorption_barrier_eV < diffusion_barrier_eV) {
        /* This means adatoms desorb before diffusing significantly */
        return hop_distance_cm;
    }

    /* delta_E = E_des - E_diff, the energetic preference for staying on surface */
    double delta_E = desorption_barrier_eV - diffusion_barrier_eV;
    /* We need temperature to compute λ. Use room T as default for comparison. */
    double kT_eV = TFN_KB * 300.0 / TFN_EV_J; /* use 300K as reference for formula */

    return hop_distance_cm * exp(delta_E / (2.0 * kT_eV));
}

/* ── Tracer Diffusion ────────────────────────────────────────────── */

double tfn_tracer_correlation_factor_2d(double coverage)
{
    /*
     * L5: Tracer correlation factor f_t for 2D surface diffusion.
     *
     * f_t < 1 because successive hops are correlated:
     * after a hop, the adatom has a higher probability of
     * hopping back to the previous site.
     *
     * For a simple square lattice with site blocking:
     * f_t(coverage) → 0.467 as θ → 0 (single vacancy mechanism)
     *
     * For θ → 1: f_t → 0 (no empty sites to hop to)
     */
    if (coverage < 0.0) coverage = 0.0;
    if (coverage > 1.0) coverage = 1.0;

    /* Simple model: f_t = f_t0·(1-θ)² where f_t0 is the zero-coverage value */
    double f_t0 = 0.467; /* square lattice tracer correlation factor */
    double free_sites = 1.0 - coverage;
    return f_t0 * free_sites * free_sites;
}

/* ── Correlated Diffusion ────────────────────────────────────────── */

double tfn_hop_correlation_forward(double barrier_on_track_eV,
                                    double barrier_off_track_eV,
                                    double temperature_K)
{
    /*
     * L8: Forward hop probability relative to random on a channeled surface:
     *
     * P(forward)/P(random) = exp(-E_on/kT) / (exp(-E_on/kT) + exp(-E_off/kT))
     *                      = 1 / (1 + exp(-(E_off - E_on)/kT))
     *
     * On fcc(110), the channeled direction has E_on ~ 0.3 eV lower,
     * giving strong forward correlation (> 0.9).
     */
    if (temperature_K <= 0.0) return 0.25; /* random for 4-fold */

    double kT_eV = TFN_KB * temperature_K / TFN_EV_J;
    double delta = barrier_off_track_eV - barrier_on_track_eV;

    if (delta <= 0.0) {
        /* off-track easier → no correlation */
        return 0.25;
    }

    double P_forward = 1.0 / (1.0 + exp(-delta / kT_eV));
    return P_forward;
}

double tfn_effective_diffusion_barrier(const double *T_K,
                                        const double *D_cm2ps,
                                        int n,
                                        double *D0_out)
{
    /*
     * L8: Extract E_diff from Arrhenius fit: ln(D) = ln(D₀) - E_diff/(kT)
     *
     * y = a + b·x where y = ln(D), x = 1/T
     * E_diff = -b·k_B  (in eV), D₀ = exp(a)
     */
    if (!T_K || !D_cm2ps || n < 3) {
        if (D0_out) *D0_out = 0.0;
        return 0.0;
    }

    double sum_x = 0.0, sum_y = 0.0, sum_xy = 0.0, sum_x2 = 0.0;
    int valid = 0;

    for (int i = 0; i < n; i++) {
        if (T_K[i] <= 0.0 || D_cm2ps[i] <= 0.0) continue;
        double x = 1.0 / T_K[i];
        double y = log(D_cm2ps[i]);
        sum_x += x;
        sum_y += y;
        sum_xy += x * y;
        sum_x2 += x * x;
        valid++;
    }

    if (valid < 2) {
        if (D0_out) *D0_out = 0.0;
        return 0.0;
    }

    double denom = (double)valid * sum_x2 - sum_x * sum_x;
    if (fabs(denom) < 1e-30) {
        if (D0_out) *D0_out = 0.0;
        return 0.0;
    }

    double b = ((double)valid * sum_xy - sum_x * sum_y) / denom;
    double a = (sum_y - b * sum_x) / (double)valid;

    /* b = -E_diff/k_B → E_diff = -b·k_B (in J), convert to eV */
    double E_diff_J = -b * TFN_KB;
    double E_diff_eV = E_diff_J / TFN_EV_J;

    if (D0_out) *D0_out = exp(a);

    return (E_diff_eV > 0.0) ? E_diff_eV : 0.0;
}

/* ── Diffusion Anisotropy ────────────────────────────────────────── */

/**
 * tfn_diffusion_tensor_from_barriers — Build 2D diffusion tensor
 *
 * L2: On anisotropic surfaces, diffusion rates differ by direction.
 *
 * For fcc(110): fast along [1-10] (channel), slow along [001]
 * For Si(001)-2×1: fast along dimer rows, slow across
 */
void tfn_diffusion_tensor_init(tfn_diffusion_tensor_2d *tensor,
                                double D_fast_cm2ps,
                                double D_slow_cm2ps,
                                double fast_direction_angle_rad)
{
    if (!tensor) return;
    memset(tensor, 0, sizeof(*tensor));

    double cos_a = cos(fast_direction_angle_rad);
    double sin_a = sin(fast_direction_angle_rad);

    /* Rotate diagonal tensor into lab frame */
    tensor->D_xx_cm2ps = D_fast_cm2ps * cos_a * cos_a + D_slow_cm2ps * sin_a * sin_a;
    tensor->D_yy_cm2ps = D_fast_cm2ps * sin_a * sin_a + D_slow_cm2ps * cos_a * cos_a;
    tensor->D_xy_cm2ps = (D_fast_cm2ps - D_slow_cm2ps) * cos_a * sin_a;
    tensor->D_yx_cm2ps = tensor->D_xy_cm2ps;

    tensor->anisotropy_ratio = (D_slow_cm2ps > 0.0) ? D_fast_cm2ps / D_slow_cm2ps : 1e9;
    tensor->fast_direction_angle_rad = fast_direction_angle_rad;
}

/**
 * tfn_diffusion_coeff_along_direction — D in a given direction
 *
 * D(dir) = n̂·D·n̂ = D_xx·cos²θ + 2·D_xy·cosθ·sinθ + D_yy·sin²θ
 */
double tfn_diffusion_along_direction(const tfn_diffusion_tensor_2d *tensor,
                                      double direction_angle_rad)
{
    if (!tensor) return 0.0;
    double c = cos(direction_angle_rad);
    double s = sin(direction_angle_rad);
    return tensor->D_xx_cm2ps * c * c
           + 2.0 * tensor->D_xy_cm2ps * c * s
           + tensor->D_yy_cm2ps * s * s;
}

/* ── Exchange Diffusion ──────────────────────────────────────────── */

/**
 * tfn_exchange_diffusion_prefactor — Prefactor for exchange mechanism
 *
 * L8: Exchange diffusion involves correlated motion of the adatom
 * and a substrate atom. The effective prefactor is modified by
 * the vibrational entropy difference.
 *
 * D₀_exchange = (ν₀·a²/4)·exp(ΔS/kB)
 *
 * where ΔS is the entropy change for the exchange transition.
 */
double tfn_exchange_prefactor(double attempt_frequency_s1,
                               double hop_distance_cm,
                               double entropy_change_JpmolK)
{
    if (attempt_frequency_s1 <= 0.0 || hop_distance_cm <= 0.0) return 0.0;

    double D0_normal = tfn_diffusion_prefactor(attempt_frequency_s1,
                                                hop_distance_cm, 2);
    double entropy_factor = exp(entropy_change_JpmolK / TFN_R);

    return D0_normal * entropy_factor;
}

/* ── Surface Diffusion Coefficient from Experiment ───────────────── */

/**
 * tfn_diffusion_from_fluctuation — D from coverage fluctuation analysis
 *
 * L5: From the decay time of coverage fluctuations in a probe area:
 * D = L²/(4τ) where L is the probe size and τ is the correlation time.
 *
 * This is the basis for STM-based diffusion measurements.
 */
double tfn_diffusion_from_correlation_time(double probe_size_cm,
                                            double correlation_time_s)
{
    if (probe_size_cm <= 0.0 || correlation_time_s <= 0.0) return 0.0;
    return probe_size_cm * probe_size_cm / (4.0 * correlation_time_s);
}

/**
 * tfn_diffusion_from_step_profile — D from step profile broadening
 *
 * L5: From the time evolution of a step concentration profile:
 * C(x,t) = (C₀/2)·erfc(x/(2√(Dt)))
 *
 * Fitting the profile width w(t)² = 4Dt + w₀² gives D.
 */
double tfn_diffusion_from_profile_width(double width_nm,
                                         double initial_width_nm,
                                         double time_s)
{
    if (time_s <= 0.0) return 0.0;
    double w2 = width_nm * width_nm - initial_width_nm * initial_width_nm;
    if (w2 <= 0.0) return 0.0;
    /* D in cm²/s */
    return (w2 * 1e-14) / (4.0 * time_s); /* convert nm²→cm² */
}
