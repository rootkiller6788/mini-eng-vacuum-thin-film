/**
 * tfn_epitaxy.c — Epitaxial Growth and Strain Engineering
 *
 * Implements: critical thickness models, strain energy,
 * misfit dislocations, strain relaxation, quantum dot self-assembly.
 *
 * References:
 *   - Matthews & Blakeslee, J. Cryst. Growth 27:118 (1974)
 *   - Freund & Suresh, "Thin Film Materials" (2003)
 *   - Pohl, "Epitaxy of Semiconductors" (2013)
 *   - Tsao, "Materials Fundamentals of Molecular Beam Epitaxy" (1993)
 */

#include "tfn_epitaxy.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

/* ── Critical Thickness: Matthews-Blakeslee ──────────────────────── */

double tfn_critical_thickness_matthews(double burgers_vector_nm,
                                        double lattice_mismatch,
                                        double poisson_ratio,
                                        double core_parameter_alpha)
{
    /*
     * L5: Matthews-Blakeslee mechanical equilibrium theory:
     *
     * h_c = (b/(4π·|ε|·(1+ν)))·ln(α·h_c/b)
     *
     * This is the thickness at which the force on a threading
     * dislocation from lattice mismatch stress exceeds the
     * line tension of the misfit segment.
     *
     * The equation is implicit (h_c appears on both sides),
     * solved by Newton iteration.
     *
     * Typical α = 4 (for semiconductor epitaxy)
     *
     * Ref: Matthews & Blakeslee (1974)
     */
    double abs_eps = fabs(lattice_mismatch);
    if (abs_eps < 1e-10 || burgers_vector_nm <= 0.0) return 1e9;

    double b = burgers_vector_nm;
    double nu = poisson_ratio;
    double alpha = (core_parameter_alpha > 0.0) ? core_parameter_alpha : 4.0;

    double prefactor = b / (4.0 * M_PI * abs_eps * (1.0 + nu));

    /* Initial guess: h0 = b/ε */
    double h_c = b / abs_eps;
    if (h_c < b) h_c = b;

    /* Newton iteration for transcendental equation:
     * f(h) = h - prefactor·ln(α·h/b) = 0
     * f'(h) = 1 - prefactor/h */
    for (int iter = 0; iter < 100; iter++) {
        double ln_arg = alpha * h_c / b;
        if (ln_arg < 1.0) ln_arg = 1.0 + 1e-6;
        double ln_term = log(ln_arg);

        double f_h = h_c - prefactor * ln_term;
        double df_dh = 1.0 - prefactor / h_c;

        if (fabs(df_dh) < 1e-15) break;

        double h_new = h_c - f_h / df_dh;
        if (fabs(h_new - h_c) < 1e-8) {
            h_c = h_new;
            break;
        }
        h_c = h_new;
        if (h_c < 0.0) { h_c = b / abs_eps; break; }
    }

    /* Practical limits */
    if (h_c < 0.1) h_c = 0.1;   /* atomic monolayer scale */
    if (h_c > 1e6) h_c = 1e6;   /* effectively no limit */

    return h_c;
}

/* ── Critical Thickness: People-Bean ─────────────────────────────── */

double tfn_critical_thickness_people_bean(double burgers_vector_nm,
                                           double lattice_mismatch,
                                           double poisson_ratio,
                                           double angle_beta_rad,
                                           double angle_lambda_rad)
{
    /*
     * L5: People-Bean equilibrium model:
     *
     * h_c = (b/(2π·ε))·(1-ν·cos²β)/((1+ν)·cosλ)·(ln(h_c/b)+1)
     *
     * Accounts for the geometry of the dislocation:
     * - β: angle between Burgers vector and line direction
     * - λ: angle between Burgers vector and the interface normal
     *   projected onto the interface plane
     *
     * For 60° dislocation in diamond/zincblende (001):
     * β = 60°, λ = 60°
     *
     * For 90° pure edge dislocation:
     * β = 90°, λ = 0° → no resolved shear stress
     *
     * Ref: People & Bean, Appl. Phys. Lett. 47:322 (1985)
     */
    double abs_eps = fabs(lattice_mismatch);
    if (abs_eps < 1e-10 || burgers_vector_nm <= 0.0) return 1e9;

    double b = burgers_vector_nm;
    double nu = poisson_ratio;
    double cos_beta = cos(angle_beta_rad);
    double cos_lambda = cos(angle_lambda_rad);

    if (fabs(cos_lambda) < 1e-10) return 1e9; /* no resolved stress */

    double geometric_factor = (1.0 - nu * cos_beta * cos_beta)
                              / ((1.0 + nu) * fabs(cos_lambda));

    double prefactor = b * geometric_factor / (2.0 * M_PI * abs_eps);

    /* Solve implicit h_c = prefactor·(ln(h_c/b) + 1) */
    double h_c = b / abs_eps; /* initial guess */

    for (int iter = 0; iter < 100; iter++) {
        double ln_arg = h_c / b;
        if (ln_arg < 1.0) ln_arg = 1.0 + 1e-6;
        double rhs = prefactor * (log(ln_arg) + 1.0);
        double h_new = rhs;

        if (fabs(h_new - h_c) < 1e-8) {
            h_c = h_new;
            break;
        }
        h_c = h_new;
    }

    if (h_c < 0.1) h_c = 0.1;
    if (h_c > 1e6) h_c = 1e6;

    return h_c;
}

/* ── Critical Thickness: Energy Balance ──────────────────────────── */

double tfn_critical_thickness_energy_balance(double burgers_vector_nm,
                                              double lattice_mismatch,
                                              double shear_modulus_GPa,
                                              double poisson_ratio)
{
    /*
     * L5: Energy balance method (Fischer, et al.):
     *
     * The critical thickness is when the stored elastic energy
     * equals the dislocation formation energy.
     *
     * E_strain(h_c) · h_c = E_dislocation(h_c)
     *
     * Using linear elastic fracture mechanics:
     * h_c = (G·b²)/(8π·(1-ν)·ε²)·ln(α·h_c/b)
     */
    double abs_eps = fabs(lattice_mismatch);
    if (abs_eps < 1e-10 || burgers_vector_nm <= 0.0 || shear_modulus_GPa <= 0.0) {
        return 1e9;
    }

    double G_Pa = shear_modulus_GPa * 1e9;
    double b = burgers_vector_nm * 1e-9;
    double nu = poisson_ratio;
    double eps_sq = abs_eps * abs_eps;

    double prefactor = (G_Pa * b * b) / (8.0 * M_PI * (1.0 - nu) * eps_sq);

    /* Convert to nm */
    prefactor *= 1e9;

    double alpha = 4.0;
    double h_c = b * 1e9 / abs_eps;

    for (int iter = 0; iter < 100; iter++) {
        double ln_arg = alpha * h_c / (b * 1e9);
        if (ln_arg < 1.0) ln_arg = 1.0 + 1e-6;
        double h_new = prefactor * log(ln_arg);
        if (fabs(h_new - h_c) < 1e-8) { h_c = h_new; break; }
        h_c = h_new;
    }

    if (h_c < 0.1) h_c = 0.1;
    if (h_c > 1e6) h_c = 1e6;
    return h_c;
}

/* ── Strain Energy ───────────────────────────────────────────────── */

double tfn_strain_energy_density(double lattice_mismatch,
                                  double shear_modulus_GPa,
                                  double poisson_ratio)
{
    /*
     * L4: Biaxial strain energy density:
     *
     * U/V = 2G·ε²·(1+ν)/(1-ν)
     *
     * This is the elastic energy stored in a pseudomorphic film.
     * It increases as ε², making large-mismatch systems
     * impossible to grow coherently.
     *
     * For ε = 0.01, G = 50 GPa, ν = 0.3:
     * U/V ≈ 2·50e9·(0.01)²·(1.3/0.7) ≈ 18.6 MJ/m³
     */
    if (shear_modulus_GPa <= 0.0) return 0.0;

    double G_Pa = shear_modulus_GPa * 1e9;
    double eps_sq = lattice_mismatch * lattice_mismatch;
    double poisson_factor = (1.0 + poisson_ratio) / (1.0 - poisson_ratio);

    return 2.0 * G_Pa * eps_sq * poisson_factor;
}

double tfn_strain_energy_per_area(double lattice_mismatch,
                                   double shear_modulus_GPa,
                                   double poisson_ratio,
                                   double film_thickness_nm)
{
    /*
     * L4: Areal strain energy:
     *
     * E/A = U/V · h = 2G·ε²·(1+ν)/(1-ν) · h
     *
     * This is the thermodynamic driving force for strain relaxation.
     * When E/A exceeds ~4 J/m² (typical dislocation energy),
     * dislocations become favorable.
     */
    double energy_density = tfn_strain_energy_density(lattice_mismatch,
                                                       shear_modulus_GPa,
                                                       poisson_ratio);
    double thickness_m = film_thickness_nm * 1e-9;
    return energy_density * thickness_m;
}

/* ── Misfit Dislocation Spacing ──────────────────────────────────── */

double tfn_equilibrium_dislocation_spacing(double burgers_vector_nm,
                                            double lattice_mismatch,
                                            double relaxation_fraction)
{
    /*
     * L5: Dislocation spacing for relaxed film:
     *
     * λ = b / (ε - ε_res) = b / (ε·(1 - β))
     *
     * where β = relaxation_fraction.
     *
     * β = 0: no relaxation → λ → ∞
     * β = 1: fully relaxed → λ = b/ε
     *
     * For ε = 1%, b = 0.4 nm: λ(fully relaxed) ≈ 40 nm.
     */
    double abs_eps = fabs(lattice_mismatch);
    if (abs_eps < 1e-10 || burgers_vector_nm <= 0.0) return 1e9;

    if (relaxation_fraction < 0.0) relaxation_fraction = 0.0;
    if (relaxation_fraction > 1.0) relaxation_fraction = 1.0;

    double residual_mismatch = abs_eps * (1.0 - relaxation_fraction);
    if (residual_mismatch < 1e-10) return 1e9; /* fully relaxed */

    return burgers_vector_nm / residual_mismatch;
}

double tfn_dislocation_line_energy(double shear_modulus_GPa,
                                    double burgers_vector_nm,
                                    double poisson_ratio,
                                    double screening_radius_nm)
{
    /*
     * L5: Self-energy per unit length of an edge dislocation:
     *
     * E_dis/L = (G·b²/(4π(1-ν)))·ln(R/b)
     *
     * where R is a screening radius (typically film thickness).
     *
     * For a typical misfit dislocation:
     * E_dis/L ≈ 1-5 nN (or 1-5 × 10⁻⁹ J/m = 1-5 eV/nm)
     */
    if (shear_modulus_GPa <= 0.0 || burgers_vector_nm <= 0.0 ||
        screening_radius_nm <= burgers_vector_nm) {
        return 0.0;
    }

    double G_Pa = shear_modulus_GPa * 1e9;
    double b_m = burgers_vector_nm * 1e-9;
    double R_m = screening_radius_nm * 1e-9;

    double factor = G_Pa * b_m * b_m / (4.0 * M_PI * (1.0 - poisson_ratio));
    double log_term = log(R_m / b_m);

    return factor * log_term; /* J/m */
}

/* ── Residual Strain ─────────────────────────────────────────────── */

double tfn_residual_strain(double lattice_mismatch,
                            double burgers_vector_nm,
                            double dislocation_density_cm1)
{
    /*
     * L5: ε_res = ε_misfit - b·ρ_dis
     *
     * The residual strain decreases linearly with dislocation density.
     * Each interfacial dislocation accommodates b of misfit per unit length.
     *
     * Convert dislocation density from cm⁻¹ to nm⁻¹:
     * ρ_dis [nm⁻¹] = ρ_dis [cm⁻¹] × 10⁻⁷
     */
    double abs_eps = fabs(lattice_mismatch);
    if (abs_eps < 1e-10) return 0.0;

    double rho_nm1 = dislocation_density_cm1 * 1e-7;
    double strain_relieved = burgers_vector_nm * rho_nm1;

    double residual = abs_eps - strain_relieved;
    if (residual < 0.0) residual = 0.0;

    /* Restore sign */
    return (lattice_mismatch >= 0.0) ? residual : -residual;
}

double tfn_dislocation_density_kinetic(double time_s,
                                        double effective_stress_GPa,
                                        double glide_barrier_eV,
                                        double temperature_K,
                                        double prefactor)
{
    /*
     * L5: Dodson-Tsao kinetic model for dislocation density evolution:
     *
     * dρ/dt = C_prefactor · τ_eff^n · exp(-E_glide/kT)
     *
     * n = 1 for linear creep, n = 2-5 for power-law creep.
     *
     * The effective stress τ_eff = τ_excess - τ_pinning
     * drives dislocation multiplication and glide.
     *
     * Ref: Dodson & Tsao, Appl. Phys. Lett. 51:1325 (1987)
     */
    if (effective_stress_GPa <= 0.0 || temperature_K <= 0.0 ||
        time_s < 0.0) {
        return 0.0;
    }

    double kT_eV = TFN_KB * temperature_K / TFN_EV_J;
    double tau_Pa = effective_stress_GPa * 1e9;

    /* Power-law exponent n = 2 typical */
    double stress_factor = tau_Pa * tau_Pa; /* n = 2 */
    double exp_factor = exp(-glide_barrier_eV / kT_eV);

    return prefactor * stress_factor * exp_factor * time_s;
}

/* ── Pseudomorphic Limit ──────────────────────────────────────────── */

double tfn_pseudomorphic_thickness(double burgers_vector_nm,
                                    double lattice_mismatch)
{
    /*
     * L5: h_pseudo ≈ b/(2ε) (rough estimate)
     *
     * Below this thickness, the energy cost of dislocations
     * exceeds the strain energy benefit.
     *
     * More precise than MB (includes core energy):
     * h_pseudo ~ 10-100 nm for ε ~ 1%
     */
    double abs_eps = fabs(lattice_mismatch);
    if (abs_eps < 1e-10 || burgers_vector_nm <= 0.0) return 1e9;

    return burgers_vector_nm / (2.0 * abs_eps);
}

/* ── Dislocation Dynamics ────────────────────────────────────────── */

double tfn_dislocation_glide_velocity(double effective_stress_GPa,
                                       double glide_barrier_eV,
                                       double temperature_K,
                                       double prefactor_nmps,
                                       double stress_exponent)
{
    /*
     * L8: v_glide = v₀·(τ_eff/τ₀)^m·exp(-E_glide/kT)
     *
     * Dislocation glide is thermally activated and stress-dependent.
     *
     * m = 1: viscous glide (solute drag)
     * m = 2-5: power-law (obstacle-controlled)
     *
     * Typical v_glide ~ 10⁻⁶-10³ nm/s for semiconductor epilayers
     * at growth temperatures.
     */
    if (effective_stress_GPa <= 0.0 || temperature_K <= 0.0) return 0.0;

    double kT_eV = TFN_KB * temperature_K / TFN_EV_J;
    double tau_ref = 1.0; /* reference stress 1 GPa */
    double stress_factor = pow(effective_stress_GPa / tau_ref, stress_exponent);
    double exp_factor = exp(-glide_barrier_eV / kT_eV);

    return prefactor_nmps * stress_factor * exp_factor;
}

double tfn_threading_dislocation_density(double film_thickness_nm,
                                          double initial_tdd_cm2,
                                          double annihilation_radius_nm)
{
    /*
     * L8: TDD evolution with film thickness (1/h law for annihilation):
     *
     * ρ_TD(h) ∝ 1/h for h > h_c (annihilation regime)
     *
     * TDD(h) = TDD_initial · h_c / h  (approximate)
     *
     * Threading dislocations propagate through the film and can
     * annihilate when two TDs with opposite Burgers vectors meet.
     *
     * Ref: Speck et al., J. Appl. Phys. 79:2167 (1996)
     */
    if (film_thickness_nm <= 0.0) return initial_tdd_cm2;

    /* Effective critical thickness for annihilation ~ annihilation_radius */
    double h_eff = film_thickness_nm;
    if (h_eff < 1.0) h_eff = 1.0;

    double reduction_factor = annihilation_radius_nm / h_eff;
    if (reduction_factor > 1.0) reduction_factor = 1.0;

    return initial_tdd_cm2 * reduction_factor;
}

/* ── Quantum Dot Self-Assembly ───────────────────────────────────── */

double tfn_dot_dot_interaction_energy(double separation_nm,
                                       double island_volume_nm3,
                                       double lattice_mismatch,
                                       double youngs_modulus_GPa,
                                       double poisson_ratio)
{
    /*
     * L8: Elastic interaction energy between two coherent islands:
     *
     * U_int ∝ ε²·V₁·V₂/(r³)  (dipole-dipole interaction in 3D)
     *
     * Islands interact through their elastic strain fields.
     * Like-sign strain → repulsive interaction
     * Unlike-sign strain → attractive interaction
     *
     * This interaction drives spatial ordering of quantum dots
     * in the SK growth mode (e.g., InAs/GaAs quantum dots).
     *
     * Ref: Shchukin & Bimberg, Rev. Mod. Phys. 71:1125 (1999)
     */
    if (separation_nm <= 0.0 || island_volume_nm3 <= 0.0 ||
        youngs_modulus_GPa <= 0.0) {
        return 0.0;
    }

    double E_Pa = youngs_modulus_GPa * 1e9;
    double eps_sq = lattice_mismatch * lattice_mismatch;
    double V = island_volume_nm3;

    /* Elastic dipole-dipole interaction scaling:
     * U = A·E·ε²·V²/((1-ν)·r³) */
    double factor = E_Pa * eps_sq * V * V /
                    ((1.0 - poisson_ratio) * separation_nm * separation_nm
                     * separation_nm);

    /* Convert to eV */
    double U_eV = factor * 1e-27 / TFN_EV_J; /* nm³ → m³ and J → eV */

    return U_eV;
}

double tfn_dot_size_distribution_width(const tfn_island_ensemble_t *ens)
{
    /*
     * L8: Width of quantum dot size distribution:
     *
     * σ_R/⟨R⟩ — the relative standard deviation of island radii.
     *
     * Narrow distributions (σ_R/⟨R⟩ < 0.1) are critical for
     * applications (lasers, single-photon sources).
     */
    if (!ens || ens->n_islands < 2) return 0.0;

    double sum_R = 0.0, sum_R2 = 0.0;
    int count = 0;
    for (int i = 0; i < ens->n_islands; i++) {
        double R = ens->islands[i].radius_nm;
        if (R <= 0.0) continue;
        sum_R += R;
        sum_R2 += R * R;
        count++;
    }
    if (count < 2) return 0.0;

    double mean = sum_R / (double)count;
    double variance = sum_R2 / (double)count - mean * mean;
    if (variance < 0.0) variance = 0.0;

    double std = sqrt(variance);
    return (mean > 0.0) ? std / mean : 0.0;
}

/* ── Epitaxial State Determination ───────────────────────────────── */

/**
 * tfn_epitaxial_state_evaluate — Compute the full epitaxial state
 *
 * L5: Given film and substrate parameters, determine:
 * - Lattice mismatch
 * - Critical thickness
 * - Whether the film is pseudomorphic
 * - Residual strain and dislocation density
 */
void tfn_epitaxial_state_evaluate(tfn_epitaxial_state_t *state,
                                   double a_film_nm,
                                   double a_substrate_nm,
                                   double film_thickness_nm,
                                   double shear_modulus_GPa,
                                   double poisson_ratio,
                                   double burgers_vector_nm)
{
    if (!state) return;
    memset(state, 0, sizeof(*state));

    state->lattice_mismatch = tfn_lattice_mismatch(a_film_nm, a_substrate_nm);
    state->film_thickness_nm = film_thickness_nm;
    state->critical_thickness_nm = tfn_critical_thickness_matthews(
        burgers_vector_nm, state->lattice_mismatch, poisson_ratio, 4.0);

    if (film_thickness_nm <= state->critical_thickness_nm) {
        /* Pseudomorphic growth */
        state->is_pseudomorphic = 1;
        state->has_relaxed = 0;
        state->in_plane_strain = state->lattice_mismatch;
        state->out_of_plane_strain = -2.0 * poisson_ratio / (1.0 - poisson_ratio)
                                     * state->in_plane_strain;
        state->relaxation_fraction = 0.0;
        state->dislocation_density_cm1 = 0.0;

        /* Stress from Hooke's law for biaxial strain */
        double G_Pa = shear_modulus_GPa * 1e9;
        state->residual_stress_GPa = 2.0 * G_Pa * (1.0 + poisson_ratio)
                                     / (1.0 - poisson_ratio)
                                     * state->in_plane_strain / 1e9;
    } else {
        /* Relaxed growth */
        state->is_pseudomorphic = 0;
        state->has_relaxed = 1;

        /* Estimate relaxation from excess thickness */
        double excess = film_thickness_nm - state->critical_thickness_nm;
        double relax = 1.0 - exp(-excess / (state->critical_thickness_nm * 2.0));
        if (relax > 1.0) relax = 1.0;
        if (relax < 0.0) relax = 0.0;
        state->relaxation_fraction = relax;

        state->in_plane_strain = state->lattice_mismatch * (1.0 - relax);
        state->out_of_plane_strain = -2.0 * poisson_ratio / (1.0 - poisson_ratio)
                                     * state->in_plane_strain;

        double abs_eps = fabs(state->lattice_mismatch);
        state->dislocation_density_cm1 = (abs_eps > 1e-10)
            ? relax * abs_eps / burgers_vector_nm * 1e7 : 0.0; /* in cm⁻¹ */

        double G_Pa = shear_modulus_GPa * 1e9;
        state->residual_stress_GPa = 2.0 * G_Pa * (1.0 + poisson_ratio)
                                     / (1.0 - poisson_ratio)
                                     * state->in_plane_strain / 1e9;
    }
}

/* ── Epitaxial Orientation Relation ──────────────────────────────── */

/**
 * tfn_epitaxial_orientation_relationship — Common epitaxial relations
 *
 * L1: Defines the crystallographic alignment between film and substrate.
 *
 * Cube-on-cube: (001)[100]_film ‖ (001)[100]_substrate
 *   → Most common for fcc/fcc, bcc/bcc systems
 *
 * 45° rotation: (001)[100]_film ‖ (001)[110]_substrate
 *   → Fe/MgO, NiO/MgO
 */
const char* tfn_epitaxial_orientation_name(int orientation_id)
{
    switch (orientation_id) {
        case 0: return "cube-on-cube";
        case 1: return "45-degree rotated";
        case 2: return "30-degree rotated (hexagonal)";
        case 3: return "Bain orientation (bcc on fcc)";
        case 4: return "Burgers orientation (hcp on bcc)";
        default: return "unknown";
    }
}

/**
 * tfn_nishiyama_wassermann_orientation — NW orientation for fcc/bcc
 *
 * Bain path: fcc(001) → bcc(001) with c/a ≈ √2
 *
 * Orientation: (001)_bcc ‖ (001)_fcc, [110]_bcc ‖ [100]_fcc
 * → 45° rotation of the bcc lattice relative to fcc
 */
void tfn_bain_orientation(double a_fcc_nm,
                          double *a_bcc_nm_out,
                          double *rotation_deg_out)
{
    if (a_bcc_nm_out) *a_bcc_nm_out = a_fcc_nm * sqrt(2.0) / 2.0;
    if (rotation_deg_out) *rotation_deg_out = 45.0;
}
