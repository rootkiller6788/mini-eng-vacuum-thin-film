/**
 * tfn_core.c — Core implementations for Thin Film Nucleation
 *
 * Implements: material/substrate/adatom/nucleus/island/ensemble init,
 * binding energy, formation energy, critical size, super-saturation,
 * wetting angle, growth mode determination.
 *
 * References:
 *   - Ohring (2002), Ch. 5: Nucleation and growth of thin films
 *   - Venables et al. (1984), Rep. Prog. Phys. 47:399
 *   - Markov (2003), Ch. 3: Crystal nucleation on substrates
 */

#include "tfn_core.h"
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdio.h>

/* ── Material Initialization ─────────────────────────────────────── */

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
                       double density_gpcm3)
{
    if (!mat) return;
    memset(mat, 0, sizeof(*mat));
    strncpy(mat->name, name ? name : "unnamed", 31);
    mat->name[31] = '\0';
    mat->atomic_volume_m3 = (atomic_volume_m3 > 0.0) ? atomic_volume_m3 : 1.7e-29;
    mat->surface_energy_Jpm2 = (surface_energy_Jpm2 > 0.0) ? surface_energy_Jpm2 : 1.5;
    mat->cohesive_energy_eV = (cohesive_energy_eV > 0.0) ? cohesive_energy_eV : 3.0;
    mat->youngs_modulus_GPa = (youngs_modulus_GPa > 0.0) ? youngs_modulus_GPa : 70.0;
    mat->poisson_ratio = (poisson_ratio >= 0.0 && poisson_ratio < 0.5) ? poisson_ratio : 0.3;
    mat->lattice_constant_nm = (lattice_constant_nm > 0.0) ? lattice_constant_nm : 0.4;
    mat->molar_mass_gpmol = (molar_mass_gpmol > 0.0) ? molar_mass_gpmol : 60.0;
    mat->melting_point_K = (melting_point_K > 0.0) ? melting_point_K : 1000.0;
    mat->density_gpcm3 = (density_gpcm3 > 0.0) ? density_gpcm3 : 5.0;
}

/* ── Substrate Initialization ────────────────────────────────────── */

void tfn_substrate_init(tfn_substrate_t *sub,
                        const char *name,
                        double surface_energy_Jpm2,
                        double lattice_constant_nm,
                        double temperature_K,
                        const char *orientation)
{
    if (!sub) return;
    memset(sub, 0, sizeof(*sub));
    strncpy(sub->name, name ? name : "Si", 31);
    sub->name[31] = '\0';
    sub->surface_energy_Jpm2 = (surface_energy_Jpm2 > 0.0) ? surface_energy_Jpm2 : 1.36;
    sub->lattice_constant_nm = (lattice_constant_nm > 0.0) ? lattice_constant_nm : 0.543;
    sub->temperature_K = (temperature_K > 0.0) ? temperature_K : 300.0;
    strncpy(sub->orientation, orientation ? orientation : "(001)", 15);
    sub->orientation[15] = '\0';
    sub->thermal_expansion_K1 = 2.6e-6;
    sub->step_density_cm1 = 1e4;
    sub->miscut_angle_deg = 0.1;
    sub->rms_roughness_nm = 0.2;
}

/* ── Adatom Initialization ───────────────────────────────────────── */

void tfn_adatom_init(tfn_adatom_t *ad,
                     double diffusion_barrier_eV,
                     double attempt_frequency_s1,
                     double hop_distance_nm)
{
    if (!ad) return;
    memset(ad, 0, sizeof(*ad));
    ad->diffusion_barrier_eV = (diffusion_barrier_eV >= 0.0) ? diffusion_barrier_eV : 0.5;
    ad->attempt_frequency_s1 = (attempt_frequency_s1 > 0.0) ? attempt_frequency_s1 : TFN_NU0_SURFACE;
    ad->hop_distance_nm = (hop_distance_nm > 0.0) ? hop_distance_nm : 0.3;
    ad->binding_energy_to_step_eV = 0.2;
    ad->binding_energy_to_kink_eV = 0.3;
    ad->ehrlich_schwoebel_barrier_eV = 0.1;
}

/* ── Nucleus Initialization ──────────────────────────────────────── */

void tfn_nucleus_init(tfn_nucleus_t *nuc, int n_atoms)
{
    if (!nuc) return;
    memset(nuc, 0, sizeof(*nuc));
    nuc->n_atoms = (n_atoms > 0) ? n_atoms : 1;
    nuc->contact_angle_deg = 90.0;
    nuc->is_epitaxial = 1;
    nuc->type = TFN_NUCLEUS_SUBCRITICAL;
}

/* ── Island Initialization ───────────────────────────────────────── */

void tfn_island_init(tfn_island_t *island, int island_id,
                     double radius_nm, double height_nm)
{
    if (!island) return;
    memset(island, 0, sizeof(*island));
    island->island_id = island_id;
    island->radius_nm = (radius_nm > 0.0) ? radius_nm : 1.0;
    island->height_nm = (height_nm > 0.0) ? height_nm : 0.3;
    island->contact_angle_deg = 90.0;
    island->aspect_ratio = island->height_nm / island->radius_nm;
    island->has_coalesced = 0;
}

/* ── Ensemble Management ─────────────────────────────────────────── */

void tfn_island_ensemble_init(tfn_island_ensemble_t *ens, int capacity)
{
    if (!ens || capacity <= 0) return;
    memset(ens, 0, sizeof(*ens));
    ens->capacity = capacity;
    ens->n_islands = 0;
    ens->islands = (tfn_island_t *)calloc((size_t)capacity, sizeof(tfn_island_t));
    ens->total_coverage = 0.0;
    ens->mean_radius_nm = 0.0;
    ens->mean_height_nm = 0.0;
    ens->island_density_cm2 = 0.0;
    ens->time_s = 0.0;
}

void tfn_island_ensemble_free(tfn_island_ensemble_t *ens)
{
    if (!ens) return;
    free(ens->islands);
    ens->islands = NULL;
    ens->n_islands = 0;
    ens->capacity = 0;
}

int tfn_island_ensemble_add(tfn_island_ensemble_t *ens,
                             const tfn_island_t *island)
{
    if (!ens || !island || !ens->islands) return -1;
    if (ens->n_islands >= ens->capacity) {
        /* Double capacity */
        int new_cap = ens->capacity * 2;
        tfn_island_t *new_arr = (tfn_island_t *)realloc(
            ens->islands, (size_t)new_cap * sizeof(tfn_island_t));
        if (!new_arr) return -1;
        ens->islands = new_arr;
        ens->capacity = new_cap;
    }
    memcpy(&ens->islands[ens->n_islands], island, sizeof(tfn_island_t));
    ens->islands[ens->n_islands].island_id = ens->n_islands;
    ens->n_islands++;
    return ens->n_islands - 1;
}

void tfn_island_ensemble_compute_stats(tfn_island_ensemble_t *ens)
{
    if (!ens || ens->n_islands == 0) return;

    double sum_R = 0.0, sum_R2 = 0.0, sum_H = 0.0;
    for (int i = 0; i < ens->n_islands; i++) {
        double R = ens->islands[i].radius_nm;
        double H = ens->islands[i].height_nm;
        sum_R += R;
        sum_R2 += R * R;
        sum_H += H;
    }
    int N = ens->n_islands;
    ens->mean_radius_nm = sum_R / (double)N;
    ens->mean_height_nm = sum_H / (double)N;

    /* Total projected coverage (for 2D islands, area fraction) */
    double area_total = 0.0;
    double area_ref = 1e6; /* 1 μm² = 10⁶ nm² reference area */
    for (int i = 0; i < N; i++) {
        area_total += M_PI * ens->islands[i].radius_nm * ens->islands[i].radius_nm;
    }
    ens->total_coverage = area_total / area_ref;
    if (ens->total_coverage > 1.0) ens->total_coverage = 1.0;

    /* Island density in cm⁻² (1 cm² = 10¹⁴ nm²) */
    double area_cm2 = area_ref * 1e-14;
    ens->island_density_cm2 = (area_cm2 > 0.0) ? (double)N / area_cm2 : 0.0;
}

/* ── Binding Energy Per Atom (size-dependent) ────────────────────── */

double tfn_binding_energy_per_atom(int n_atoms,
                                   double bulk_cohesive_energy_eV,
                                   double surface_energy_Jpm2,
                                   double atomic_volume_m3)
{
    /*
     * E_bind(n) = E_coh - c_surf·γ·(Ω²)^(1/3) / n^(1/3)
     *
     * As n→∞, E_bind→E_coh. Small clusters have reduced binding
     * due to increased surface-to-volume ratio.
     *
     * The coefficient c_surf is the shape factor:
     *   sphere: c_surf ≈ (36π)^(1/3) ≈ 4.84
     *   half-sphere on surface: c_surf ≈ 0.5 × 4.84
     */
    if (n_atoms <= 0) return 0.0;
    if (n_atoms == 1) return 0.0; /* monomer has no binding */

    double shape_factor = 3.0; /* Approximate for hemispherical cluster */
    double area_per_atom = pow(atomic_volume_m3, 2.0 / 3.0);
    double surface_term = shape_factor * surface_energy_Jpm2 *
                          area_per_atom / pow((double)n_atoms, 1.0 / 3.0);

    /* Convert surface term from J to eV */
    double surface_term_eV = surface_term / TFN_EV_J;

    double e_bind = bulk_cohesive_energy_eV - surface_term_eV;
    return (e_bind > 0.0) ? e_bind : 0.0;
}

/* ── Total Formation Energy ──────────────────────────────────────── */

double tfn_total_formation_energy(const tfn_nucleus_t *nuc,
                                   double supersaturation,
                                   double temperature_K,
                                   double edge_energy_per_unit_length_eV_pm)
{
    /*
     * ΔG(n) = -n·kT·ln(S) + γ_perimeter·√n
     *
     * For 3D cap on surface:
     * ΔG(n) = -n·kT·ln(S) + γ_cap·n^(2/3)·χ(θ)
     *
     * where χ(θ) = (2-3cosθ+cos³θ)^(2/3) / (4^(2/3)·sin^(4/3)(θ))
     *
     * L4: The free energy barrier ΔG* determines nucleation rate.
     */
    if (!nuc || nuc->n_atoms <= 0) return 0.0;
    if (supersaturation <= 0.0) return 0.0;
    if (temperature_K <= 0.0) return 0.0;

    double kT_eV = TFN_KB * temperature_K / TFN_EV_J;
    double n = (double)nuc->n_atoms;
    double delta_mu_eV = kT_eV * log(supersaturation);

    /* Volume (driving) term */
    double volume_term = -n * delta_mu_eV;

    /* Surface/perimeter term for a 2D disk nucleus approximation */
    double sqrt_n = sqrt(n);
    double perimeter_term = edge_energy_per_unit_length_eV_pm * sqrt_n;

    return volume_term + perimeter_term;
}

/* ── Critical Nucleus Size (Capillarity Theory) ──────────────────── */

double tfn_critical_nucleus_size(double edge_energy_per_unit_eV_pm,
                                  double supersaturation,
                                  double temperature_K,
                                  double atomic_volume_m3)
{
    /*
     * L4: i* = (γ_perimeter · a)² / (2 · kT · ln S)²
     *
     * For 2D disk nucleus on a surface:
     * ΔG(n) = -n·Δμ + 2√(πn)·a·γ_edge
     * ∂ΔG/∂n = -Δμ + √(π/n)·a·γ_edge = 0
     * n* = π·a²·γ_edge² / Δμ²
     *
     * For a more general approach:
     * i* ≈ (γ_edge · Ω^(1/3))² / (kT · ln S)²
     */
    if (supersaturation <= 1.0) return 1e9; /* No nucleation below S=1 */
    if (temperature_K <= 0.0) return 1e9;

    double kT_eV = TFN_KB * temperature_K / TFN_EV_J;
    double ln_S = log(supersaturation);

    if (ln_S <= 0.0) return 1e9;

    /* Convert edge energy: eV/pm → eV/m */
    double gamma_edge_eVpm = edge_energy_per_unit_eV_pm;
    /* Atomic scale a ~ Ω^(1/3) */
    double a_m = pow(atomic_volume_m3, 1.0 / 3.0);

    double numerator = M_PI * a_m * a_m * gamma_edge_eVpm * gamma_edge_eVpm;
    double denominator = kT_eV * kT_eV * ln_S * ln_S;

    if (denominator <= 0.0) return 1e9;
    double i_star = numerator / denominator;

    /* Clamp to physically reasonable range (1-10000 atoms) */
    if (i_star < 1.0) i_star = 1.0;
    if (i_star > 10000.0) i_star = 10000.0;

    return i_star;
}

/* ── Critical Free Energy Barrier ────────────────────────────────── */

double tfn_critical_free_energy(double edge_energy_per_unit_eV_pm,
                                 double supersaturation,
                                 double temperature_K,
                                 double atomic_volume_m3)
{
    /*
     * L4: ΔG* = π·a²·γ_edge² / (kT·ln S)
     *
     * This is the nucleation barrier. It scales as:
     *   ΔG* ∝ 1/(ln S)² — very sensitive to supersaturation
     *   ΔG* ∝ T² — higher T requires higher S for same rate
     */
    if (supersaturation <= 1.0) return 1e9;
    if (temperature_K <= 0.0) return 1e9;

    double kT_eV = TFN_KB * temperature_K / TFN_EV_J;
    double ln_S = log(supersaturation);
    if (ln_S <= 0.0) return 1e9;

    double a_m = pow(atomic_volume_m3, 1.0 / 3.0);
    double gamma_edge_eVpm = edge_energy_per_unit_eV_pm;

    double delta_G_star = M_PI * a_m * a_m * gamma_edge_eVpm * gamma_edge_eVpm
                          / (kT_eV * ln_S);

    if (delta_G_star > 1000.0) delta_G_star = 1000.0;
    if (delta_G_star < 0.0) delta_G_star = 0.0;

    return delta_G_star;
}

/* ── Supersaturation ─────────────────────────────────────────────── */

double tfn_supersaturation(double deposition_rate_nmps,
                            double equilibrium_vapor_pressure_Pa,
                            double temperature_K,
                            double atomic_volume_m3)
{
    /*
     * L3: Supersaturation S = R / R_eq
     *
     * where R_eq is the equilibrium deposition rate at the
     * equilibrium vapor pressure. High S drives nucleation.
     *
     * From Hertz-Knudsen: R_eq = P_eq / √(2πmkT)
     *
     * For thin film deposition, S >> 1 (typically 10³-10⁶).
     * At MBE conditions S can be 10¹⁰ or higher.
     *
     * This simplified form returns the ratio of impingement
     * to equilibrium re-evaporation rate.
     */
    if (equilibrium_vapor_pressure_Pa <= 0.0 || temperature_K <= 0.0) {
        return 1.0;
    }

    /* Estimate molecular mass from atomic volume */
    double rho_approx = 5000.0; /* kg/m³ */
    double m_atom = rho_approx * atomic_volume_m3;

    /* Impingement flux (Hertz-Knudsen) equivalent */
    double flux_dep = deposition_rate_nmps * 1e-9 / atomic_volume_m3; /* atoms/(m²·s) */
    double flux_eq = equilibrium_vapor_pressure_Pa /
                     sqrt(2.0 * M_PI * m_atom * TFN_KB * temperature_K);

    if (flux_eq <= 0.0) return 1e12;
    double S = flux_dep / flux_eq;
    if (S < 1.0) S = 1.0;
    if (S > 1e20) S = 1e20;
    return S;
}

/* ── Wetting Angle (Young's Equation) ────────────────────────────── */

double tfn_wetting_angle(double film_surface_energy_Jpm2,
                          double substrate_surface_energy_Jpm2,
                          double interface_energy_Jpm2)
{
    /*
     * L2: Young's equation: γ_sub = γ_int + γ_film·cosθ
     *
     * cosθ = (γ_sub - γ_int) / γ_film
     *
     * θ → 0°: complete wetting (FM growth)
     * θ → 180°: complete dewetting (no film)
     * 0° < θ < 180°: partial wetting (VW growth)
     *
     * For θ < 0°, cosθ > 1 → complete wetting
     * For θ > 180°, cosθ < -1 → dewetting
     */
    if (film_surface_energy_Jpm2 <= 0.0) return 90.0;

    double cos_theta = (substrate_surface_energy_Jpm2 - interface_energy_Jpm2)
                       / film_surface_energy_Jpm2;

    if (cos_theta > 1.0) cos_theta = 1.0;
    if (cos_theta < -1.0) cos_theta = -1.0;

    double theta_rad = acos(cos_theta);
    return theta_rad * 180.0 / M_PI;
}

/* ── Growth Mode Determination ───────────────────────────────────── */

tfn_growth_mode_t tfn_determine_growth_mode(
    double film_surface_energy_Jpm2,
    double substrate_surface_energy_Jpm2,
    double interface_energy_Jpm2,
    double lattice_mismatch)
{
    /*
     * L2: Growth mode selection criteria:
     *
     * FM (Frank-van der Merwe): γ_f + γ_i ≤ γ_s, complete wetting
     *   → Layer-by-layer growth, maintains 2D morphology
     * VW (Volmer-Weber): γ_f + γ_i > γ_s, partial wetting
     *   → 3D island growth from the start
     * SK (Stranski-Krastanov): starts FM, transitions to VW
     *   → Wetting layer + islands, driven by strain
     *
     * L8: Lattice mismatch is a key factor in SK transition.
     * Large mismatch (>2%) favors SK even with good wetting.
     */
    /* Energy-based criterion (Young's equation determines wetting) */
    int energy_favors_wetting = (film_surface_energy_Jpm2 + interface_energy_Jpm2
                                 <= substrate_surface_energy_Jpm2 + 0.01);

    /* Check for SK: good wetting but large mismatch */
    double abs_mismatch = fabs(lattice_mismatch);

    if (energy_favors_wetting && abs_mismatch < 0.01) {
        return TFN_GROWTH_FRANK_VAN_DER_MERWE;
    } else if (energy_favors_wetting && abs_mismatch >= 0.01) {
        return TFN_GROWTH_STRANSKI_KRASTANOV;
    } else {
        return TFN_GROWTH_VOLMER_WEBER;
    }
}

/* ── Lattice Mismatch ────────────────────────────────────────────── */

double tfn_lattice_mismatch(double a_film_nm, double a_substrate_nm)
{
    /*
     * L1: ε = (a_f - a_s) / a_s
     *
     * Positive ε: compressive strain in film (tensile in substrate)
     * Negative ε: tensile strain in film
     *
     * L3: Typical epitaxial systems:
     *   Si₁₋ₓGeₓ/Si: ε = 0-4.2% (compressive)
     *   InAs/GaAs: ε = 7.2% (compressive)
     *   GaN/Al₂O₃: ε = -16% (tensile)
     */
    if (a_substrate_nm <= 0.0) return 0.0;
    return (a_film_nm - a_substrate_nm) / a_substrate_nm;
}

/* ── Name Lookup Functions ───────────────────────────────────────── */

const char* tfn_growth_mode_name(tfn_growth_mode_t mode)
{
    switch (mode) {
        case TFN_GROWTH_FRANK_VAN_DER_MERWE: return "Frank-van der Merwe (FM)";
        case TFN_GROWTH_VOLMER_WEBER:       return "Volmer-Weber (VW)";
        case TFN_GROWTH_STRANSKI_KRASTANOV: return "Stranski-Krastanov (SK)";
        default:                             return "Unknown";
    }
}

const char* tfn_nucleus_type_name(tfn_nucleus_type_t type)
{
    switch (type) {
        case TFN_NUCLEUS_SUBCRITICAL:   return "subcritical";
        case TFN_NUCLEUS_CRITICAL:      return "critical";
        case TFN_NUCLEUS_SUPERCRITICAL: return "supercritical";
        default:                        return "unknown";
    }
}

const char* tfn_source_type_name(tfn_source_type_t type)
{
    switch (type) {
        case TFN_SOURCE_THERMAL_EVAPORATION: return "Thermal Evaporation";
        case TFN_SOURCE_SPUTTERING:          return "Sputtering";
        case TFN_SOURCE_CVD:                 return "Chemical Vapor Deposition";
        case TFN_SOURCE_MBE:                 return "Molecular Beam Epitaxy";
        case TFN_SOURCE_ALD:                 return "Atomic Layer Deposition";
        case TFN_SOURCE_PLD:                 return "Pulsed Laser Deposition";
        default:                             return "Unknown";
    }
}

/* ── Additional Core Utilities ───────────────────────────────────── */

/**
 * tfn_surface_site_density — Estimate site density from lattice constant
 *
 * L3: N₀ ≈ 1/a² for simple square lattice (cm⁻²)
 *     N₀ ≈ 2/(√3 a²) for hexagonal close-packed
 *     N₀ ≈ 2/a² for fcc(100)
 *     N₀ ≈ 1/(√2 a²) for fcc(111)
 */
double tfn_surface_site_density_fcc111(double a_nm)
{
    if (a_nm <= 0.0) return TFN_N0_FCC111;
    double a_cm = a_nm * 1e-7;
    return 2.0 / (sqrt(3.0) * a_cm * a_cm);
}

double tfn_surface_site_density_fcc100(double a_nm)
{
    if (a_nm <= 0.0) return TFN_N0_FCC100;
    double a_cm = a_nm * 1e-7;
    return 2.0 / (a_cm * a_cm);
}

/**
 * tfn_atomic_volume_from_lattice — Ω = a³/n_atoms_per_cell
 *
 * L3: Convert lattice constant to atomic volume.
 * fcc: 4 atoms per unit cell → Ω = a³/4
 * bcc: 2 atoms per unit cell → Ω = a³/2
 */
double tfn_atomic_volume_fcc(double a_nm)
{
    if (a_nm <= 0.0) return 1.7e-29;
    double a_m = a_nm * 1e-9;
    return (a_m * a_m * a_m) / 4.0;
}

double tfn_atomic_volume_bcc(double a_nm)
{
    if (a_nm <= 0.0) return 1.7e-29;
    double a_m = a_nm * 1e-9;
    return (a_m * a_m * a_m) / 2.0;
}

/**
 * tfn_deposition_time_to_coverage — Time to reach given coverage
 *
 * L5: t = θ · N₀ / F
 *
 * Where F is the deposition flux (atoms/(cm²·s))
 * and N₀ is the monolayer areal density.
 */
double tfn_deposition_time_to_coverage(double target_coverage,
                                        double flux_cm2s1,
                                        double n0_cm2)
{
    if (flux_cm2s1 <= 0.0 || n0_cm2 <= 0.0) return 0.0;
    if (target_coverage <= 0.0 || target_coverage > 1.0) return 0.0;
    return target_coverage * n0_cm2 / flux_cm2s1;
}

/**
 * tfn_island_spacing_average — Average center-to-center island spacing
 *
 * L5: ⟨L⟩ = 1/√N  (for random distribution of islands)
 *
 * Island spacing (cm) from island density (cm⁻²).
 */
double tfn_island_spacing_average(double island_density_cm2)
{
    if (island_density_cm2 <= 0.0) return 1e-4;
    return 1.0 / sqrt(island_density_cm2);
}

/**
 * tfn_coverage_from_island_radius — Coverage from radius and density
 *
 * L5: θ = π·⟨R⟩²·N
 *
 * For randomly placed circular islands.
 */
double tfn_coverage_from_islands(double mean_radius_cm,
                                  double island_density_cm2)
{
    if (mean_radius_cm <= 0.0 || island_density_cm2 <= 0.0) return 0.0;
    double coverage = M_PI * mean_radius_cm * mean_radius_cm * island_density_cm2;
    return (coverage < 1.0) ? coverage : 1.0;
}

/**
 * tfn_contact_angle_volume_factor — Geometric factor χ(θ) for spherical cap
 *
 * χ(θ) = (2 - 3cosθ + cos³θ) / 4sin³θ
 *
 * This factor relates the volume of a spherical cap to
 * the volume of a full sphere with the same radius.
 * χ(90°) = 1/2 (hemisphere), χ(180°) = 1 (full sphere).
 */
double tfn_contact_angle_volume_factor(double contact_angle_rad)
{
    double cos_t = cos(contact_angle_rad);
    double sin_t = sin(contact_angle_rad);
    if (sin_t < 1e-10) return 1.0; /* complete wetting limit */
    return (2.0 - 3.0 * cos_t + cos_t * cos_t * cos_t) / (4.0 * sin_t * sin_t * sin_t);
}

/**
 * tfn_contact_angle_area_factor — f(θ) for projected area of spherical cap
 *
 * Projected (base) area of a spherical cap:
 * A_base = π·R²·sin²θ
 */
double tfn_contact_angle_area_factor(double contact_angle_rad)
{
    double sin_t = sin(contact_angle_rad);
    return sin_t * sin_t;
}

/**
 * tfn_nucleus_equilibrium_shape — Determine equilibrium nucleus shape
 *
 * For given bulk cohesive energy and surface energy:
 * The equilibrium shape minimizes surface energy for fixed volume.
 */
double tfn_nucleus_equilibrium_aspect_ratio(double gamma_top_Jpm2,
                                             double gamma_side_Jpm2)
{
    /*
     * Cylinder model: Volume V = π·R²·h, Surface E = 2π·R²·γ_top + 2π·R·h·γ_side
     * Minimizing E for fixed V: ∂E/∂R|_V → h/R = γ_top/γ_side
     */
    if (gamma_side_Jpm2 <= 0.0) return 10.0;
    return gamma_top_Jpm2 / gamma_side_Jpm2;
}

/**
 * tfn_thermal_accommodation — Thermal accommodation coefficient
 *
 * The fraction of incident vapor atoms that thermally equilibrate
 * with the substrate before desorbing. α_T ≈ 1 for metals on metals,
 * α_T ≈ 0.1-0.5 for inert gases on metals.
 */
double tfn_thermal_accommodation(double mass_film_amu,
                                  double mass_substrate_amu)
{
    if (mass_film_amu <= 0.0 || mass_substrate_amu <= 0.0) return 0.5;
    /* Baule formula for elastic collision accommodation */
    double mu = mass_film_amu / mass_substrate_amu;
    return 2.0 * mu / ((1.0 + mu) * (1.0 + mu));
}

/**
 * tfn_effective_deposition_rate — Net deposition rate accounting for
 *                                  thermal accommodation and re-evaporation
 *
 * R_net = α_T · R_dep - R_evap(T)
 *
 * where R_evap follows Arrhenius with desorption energy.
 */
double tfn_effective_deposition_rate(double nominal_rate_nmps,
                                      double thermal_accommodation,
                                      double desorption_barrier_eV,
                                      double temperature_K,
                                      double attempt_frequency_s1,
                                      double n0_cm2)
{
    if (temperature_K <= 0.0) return nominal_rate_nmps * thermal_accommodation;

    double kT_eV = TFN_KB * temperature_K / TFN_EV_J;
    double re_evap_rate_nmps = (attempt_frequency_s1 * exp(-desorption_barrier_eV / kT_eV))
                                / n0_cm2 * 1e7; /* Convert cm to nm, atoms→ML */

    double net_rate = thermal_accommodation * nominal_rate_nmps - re_evap_rate_nmps;
    return (net_rate > 0.0) ? net_rate : 0.0;
}

/* ── Nucleation Density from Rate Equations ──────────────────────── */

/**
 * tfn_nucleation_density_saturation -- Solve nucleation density
 *
 * L5: From rate equation analysis (Venables 1984):
 *   N_sat = eta * (R/D)^{i* / (i* + 2.5)} * N0
 *
 * where eta ~ 1-10 depends on dimensionality and capture number.
 */
double tfn_nucleation_density_saturation(double deposition_rate_cm2s1,
                                          double diffusion_coeff_cm2ps,
                                          int i_star,
                                          double n0_cm2,
                                          double dimensionality)
{
    if (diffusion_coeff_cm2ps <= 0.0 || n0_cm2 <= 0.0) return 0.0;
    if (deposition_rate_cm2s1 <= 0.0) return 0.0;

    double ratio = deposition_rate_cm2s1 / diffusion_coeff_cm2ps;
    double exponent = (double)i_star / ((double)i_star + dimensionality + 0.5);
    double eta = 1.5; /* approximate */

    double N_sat = eta * pow(ratio, exponent) * n0_cm2;
    return N_sat;
}
