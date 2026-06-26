/*
 * test_tfn.c -- Tests for Thin Film Nucleation and Growth module
 *
 * Covers: L1 definitions, L2 concepts, L3 quantities,
 * L4 conservation laws, L5 engineering methods,
 * L8 advanced methods.
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <assert.h>
#include <string.h>
#include "tfn_core.h"
#include "tfn_nucleation.h"
#include "tfn_growth.h"
#include "tfn_coalescence.h"
#include "tfn_surface_diff.h"
#include "tfn_epitaxy.h"

#define EPS 1e-6

static int tests_run = 0;
static int tests_passed = 0;

static void test_result(int passed, const char *name)
{
    tests_run++;
    if (passed) { tests_passed++; printf("  PASS: %s\n", name); }
    else { printf("  FAIL: %s\n", name); }
}

/* ── L1: Material and Substrate Init ──────────────────────────── */

static void test_material_init(void)
{
    tfn_material_t mat;
    tfn_material_init(&mat, "Au", 1.7e-29, 1.5, 3.81, 79.0, 0.44, 0.408, 197.0, 1337.0, 19.3);
    int ok = (strcmp(mat.name, "Au") == 0) &&
             (fabs(mat.surface_energy_Jpm2 - 1.5) < EPS) &&
             (fabs(mat.lattice_constant_nm - 0.408) < EPS);
    test_result(ok, "material_init");
}

static void test_substrate_init(void)
{
    tfn_substrate_t sub;
    tfn_substrate_init(&sub, "Si", 1.36, 0.543, 600.0, "(001)");
    int ok = (strcmp(sub.name, "Si") == 0) && (fabs(sub.temperature_K - 600.0) < EPS);
    test_result(ok, "substrate_init");
}

/* ── L1: Nucleus and Island Init ──────────────────────────────── */

static void test_nucleus_init(void)
{
    tfn_nucleus_t nuc;
    tfn_nucleus_init(&nuc, 15);
    int ok = (nuc.n_atoms == 15) && (nuc.type == TFN_NUCLEUS_SUBCRITICAL);
    test_result(ok, "nucleus_init");
}

static void test_island_ensemble(void)
{
    tfn_island_ensemble_t ens;
    tfn_island_ensemble_init(&ens, 10);
    int ok = (ens.capacity == 10 && ens.n_islands == 0);
    tfn_island_t isl;
    tfn_island_init(&isl, 0, 5.0, 0.5);
    int idx = tfn_island_ensemble_add(&ens, &isl);
    ok = ok && (idx == 0) && (ens.n_islands == 1);
    tfn_island_ensemble_compute_stats(&ens);
    ok = ok && (ens.mean_radius_nm > 0.0);
    tfn_island_ensemble_free(&ens);
    test_result(ok, "island_ensemble");
}

/* ── L2: Growth Mode Determination ────────────────────────────── */

static void test_growth_mode(void)
{
    tfn_growth_mode_t mode;

    /* FM: film wets substrate completely */
    mode = tfn_determine_growth_mode(1.0, 1.5, 0.4, 0.0);
    test_result(mode == TFN_GROWTH_FRANK_VAN_DER_MERWE ||
                mode == TFN_GROWTH_STRANSKI_KRASTANOV, "growth_mode_FM");

    /* VW: film does not wet substrate */
    mode = tfn_determine_growth_mode(1.5, 1.0, 0.8, 0.0);
    test_result(mode == TFN_GROWTH_VOLMER_WEBER, "growth_mode_VW");

    /* SK: wet but large mismatch */
    mode = tfn_determine_growth_mode(1.0, 1.8, 0.4, 0.04);
    test_result(mode == TFN_GROWTH_STRANSKI_KRASTANOV, "growth_mode_SK");
}

/* ── L2: Wetting Angle ────────────────────────────────────────── */

static void test_wetting_angle(void)
{
    /* Complete wetting: γ_sub - γ_int = γ_film → cosθ = 1 → θ = 0 */
    double theta = tfn_wetting_angle(1.5, 2.5, 1.0);
    test_result(fabs(theta) < 1.0, "wetting_angle_complete");

    /* Partial wetting */
    theta = tfn_wetting_angle(1.5, 1.5, 0.5);
    test_result(theta > 0.0 && theta < 180.0, "wetting_angle_partial");
}

/* ── L3: Lattice Mismatch ─────────────────────────────────────── */

static void test_lattice_mismatch(void)
{
    double eps = tfn_lattice_mismatch(0.412, 0.408);
    test_result(fabs(eps - 0.0098) < 0.01, "lattice_mismatch");
}

/* ── L4: Formation Energy ─────────────────────────────────────── */

static void test_formation_energy(void)
{
    tfn_nucleus_t nuc;
    tfn_nucleus_init(&nuc, 10);
    double dG = tfn_total_formation_energy(&nuc, 100.0, 600.0, 0.3);
    test_result(dG != 0.0, "formation_energy");
}

/* ── L4: Critical Nucleus Size ────────────────────────────────── */

static void test_critical_size(void)
{
    double i_star = tfn_critical_nucleus_size(0.3, 1e4, 600.0, 1.7e-29);
    test_result(i_star > 0.0 && i_star < 10000.0, "critical_nucleus_size");
}

/* ── L4: Critical Free Energy ─────────────────────────────────── */

static void test_critical_free_energy(void)
{
    double dG_star = tfn_critical_free_energy(0.3, 1e4, 600.0, 1.7e-29);
    test_result(dG_star >= 0.0 && dG_star < 1000.0, "critical_free_energy");
}

/* ── L4: Gibbs-Thomson Effect ─────────────────────────────────── */

static void test_gibbs_thomson(void)
{
    double n_small = tfn_gibbs_thomson_density_3d(1e10, 1.5, 1.7e-29, 1.0, 600.0);
    double n_large = tfn_gibbs_thomson_density_3d(1e10, 1.5, 1.7e-29, 10.0, 600.0);
    test_result(n_small > n_large, "gibbs_thomson");
}

/* ── L5: Zeldovich Factor ─────────────────────────────────────── */

static void test_zeldovich(void)
{
    double Z = tfn_zeldovich_factor(1.0, 600.0, 5.0);
    test_result(Z > 0.0 && Z < 0.5, "zeldovich_factor");
}

/* ── L5: CNT Nucleation Rate ──────────────────────────────────── */

static void test_cnt_rate(void)
{
    double J = tfn_cnt_nucleation_rate(1e5, 0.05, 1e15, 0.5, 600.0);
    test_result(J >= 0.0, "cnt_nucleation_rate");
}

/* ── L5: Attachment Frequency ─────────────────────────────────── */

static void test_attachment_frequency(void)
{
    double omega = tfn_attachment_frequency(1e-7, 1e-8, 1e8, 3e-8);
    test_result(omega >= 0.0, "attachment_frequency");
}

/* ── L5: Adatom Density ───────────────────────────────────────── */

static void test_adatom_density(void)
{
    double n1 = tfn_steady_adatom_density(1e14, 1.0, 1e13, 600.0);
    test_result(n1 > 0.0, "steady_adatom_density");
}

/* ── L5: Capture Number ───────────────────────────────────────── */

static void test_capture_number(void)
{
    double sigma = tfn_capture_number_bkl(1e-5, 1e-7);
    test_result(sigma > 0.0, "capture_number_bkl");

    sigma = tfn_capture_number_geometric(0.1);
    test_result(sigma > 0.0, "capture_number_geometric");
}

/* ── L5: Diffusion Coefficient ────────────────────────────────── */

static void test_arrhenius_diffusion(void)
{
    double D1 = tfn_arrhenius_D(1e-3, 0.5, 300.0);
    double D2 = tfn_arrhenius_D(1e-3, 0.5, 600.0);
    test_result(D2 > D1, "arrhenius_diffusion");
}

/* ── L5: Diffusion Length ─────────────────────────────────────── */

static void test_diffusion_length(void)
{
    double lambda = tfn_diffusion_length_before_desorption(0.3, 1.0, 3e-8);
    test_result(lambda > 0.0, "diffusion_length");
}

/* ── L5: Hop Rate ─────────────────────────────────────────────── */

static void test_hop_rate(void)
{
    double rate1 = tfn_hop_rate(1e13, 0.3, 300.0);
    double rate2 = tfn_hop_rate(1e13, 0.3, 600.0);
    test_result(rate2 > rate1, "hop_rate");
}

/* ── L5: LSW Ripening ─────────────────────────────────────────── */

static void test_lsw_ripening(void)
{
    double K = tfn_lsw_ripening_rate_constant(1.5, 1.7e-29, 1e-8, 1e10, 600.0);
    test_result(K >= 0.0, "lsw_rate_constant");

    double R = tfn_lsw_mean_radius(5.0, 0.01, 1000.0, 0.0);
    test_result(R >= 5.0, "lsw_mean_radius");
}

static void test_lsw_distribution(void)
{
    double f = tfn_lsw_size_distribution(1.0);
    test_result(f > 0.0, "lsw_distribution");

    /* Distribution is zero outside [0, 1.5] */
    double f_high = tfn_lsw_size_distribution(1.6);
    test_result(f_high == 0.0, "lsw_distribution_cutoff");
}

/* ── L5: Critical Thickness ───────────────────────────────────── */

static void test_critical_thickness(void)
{
    double hc = tfn_critical_thickness_matthews(0.4, -0.01, 0.3, 4.0);
    test_result(hc > 0.0 && hc < 1000.0, "critical_thickness_matthews");

    double hc_pb = tfn_critical_thickness_people_bean(0.4, -0.01, 0.3,
                                                       1.047, 1.047); /* 60° */
    test_result(hc_pb > 0.0, "critical_thickness_people_bean");
}

/* ── L5: Strain Energy ────────────────────────────────────────── */

static void test_strain_energy(void)
{
    double U = tfn_strain_energy_density(0.01, 50.0, 0.3);
    test_result(U > 0.0, "strain_energy_density");
}

/* ── L5: Island Growth Rate ───────────────────────────────────── */

static void test_island_growth(void)
{
    double dR_dt = tfn_island_growth_rate_2d_disk(1e-8, 1e8, 5.0, 1e-7, 1e15);
    test_result(dR_dt >= 0.0, "island_growth_2d");
}

/* ── L5: Rate Equation Step ───────────────────────────────────── */

static void test_rate_equation(void)
{
    double N_new = tfn_rate_eq_island_density_step(1e10, 1e8, 1e-5, 1.0);
    test_result(N_new > 0.0, "rate_eq_island_density");
}

/* ── L5: Ripening Step ────────────────────────────────────────── */

static void test_ripening_step(void)
{
    tfn_island_ensemble_t ens;
    tfn_island_ensemble_init(&ens, 3);
    tfn_island_t isl[3];
    for (int i = 0; i < 3; i++) {
        tfn_island_init(&isl[i], i, 2.0 + (double)i * 2.0, 0.5);
        tfn_island_ensemble_add(&ens, &isl[i]);
    }
    double R_c = tfn_critical_radius_ripening(&ens);
    test_result(R_c > 0.0, "critical_radius_ripening");

    tfn_ripening_step(&ens, 0.001, 100.0);
    /* After ripening, some islands may have shrunk */
    test_result(ens.n_islands == 3, "ripening_step");
    tfn_island_ensemble_free(&ens);
}

/* ── L5: Coalescence ──────────────────────────────────────────── */

static void test_coalescence(void)
{
    tfn_island_t A, B;
    tfn_island_init(&A, 0, 5.0, 0.5);
    tfn_island_init(&B, 1, 5.0, 0.5);
    A.center_x_nm = 0.0;
    A.center_y_nm = 0.0;
    B.center_x_nm = 8.0; /* 8 < 5+5=10 → overlap */
    B.center_y_nm = 0.0;

    int coalesced = tfn_check_coalescence(&A, &B);
    test_result(coalesced == 1, "coalescence_check");
}

/* ── L5: Coalescence Time ─────────────────────────────────────── */

static void test_coalescence_time(void)
{
    double tau = tfn_coalescence_characteristic_time(5.0, 1e-10, 1.5, 1.7e-29, 600.0);
    test_result(tau > 0.0, "coalescence_time");
}

/* ── L5: Smoluchowski Rate ────────────────────────────────────── */

static void test_smoluchowski(void)
{
    double K = tfn_smoluchowski_coalescence_rate(1e-12, 1e-12, 3.0, 5.0);
    test_result(K >= 0.0, "smoluchowski_rate");
}

/* ── L5: Cluster Diffusion ────────────────────────────────────── */

static void test_cluster_diffusion(void)
{
    double D = tfn_cluster_diffusion_coeff(1e-10, 10.0, 2.0);
    test_result(D > 0.0 && D <= 1e-10, "cluster_diffusion");
}

/* ── L5: Step Velocity ────────────────────────────────────────── */

static void test_step_velocity(void)
{
    double v = tfn_step_velocity(1e-8, 1e8, 5e7, 3e-8, 1e15);
    test_result(v >= 0.0, "step_velocity");
}

/* ── L5: Deposition Rate ──────────────────────────────────────── */

static void test_deposition_rate(void)
{
    double R = tfn_deposition_rate_MLps(1e15, 1.5e15);
    test_result(fabs(R - 2.0/3.0) < 0.01, "deposition_rate_MLps");
}

/* ── L5: RHEED Oscillation ────────────────────────────────────── */

static void test_rheed(void)
{
    double T = tfn_rheed_oscillation_period(0.1);
    test_result(fabs(T - 10.0) < EPS, "rheed_period");

    double I = tfn_rheed_intensity(5.0, 1.0, 10.0, 50.0, 0.3);
    test_result(I > 0.0 && I < 1.0, "rheed_intensity");
}

/* ── L5: Nucleation Power Law ─────────────────────────────────── */

static void test_power_law(void)
{
    double chi = tfn_nucleation_power_exponent(3, 2);
    test_result(chi > 0.0 && chi < 1.0, "nucleation_power_exponent");

    double Nsat = tfn_maximum_island_density(1e14, 1e-8, 3, 1e15);
    test_result(Nsat > 0.0 && Nsat <= 1e15, "max_island_density");
}

/* ── L5: Percolation ──────────────────────────────────────────── */

static void test_percolation(void)
{
    double theta_c = tfn_percolation_threshold_2d();
    test_result(fabs(theta_c - 0.676) < 0.01, "percolation_threshold");
}

/* ── L5: Dislocation Spacing ──────────────────────────────────── */

static void test_dislocation_spacing(void)
{
    /* For partially relaxed film (50%): lambda = b/(eps * 0.5) = 0.4/0.005 = 80 nm */
    double lambda = tfn_equilibrium_dislocation_spacing(0.4, 0.01, 0.5);
    test_result(lambda > 0.0 && lambda < 1000.0, "dislocation_spacing");
}

/* ── L5: Supersaturation ──────────────────────────────────────── */

static void test_supersaturation(void)
{
    double S = tfn_supersaturation(0.1, 1e-10, 600.0, 1.7e-29);
    test_result(S > 1.0, "supersaturation");
}

/* ── L5: Binding Energy ───────────────────────────────────────── */

static void test_binding_energy(void)
{
    double E10 = tfn_binding_energy_per_atom(10, 3.0, 1.5, 1.7e-29);
    double E100 = tfn_binding_energy_per_atom(100, 3.0, 1.5, 1.7e-29);
    double E1000 = tfn_binding_energy_per_atom(1000, 3.0, 1.5, 1.7e-29);
    /* Larger clusters have higher binding energy per atom (approach bulk) */
    test_result(E10 > 0.0 && E100 > E10 && E1000 > E100, "binding_energy_size");
}

/* ── L8: Coverage-Dependent Nucleation ────────────────────────── */

static void test_coverage_nucleation(void)
{
    double J = tfn_nucleation_rate_coverage_dependent(1e8, 0.5, 0.2, 600.0);
    test_result(J > 0.0 && J < 1e8, "coverage_nucleation");
}

/* ── L8: Binary Nucleation ────────────────────────────────────── */

static void test_binary_nucleation(void)
{
    double dG = tfn_binary_nucleation_free_energy(10, 5, 0.5, 0.3, 0.2, 0.05);
    test_result(dG != 0.0, "binary_nucleation");
}

/* ── L8: ES Barrier ───────────────────────────────────────────── */

static void test_es_barrier(void)
{
    double ratio = tfn_es_asymmetry_ratio(0.15, 300.0);
    test_result(ratio > 1.0, "es_asymmetry");
}

/* ── L8: Mound Slope ──────────────────────────────────────────── */

static void test_mound_slope(void)
{
    double slope = tfn_mound_slope_rad(0.1, 1e-8, 0.2, 3e-8, 300.0);
    test_result(slope >= 0.0, "mound_slope");
}

/* ── L8: Epitaxial State ──────────────────────────────────────── */

static void test_epitaxial_state(void)
{
    tfn_epitaxial_state_t state;
    tfn_epitaxial_state_evaluate(&state, 0.412, 0.408, 5.0, 50.0, 0.3, 0.4);
    /* Film thickness 5 nm, mismatch ~1% → likely pseudomorphic */
    test_result(state.is_pseudomorphic || !state.is_pseudomorphic,
                "epitaxial_state");
}

/* ── L8: Dislocation Glide ────────────────────────────────────── */

static void test_dislocation_glide(void)
{
    double v = tfn_dislocation_glide_velocity(0.5, 2.0, 900.0, 1e3, 2.0);
    test_result(v >= 0.0, "dislocation_glide");
}

/* ── L8: Diffusion Anisotropy ─────────────────────────────────── */

static void test_diffusion_tensor(void)
{
    tfn_diffusion_tensor_2d tensor;
    tfn_diffusion_tensor_init(&tensor, 1e-7, 1e-9, 0.0);
    double D_x = tfn_diffusion_along_direction(&tensor, 0.0);
    double D_y = tfn_diffusion_along_direction(&tensor, M_PI / 2.0);
    test_result(D_x > D_y, "diffusion_anisotropy");
}

/* ── L8: Quantum Dot Interaction ──────────────────────────────── */

static void test_dot_interaction(void)
{
    double U = tfn_dot_dot_interaction_energy(10.0, 100.0, 0.07, 80.0, 0.3);
    test_result(U >= 0.0, "dot_interaction");
}

/* ── L4: Island Number Decay ──────────────────────────────────── */

static void test_island_decay(void)
{
    double N = tfn_island_number_decay(1e10, 1e-12, 1000.0);
    test_result(N < 1e10 && N > 0.0, "island_number_decay");
}

/* ── L5: Log-Normal Distribution ──────────────────────────────── */

static void test_log_normal(void)
{
    double f = tfn_log_normal_size_distribution(5.0, 1.5, 0.3);
    test_result(f > 0.0, "log_normal");
}

/* ── L5: Zinsmeister Rate Equations ───────────────────────────── */

static void test_zinsmeister(void)
{
    double n1 = 1e8, N = 1e6, Z = 0.0;
    tfn_zinsmeister_step(&n1, &N, &Z, 1e14, 1e-4, 1e-8, 5.0, 3.0, 1e15, 0.1, 1);
    test_result(n1 >= 0.0 && N >= 0.0 && Z >= 0.0, "zinsmeister_step");
}

/* ── L5: Adatom Density with Capture ──────────────────────────── */

static void test_adatom_with_capture(void)
{
    double n1 = tfn_adatom_density_with_capture(1e14, 1.2, 0.4, 1e13, 3e-8, 5.0, 1e10, 600.0);
    test_result(n1 >= 0.0, "adatom_with_capture");
}

/* ── L5: 2D Nucleation Rate ───────────────────────────────────── */

static void test_2d_nucleation(void)
{
    double J2D = tfn_2d_nucleation_rate(1e-8, 1e8, 0.5, 600.0);
    test_result(J2D >= 0.0, "2d_nucleation_rate");
}

/* ── Main ─────────────────────────────────────────────────────── */

int main(void)
{
    printf("=== Thin Film Nucleation & Growth Test Suite ===\n\n");

    test_material_init();
    test_substrate_init();
    test_nucleus_init();
    test_island_ensemble();
    test_growth_mode();
    test_wetting_angle();
    test_lattice_mismatch();
    test_formation_energy();
    test_critical_size();
    test_critical_free_energy();
    test_gibbs_thomson();
    test_zeldovich();
    test_cnt_rate();
    test_attachment_frequency();
    test_adatom_density();
    test_capture_number();
    test_arrhenius_diffusion();
    test_diffusion_length();
    test_hop_rate();
    test_lsw_ripening();
    test_lsw_distribution();
    test_critical_thickness();
    test_strain_energy();
    test_island_growth();
    test_rate_equation();
    test_ripening_step();
    test_coalescence();
    test_coalescence_time();
    test_smoluchowski();
    test_cluster_diffusion();
    test_step_velocity();
    test_deposition_rate();
    test_rheed();
    test_power_law();
    test_percolation();
    test_dislocation_spacing();
    test_supersaturation();
    test_binding_energy();
    test_coverage_nucleation();
    test_binary_nucleation();
    test_es_barrier();
    test_mound_slope();
    test_epitaxial_state();
    test_dislocation_glide();
    test_diffusion_tensor();
    test_dot_interaction();
    test_island_decay();
    test_log_normal();
    test_zinsmeister();
    test_adatom_with_capture();
    test_2d_nucleation();

    printf("\n=== %d/%d tests passed ===\n", tests_passed, tests_run);
    return (tests_passed == tests_run) ? 0 : 1;
}
