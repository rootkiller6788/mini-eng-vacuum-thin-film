/*
 * example_island_growth.c — Island Growth and Coalescence Simulation
 *
 * L6/L7: Simulates island nucleation, growth, and coalescence during
 * thin film deposition. Demonstrates island density saturation,
 * coverage evolution, and the transition from nucleation to growth regime.
 *
 * Based on the standard rate equation model (Venables 1984),
 * this example shows how growth parameters (T, R, E_diff, E_des)
 * determine the final film morphology.
 */

#include <stdio.h>
#include <math.h>
#include "tfn_core.h"
#include "tfn_nucleation.h"
#include "tfn_growth.h"
#include "tfn_coalescence.h"
#include "tfn_surface_diff.h"

int main(void)
{
    printf("=== Island Growth During Thin Film Deposition ===\n\n");

    /* ── System parameters ──────────────────────────────────── */
    double T_K = 500.0;
    double R_MLps = 0.01;      /* deposition rate: 0.01 ML/s */
    double E_diff = 0.5;       /* diffusion barrier (eV) */
    double E_des = 1.2;        /* desorption barrier (eV) */
    double nu0 = 1e13;         /* attempt frequency */
    double a_cm = 3e-8;        /* hop distance */
    double N0 = 1.5e15;        /* site density (cm⁻²) */
    double R_cm2s1 = R_MLps * N0; /* flux in atoms/(cm²·s) */

    printf("Deposition parameters:\n");
    printf("  Temperature:     %.0f K\n", T_K);
    printf("  Deposition rate: %.3f ML/s (%.2e atoms/(cm²·s))\n", R_MLps, R_cm2s1);
    printf("  Diffusion barrier: %.2f eV\n", E_diff);
    printf("  Desorption barrier: %.2f eV\n\n", E_des);

    /* ── Diffusion and adatom properties ────────────────────── */
    double D_cm2ps = tfn_arrhenius_D(
        tfn_diffusion_prefactor(nu0, a_cm, 2), E_diff, T_K);
    double tau_des = tfn_adatom_lifetime_desorption(E_des, nu0, T_K);
    double lambda_diff = tfn_diffusion_length_from_time(D_cm2ps, tau_des);

    printf("Surface kinetics:\n");
    printf("  Diffusion coefficient: %.2e cm²/s\n", D_cm2ps);
    printf("  Adatom lifetime:      %.2e s\n", tau_des);
    printf("  Diffusion length:     %.2e cm (%.1f nm)\n\n",
           lambda_diff, lambda_diff * 1e7);

    /* ── Nucleation barrier ─────────────────────────────────── */
    double gamma_edge = 0.3;   /* edge energy (eV/perimeter unit) */
    double Omega = 1.7e-29;    /* atomic volume (m³) */
    double S = tfn_supersaturation(R_MLps, 1e-15, T_K, Omega);
    double i_star_d = tfn_critical_nucleus_size(gamma_edge, S, T_K, Omega);
    int i_star = (int)ceil(i_star_d);
    if (i_star < 1) i_star = 1;
    if (i_star > 20) i_star = 20;
    double G_star = tfn_critical_free_energy(gamma_edge, S, T_K, Omega);

    printf("Nucleation parameters:\n");
    printf("  Supersaturation:   %.2e\n", S);
    printf("  Critical size i*:  %d atoms\n", i_star);
    printf("  Barrier ΔG*:      %.3f eV\n\n", G_star);

    /* ── Time-stepping simulation ───────────────────────────── */
    int n_steps = 50;
    double dt = 0.1; /* seconds per step */
    double n1 = 0.0;
    double N_isl = 0.0;
    double theta = 0.0;
    double sigma_capture = 5.0;

    printf("Time-stepping (Zinsmeister rate equations):\n");
    printf("%-8s %-14s %-14s %-12s\n", "t(s)", "n1(cm^-2)", "N(cm^-2)", "coverage");

    for (int step = 0; step <= n_steps; step++) {
        double t = (double)step * dt;

        if (step > 0) {
            tfn_zinsmeister_step(&n1, &N_isl, &theta,
                                  R_cm2s1, tau_des, D_cm2ps,
                                  sigma_capture, sigma_capture,
                                  N0, dt, i_star);
        }

        if (step % 10 == 0 || step == n_steps) {
            printf("%-8.1f %-14.3e %-14.3e %-12.4f\n",
                   t, n1, N_isl, theta);
        }
    }

    /* ── Saturation island density ──────────────────────────── */
    double N_sat = tfn_maximum_island_density(R_cm2s1, D_cm2ps, i_star, N0);
    printf("\nPredicted saturation island density: %.2e cm⁻²\n", N_sat);
    printf("Simulated island density at t=%.1fs: %.2e cm⁻²\n",
           n_steps * dt, N_isl);

    /* ── Island spacing ─────────────────────────────────────── */
    double L_nm = 1.0 / sqrt(N_isl * 1e-14); /* convert cm⁻² to nm⁻² */
    printf("Average island spacing: %.0f nm\n", L_nm);

    /* ── Growth mode classification ─────────────────────────── */
    tfn_growth_mode_t mode = tfn_determine_growth_mode(1.5, 1.8, 0.3, 0.0);
    printf("\nGrowth mode: %s\n", tfn_growth_mode_name(mode));

    return 0;
}
