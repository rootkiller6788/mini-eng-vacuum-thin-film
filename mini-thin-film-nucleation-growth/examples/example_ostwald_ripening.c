/*
 * example_ostwald_ripening.c — Ostwald Ripening of Island Ensemble
 *
 * L6/L7: Demonstrates the LSW theory of Ostwald ripening for a
 * surface island ensemble. Islands grow/shrink according to the
 * Gibbs-Thomson effect: small islands dissolve while large ones grow.
 *
 * Key results:
 * - ⟨R⟩³ ∝ t (LSW ripening law)
 * - Island density decays as N ∝ t⁻¹
 * - Size distribution approaches universal LSW form
 *
 * This phenomenon is critical for thermal stability of
 * supported catalysts and post-deposition annealing.
 */

#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include "tfn_core.h"
#include "tfn_coalescence.h"

int main(void)
{
    printf("=== Ostwald Ripening of Surface Islands ===\n\n");

    /* ── System: Pt islands on Al₂O₃ ────────────────────────── */
    double T_K = 800.0;
    double gamma = 2.49;       /* Pt surface energy (J/m²) */
    double Omega = 1.51e-29;   /* Pt atomic volume (m³) */
    double n_eq_inf = 1e8;     /* equilibrium adatom density (cm⁻²) */
    double D_s = 1e-12;         /* surface diffusion coeff (cm²/s) */

    printf("System: Pt islands on Al₂O₃ support\n");
    printf("  Temperature: %.0f K\n", T_K);
    printf("  Surface energy: %.2f J/m²\n", gamma);
    printf("  Atomic volume: %.2e m³\n\n", Omega);

    /* ── LSW ripening rate constant ──────────────────────────── */
    double K_lsw = tfn_lsw_ripening_rate_constant(gamma, Omega, D_s, n_eq_inf, T_K);
    printf("LSW ripening rate constant: K = %.4e nm³/s\n\n", K_lsw);

    /* ── Create initial island ensemble ──────────────────────── */
    int n_initial = 30;
    tfn_island_ensemble_t ens;
    tfn_island_ensemble_init(&ens, n_initial);

    /* Log-normal initial distribution */
    double R_mean_initial = 3.0; /* nm */
    double sigma_R = 0.3;

    printf("Initial island ensemble (%d islands):\n", n_initial);
    for (int i = 0; i < n_initial; i++) {
        /* Generate from log-normal distribution */
        double u = ((double)(i + 1)) / (double)(n_initial + 1);
        /* Quantile-based pseudo log-normal */
        double R = R_mean_initial * exp(sigma_R * (u - 0.5) * 3.0);
        if (R < 0.5) R = 0.5;
        if (R > 20.0) R = 20.0;

        tfn_island_t isl;
        tfn_island_init(&isl, i, R, 0.3);
        isl.center_x_nm = (double)(i % 5) * 20.0;
        isl.center_y_nm = (double)(i / 5) * 20.0;
        isl.n_atoms_island = (int)(M_PI * R * R * 0.3 / (Omega * 1e21));
        tfn_island_ensemble_add(&ens, &isl);
    }

    tfn_island_ensemble_compute_stats(&ens);
    printf("  Mean radius: %.2f nm\n", ens.mean_radius_nm);
    printf("  Island density: %.2e cm⁻²\n", ens.island_density_cm2);
    printf("  Coverage: %.4f\n\n", ens.total_coverage);

    /* ── Time evolution ──────────────────────────────────────── */
    printf("=== Ripening Evolution ===\n");
    printf("%-10s %-14s %-14s %-12s %s\n",
           "t(h)", "<R>(nm)", "N(cm⁻²)", "θ", "R_c(nm)");

    double dt_s = 100.0;  /* 100 seconds per step */
    double total_time_s = 3600.0; /* 1 hour */
    int n_steps = (int)(total_time_s / dt_s);

    for (int step = 0; step <= n_steps; step += n_steps / 10) {
        double t_s = (double)step * dt_s;
        double t_h = t_s / 3600.0;

        tfn_island_ensemble_compute_stats(&ens);
        double R_c = tfn_critical_radius_ripening(&ens);

        printf("%-10.2f %-14.2f %-14.2e %-12.4f %.2f\n",
               t_h, ens.mean_radius_nm, ens.island_density_cm2,
               ens.total_coverage, R_c);

        /* Evolve */
        if (step < n_steps) {
            tfn_ripening_step(&ens, K_lsw, dt_s);
            /* Remove zero-radius islands */
            for (int i = 0; i < ens.n_islands; i++) {
                if (ens.islands[i].radius_nm <= 0.05) {
                    /* Compact by moving last island here */
                    if (i < ens.n_islands - 1) {
                        ens.islands[i] = ens.islands[ens.n_islands - 1];
                    }
                    ens.n_islands--;
                    i--;
                }
            }
        }
    }

    /* ── LSW theoretical comparison ──────────────────────────── */
    printf("\n=== LSW Theory Comparison ===\n");
    printf("Theoretical R(t) from LSW:\n");
    double R0 = R_mean_initial;
    for (int i = 0; i <= 5; i++) {
        double t_h = (double)i * 0.2;
        double R_lsw = tfn_lsw_mean_radius(R0, K_lsw, t_h * 3600.0, 0.0);
        printf("  t = %.1f h: R_LSW = %.2f nm\n", t_h, R_lsw);
    }

    /* ── Size distribution ───────────────────────────────────── */
    printf("\n=== LSW Asymptotic Size Distribution ===\n");
    printf("  ρ = R/<R>    f(ρ)\n");
    for (int i = 0; i <= 15; i++) {
        double rho = (double)i * 0.1;
        double f = tfn_lsw_size_distribution(rho);
        printf("  %.2f         %.4f\n", rho, f);
    }

    /* ── Gibbs-Thomson demonstration ──────────────────────────── */
    printf("\n=== Gibbs-Thomson Effect ===\n");
    printf("Equilibrium adatom concentration vs island radius:\n");
    printf("%-6s %-16s\n", "R(nm)", "n_eq/n_eq(∞)");

    for (int i = 0; i < 10; i++) {
        double R = 1.0 + (double)i;
        double ratio = tfn_gibbs_thomson_density_3d(1.0, gamma, Omega, R, T_K);
        printf("%-6.0f %-16.4f\n", R, ratio);
    }

    /* ── Percolation ─────────────────────────────────────────── */
    printf("\n=== Percolation Status ===\n");
    int percolated = tfn_check_percolation(&ens);
    printf("Current coverage: %.4f\n", ens.total_coverage);
    printf("Percolation threshold: %.3f\n", tfn_percolation_threshold_2d());
    printf("Is percolated: %s\n", percolated ? "YES" : "NO");

    tfn_island_ensemble_free(&ens);
    return 0;
}
