/*
 * example_nucleation_rate.c — Nucleation Rate as Function of Temperature
 *                              and Deposition Rate
 *
 * L6/L7: Measures the nucleation rate J(T, R) and demonstrates:
 * - Arrhenius behavior: ln(J) vs 1/T
 * - Power-law scaling: ln(J) vs ln(R) → extract i*
 * - Transition from atomistic to CNT regime
 *
 * This is the primary experimental method for determining
 * critical nucleus size in thin film growth.
 */

#include <stdio.h>
#include <math.h>
#include "tfn_core.h"
#include "tfn_nucleation.h"
#include "tfn_surface_diff.h"
#include "tfn_growth.h"

int main(void)
{
    printf("=== Nucleation Rate Analysis ===\n\n");

    /* ── Material: Au on NaCl(001) ──────────────────────────── */
    double E_a = 0.52;         /* Au adsorption energy on NaCl (eV) */
    double E_diff = 0.15;      /* Au surface diffusion barrier (eV) */
    double E_i3 = 1.2;         /* trimer binding energy (eV) */
    double nu0 = 1e13;         /* attempt frequency */
    double a_cm = 3e-8;        /* hop distance */
    double N0 = 1.0e15;        /* site density (cm⁻²) */
    double Omega = 1.7e-29;    /* atomic volume (m³) */

    printf("System: Au on NaCl(001)\n");
    printf("  E_ads = %.2f eV, E_diff = %.2f eV\n", E_a, E_diff);
    printf("  Critical nucleus: i* = 3 (trimer)\n\n");

    /* ── Temperature sweep ──────────────────────────────────── */
    printf("=== Temperature Dependence (R = 0.01 ML/s) ===\n");
    printf("%-10s %-10s %-18s %-18s\n", "T(K)", "1000/T", "J_CNT(cm⁻²s⁻¹)", "J_Walton(cm⁻²s⁻¹)");

    double R_fixed = 0.01; /* ML/s */
    double R_flux = R_fixed * N0;

    for (int Ti = 0; Ti < 10; Ti++) {
        double T_K = 300.0 + (double)Ti * 50.0;
        double invT = 1000.0 / T_K;

        /* CNT approach */
        double S = tfn_supersaturation(R_fixed, 1e-20, T_K, Omega);
        double gamma_edge = 0.25;
        double G_star = tfn_critical_free_energy(gamma_edge, S, T_K, Omega);
        double i_star_d = tfn_critical_nucleus_size(gamma_edge, S, T_K, Omega);
        double Z = tfn_zeldovich_factor(G_star, T_K, i_star_d);
        double D = tfn_arrhenius_D(
            tfn_diffusion_prefactor(nu0, a_cm, 2), E_diff, T_K);
        double n1 = tfn_steady_adatom_density(R_flux, E_a, nu0, T_K);
        double omega_star = (i_star_d > 0.0)
            ? tfn_attachment_frequency(i_star_d * a_cm, D, n1, a_cm) : 0.0;
        double J_cnt = tfn_cnt_nucleation_rate(omega_star, Z, N0, G_star, T_K);

        /* Walton atomistic approach */
        double J_walton = tfn_atomistic_nucleation_rate(
            R_flux, nu0, N0, 3, E_a, E_i3, T_K);

        printf("%-10.0f %-10.3f %-18.3e %-18.3e\n",
               T_K, invT, J_cnt, J_walton);
    }

    /* ── Rate dependence ────────────────────────────────────── */
    printf("\n=== Deposition Rate Dependence (T = 500 K) ===\n");
    printf("%-15s %-18s %-12s\n",
           "R (ML/s)", "N_sat (cm⁻²)", "chi_eff");

    double T_fixed = 500.0;
    double rates[] = {0.001, 0.003, 0.01, 0.03, 0.1, 0.3, 1.0};

    for (int ri = 0; ri < 7; ri++) {
        double R_ml = rates[ri];
        double D_T = tfn_arrhenius_D(
            tfn_diffusion_prefactor(nu0, a_cm, 2), E_diff, T_fixed);
        double N_sat = tfn_maximum_island_density(R_ml * N0, D_T, 3, N0);
        double chi = tfn_nucleation_power_exponent(3, 2);

        printf("%-15.3f %-18.3e %-12.3f\n", R_ml, N_sat, chi);
    }

    /* ── Extract i* from power law ──────────────────────────── */
    printf("\n=== Critical Size Extraction ===\n");
    printf("Power-law exponent χ = i*/(i*+2.5)\n");
    for (int i = 1; i <= 10; i++) {
        double chi = tfn_nucleation_power_exponent(i, 2);
        double extracted = chi * ((double)i + 2.5);
        printf("  i*=%2d: χ=%.4f  (extracted i*=%.2f)\n",
               i, chi, extracted);
    }

    /* ── Nucleation regime map ──────────────────────────────── */
    printf("\n=== Growth Regime Parameter φ = D/(R·a²) ===\n");
    printf("%-10s %-12s %-20s %s\n", "T(K)", "R(ML/s)", "φ", "Regime");

    for (int Ti = 0; Ti < 7; Ti++) {
        double T = 350.0 + (double)Ti * 50.0;
        for (int ri = 0; ri < 5; ri++) {
            double R = 0.001 * pow(10.0, (double)ri * 0.5);
            double D_T = tfn_arrhenius_D(
                tfn_diffusion_prefactor(nu0, a_cm, 2), E_diff, T);
            double phi = tfn_growth_regime_parameter(D_T, R, a_cm);
            const char *regime = (phi > 1e4) ? "step-flow" :
                                 (phi > 1.0) ? "layer-by-layer" :
                                 (phi > 1e-4) ? "nucleation" : "kinetic roughening";
            printf("%-10.0f %-12.4f %-20.2e %s\n", T, R, phi, regime);
        }
    }

    return 0;
}
