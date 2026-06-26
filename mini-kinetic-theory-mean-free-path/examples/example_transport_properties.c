/**
 * @file example_transport_properties.c
 * @brief End-to-End Example: Transport properties of common gases
 *
 * Demonstrates comprehensive transport property computation for
 * N2, O2, Ar, He, and Air at various temperatures.
 *
 * Reference: Bird, Stewart, Lightfoot (2007), Incropera (2007)
 */

#include <stdio.h>
#include <math.h>
#include "kinetic_theory.h"
#include "mean_free_path.h"
#include "transport_coefficients.h"

int main(void)
{
    printf("\n");
    printf("╔══════════════════════════════════════════════════════════════╗\n");
    printf("║  Transport Properties of Common Gases at 1 atm               ║\n");
    printf("║  Chapman-Enskog Theory with Lennard-Jones Parameters         ║\n");
    printf("╚══════════════════════════════════════════════════════════════╝\n\n");

    /* Gas database: name, mass, epsilon/K, sigma, gamma */
    typedef struct {
        const char *name;
        double mass;
        double eps_K;
        double sigma;
        double gamma;
    } GasInfo;

    GasInfo gases[] = {
        {"N2",  KINETIC_M_N2,  91.5,  3.681e-10, 1.400},
        {"O2",  KINETIC_M_O2,  113.0, 3.433e-10, 1.400},
        {"Ar",  KINETIC_M_AR,  122.0, 3.418e-10, 1.667},
        {"He",  KINETIC_M_HE,  10.2,  2.556e-10, 1.667},
        {"H2",  KINETIC_M_H2,  38.0,  2.915e-10, 1.405},
        {"CO2", KINETIC_M_CO2, 190.0, 3.941e-10, 1.289},
    };
    int n_gases = sizeof(gases) / sizeof(gases[0]);

    /* Compute transport properties at 300 K */
    printf("Temperature: 300 K | Pressure: 101325 Pa\n\n");
    printf("%-4s %12s %12s %12s %12s %8s %8s %8s\n",
           "Gas", "η(Pa·s)", "κ(W/mK)", "D(m²/s)", "λ(nm)",
           "Pr", "Sc", "Le");
    printf("---- ------------ ------------ ------------ ------------ -------- -------- --------\n");

    for (int i = 0; i < n_gases; i++) {
        TransportProperties props;
        transport_properties_compute(gases[i].mass, 300.0, 101325.0,
                                     gases[i].eps_K, gases[i].sigma,
                                     gases[i].gamma, &props);

        printf("%-4s %12.4e %12.4e %12.4e %12.1f %8.4f %8.4f %8.4f\n",
               gases[i].name,
               props.viscosity_Pa_s,
               props.thermal_conductivity_W_mK,
               props.self_diffusion_m2_s,
               props.mean_free_path_m * 1e9,
               props.prandtl_number,
               props.schmidt_number,
               props.lewis_number);
    }

    /* Temperature dependence for N2 */
    printf("\n\n");
    printf("╔══════════════════════════════════════════════════════════════╗\n");
    printf("║  Temperature Dependence — N₂ Viscosity & Conductivity       ║\n");
    printf("╚══════════════════════════════════════════════════════════════╝\n\n");

    SutherlandParams sp_n2;
    sutherland_params_init(&sp_n2, "N2");

    printf("  T(K)    η(Pa·s)     κ(W/mK)    λ(nm)     ⟨v⟩(m/s)   ν(GHz)\n");
    printf("  ----    --------    --------    ------    --------   -------\n");

    double temperatures[] = {200.0, 250.0, 300.0, 400.0, 500.0, 800.0, 1000.0};
    for (int i = 0; i < 7; i++) {
        double T = temperatures[i];
        double eta = viscosity_sutherland(T, &sp_n2);
        double k = thermal_conductivity_sutherland(T, sp_n2.k_ref_W_mK,
                                                     sp_n2.T_ref_K, sp_n2.S_K);
        double lambda = mfp_from_pressure(101325.0, T, KINETIC_D_N2);
        double vmean = mean_thermal_speed(KINETIC_M_N2, T);
        double n = number_density(101325.0, T);
        double nu = collision_frequency_per_molecule(n, KINETIC_D_N2, KINETIC_M_N2, T);

        printf("  %6.0f  %10.3e  %10.4f  %8.2f  %8.1f  %8.2f\n",
               T, eta, k, lambda * 1e9, vmean, nu * 1e-9);
    }

    /* Comparison with experimental values */
    printf("\n\nExperimental Comparison (N2, 300K):\n");
    printf("  Property    Calculated    Experimental    Error\n");
    printf("  --------    ----------    ------------    -----\n");

    double eta_calc = viscosity_sutherland(300.0, &sp_n2);
    double eta_exp = 1.781e-5;
    printf("  η (Pa·s)    %.4e      %.4e      %.1f%%\n",
           eta_calc, eta_exp, fabs(eta_calc - eta_exp) / eta_exp * 100.0);

    double k_exp = 0.0259;
    double k_calc = thermal_conductivity_sutherland(300.0, sp_n2.k_ref_W_mK,
                                                      sp_n2.T_ref_K, sp_n2.S_K);
    printf("  κ (W/mK)    %.4f         %.4f         %.1f%%\n",
           k_calc, k_exp, fabs(k_calc - k_exp) / k_exp * 100.0);

    printf("\n");
    return 0;
}
