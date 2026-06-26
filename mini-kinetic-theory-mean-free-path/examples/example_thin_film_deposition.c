/**
 * @file example_thin_film_deposition.c
 * @brief End-to-End Example: Thin Film Deposition Kinetics
 *
 * Models PVD processes:
 *   - Sputtering deposition rate (Sigmund yield model)
 *   - Evaporation source design (Knudsen cell)
 *   - Film thickness uniformity vs. source-substrate geometry
 *   - Step coverage for trench structures
 *   - Process pressure requirements
 *
 * References:
 *   - Ohring (2002) Materials Science of Thin Films
 *   - Rossnagel (1998) Directional sputtering
 *   - Smith (1995) Thin-Film Deposition
 */

#include <stdio.h>
#include <math.h>
#include "kinetic_theory.h"
#include "mean_free_path.h"
#include "molecular_flux.h"
#include "vacuum_regimes.h"
#include "thin_film_kinetics.h"

int main(void)
{
    printf("\n");
    printf("╔══════════════════════════════════════════════════════════════╗\n");
    printf("║  Thin Film Deposition Kinetics — Engineering Analysis        ║\n");
    printf("╚══════════════════════════════════════════════════════════════╝\n\n");

    /* =====================================================================
     * Section 1: Sputtering Deposition Rate
     * ===================================================================== */
    printf("┌─ Section 1: DC Magnetron Sputtering of Cu ──────────────────┐\n");

    double Y = sputtering_yield_sigmund(500.0, 2.5, 600.0);
    printf("│  Ar⁺ at 500 eV on Cu: Y = %.2f atoms/ion                  │\n", Y);

    double rate = sputter_deposition_rate(Y, 1.0, 0.005,     /* I=1A, target=50cm² */
                                           1.06e-25,          /* Cu mass */
                                           8960.0,            /* Cu density kg/m³ */
                                           0.02);             /* substrate 200cm² */
    printf("│  Deposition rate: %.2f nm/s = %.1f nm/min                │\n",
           rate, rate * 60.0);

    /* =====================================================================
     * Section 2: Evaporation Source Design
     * ===================================================================== */
    printf("├─ Section 2: Al Thermal Evaporation ─────────────────────────┤\n");

    /* Al vapor pressure ~1 Pa at ~1500 K (Antoine A=9.5, B=16000, C=0 approx) */
    double p_eq_al = 1.0; /* Pa at source temp */
    double J_al = hertz_knudsen_flux(p_eq_al, KINETIC_AMU * 27.0, 1500.0);
    printf("│  Al flux at source: %.2e atoms/(cm²·s)                    │\n", J_al * 1e-4);

    double beam_flux = knudsen_cell_beam_flux(1.0e-4, 0.3, p_eq_al,
                                                KINETIC_AMU * 27.0, 1500.0);
    double evap_rate = beam_flux * 27.0 * KINETIC_AMU / 2700.0 * 1e9;
    printf("│  Beam flux at 0.3 m: %.2e atoms/(cm²·s)                   │\n",
           beam_flux * 1e-4);
    printf("│  Estimated dep rate: %.2f nm/s                            │\n", evap_rate);

    /* =====================================================================
     * Section 3: Deposition Uniformity
     * ===================================================================== */
    printf("├─ Section 3: Film Thickness Uniformity ──────────────────────┤\n");

    double heights[] = {0.15, 0.20, 0.30, 0.50};
    double r_sub = 0.05; /* 100 mm wafer, r=50mm */
    printf("│  Substrate radius: %.0f mm                                 │\n", r_sub * 1000.0);
    printf("│  Height(m)  Uniformity  Edge/Center  Comment                │\n");
    printf("│  ---------  ----------  -----------  ---------------------  │\n");

    for (int i = 0; i < 4; i++) {
        double h = heights[i];
        double U = deposition_uniformity(h, r_sub, 1.0);
        const char *comment;
        if (U > 0.95) comment = "Excellent uniformity";
        else if (U > 0.85) comment = "Good uniformity";
        else if (U > 0.70) comment = "Acceptable";
        else comment = "Needs correction mask";

        printf("│  %9.2f  %10.4f  %11.4f  %-21s  │\n",
               h, U, sqrt(U), comment);
    }

    double h_req = required_source_height(0.95, r_sub, 1.0);
    printf("│  Required height for 95%% uniformity: %.3f m                │\n", h_req);

    /* =====================================================================
     * Section 4: Step Coverage
     * ===================================================================== */
    printf("├─ Section 4: Trench Step Coverage — PVD ─────────────────────┤\n");

    printf("│  Trench geometry: width=0.5μm, AR=2:1, depth=1.0μm         │\n");
    printf("│  Pressure(Pa)  MFP(μm)  Kn=λ/w  StepCov  BottomCov  Regime │\n");
    printf("│  ------------  -------  ------  -------  ---------  ------  │\n");

    double p_trench[] = {10.0, 1.0, 0.1, 0.01};
    for (int i = 0; i < 4; i++) {
        double lam = mfp_from_pressure(p_trench[i], 300.0, KINETIC_D_AR);
        double kn = knudsen_number(lam, 0.5e-6);
        double sc = step_coverage_estimate(2.0, kn);
        double bc = bottom_coverage_pvd(2.0, kn, 4.0);
        int reg = deposition_regime_classify(0.5e-6, lam);

        printf("│  %12.4f  %7.2f  %6.2f  %7.4f  %9.4f  %-6s  │\n",
               p_trench[i], lam * 1e6, kn, sc, bc, deposition_regime_name(reg));
    }

    /* =====================================================================
     * Section 5: Process Pressure Recommendation
     * ===================================================================== */
    printf("├─ Section 5: Pressure for High-Quality Film ─────────────────┤\n");

    double throw = 0.3; /* 300 mm source-substrate */
    double p_rec = process_pressure_recommendation(throw, 5.0, 300.0, KINETIC_D_AR);
    printf("│  For throw=%.1f m, safety factor=5×:                       │\n", throw);
    printf("│  Recommended: p < %.3e Pa  (%.3e Torr)                    │\n",
           p_rec, pa_to_torr(p_rec));

    double frac_arrive = arrival_fraction(throw - 0.1, mfp_from_pressure(p_rec, 300.0, KINETIC_D_AR));
    printf("│  At this pressure: %.1f%% molecules arrive unscattered      │\n",
           frac_arrive * 100.0);

    /* =====================================================================
     * Section 6: Multi-Source Deposition Profile
     * ===================================================================== */
    printf("├─ Section 6: Multi-Source Co-Deposition ─────────────────────┤\n");

    double sx[] = {-0.1, 0.1};   /* two sources 20cm apart */
    double sy[] = {0.0, 0.0};
    double sz[] = {0.3, 0.3};
    double sr[] = {1.0, 0.8};    /* relative rates */

    double thickness_center = multi_source_thickness(sx, sy, sz, sr, 2,
                                                      0.0, 0.0, 1000.0, 1.0);
    double thickness_edge = multi_source_thickness(sx, sy, sz, sr, 2,
                                                    0.05, 0.0, 1000.0, 1.0);

    printf("│  Dual-source, 20cm apart, h=0.3m:                          │\n");
    printf("│  Center thickness: %.4f (arb. units)                       │\n",
           thickness_center);
    printf("│  Edge (r=5cm):     %.4f (arb. units)                       │\n",
           thickness_edge);
    printf("│  Uniformity U = %.4f                                       │\n",
           thickness_edge / thickness_center);

    printf("└─────────────────────────────────────────────────────────────┘\n");

    /* =====================================================================
     * Section 7: Substrate Heating
     * ===================================================================== */
    printf("\n┌─ Section 7: Substrate Heating from Condensation ────────────┐\n");

    double heat_flux = condensation_heat_flux(rate, 8960.0, 1.06e-25,
                                               3.5e6);  /* ΔH ~3.5 MJ/kg for Cu */
    double dT = substrate_temperature_rise(heat_flux, 0.3, 300.0);

    printf("│  Cu deposition at %.2f nm/s:                               │\n", rate);
    printf("│  Condensation heat flux: %.1f W/m²                         │\n", heat_flux);
    printf("│  Substrate ΔT (radiative): %.1f K                          │\n", dT);
    printf("│  Note: Additional heating from plasma in sputtering        │\n");
    printf("└─────────────────────────────────────────────────────────────┘\n\n");

    return 0;
}
