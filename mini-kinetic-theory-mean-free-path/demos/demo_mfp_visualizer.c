#include <stdio.h>
#include <math.h>
#include "kinetic_theory.h"
#include "mean_free_path.h"

int main(void) {
    printf("MFP vs. Pressure for Common Deposition Gases (T=300K)\n");
    printf("======================================================\n\n");
    printf("%-14s %-12s %-12s %-12s\n", "Pressure(Pa)", "N2_MFP(m)", "Ar_MFP(m)", "He_MFP(m)");
    printf("%-14s %-12s %-12s %-12s\n", "-----------", "---------", "---------", "---------");
    double pressures[] = {1e5, 1e4, 1e3, 100, 10, 1, 0.1, 0.01, 0.001, 1e-4, 1e-5, 1e-6};
    for (int i = 0; i < 12; i++) {
        double p = pressures[i];
        printf("%-14.1e %-12.4e %-12.4e %-12.4e\n",
               p,
               mfp_from_pressure(p, 300.0, KINETIC_D_N2),
               mfp_from_pressure(p, 300.0, KINETIC_D_AR),
               mfp_from_pressure(p, 300.0, KINETIC_D_HE));
    }
    printf("\nKey insight: At 0.1 Pa, MFP(Ar) ~ 0.6 m — typical sputter throw distance.\n");
    printf("For high-quality PVD with <1%% gas scattering, need p < 1e-3 Pa.\n\n");
    return 0;
}
