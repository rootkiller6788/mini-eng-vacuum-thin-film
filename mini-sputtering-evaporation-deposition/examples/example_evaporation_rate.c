#include "evaporation.h"
#include "deposition.h"
#include "film_profile.h"
#include <stdio.h>
#include <math.h>

int main(void) {
  puts("=== Thermal Evaporation Process ===");
  Evaporant mats[] = {evap_material_Al(), evap_material_Cu(), evap_material_Au()};
  double T_ops[] = {1400, 1600, 1700};
  printf("Material  T(K)     P_vap(Pa)  Rate(A/s)\n");
  for (int i=0; i<3; i++) {
    double P, fm, fmo;
    evap_vapor_pressure_antoine(&mats[i], T_ops[i], &P);
    evap_hertz_knudsen_flux(&mats[i], T_ops[i], 0.0, 1.0, &fm, &fmo);
    double R = fm / mats[i].density;
    double RA; dep_rate_convert(R, &RA, NULL, NULL);
    printf("%-8s  %6.0f   %.2e     %6.1f\n", mats[i].name, T_ops[i], P, RA);
  }
  puts("");
  puts("Thickness profile (point source, h=0.3m):");
  double h=0.3;
  for (int i=0; i<=10; i++) {
    double r=0.05*i/10.0, ratio;
    prof_cosine_point_source(r, h, 0, &ratio);
    printf("  r=%4.1fmm  d/d0=%.4f\n", r*1000, ratio);
  }
  printf("\nEngineering: Al at 1400K gives ~10-100 A/s. MFP > 7cm at 1e-3 Pa.\n");
  return 0;
}
