#include "sputtering.h"
#include "deposition.h"
#include <stdio.h>
#include <math.h>

int main(void) {
  puts("=== Sputtering Yield vs Ion Energy ===");
  printf("Material  E(eV)    Yield(at/ion)  E_th(eV)  Gamma\n");
  SputterMaterial mats[] = {sput_material_Al(), sput_material_Cu(), sput_material_Ti(), sput_material_W()};
  const char* names[] = {"Al","Cu","Ti","W"};
  double Es[] = {200,500,1000,2000};
  for (int m=0; m<4; m++) {
    double Eth, gam;
    sput_threshold_energy(&mats[m], &Eth);
    sput_energy_transfer_factor(mats[m].M1, mats[m].M2, &gam);
    for (int e=0; e<4; e++) {
      if (Es[e] < Eth) continue;
      SputterYield y;
      sput_sigmund_yield(&mats[m], Es[e], 0.0, &y);
      printf("%-8s  %6.0f   %10.4f           %6.1f    %5.3f\n", names[m], Es[e], y.Y_total, Eth, gam);
    }
  }
  puts("");
  puts("Engineering: W lowest yield (Us=8.9eV), Al/Cu good for metallization.");
  return 0;
}
