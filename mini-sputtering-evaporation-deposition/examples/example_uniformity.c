#include "sputtering.h"
#include "evaporation.h"
#include "deposition.h"
#include "film_profile.h"
#include "rate_monitor.h"
#include <stdio.h>
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

int main(void) {
  puts("=== Film Uniformity Engineering ===");
  puts("");
  puts("1. Source comparison:");
  double h=0.3;
  for (int i=0; i<=10; i++) {
    double r=0.3*i/10.0, dp, ds;
    prof_cosine_point_source(r, h, 0, &dp);
    prof_cosine_point_source(r, h, 1, &ds);
    printf("  r/h=%.2f  point=%.4f  area=%.4f\n", r/h, dp, ds);
  }
  puts("");
  puts("2. Step coverage vs AR:");
  double ARs[] = {1.0, 2.0, 3.0, 5.0};
  for (int i=0; i<4; i++) {
    double depth = ARs[i] * 1e-6;
    TrenchCrossSection t = {1e-6, depth, 0, M_PI/2, 0, 0};
    StepCoverage sc;
    prof_ballistic_step_coverage(&t, 0.1, &sc);
    printf("  AR=%.0f  SC=%.4f\n", ARs[i], sc.step_coverage);
  }
  puts("");
  puts("3. QCM monitoring:");
  QCMSensor qcm = qcm_sensor_standard(6e6, 0.01);
  QCMParams qcmp = {6e6, qcm.Z_q, qcm.Z_q, qcm.rho_q, qcm.mu_q, qcm.electrode_area, 0};
  double ma = 2700*100e-9, df;
  dep_qcm_frequency_shift(&qcmp, ma, &df);
  printf("  100nm Al: df=%.0f Hz\n", df);
  puts("");
  puts("4. Process capability:");
  double cpk;
  dep_process_capability(100, 2, 90, 110, &cpk);
  printf("  Cpk=%.3f\n", cpk);
  puts("");
  puts("5. Optical monitoring:");
  OpticalConfig cfg = {500e-9, 0, 1.52, 0, 2.35, 0, 0};
  double dqw, R;
  optical_turning_point(&cfg, 0, &dqw);
  optical_reflectance(&cfg, dqw, &R);
  printf("  TiO2 QWOT=%.1fnm, R_QWOT=%.4f\n", dqw*1e9, R);
  printf("\nNotes: Small area sources better uniformity. PVD SC<25%% for AR>2. Cpk>=1.33 for HVM.\n");
  return 0;
}
