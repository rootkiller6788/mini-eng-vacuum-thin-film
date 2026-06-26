#include "vacuum_leak_types.h"
#include <stdio.h>
#include <math.h>

int main(void) {
  printf("=== Helium Leak Detection Example ===\n\n");
  HeliumDetectorConfig cfg;
  helium_detector_init(&cfg);
  printf("Detector sensitivity: %.2e A/Pa\n", cfg.detector_sensitivity);
  printf("Minimum detectable leak: %.2e Pa.m3/s\n", cfg.minimum_detectable_leak);
  printf("\n--- Spray Mode Test ---\n");
  double signal = 1.0e-10;
  double background = 5.0e-13;
  double leak = helium_leak_rate_spray(&cfg, signal, background);
  printf("Signal: %.2e A, Background: %.2e A\n", signal, background);
  printf("Estimated leak rate: %.2e Pa.m3/s\n", leak);
  if (leak > cfg.minimum_detectable_leak)
    printf("RESULT: LEAK DETECTED\n");
  else
    printf("RESULT: No detectable leak\n");
  printf("\n--- Pressure Rise Test ---\n");
  double V = 0.05;
  double dpdt = 0.01;
  double q_pr = pressure_rise_leak_rate(V, dpdt, 295.0);
  printf("Chamber volume: %.3f m3\n", V);
  printf("Pressure rise rate: %.3f Pa/s\n", dpdt);
  printf("Leak rate: %.2e Pa.m3/s\n", q_pr);
  return 0;
}