#include "vacuum_leak_types.h"
#include <stdio.h>
#include <math.h>

int main(void) {
  printf("=== Vacuum Chamber Design Example ===\n\n");
  printf("--- Chamber Specification ---\n");
  VacuumChamber ch;
  vacuum_chamber_init(&ch, "CH-001", 0.15);
  printf("Chamber ID: %s\n", ch.chamber_id);
  printf("Volume: %.3f m3\n", ch.volume);
  printf("\n--- Pumpdown Analysis ---\n");
  PumpdownCurve pc;
  pumpdown_curve_init(&pc, 0.15, 101325.0, 0.05, 0.1);
  printf("Effective pumping speed: %.4f m3/s\n", pc.effective_speed);
  printf("Time constant: %.1f s\n", pc.time_constant);
  double t_hv = pumpdown_time_to_pressure(&pc, 1.0e-3);
  printf("Time to 1e-3 Pa: %.1f s (%.1f min)\n", t_hv, t_hv/60.0);
  printf("\n--- Pressure Profile ---\n");
  for (int i = 0; i <= 10; i++) {
    double t = i * pc.time_constant;
    double p = pumpdown_pressure_at_time(&pc, t);
    printf("  t=%.0fs: P=%.2e Pa\n", t, p);
  }
  printf("\n--- Gas Load Budget ---\n");
  VacuumMaterial ss;
  vacuum_material_init(&ss, "Stainless Steel 304L");
  ss.outgassing_rate_after_1h = 1.0e-9;
  double q_out = chamber_outgassing_load(&ch, &ss);
  printf("Outgassing load: %.2e Pa.m3/s\n", q_out);
  double q_leak = 1.0e-8;
  double q_total = total_gas_load(q_leak, q_out, 0.0, 0.0);
  double p_ult = ultimate_pressure(q_total, pc.effective_speed);
  printf("Ultimate pressure: %.2e Pa (%.2e Torr)\n", p_ult, pa_to_torr(p_ult));
  VacuumLevel vl = vacuum_level_from_pressure(p_ult);
  printf("Vacuum level achieved: %s\n", vacuum_level_name(vl));
  return 0;
}