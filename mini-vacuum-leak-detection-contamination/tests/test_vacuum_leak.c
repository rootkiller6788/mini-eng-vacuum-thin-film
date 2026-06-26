#include "vacuum_leak_types.h"
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <string.h>

int main(void) {
  printf("=== mini-vacuum-leak-detection-contamination tests ===\n");

  /* L1: Name functions */
  printf("L1: Name functions...\n");
  assert(strcmp(leak_mechanism_name(LEAK_REAL_APERTURE), "Real Aperture") == 0);
  assert(strcmp(flow_regime_name(FLOW_MOLECULAR), "Molecular") == 0);
  assert(strcmp(vacuum_level_name(VACUUM_ULTRA_HIGH), "Ultra-High Vacuum") == 0);
  assert(strcmp(contamination_type_name(CONTAM_PARTICULATE), "Particulate") == 0);

  /* L1: Vacuum level from pressure */
  printf("L1: Vacuum level classification...\n");
  assert(vacuum_level_from_pressure(500.0) == VACUUM_ROUGH);
  assert(vacuum_level_from_pressure(0.1) == VACUUM_HIGH);
  assert(vacuum_level_from_pressure(1e-5) == VACUUM_HIGH);
  assert(vacuum_level_from_pressure(1e-9) == VACUUM_ULTRA_HIGH);

  /* L3: Unit conversions */
  printf("L3: Unit conversions...\n");
  assert(fabs(torr_l_s_to_pa_m3_s(1.0) - 0.133322) < 0.001);
  assert(fabs(pa_to_torr(133.322) - 1.0) < 0.01);
  assert(fabs(torr_to_pa(1.0) - 133.322) < 1.0);

  /* L1: Leak spec */
  printf("L1: Leak specification...\n");
  LeakSpecification leak;
  leak_spec_init(&leak, LEAK_REAL_APERTURE, LEAK_GEOM_PINHOLE);
  assert(leak.mechanism == LEAK_REAL_APERTURE);
  leak_spec_set_rate(&leak, 1e-6);
  assert(fabs(leak.leak_rate_torr_l_s - 1e-6) < 1e-12);

  /* L4: Knudsen number */
  printf("L4: Knudsen number...\n");
  double Kn = knudsen_number(0.066, 0.001);
  assert(Kn == 66.0);
  assert(determine_flow_regime(0.005) == FLOW_VISCOUS_CONTINUUM);
  assert(determine_flow_regime(0.05) == FLOW_VISCOUS_SLIP);
  assert(determine_flow_regime(1.0) == FLOW_TRANSITIONAL);
  assert(determine_flow_regime(100.0) == FLOW_MOLECULAR);

  /* L4: Conductance */
  printf("L4: Conductance calculations...\n");
  double Cm = conductance_molecular_tube(0.01, 0.1, 293.0, 0.028);
  assert(Cm > 0.0);
  double Cv = conductance_viscous_tube(0.01, 0.1, 100.0, 1.8e-5);
  assert(Cv > 0.0);
  double Cs = conductance_series(0.1, 0.2);
  assert(fabs(1.0/Cs - (1.0/0.1 + 1.0/0.2)) < 1e-6);

  /* L4: Pumpdown */
  printf("L4: Pumpdown curve...\n");
  PumpdownCurve pc;
  pumpdown_curve_init(&pc, 0.1, 101325.0, 0.01, 0.02);
  double p10 = pumpdown_pressure_at_time(&pc, 10.0);
  assert(p10 < 101325.0 && p10 > 0.0);

  /* L5: Helium leak detection */
  printf("L5: Helium leak detection...\n");
  HeliumDetectorConfig he_cfg;
  helium_detector_init(&he_cfg);
  double mdl = helium_min_detectable_leak(&he_cfg);
  assert(mdl > 0.0);

  /* L5: Pressure rise test */
  printf("L5: Pressure rise test...\n");
  double q_pr = pressure_rise_leak_rate(0.1, 0.001, 293.0);
  assert(q_pr > 0.0);

  /* L5: RGA */
  printf("L5: RGA operations...\n");
  RGAConfig rga;
  rga_config_init(&rga);
  double mz = rga_mass_to_charge_ratio(28.0, 1);
  assert(fabs(mz - 28.0) < 0.01);

  /* L5: TDS */
  printf("L5: TDS analysis...\n");
  double rate = tds_desorption_rate_polanyi_wagner(500.0, 1.5, 1e13, 1.0);
  assert(rate > 0.0);

  /* L7: Semiconductor fab */
  printf("L7: Semiconductor fab spec...\n");
  SemiconductorFabSpec fab;
  semiconductor_fab_spec_init(&fab, 5);
  assert(fab.technology_node_nm == 5);
  double yl = fab_yield_loss_from_leak(&fab, 1e-10);
  assert(yl >= 0.0 && yl <= 1.0);

  /* L7: Space simulation */
  printf("L7: Space simulation...\n");
  SpaceSimSpec ss;
  space_sim_spec_init(&ss, "NASA JSC");
  assert(strcmp(ss.facility_name, "NASA JSC") == 0);

  /* L8: Bayesian leak localization */
  printf("L8: Bayesian leak localization...\n");
  BayesianLeakLocalizer bl;
  bayesian_leak_localizer_init(&bl, 5);
  assert(bl.num_possible_locations == 5);
  size_t best = bayesian_most_likely_location(&bl);
  assert(best < 5);

  /* L8: Monte Carlo */
  printf("L8: Monte Carlo vacuum simulation...\n");
  MonteCarloVacuum mc;
  monte_carlo_vacuum_init(&mc, 1000, 0.001, 300.0);
  assert(mc.num_particles == 1000);
  for (int i = 0; i < 10; i++) monte_carlo_step(&mc);
  double p_est = monte_carlo_pressure_estimate(&mc);
  assert(p_est >= 0.0);
  monte_carlo_vacuum_free(&mc);

  /* Gas species database */
  printf("L1: Gas species database...\n");
  assert(gas_species_count() == 8);
  const GasSpecies *n2 = get_gas_species_by_id(1);
  assert(n2 && strcmp(n2->formula, "N2") == 0);
  const GasSpecies *he = get_gas_species_by_formula("He");
  assert(he && he->species_id == 2);

  /* Cleanroom classification */
  printf("L3: ISO 14644 cleanroom...\n");
  CleanroomClass cr;
  cleanroom_class_init(&cr, 5);
  assert(cr.iso_class == 5);
  assert(cr.max_particles_0_5um > 0.0);

  printf("\n=== All tests passed! ===\n");
  return 0;
}