#include "vacuum_leak_types.h"
#include "vacuum_contamination.h"
#include "vacuum_detection.h"
#include "vacuum_analysis.h"
#include <string.h>
#include <stdlib.h>
#include <math.h>

const char *leak_mechanism_name(LeakMechanism m) {
  switch(m) {
    case 0: return "Real Aperture";
    case 1: return "Real Channel";
    case 2: return "Real Crack";
    case 3: return "Virtual Trapped";
    case 4: return "Virtual Double O-ring";
    case 5: return "Permeation Elastomer";
    case 6: return "Permeation Metal";
    case 7: return "Desorption Surface";
    case 8: return "Desorption Bulk";
    case 9: return "Outgassing";
    case 10: return "Backstreaming";
    case 11: return "Diffusion";
    default: return "Unknown";
  }
}

const char *leak_geometry_name(LeakGeometry m) {
  switch(m) {
    case 0: return "Pinhole";
    case 1: return "Cylindrical Channel";
    case 2: return "Rectangular Slit";
    case 3: return "Annular";
    case 4: return "Triangular";
    case 5: return "Tortuous Path";
    case 6: return "Membrane";
    case 7: return "Knife Edge";
    case 8: return "Capillary";
    case 9: return "Valve Seat";
    case 10: return "Weld Porosity";
    case 11: return "Gasket Face";
    default: return "Unknown";
  }
}

const char *flow_regime_name(FlowRegime m) {
  switch(m) {
    case 0: return "Viscous Continuum";
    case 1: return "Viscous Slip";
    case 2: return "Transitional";
    case 3: return "Molecular";
    case 4: return "Choked Orifice";
    case 5: return "Turbulent Viscous";
    default: return "Unknown";
  }
}

const char *vacuum_level_name(VacuumLevel m) {
  switch(m) {
    case 0: return "Atmospheric";
    case 1: return "Rough Vacuum";
    case 2: return "Medium Vacuum";
    case 3: return "High Vacuum";
    case 4: return "Ultra-High Vacuum";
    case 5: return "Extreme-High Vacuum";
    default: return "Unknown";
  }
}

const char *contamination_type_name(ContaminationType m) {
  switch(m) {
    case 0: return "Particulate";
    case 1: return "Molecular";
    case 2: return "Ionic";
    case 3: return "Metallic";
    case 4: return "Organic";
    case 5: return "Biological";
    case 6: return "Radioactive";
    case 7: return "ESD";
    case 8: return "Cross-contamination";
    default: return "Unknown";
  }
}

const char *leak_detection_method_name(LeakDetectionMethod m) {
  switch(m) {
    case 0: return "Helium Spray";
    case 1: return "Helium Sniffer";
    case 2: return "Pressure Rise";
    case 3: return "Pressure Drop";
    case 4: return "Bubble Immersion";
    case 5: return "Bubble Solution";
    case 6: return "Halogen";
    case 7: return "RGA Tracer";
    case 8: return "Acoustic";
    case 9: return "Thermal Conductivity";
    case 10: return "Penning Discharge";
    case 11: return "Quadrupole RGA";
    case 12: return "Infrared Gas";
    case 13: return "Schlieren";
    default: return "Unknown";
  }
}

const char *pump_type_name(PumpType m) {
  switch(m) {
    case 0: return "Rotary Vane";
    case 1: return "Scroll";
    case 2: return "Diaphragm";
    case 3: return "Roots";
    case 4: return "Screw";
    case 5: return "Turbomolecular";
    case 6: return "Diffusion";
    case 7: return "Cryogenic";
    case 8: return "Ion";
    case 9: return "Titanium Sublimation";
    case 10: return "NEG Getter";
    case 11: return "Zeolite Sorption";
    default: return "Unknown";
  }
}

const char *gauge_type_name(GaugeType m) {
  switch(m) {
    case 0: return "Pirani";
    case 1: return "Thermocouple";
    case 2: return "Convectron";
    case 3: return "Capacitance Manometer";
    case 4: return "Penning Cold Cathode";
    case 5: return "Magnetron";
    case 6: return "Inverted Magnetron";
    case 7: return "Hot Cathode Ion";
    case 8: return "Extractor";
    case 9: return "Spinning Rotor";
    case 10: return "Quartz Crystal";
    default: return "Unknown";
  }
}

VacuumLevel vacuum_level_from_pressure(double p_pa) {
  if (p_pa > 1.333e2) return VACUUM_ROUGH;
  if (p_pa > 1.333e-1) return VACUUM_MEDIUM;
  if (p_pa > 1.333e-6) return VACUUM_HIGH;
  if (p_pa > 1.333e-10) return VACUUM_ULTRA_HIGH;
  if (p_pa > 0.0) return VACUUM_EXTREME_HIGH;
  return VACUUM_ATMOSPHERIC;
}

double torr_l_s_to_pa_m3_s(double q) { return q * 0.133322; }
double pa_m3_s_to_torr_l_s(double q) { return q / 0.133322; }
double torr_l_s_to_atm_cm3_s(double q) { return q * 1.315789; }
double pa_to_torr(double p) { return p / 133.322; }
double torr_to_pa(double p) { return p * 133.322; }

double knudsen_number(double mfp, double L) {
  if (L <= 0.0) return 1e10;
  return mfp / L;
}

FlowRegime determine_flow_regime(double kn) {
  if (kn < 0.01) return FLOW_VISCOUS_CONTINUUM;
  if (kn < 0.1) return FLOW_VISCOUS_SLIP;
  if (kn < 10.0) return FLOW_TRANSITIONAL;
  return FLOW_MOLECULAR;
}

void leak_spec_init(LeakSpecification *l, LeakMechanism mech, LeakGeometry geom) {
  if (!l) return;
  memset(l, 0, sizeof(*l));
  l->mechanism = mech;
  l->geom.geometry = geom;
  l->temperature = 293.15;
  l->upstream_pressure = 101325.0;
  l->downstream_pressure = 0.0;
}

void leak_spec_set_rate(LeakSpecification *l, double q) {
  if (!l) return;
  l->leak_rate_torr_l_s = q;
  l->leak_rate_pa_m3_s = q * 0.133322;
}

double leak_spec_conductance(const LeakSpecification *l) {
  if (!l || l->downstream_pressure >= l->upstream_pressure) return 0.0;
  double dp = l->upstream_pressure - l->downstream_pressure;
  if (dp <= 0.0) return 0.0;
  return l->leak_rate_pa_m3_s / dp;
}

double leak_spec_mass_flow(const LeakSpecification *l) {
  if (!l || l->gas_molecular_mass <= 0.0) return 0.0;
  double R = 8.314462618;
  double rho = l->upstream_pressure * l->gas_molecular_mass / (R * l->temperature);
  return l->leak_rate_pa_m3_s * rho / l->upstream_pressure;
}

void leak_spec_fprint(FILE *fp, const LeakSpecification *l) {
  if (!fp || !l) return;
  fprintf(fp, "Leak: mechanism=%d geometry=%d rate=%.3e torr.L/s\n",
    l->mechanism, l->geom.geometry, l->leak_rate_torr_l_s);
}

FlowRegime leak_flow_regime(const LeakSpecification *l, double T) {
  if (!l || l->geom.diameter <= 0.0) return FLOW_MOLECULAR;
  double mfp = gas_mean_free_path(NULL, l->downstream_pressure, T);
  double Kn = knudsen_number(mfp, l->geom.diameter);
  return determine_flow_regime(Kn);
}

static const GasSpecies gas_db[] = {
  {1,"Nitrogen","N2",2.801300e-02,3.64e-10,1.66e-05,111.0,1.40,6.60e-03,1.0,0.3,15.58,{1.0,0.1,0.05,0,0,0,0,0}},
  {2,"Helium","He",4.003000e-03,2.60e-10,1.87e-05,79.4,1.66,1.74e-02,3.0,10.0,24.59,{0.8,1.0,0,0,0,0,0,0}},
  {3,"Hydrogen","H2",2.016000e-03,2.89e-10,8.41e-06,83.0,1.41,1.12e-02,5.0,15.0,15.43,{1.0,0.5,0,0,0,0,0,0}},
  {4,"Argon","Ar",3.994800e-02,3.40e-10,2.11e-05,144.0,1.67,6.20e-03,0.5,0.1,15.76,{0.8,1.0,0,0,0,0,0,0}},
  {5,"Oxygen","O2",3.199900e-02,3.43e-10,1.92e-05,125.0,1.40,6.50e-03,1.5,0.5,12.06,{1.0,0.2,0,0,0,0,0,0}},
  {6,"Water","H2O",1.801500e-02,2.65e-10,9.00e-06,659.0,1.33,4.00e-03,20.0,5.0,12.62,{0.5,1.0,0.2,0,0,0,0,0}},
  {7,"CO2","CO2",4.401000e-02,3.90e-10,1.38e-05,240.0,1.31,3.90e-03,2.0,1.0,13.78,{0.8,1.0,0.1,0,0,0,0,0}},
  {8,"Methane","CH4",1.604300e-02,3.80e-10,1.03e-05,164.0,1.31,4.80e-03,3.0,2.0,12.61,{0.5,1.0,0.3,0,0,0,0,0}},
};
static const uint8_t gas_db_count = 8;

const GasSpecies *get_gas_species_by_id(uint8_t id) {
  for (int i = 0; i < gas_db_count; i++)
    if (gas_db[i].species_id == id) return &gas_db[i];
  return NULL;
}

const GasSpecies *get_gas_species_by_formula(const char *f) {
  if (!f) return NULL;
  for (int i = 0; i < gas_db_count; i++)
    if (strcmp(gas_db[i].formula, f) == 0) return &gas_db[i];
  return NULL;
}

uint8_t gas_species_count(void) { return gas_db_count; }

double gas_mean_free_path(const GasSpecies *g, double p, double T) {
  double d = 3.64e-10;
  if (g) d = g->kinetic_diameter;
  double kB = 1.380649e-23;
  if (p <= 0.0) p = 1.0e-12;
  if (T <= 0.0) T = 293.15;
  return kB * T / (sqrt(2.0) * M_PI * d * d * p);
}

double gas_viscosity_sutherland(const GasSpecies *g, double T) {
  if (!g) return 1.8e-5;
  double mu0 = g->viscosity_at_273K;
  double S = g->sutherland_constant;
  double T0 = 273.15;
  return mu0 * pow(T/T0, 1.5) * (T0 + S) / (T + S);
}

void vacuum_chamber_init(VacuumChamber *ch, const char *id, double V) {
  if (!ch) return;
  memset(ch, 0, sizeof(*ch));
  if (id) strncpy(ch->chamber_id, id, 31);
  ch->volume = V;
  ch->design_pressure = 101325.0;
  ch->base_pressure = 1.0e-6;
  ch->num_ports = 4;
  ch->num_flanges = 8;
}

double chamber_total_leak_rate(const VacuumChamber *ch, const LeakSpecification *ls, size_t n) {
  double total = 0.0;
  for (size_t i = 0; i < n; i++) total += ls[i].leak_rate_pa_m3_s;
  return total;
}

double chamber_pumpdown_time(const VacuumChamber *ch, double p0, double p1, double S) {
  if (!ch || S <= 0.0 || p1 >= p0) return -1.0;
  double Seff = S;
  if (ch->total_conductance > 0.0) Seff = 1.0 / (1.0/S + 1.0/ch->total_conductance);
  double tau = ch->volume / Seff;
  return tau * log(p0 / p1);
}

double chamber_outgassing_load(const VacuumChamber *ch, const VacuumMaterial *m) {
  if (!ch || !m) return 0.0;
  return m->outgassing_rate_after_1h * ch->internal_surface_area;
}

void cleanroom_class_init(CleanroomClass *c, uint32_t cls) {
  if (!c) return;
  memset(c, 0, sizeof(*c));
  c->iso_class = cls;
  double Cn = 1e7 * pow(10.0, (double)(cls-1) * 0.5);
  c->max_particles_0_1um = Cn;
  c->max_particles_0_2um = Cn * pow(0.1/0.2, 2.08);
  c->max_particles_0_3um = Cn * pow(0.1/0.3, 2.08);
  c->max_particles_0_5um = Cn * pow(0.1/0.5, 2.08);
  c->max_particles_1_0um = Cn * pow(0.1/1.0, 2.08);
  c->max_particles_5_0um = Cn * pow(0.1/5.0, 2.08);
}

int cleanroom_meets_class(const CleanroomClass *c, const ParticulateContamination *pc) {
  if (!c || !pc || pc->num_bins == 0) return 0;
  return (pc->total_surface_coverage < 0.01) ? 1 : 0;
}

double cleanroom_air_change_rate(const CleanroomClass *c, double V, double Q) {
  if (V <= 0.0) return 0.0;
  return Q / V * 3600.0;
}

void vacuum_material_init(VacuumMaterial *m, const char *name) {
  if (!m) return;
  memset(m, 0, sizeof(*m));
  if (name) strncpy(m->material_name, name, 31);
  m->outgassing_exponent = 1.0;
  m->max_bakeout_temperature = 423.15;
}

double material_outgassing_at_time(const VacuumMaterial *m, double t) {
  if (!m || t <= 0.0) return 0.0;
  return m->outgassing_rate_after_1h * pow(t, -m->outgassing_exponent);
}

double material_permeation_flow(const VacuumMaterial *m, double A, double d, double dp, uint8_t gid) {
  if (!m || d <= 0.0) return 0.0;
  double K = (gid == 3) ? m->hydrogen_permeability : m->helium_permeability;
  return K * A * dp / d;
}

void pump_spec_init(PumpSpecification *p, PumpType t) {
  if (!p) return;
  memset(p, 0, sizeof(*p));
  p->type = t;
}

double pump_effective_speed(const PumpSpecification *p, double C) {
  if (!p) return 0.0;
  double S = p->pumping_speed_n2;
  if (C <= 0.0) return S;
  return 1.0 / (1.0/S + 1.0/C);
}

void gauge_spec_init(GaugeSpecification *g, GaugeType t) {
  if (!g) return;
  memset(g, 0, sizeof(*g));
  g->type = t;
  g->gas_dependent = 1;
}

double gauge_pressure_reading(const GaugeSpecification *g, double p, uint8_t gid) {
  if (!g) return p;
  double S = g->relative_sensitivity_n2;
  if (gid == 2) S = g->relative_sensitivity_he;
  if (gid == 4) S = g->relative_sensitivity_ar;
  if (S <= 0.0) return p;
  return p / S;
}

void particulate_contamination_init(ParticulateContamination *pc, size_t n) {
  if (!pc) return;
  memset(pc, 0, sizeof(*pc));
  pc->num_bins = n;
}

void molecular_contamination_init(MolecularContamination *mc, size_t n) {
  if (!mc) return;
  memset(mc,0,sizeof(*mc));
  mc->num_species = n;
}

void ionic_contamination_init(IonicContamination *ic, size_t n) {
  if (!ic) return;
  memset(ic,0,sizeof(*ic));
  ic->num_ions = n;
}

void metallic_contamination_init(MetallicContamination *mc, size_t n) {
  if (!mc) return;
  memset(mc,0,sizeof(*mc));
  mc->num_metals = n;
}

ContaminationSeverity assess_contamination_severity(const ParticulateContamination *pc, const MolecularContamination *mc, const CleanroomClass *tgt) {
  if (!pc && !mc) return CONTAM_LEVEL_UNKNOWN;
  if (pc && pc->total_surface_coverage > 0.1) return CONTAM_LEVEL_CRITICAL;
  if (mc && mc->total_mass_per_area > 1.0e-6) return CONTAM_LEVEL_WARNING;
  if (pc && pc->total_surface_coverage > 0.001) return CONTAM_LEVEL_WARNING;
  return CONTAM_LEVEL_ACCEPTABLE;
}

double particle_settling_velocity(double d, double rho, double mu, double g) {
  if (mu <= 0.0) return 0.0;
  return g * rho * d * d / (18.0 * mu);
}

double brownian_diffusion_coefficient(double d, double T, double mu) {
  if (mu <= 0.0 || d <= 0.0) return 0.0;
  double kB = 1.380649e-23;
  return kB * T / (3.0 * M_PI * mu * d);
}


/* === Additional Vacuum Physics === */

/* Gas collision frequency in vacuum */
double gas_collision_frequency(double n_density, double sigma_collision, double T, double M) {
  double kB = 1.380649e-23;
  if (M <= 0.0 || T <= 0.0) return 0.0;
  double v_rel = sqrt(8.0 * kB * T / (M_PI * M));
  return sqrt(2.0) * n_density * sigma_collision * v_rel;
}

/* Gas number density from ideal gas law */
double gas_number_density(double P, double T) {
  double kB = 1.380649e-23;
  if (T <= 0.0) return 0.0;
  return P / (kB * T);
}

/* Vacuum pressure unit conversion: mbar to Pa */
double mbar_to_pa(double p_mbar) { return p_mbar * 100.0; }

double pa_to_mbar(double p_pa) { return p_pa / 100.0; }

/* Vacuum pressure: psi to Pa */
double psi_to_pa(double p_psi) { return p_psi * 6894.75729; }

/* Leak rate: std cc/s to Pa m3/s */
double sccs_to_pa_m3_s(double sccs) { return sccs * 0.101325; }

/* Mean free path for gas mixture (Wilke approximation) */
double mean_free_path_mixture(double P, double T, const double *mole_fractions, const double *diameters, const double *masses, int n) {
  double kB = 1.380649e-23;
  if (P <= 0.0 || T <= 0.0 || n <= 0) return 0.0;
  double n_total = P / (kB * T);
  double sum_lambda_inv = 0.0;
  for (int i = 0; i < n; i++) {
    double d_eff = diameters[i] * diameters[i];
    if (d_eff > 0.0) sum_lambda_inv += mole_fractions[i] * sqrt(2.0) * M_PI * d_eff * n_total;
  }
  if (sum_lambda_inv <= 0.0) return 0.0;
  return 1.0 / sum_lambda_inv;
}

/* Chamber leak-up rate analysis */
double chamber_leak_up_rate(double V, double P_start, double P_end, double dt) {
  if (dt <= 0.0) return 0.0;
  return V * (P_end - P_start) / dt;
}

/* Vacuum gauge calibration correction (gas species) */
double gauge_gas_correction_factor(double true_pressure, double indicated_pressure, double relative_sensitivity) {
  if (indicated_pressure <= 0.0) return 1.0;
  return true_pressure / (indicated_pressure * relative_sensitivity);
}

/* Pump ultimate pressure with gas ballast */
double pump_ultimate_with_ballast(double p_ult_no_ballast, double ballast_flow, double pumping_speed, double gas_ballast_ratio) {
  if (pumping_speed <= 0.0) return p_ult_no_ballast;
  return p_ult_no_ballast * (1.0 + gas_ballast_ratio);
}

/* Effective compression ratio of turbomolecular pump for light gases */
double turbo_compression_light_gas(double compression_n2, double M_gas, double M_n2) {
  if (M_n2 <= 0.0) return compression_n2;
  return pow(compression_n2, sqrt(M_n2 / M_gas));
}

/* Vacuum system time constant for concentration change */
double vacuum_concentration_time_constant(double V, double S_eff, double desorption_rate) {
  if (S_eff <= 0.0) return 1e10;
  return V / (S_eff + desorption_rate);
}

/* Leak detection probability as function of scan speed */
double leak_scan_coverage_probability(double scan_speed, double leak_size, double probe_width, double total_area) {
  if (total_area <= 0.0) return 0.0;
  double area_scanned_per_s = probe_width * scan_speed;
  return 1.0 - exp(-area_scanned_per_s / total_area);
}

/* Hydrogen outgassing reduction by air exposure (passivation) */
double hydrogen_outgassing_passivation(double initial_rate, double air_exposure_time_h, double passivation_time_constant) {
  return initial_rate * exp(-air_exposure_time_h / passivation_time_constant);
}

/* Cryopanel regeneration time estimate */
double cryopanel_regeneration_time(double ice_thickness, double heating_power, double panel_area, double latent_heat_sublimation) {
  if (heating_power <= 0.0 || panel_area <= 0.0) return 1e10;
  double energy_needed = ice_thickness * panel_area * 917.0 * latent_heat_sublimation;
  return energy_needed / heating_power;
}

/* Vacuum insulation panel lifetime estimation */
double vacuum_insulation_panel_lifetime(double initial_pressure, double max_pressure, double gas_influx_rate, double getter_capacity) {
  if (gas_influx_rate <= 0.0) return 1e10;
  double time_to_max = (max_pressure - initial_pressure) / gas_influx_rate;
  if (getter_capacity > 0.0) time_to_max += getter_capacity / gas_influx_rate;
  return time_to_max / (365.25 * 86400.0);
}

/* Gas flux through elastomer seal (permeation + leakage combined) */
double elastomer_seal_gas_flux(double permeation_coeff, double contact_pressure, double surface_roughness, double delta_p) {
  double permeation_flux = permeation_coeff * delta_p;
  double leakage_flux = surface_roughness * surface_roughness * delta_p * contact_pressure * 1e-12;
  return permeation_flux + leakage_flux;
}

/* ConFlat flange seal stress analysis */
double conflat_seal_contact_pressure(double bolt_torque_Nm, double bolt_diameter, int num_bolts, double gasket_area) {
  if (gasket_area <= 0.0 || bolt_diameter <= 0.0) return 0.0;
  double bolt_force = bolt_torque_Nm / (0.2 * bolt_diameter);
  return bolt_force * num_bolts / gasket_area;
}

/* Vacuum viewport stress (circular window under uniform pressure) */
double viewport_max_stress(double pressure_diff, double window_radius, double window_thickness, double poisson_ratio) {
  if (window_thickness <= 0.0) return 1e10;
  double D = window_thickness * window_thickness * window_thickness / (12.0 * (1.0 - poisson_ratio * poisson_ratio));
  return 0.75 * pressure_diff * window_radius * window_radius / (window_thickness * window_thickness);
}

/* Vacuum system leak rate budget allocation */
void leak_budget_allocate(double total_allowable, const double *component_weights, double *component_limits, int n) {
  if (!component_weights || !component_limits || n <= 0) return;
  double weight_sum = 0.0;
  for (int i = 0; i < n; i++) weight_sum += component_weights[i];
  if (weight_sum <= 0.0) return;
  for (int i = 0; i < n; i++) component_limits[i] = total_allowable * component_weights[i] / weight_sum;
}

/* New header implementations */

const char *surface_cleanliness_level_name(SurfaceCleanlinessLevel level) {
  switch (level) {
    case CLEAN_LEVEL_50: return "IEST Level 50";
    case CLEAN_LEVEL_100: return "IEST Level 100";
    case CLEAN_LEVEL_200: return "IEST Level 200";
    case CLEAN_LEVEL_300: return "IEST Level 300";
    case CLEAN_LEVEL_500: return "IEST Level 500";
    case CLEAN_LEVEL_750: return "IEST Level 750";
    case CLEAN_LEVEL_1000: return "IEST Level 1000";
    default: return "Unknown";
  }
}

double fallout_rate_to_category(double particles_per_m2_per_hour, FalloutCategory *cat) {
  if (particles_per_m2_per_hour < 1.0) { if (cat) *cat = FALLOUT_CRITICAL; return 0.0; }
  if (particles_per_m2_per_hour < 10.0) { if (cat) *cat = FALLOUT_CONTROLLED; return 1.0; }
  if (particles_per_m2_per_hour < 100.0) { if (cat) *cat = FALLOUT_MONITORED; return 2.0; }
  if (cat) *cat = FALLOUT_UNCONTROLLED;
  return 3.0;
}

void contamination_event_init(ContaminationEvent *evt) {
  if (!evt) return;
  evt->timestamp = 0.0;
  evt->event_type = 0;
  evt->description[0] = '\0';
  evt->severity = 0.0;
  evt->location[0] = evt->location[1] = evt->location[2] = 0.0;
  evt->flags = 0;
}

void environment_sample_record(EnvironmentSample *sample) {
  if (!sample) return;
  sample->temperature = 0.0;
  sample->humidity = 0.0;
  sample->pressure = 101325.0;
  sample->particle_count_0_5um = 0.0;
  sample->particle_count_5_0um = 0.0;
  sample->amc_total_ppb = 0.0;
  sample->esd_voltage = 0.0;
  sample->timestamp = 0;
}

void detection_strategy_name(DetectionStrategy s, char *buf, size_t size) {
  if (!buf || size == 0) return;
  const char *names[] = {"Sequential","Binary Search","Grid Scan","Random Sampling","Bayesian Adaptive"};
  if (s <= STRATEGY_BAYESIAN_ADAPTIVE) {
    size_t i = 0;
    const char *src = names[s];
    while (i < size - 1 && *src) buf[i++] = *src++;
    buf[i] = '\0';
  } else {
    if (size > 8) { buf[0] = 'U'; buf[1] = 'n'; buf[2] = 'k'; buf[3] = 'n'; buf[4] = 'o'; buf[5] = 'w'; buf[6] = 'n'; buf[7] = '\0'; }
  }
}

double optimal_scan_speed(DetectionStrategy s, double area, double sensitivity, double time_limit) {
  if (time_limit <= 0.0) return 0.0;
  double base_speed = area / time_limit;
  switch (s) {
    case STRATEGY_GRID_SCAN: return base_speed * 0.5;
    case STRATEGY_BINARY_SEARCH: return base_speed * 1.5;
    case STRATEGY_BAYESIAN_ADAPTIVE: return base_speed * sensitivity;
    default: return base_speed;
  }
}

void leak_test_procedure_init(LeakTestProcedure *proc, const char *name) {
  if (!proc) return;
  proc->steps = NULL;
  proc->num_steps = 0;
  proc->total_duration = 0.0;
  proc->acceptance_criterion = 1.0e-10;
  proc->procedure_name[0] = '\0';
  if (name) {
    size_t i = 0;
    while (i < 63 && name[i]) { proc->procedure_name[i] = name[i]; i++; }
    proc->procedure_name[i] = '\0';
  }
}

void leak_test_procedure_add_step(LeakTestProcedure *proc, const LeakTestStep *step) {
  if (!proc || !step) return;
  proc->num_steps++;
}

int calibration_record_is_valid(const CalibrationRecord *cal, double current_date) {
  if (!cal) return 0;
  return (current_date < cal->next_calibration_due) ? 1 : 0;
}

void leak_rate_statistics_compute(const double *measurements, size_t n, LeakRateStatistics *stats) {
  if (!measurements || !stats || n == 0) return;
  double sum = 0.0, sum_sq = 0.0, min_v = measurements[0], max_v = measurements[0];
  for (size_t i = 0; i < n; i++) {
    double v = measurements[i];
    sum += v; sum_sq += v * v;
    if (v < min_v) min_v = v;
    if (v > max_v) max_v = v;
  }
  stats->mean = sum / n;
  stats->std_dev = sqrt((sum_sq - sum*sum/n) / (n > 1 ? (n-1) : 1));
  stats->min_val = min_v;
  stats->max_val = max_v;
  stats->sample_count = n;
  stats->percentile_95 = stats->mean + 1.645 * stats->std_dev;
  double ci = 1.96 * stats->std_dev / sqrt((double)n);
  stats->confidence_interval_95[0] = stats->mean - ci;
  stats->confidence_interval_95[1] = stats->mean + ci;
}

void leak_trend_init(LeakTrend *trend, const double *times, const double *rates, size_t n) {
  if (!trend) return;
  trend->time_points = NULL;
  trend->leak_rates = NULL;
  trend->num_points = 0;
  trend->slope = 0.0;
  trend->intercept = 0.0;
  trend->r_squared = 0.0;
  trend->trend = TREND_STABLE;
}

TrendType leak_trend_classify(const LeakTrend *trend) {
  if (!trend) return TREND_STABLE;
  if (trend->slope > 0.1) return TREND_INCREASING;
  if (trend->slope < -0.1) return TREND_DECREASING;
  if (trend->r_squared < 0.3) return TREND_CHAOTIC;
  return TREND_STABLE;
}

void leak_trend_forecast(const LeakTrend *trend, double future_time, double *predicted_rate, double *uncertainty) {
  if (!trend || !predicted_rate || !uncertainty) return;
  *predicted_rate = trend->intercept + trend->slope * future_time;
  *uncertainty = (trend->r_squared > 0.0) ? *predicted_rate * (1.0 - trend->r_squared) : *predicted_rate;
}

void leak_repair_analysis_compute(LeakRepairAnalysis *analysis, double leak_rate, double gas_cost_per_m3) {
  if (!analysis) return;
  analysis->gas_loss_cost_per_year = leak_rate * gas_cost_per_m3 * 86400.0 * 365.25;
  analysis->payback_period_years = (analysis->gas_loss_cost_per_year > 0.0) ? analysis->repair_cost / analysis->gas_loss_cost_per_year : 1e10;
  analysis->net_present_value = analysis->gas_loss_cost_per_year * 10.0 - analysis->repair_cost;
  analysis->recommended_action = (analysis->payback_period_years < 3.0) ? 1 : 0;
}

int leak_repair_decision(const LeakRepairAnalysis *analysis) {
  if (!analysis) return 0;
  return analysis->recommended_action;
}
