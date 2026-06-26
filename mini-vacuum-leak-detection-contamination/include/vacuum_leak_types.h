#ifndef VACUUM_LEAK_TYPES_H
#define VACUUM_LEAK_TYPES_H
#include <stddef.h>
#include <stdint.h>
#include <stdio.h>
#define _USE_MATH_DEFINES
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

typedef enum {
  LEAK_REAL_APERTURE=0,
  LEAK_REAL_CHANNEL=1,
  LEAK_REAL_CRACK=2,
  LEAK_VIRTUAL_TRAPPED=3,
  LEAK_VIRTUAL_DOUBLEORING=4,
  LEAK_PERMEATION_ELASTOMER=5,
  LEAK_PERMEATION_METAL=6,
  LEAK_DESORPTION_SURFACE=7,
  LEAK_DESORPTION_BULK=8,
  LEAK_OUTGASSING=9,
  LEAK_BACKSTREAMING=10,
  LEAK_DIFFUSION=11
} LeakMechanism;

typedef enum {
  LEAK_GEOM_PINHOLE=0,
  LEAK_GEOM_CYLINDRICAL_CHANNEL=1,
  LEAK_GEOM_RECTANGULAR_SLIT=2,
  LEAK_GEOM_ANNULAR=3,
  LEAK_GEOM_TRIANGULAR=4,
  LEAK_GEOM_TORTUOUS_PATH=5,
  LEAK_GEOM_MEMBRANE=6,
  LEAK_GEOM_KNIFE_EDGE=7,
  LEAK_GEOM_CAPILLARY=8,
  LEAK_GEOM_VALVE_SEAT=9,
  LEAK_GEOM_WELD_POROSITY=10,
  LEAK_GEOM_GASKET_FACE=11
} LeakGeometry;

typedef enum {
  FLOW_VISCOUS_CONTINUUM=0,
  FLOW_VISCOUS_SLIP=1,
  FLOW_TRANSITIONAL=2,
  FLOW_MOLECULAR=3,
  FLOW_CHOKED_ORIFICE=4,
  FLOW_TURBULENT_VISCOUS=5
} FlowRegime;

typedef enum {
  VACUUM_ATMOSPHERIC=0,
  VACUUM_ROUGH=1,
  VACUUM_MEDIUM=2,
  VACUUM_HIGH=3,
  VACUUM_ULTRA_HIGH=4,
  VACUUM_EXTREME_HIGH=5
} VacuumLevel;

typedef struct {
  LeakGeometry geometry;
  double diameter, length, cross_section_area;
  double perimeter, hydraulic_diameter, tortuosity;
  double surface_roughness, aspect_ratio;
  double entry_loss_coeff, exit_loss_coeff, curvature_radius;
} LeakGeometryDescriptor;

typedef struct {
  LeakMechanism mechanism;
  LeakGeometryDescriptor geom;
  FlowRegime flow_regime;
  double leak_rate_torr_l_s, leak_rate_pa_m3_s;
  double upstream_pressure, downstream_pressure, temperature;
  uint8_t gas_species_id;
  double gas_viscosity, gas_molecular_mass;
  double molecular_diameter, detected_time;
  uint32_t flags;
} LeakSpecification;

typedef struct {
  uint8_t species_id;
  char name[16], formula[8];
  double molar_mass, kinetic_diameter, viscosity_at_273K;
  double sutherland_constant, specific_heat_ratio;
  double mean_free_path_at_1Pa_273K;
  double solubility_in_viton, solubility_in_ptfe;
  double ionization_potential;
  double cracking_pattern[8];
} GasSpecies;

typedef struct {
  char chamber_id[32];
  double volume, internal_surface_area, external_surface_area;
  double wall_thickness, design_pressure, base_pressure;
  double operating_pressure, pump_effective_speed;
  double total_conductance, outgassing_area;
  uint32_t num_ports, num_flanges, num_feedthroughs;
  uint32_t num_valves, material_code, flags;
} VacuumChamber;

typedef struct {
  char material_name[32];
  double outgassing_rate_after_1h, outgassing_rate_after_10h;
  double outgassing_exponent;
  double hydrogen_permeability, helium_permeability;
  double water_vapor_affinity, max_bakeout_temperature;
  double thermal_expansion_coeff, thermal_conductivity;
  double electrical_resistivity, yield_strength, youngs_modulus;
  uint32_t flags;
} VacuumMaterial;

#define LEAK_FLAG_CONFIRMED (1u<<0)
#define LEAK_FLAG_REPAIRED (1u<<1)
#define LEAK_FLAG_TEMPERATURE_DEP (1u<<2)
#define LEAK_FLAG_PRESSURE_DEP (1u<<3)
#define LEAK_FLAG_INTERMITTENT (1u<<4)
#define LEAK_FLAG_ACCEPTABLE (1u<<5)
#define LEAK_FLAG_LOCATED (1u<<6)
#define LEAK_FLAG_QUANTIFIED (1u<<7)

#define CHAMBER_FLAG_BAKEOUT (1u<<0)
#define CHAMBER_FLAG_HEATED (1u<<1)
#define CHAMBER_FLAG_COOLED (1u<<2)
#define CHAMBER_FLAG_LOADLOCK (1u<<3)
#define CHAMBER_FLAG_GLOVEBOX (1u<<4)
#define CHAMBER_FLAG_CLEANROOM (1u<<5)
#define CHAMBER_FLAG_UHV_COMPAT (1u<<6)
#define CHAMBER_FLAG_PARTICLE_FREE (1u<<7)

#define MATERIAL_FLAG_MAGNETIC (1u<<0)
#define MATERIAL_FLAG_NONMAGNETIC (1u<<1)
#define MATERIAL_FLAG_BAKEOUT_OK (1u<<2)
#define MATERIAL_FLAG_CORROSION_RESIST (1u<<3)
#define MATERIAL_FLAG_LOW_OUTGAS (1u<<4)
#define MATERIAL_FLAG_PLASMA_COMPAT (1u<<5)

typedef enum {
  CONTAM_PARTICULATE=0,
  CONTAM_MOLECULAR=1,
  CONTAM_IONIC=2,
  CONTAM_METALLIC=3,
  CONTAM_ORGANIC=4,
  CONTAM_BIOLOGICAL=5,
  CONTAM_RADIOACTIVE=6,
  CONTAM_ESD=7,
  CONTAM_CROSS=8
} ContaminationType;

typedef enum {
  CONTAM_LEVEL_CRITICAL=0,
  CONTAM_LEVEL_WARNING=1,
  CONTAM_LEVEL_ACCEPTABLE=2,
  CONTAM_LEVEL_NEGLIGIBLE=3,
  CONTAM_LEVEL_UNKNOWN=4
} ContaminationSeverity;

typedef struct {
  double particle_diameter, particle_density;
  double settling_velocity, diffusion_coefficient;
  double electrical_mobility;
  uint32_t count;
} ParticleSizeBin;

typedef struct {
  size_t num_bins;
  ParticleSizeBin *bins;
  double total_surface_coverage, critical_particle_size;
  char source_material[32], deposition_mechanism[32];
} ParticulateContamination;

typedef struct {
  char species_name[32];
  double molecular_mass, vapor_pressure;
  double sticking_coefficient, surface_coverage;
  double desorption_energy, residence_time;
  double mass_per_area, optical_transmission_loss;
  uint8_t is_corrosive, is_toxic;
} MolecularSpecies;

typedef struct {
  size_t num_species;
  MolecularSpecies *species;
  double total_mass_per_area, effective_thickness;
  double surface_energy_change, water_contact_angle;
} MolecularContamination;

typedef struct {
  char ion_species[16];
  double concentration, mobility;
  double penetration_depth, threshold_voltage_shift;
} IonicSpecies;

typedef struct {
  size_t num_ions;
  IonicSpecies *ions;
  double total_charge_density, oxide_integrity_drop;
} IonicContamination;

typedef struct {
  char metal_name[16];
  double concentration, diffusivity_in_si;
  double solubility_in_si;
  double minority_carrier_lifetime_impact;
  double recombination_center_energy;
} MetallicSpecies;

typedef struct {
  size_t num_metals;
  MetallicSpecies *metals;
  double total_metal_conc, effective_lifetime;
  double leakage_current_density;
} MetallicContamination;

typedef struct {
  uint32_t iso_class;
  double max_particles_0_1um, max_particles_0_2um;
  double max_particles_0_3um, max_particles_0_5um;
  double max_particles_1_0um, max_particles_5_0um;
  double air_changes_per_hour, filter_efficiency;
  double airflow_velocity, recovery_time;
  char typical_application[64];
} CleanroomClass;

typedef enum {
  LEAK_DETECT_HELIUM_SPRAY=0,
  LEAK_DETECT_HELIUM_SNIFFER=1,
  LEAK_DETECT_PRESSURE_RISE=2,
  LEAK_DETECT_PRESSURE_DROP=3,
  LEAK_DETECT_BUBBLE_IMMERSION=4,
  LEAK_DETECT_BUBBLE_SOLUTION=5,
  LEAK_DETECT_HALOGEN=6,
  LEAK_DETECT_RGA_TRACER=7,
  LEAK_DETECT_ACOUSTIC=8,
  LEAK_DETECT_THERMAL_CONDUCT=9,
  LEAK_DETECT_PENNING_DISCHARGE=10,
  LEAK_DETECT_QUADRUPOLE_RGA=11,
  LEAK_DETECT_INFRARED_GAS=12,
  LEAK_DETECT_SCHLIEREN=13
} LeakDetectionMethod;

typedef enum {
  PUMP_ROTARY_VANE=0,
  PUMP_SCROLL=1,
  PUMP_DIAPHRAGM=2,
  PUMP_ROOTS=3,
  PUMP_SCREW=4,
  PUMP_TURBOMOLECULAR=5,
  PUMP_DIFFUSION=6,
  PUMP_CRYOGENIC=7,
  PUMP_ION=8,
  PUMP_TITANIUM_SUBLIM=9,
  PUMP_GETTER=10,
  PUMP_ZEOLITE_SORPTION=11
} PumpType;

typedef enum {
  GAUGE_PIRANI=0,
  GAUGE_THERMOCOUPLE=1,
  GAUGE_CONVECTRON=2,
  GAUGE_CAPACITANCE_MANOMETER=3,
  GAUGE_PENNING_COLD=4,
  GAUGE_MAGNETRON=5,
  GAUGE_INVERTED_MAGNETRON=6,
  GAUGE_HOT_CATHODE_ION=7,
  GAUGE_EXTRACTOR=8,
  GAUGE_SPINNING_ROTOR=9,
  GAUGE_QUARTZ_CRYSTAL=10
} GaugeType;

typedef struct {
  PumpType type;
  double pumping_speed_n2, pumping_speed_he;
  double pumping_speed_h2, pumping_speed_h2o;
  double ultimate_pressure, max_foreline_pressure;
  double compression_ratio_n2, compression_ratio_h2;
  double power_consumption, cooling_water_flow, weight;
  uint32_t flags;
} PumpSpecification;

typedef struct {
  GaugeType type;
  double min_pressure, max_pressure;
  double accuracy, repeatability, response_time;
  uint8_t gas_dependent;
  double relative_sensitivity_n2, relative_sensitivity_he, relative_sensitivity_ar;
  uint32_t flags;
} GaugeSpecification;

typedef struct {
  double conductance_molecular, conductance_viscous;
  double conductance_transition, conductance_total;
  double upstream_pressure, downstream_pressure;
  double throughput, gas_viscosity, gas_molar_mass;
  double temperature, mean_free_path, knudsen_number;
} Conductance;

typedef struct {
  double volume, initial_pressure, final_pressure;
  double pump_speed, conductance, effective_speed;
  double time_constant, outgassing_rate;
  double leak_rate, ultimate_pressure;
} PumpdownCurve;

typedef struct {
  double time, pressure, throughput, cumulative_gas_removed;
} PumpdownPoint;

typedef struct {
  double detector_sensitivity, minimum_detectable_leak;
  double response_time, background_helium;
  double probe_flow_rate, sniffer_sampling_rate;
  double spray_coverage_rate, tracer_gas_concentration;
  uint8_t tracer_gas_id;
  double test_pressure, dwell_time;
  uint32_t flags;
} HeliumDetectorConfig;

typedef struct {
  double mass_range_min, mass_range_max, mass_resolution;
  double sensitivity, minimum_detectable_partial_pressure;
  double scan_speed, electron_energy;
  double emission_current, filament_temperature;
  uint32_t detector_type, flags;
} RGAConfig;

typedef struct {
  double initial_temperature, final_temperature, ramp_rate;
  double sample_area, pumping_speed_during_ramp;
  double background_pressure;
  uint32_t num_mass_channels;
  uint8_t monitored_masses[16];
} TDSConfig;

typedef struct {
  double temperature;
  double partial_pressure[16], desorption_rate[16];
  double total_pressure;
} TDSPoint;

typedef struct {
  char system_identifier[64];
  LeakDetectionMethod method_primary, method_verification;
  size_t num_leaks_found;
  LeakSpecification *leaks;
  double total_leak_rate, acceptance_criterion;
  uint8_t passed;
  double test_duration, test_date;
  char operator_name[32], remarks[256];
} LeakTestReport;

typedef struct {
  char fab_name[64], process_tool_id[32];
  double wafer_size_mm;
  uint32_t technology_node_nm;
  double killer_defect_size_nm, max_allowable_leak_rate;
  double max_particle_add_per_wafer_pass;
  double max_molecular_contamination;
  double base_pressure_required;
  CleanroomClass cleanroom;
  uint32_t num_process_steps;
  double yield_impact_per_leak;
  uint32_t flags;
} SemiconductorFabSpec;

typedef struct {
  char facility_name[64];
  double chamber_volume, required_pressure;
  double cold_shroud_temperature, thermal_vacuum_cycles;
  double max_leak_rate, contamination_budget_mass;
  double solar_simulation_power;
  char test_standard[32];
  uint32_t flags;
} SpaceSimSpec;

typedef struct {
  size_t num_possible_locations;
  double *prior_probability, *likelihood_given_measurement;
  double *posterior_probability, *location_coordinates;
  size_t max_iterations;
  double convergence_threshold, entropy_current, entropy_initial;
} BayesianLeakLocalizer;

typedef struct {
  size_t num_particles;
  double *positions, *velocities;
  double time_step, chamber_dimensions[3];
  double sticking_coefficient_wall, temperature;
  double current_pressure;
  size_t num_collisions;
  double mean_free_path_actual;
  uint32_t flags;
} MonteCarloVacuum;

typedef struct {
  double shot_noise_limit, heisenberg_limit;
  double nv_center_sensitivity, squid_sensitivity;
  double atom_interferometer_phase;
  uint32_t quantum_method;
} QuantumLeakDetection;

#define PUMP_FLAG_OIL_FREE (1u<<0)
#define PUMP_FLAG_DRY (1u<<1)
#define PUMP_FLAG_HIGH_VACUUM (1u<<2)
#define PUMP_FLAG_UHV_CAPABLE (1u<<3)
#define PUMP_FLAG_REGEN_NEEDED (1u<<4)
#define PUMP_FLAG_CONTINUOUS (1u<<5)

#define GAUGE_FLAG_BAKEOUT_OK (1u<<0)
#define GAUGE_FLAG_UHV_COMPAT (1u<<1)
#define GAUGE_FLAG_RADIATION_SAFE (1u<<2)

#define HE_DETECT_FLAG_VACUUM_MODE (1u<<0)
#define HE_DETECT_FLAG_SNIFFER_MODE (1u<<1)
#define HE_DETECT_FLAG_HOOD_TEST (1u<<2)
#define HE_DETECT_FLAG_BOMBING_TEST (1u<<3)
#define HE_DETECT_FLAG_ACCUMULATION (1u<<4)

#ifdef __cplusplus
extern "C" {
#endif

const char *leak_mechanism_name(LeakMechanism m);
const char *leak_geometry_name(LeakGeometry g);
const char *flow_regime_name(FlowRegime r);
const char *vacuum_level_name(VacuumLevel v);
const char *contamination_type_name(ContaminationType t);
const char *leak_detection_method_name(LeakDetectionMethod m);
const char *pump_type_name(PumpType t);
const char *gauge_type_name(GaugeType t);
VacuumLevel vacuum_level_from_pressure(double p_pa);
void leak_spec_init(LeakSpecification *l,LeakMechanism mech,LeakGeometry geom);
void leak_spec_set_rate(LeakSpecification *l,double q);
double leak_spec_conductance(const LeakSpecification *l);
double leak_spec_mass_flow(const LeakSpecification *l);
void leak_spec_fprint(FILE *fp,const LeakSpecification *l);
FlowRegime determine_flow_regime(double kn);
FlowRegime leak_flow_regime(const LeakSpecification *l,double T);
double knudsen_number(double mfp,double L);
const GasSpecies *get_gas_species_by_id(uint8_t id);
const GasSpecies *get_gas_species_by_formula(const char *f);
uint8_t gas_species_count(void);
double gas_mean_free_path(const GasSpecies *g,double p,double T);
double gas_viscosity_sutherland(const GasSpecies *g,double T);
void vacuum_chamber_init(VacuumChamber *ch,const char *id,double V);
double chamber_total_leak_rate(const VacuumChamber *ch,const LeakSpecification *ls,size_t n);
double chamber_pumpdown_time(const VacuumChamber *ch,double p0,double p1,double S);
double chamber_outgassing_load(const VacuumChamber *ch,const VacuumMaterial *m);
void cleanroom_class_init(CleanroomClass *c,uint32_t cls);
int cleanroom_meets_class(const CleanroomClass *c,const ParticulateContamination *pc);
double cleanroom_air_change_rate(const CleanroomClass *c,double V,double Q);
void vacuum_material_init(VacuumMaterial *m,const char *name);
double material_outgassing_at_time(const VacuumMaterial *m,double t);
double material_permeation_flow(const VacuumMaterial *m,double A,double d,double dp,uint8_t gid);
void pump_spec_init(PumpSpecification *p,PumpType t);
double pump_effective_speed(const PumpSpecification *p,double C);
void gauge_spec_init(GaugeSpecification *g,GaugeType t);
double gauge_pressure_reading(const GaugeSpecification *g,double p,uint8_t gid);
void particulate_contamination_init(ParticulateContamination *pc,size_t n);
void molecular_contamination_init(MolecularContamination *mc,size_t n);
void ionic_contamination_init(IonicContamination *ic,size_t n);
void metallic_contamination_init(MetallicContamination *mc,size_t n);
ContaminationSeverity assess_contamination_severity(const ParticulateContamination *pc,const MolecularContamination *mc,const CleanroomClass *tgt);
double particle_settling_velocity(double d,double rho,double mu,double g);
double brownian_diffusion_coefficient(double d,double T,double mu);
double torr_l_s_to_pa_m3_s(double q);
double pa_m3_s_to_torr_l_s(double q);
double pa_to_torr(double p);
double torr_to_pa(double p);
double conductance_molecular_tube(double d,double L,double T,double M);
double conductance_viscous_tube(double d,double L,double Pavg,double mu);
double conductance_transition_knudsen(double Cm,double Cv,double Kn);
double conductance_orifice_molecular(double A,double T,double M);
double conductance_series(double c1,double c2);
double conductance_parallel(double c1,double c2);
double effective_pumping_speed(double S,double C);
double throughput_from_leak_rate(double q);
double total_gas_load(double leak,double outgas,double perm,double proc);
double ultimate_pressure(double Qtot,double Seff);
void pumpdown_curve_init(PumpdownCurve *c,double V,double p0,double S,double C);
double pumpdown_pressure_at_time(const PumpdownCurve *c,double t);
double pumpdown_time_to_pressure(const PumpdownCurve *c,double pt);
void pumpdown_generate_curve(const PumpdownCurve *c,PumpdownPoint *pts,size_t n,double tmax);
void helium_detector_init(HeliumDetectorConfig *cfg);
double helium_leak_rate_spray(const HeliumDetectorConfig *cfg,double sig,double bg);
double helium_leak_rate_sniffer(const HeliumDetectorConfig *cfg,double r,double d);
double helium_min_detectable_leak(const HeliumDetectorConfig *cfg);
double helium_test_sensitivity(const HeliumDetectorConfig *cfg,double ratio);
double pressure_rise_leak_rate(double V,double dpdt,double T);
double pressure_rise_min_detectable(double V,double res,double t);
void rga_config_init(RGAConfig *cfg);
double rga_partial_pressure(const RGAConfig *cfg,double I,uint8_t mz);
double rga_mass_to_charge_ratio(double amu,int c);
int rga_identify_species(const RGAConfig *cfg,const double *spec,size_t len,uint8_t *ids,size_t max_ids);
void tds_config_init(TDSConfig *cfg);
double tds_desorption_rate_polanyi_wagner(double T,double Ea,double nu,double order);
double tds_redhead_peak_temp(double Ea,double beta,double nu);
void tds_generate_spectrum(const TDSConfig *cfg,const double *Ea,const double *nu,const double *th0,size_t ns,TDSPoint *spec,size_t np);
void leak_test_report_init(LeakTestReport *rpt);
void leak_test_report_add_leak(LeakTestReport *rpt,const LeakSpecification *l);
int leak_test_report_evaluate(LeakTestReport *rpt,double crit);
void semiconductor_fab_spec_init(SemiconductorFabSpec *s,uint32_t nm);
double fab_yield_loss_from_leak(const SemiconductorFabSpec *s,double q);
double fab_contamination_cost(const SemiconductorFabSpec *s,double t);
void space_sim_spec_init(SpaceSimSpec *s,const char *name);
double space_sim_required_pump_speed(const SpaceSimSpec *s,double qo);
double space_sim_contamination_thickness(const SpaceSimSpec *s,double t,double dr);
void bayesian_leak_localizer_init(BayesianLeakLocalizer *bl,size_t n);
void bayesian_update_posterior(BayesianLeakLocalizer *bl,const double *meas,double (*lik_fn)(double,const double*));
size_t bayesian_most_likely_location(const BayesianLeakLocalizer *bl);
double bayesian_entropy(const BayesianLeakLocalizer *bl);
double bayesian_expected_information_gain(const BayesianLeakLocalizer *bl);
void monte_carlo_vacuum_init(MonteCarloVacuum *mc,size_t n,double L,double T);
void monte_carlo_step(MonteCarloVacuum *mc);
double monte_carlo_pressure_estimate(const MonteCarloVacuum *mc);
void monte_carlo_vacuum_free(MonteCarloVacuum *mc);

#ifdef __cplusplus
}
#endif
#endif