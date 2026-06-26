/**
 * @file thin_film_kinetics.h
 * @brief Thin Film Deposition Kinetics — MFP-Limited Transport Models
 *
 * Reference: Ohring (2002), Rossnagel (1998), Smith (1995)
 */

#ifndef THIN_FILM_KINETICS_H
#define THIN_FILM_KINETICS_H

double point_source_thickness_profile(double r, double source_height, double cosine_power);
double deposition_uniformity(double source_height, double substrate_radius, double cosine_power);
double required_source_height(double uniformity, double substrate_radius, double cosine_power);
double arrival_fraction(double throw_distance_m, double mfp_m);
double effective_deposition_rate(double rate_ideal, double throw_m, double mfp_m);
double scattering_loss(double throw_distance_m, double mfp_m);
double step_coverage_estimate(double aspect_ratio, double knudsen);
double bottom_coverage_pvd(double aspect_ratio, double knudsen, double alpha);
double max_pressure_for_mfp(double target_mfp_m, double temperature_K, double collision_diameter_m);
double process_pressure_recommendation(double throw_distance_m, double safety_factor, double temperature_K, double collision_diameter_m);
int    deposition_regime_classify(double throw_distance_m, double mfp_m);
const char *deposition_regime_name(int regime);
double multi_source_thickness(const double *source_x, const double *source_y, const double *source_z, const double *source_rate, int n_sources, double x, double y, double mfp_m, double cosine_power);
double condensation_heat_flux(double deposition_rate_nm_s, double solid_density_kg_m3, double mass_per_atom_kg, double heat_of_condensation_J_kg);
double substrate_temperature_rise(double heat_flux_W_m2, double emissivity, double base_temperature_K);
double sputtering_yield_sigmund(double ion_energy_eV, double Y_max, double E_opt_eV);
double sputter_deposition_rate(double sputter_yield, double ion_current_A, double target_area_m2, double mass_per_atom_kg, double film_density_kg_m3, double substrate_area_m2);
double knudsen_cell_beam_flux(double orifice_area_m2, double distance_m, double p_eq_Pa, double mass_kg, double temperature_K);
double antoine_temperature(double target_pressure_Pa, double A, double B, double C);

#endif /* THIN_FILM_KINETICS_H */
