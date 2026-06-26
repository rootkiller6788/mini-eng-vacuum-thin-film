/**
 * vacuum_gas_flow.h
 * =================
 * Gas flow models through vacuum conduits: throughput, conductance in all
 * flow regimes, gas species effects, and time-dependent phenomena.
 *
 * Reference: O'Hanlon, J.F. (2003) "A User's Guide to Vacuum Technology"
 *            Chapter 3 (Gas Flow and Pumping)
 *            Chapter 4 (System Design)
 *
 * Additional: Roth, A. (1994) "Vacuum Technology"
 *              Chapter 3 (Gas Flow at Low Pressures)
 *              Chapter 4 (Flow in Components)
 *
 * Knowledge coverage: L4 Conservation Laws, L5 Engineering Methods,
 *                     L6 Engineering Problems, L8 Advanced Methods
 */

#ifndef VACUUM_GAS_FLOW_H
#define VACUUM_GAS_FLOW_H

#include "vacuum_types.h"

/* ============================================================================
 * L4: Continuum Gas Flow ? Throughput Conservation
 * ============================================================================ */

/**
 * Compute throughput from pressure and volumetric flow rate.
 * Q = p * S  (steady-state continuity under isothermal conditions)
 *
 * @param pressure_Pa  Pressure (Pa)
 * @param flow_m3s     Volumetric flow rate (m?/s)
 * @return Throughput (Pa?m?/s)
 * Complexity: O(1)
 */
double gas_flow_throughput(double pressure_Pa, double flow_m3s);

/**
 * Compute mass flow rate from throughput.
 * m_dot = (M / (R*T)) * Q  (from ideal gas law: pV = nRT)
 *
 * @param throughput_Pam3s Throughput (Pa?m?/s)
 * @param molar_mass_kgmol Molar mass (kg/mol)
 * @param temperature_K    Temperature (K)
 * @return Mass flow rate (kg/s)
 * Complexity: O(1)
 */
double gas_flow_mass_rate(double throughput_Pam3s, double molar_mass_kgmol,
                           double temperature_K);

/**
 * Convert sccm (standard cm?/min) to throughput.
 * 1 sccm = 1.69e-3 Pa?m?/s at STP (0?C, 1 atm)
 *
 * @param sccm  Flow rate in standard cubic centimeters per minute
 * @return Throughput in Pa?m?/s
 * Complexity: O(1)
 */
double gas_flow_sccm_to_throughput(double sccm);

/**
 * Convert throughput to sccm.
 *
 * @param throughput_Pam3s  Throughput (Pa?m?/s)
 * @return Flow rate in sccm
 * Complexity: O(1)
 */
double gas_flow_throughput_to_sccm(double throughput_Pam3s);

/* ============================================================================
 * L4: Gas Species Database
 * ============================================================================ */

/**
 * Get physical properties for a given gas species.
 * Returns pre-computed values from standard reference data (CRC Handbook,
 * NIST database, O'Hanlon Appendix A).
 *
 * @param species  Gas species identifier
 * @param[out] props Gas properties (fully populated)
 * Complexity: O(1)
 */
void gas_properties_get(GasSpecies species, GasProperties *props);

/**
 * Compute the relative sensitivity factor for an ion gauge.
 * Ratio of ionization cross-section of species i to N2 at 100 eV.
 * Uses empirical data from O'Hanlon Table 5.1.
 *
 * @param species  Gas species
 * @return Relative sensitivity factor (N2 = 1.0)
 * Complexity: O(1)
 */
double gas_ionization_sensitivity(GasSpecies species);

/* ============================================================================
 * L5: Transition Flow ? Knudsen Interpolation Formula
 * ============================================================================ */

/**
 * Conductance in the transition flow regime.
 * Uses the Knudsen empirical interpolation formula:
 * C_trans = C_viscous + Z * C_molecular
 * where Z = (1 + 2*a*Kn) / (1 + 2.47*a*Kn)
 * and a is an empirical factor.
 *
 * @param C_molecular_m3s  Molecular flow conductance (m?/s)
 * @param C_viscous_m3s    Viscous laminar flow conductance (m?/s)
 * @param knudsen_number   Knudsen number
 * @param tube_diameter_m  Tube diameter (m)
 * @param tube_length_m    Tube length (m)
 * @return Transition flow conductance (m?/s)
 * Complexity: O(1)
 * Reference: Knudsen (1909); O'Hanlon ?3.7
 */
double gas_flow_conductance_transition(double C_molecular_m3s,
                                        double C_viscous_m3s,
                                        double knudsen_number,
                                        double tube_diameter_m,
                                        double tube_length_m);

/**
 * Universal conductance formula for a circular tube (all regimes).
 * Automatically selects the appropriate formula based on Knudsen number.
 *
 * @param diameter_m      Tube diameter (m)
 * @param length_m        Tube length (m)
 * @param pressure_avg_Pa Average pressure in tube (Pa)
 * @param temperature_K   Gas temperature (K)
 * @param molecular_mass_kg Molecular mass (kg)
 * @param viscosity_Pas   Dynamic viscosity (Pa?s)
 * @return Conductance (m?/s) across all flow regimes
 * Complexity: O(1)
 */
double gas_flow_conductance_universal_tube(double diameter_m, double length_m,
                                            double pressure_avg_Pa,
                                            double temperature_K,
                                            double molecular_mass_kg,
                                            double viscosity_Pas);

/* ============================================================================
 * L5: Conductance for Common Vacuum Elements
 * ============================================================================ */

/**
 * Conductance of a short tube (finite length correction).
 * Corrects the long-tube molecular conductance for finite L/d ratio.
 * Uses Dushman's formula incorporating Clausing factor.
 *
 * C_short = C_orifice * Alpha_clausing
 *
 * @param diameter_m     Tube diameter (m)
 * @param length_m       Tube length (m)
 * @param temperature_K  Gas temperature (K)
 * @param molecular_mass_kg Molecular mass (kg)
 * @return Conductance (m?/s)
 * Complexity: O(1)
 */
double gas_flow_conductance_short_tube(double diameter_m, double length_m,
                                        double temperature_K,
                                        double molecular_mass_kg);

/**
 * Conductance of an annular gap (e.g., around a bellows, valve stem).
 * Molecular flow: C = C_orifice * K_annular
 * where K_annular accounts for the reduced area and shape factor.
 *
 * @param outer_diameter_m Outer diameter (m)
 * @param inner_diameter_m Inner diameter (m)
 * @param length_m         Gap length (m)
 * @param temperature_K    Gas temperature (K)
 * @param molecular_mass_kg Molecular mass (kg)
 * @return Conductance (m?/s)
 * Complexity: O(1)
 * Reference: Roth ?4.5
 */
double gas_flow_conductance_annular(double outer_diameter_m,
                                     double inner_diameter_m,
                                     double length_m,
                                     double temperature_K,
                                     double molecular_mass_kg);

/**
 * Conductance of a rectangular slit (molecular flow).
 * Important for gate valves and rectangular apertures.
 * C = K_rect * v_mean/4 * w * h
 *
 * @param width_m        Slit width (m)
 * @param height_m       Slit height (m)
 * @param temperature_K  Gas temperature (K)
 * @param molecular_mass_kg Molecular mass (kg)
 * @return Conductance (m?/s)
 * Complexity: O(1)
 * Reference: O'Hanlon Table 3.2
 */
double gas_flow_conductance_rectangular_slit(double width_m, double height_m,
                                              double temperature_K,
                                              double molecular_mass_kg);

/**
 * Conductance of an elbow (90? bend).
 * Effective length: L_eff = L_centerline + 1.33*d (for molecular flow)
 *
 * @param diameter_m     Tube inner diameter (m)
 * @param centerline_length_m Length along centerline (m)
 * @param temperature_K  Gas temperature (K)
 * @param molecular_mass_kg Molecular mass (kg)
 * @return Conductance (m?/s)
 * Complexity: O(1)
 * Reference: Roth ?4.4.4
 */
double gas_flow_conductance_elbow(double diameter_m, double centerline_length_m,
                                   double temperature_K,
                                   double molecular_mass_kg);

/* ============================================================================
 * L6: Complex Vacuum Manifold Analysis
 * ============================================================================ */

/**
 * Compute overall conductance of a vacuum manifold network.
 * Uses node-based analysis for series-parallel networks.
 *
 * The network is specified as:
 *   C_total = f(C1, C2, ..., Cn, topology)
 * where topology = 0 means all in series, 1 means all in parallel.
 *
 * For mixed topologies, use this function recursively on sub-networks.
 *
 * @param conductances   Array of element conductances (m?/s)
 * @param n              Number of elements
 * @param is_parallel    true for parallel, false for series
 * @return Network conductance (m?/s)
 * Complexity: O(n)
 */
double gas_flow_network_conductance(const double *conductances, size_t n,
                                     bool is_parallel);

/**
 * Calculate pressure distribution in a vacuum manifold.
 * Given inlet pressure and distributed pumping, computes pressure
 * at each segment along the manifold using finite-difference method.
 *
 * Model: d?p/dx? = -(S/V_segment) * p (1D diffusion with pumping)
 * Solve with tri-diagonal matrix algorithm.
 *
 * @param length_m            Manifold length (m)
 * @param n_segments          Number of discrete segments
 * @param inlet_pressure_Pa   Pressure at x=0 (Pa)
 * @param S_per_segment_m3s   Pumping speed per segment (m?/s)
 * @param segment_conductance_m3s Conductance between adjacent segments (m?/s)
 * @param[out] pressure_profile_Pa Output pressure at each node (n_segments+1 values)
 * @return 0 on success, -1 on error
 * Complexity: O(n_segments)
 * Reference: O'Hanlon ?4.4 (distributed pumping)
 */
int gas_flow_manifold_pressure_distribution(
    double length_m, size_t n_segments,
    double inlet_pressure_Pa,
    double S_per_segment_m3s,
    double segment_conductance_m3s,
    double *pressure_profile_Pa);

/* ============================================================================
 * L6: Time-Dependent Gas Flow
 * ============================================================================ */

/**
 * Gas burst/puff analysis for process control.
 * Models pressure response to a gas injection pulse.
 *
 * p(t) = p_ss * (1 - exp(-t/tau)) during injection
 * p(t) = p_inj * exp(-(t-t_inj)/tau) during pump-out
 * where tau = V / S_eff is the system time constant.
 *
 * @param volume_m3         Chamber volume (m?)
 * @param S_eff_m3s         Effective pumping speed (m?/s)
 * @param injection_rate_sccm Gas injection rate (sccm)
 * @param injection_duration_s Duration of gas pulse (s)
 * @param n_time_points     Number of time points to output
 * @param[out] time_s       Time array (allocated by caller, size n_time_points)
 * @param[out] pressure_Pa  Pressure array (allocated by caller, size n_time_points)
 * Complexity: O(n_time_points)
 */
void gas_flow_pulse_response(double volume_m3, double S_eff_m3s,
                              double injection_rate_sccm,
                              double injection_duration_s,
                              size_t n_time_points,
                              double *time_s, double *pressure_Pa);

/**
 * Soft-start pump-down analysis.
 * Models the pressure profile when a valve is slowly opened to protect
 * sensitive instrumentation (e.g., RGA, ion gauge filaments).
 *
 * @param volume_m3          Chamber volume (m?)
 * @param S_final_m3s        Final effective pumping speed (m?/s)
 * @param p_initial_Pa       Initial pressure (Pa)
 * @param valve_open_time_s  Time for valve to fully open (s)
 * @param n_time_points      Number of time points
 * @param[out] time_s        Time array
 * @param[out] pressure_Pa   Pressure array
 * Complexity: O(n_time_points)
 */
void gas_flow_soft_start(double volume_m3, double S_final_m3s,
                          double p_initial_Pa, double valve_open_time_s,
                          size_t n_time_points,
                          double *time_s, double *pressure_Pa);

/* ============================================================================
 * L8: Advanced ? Monte Carlo Simulation of Molecular Flow
 * ============================================================================ */

/**
 * Test particle Monte Carlo (TPMC) simulation for molecular flow.
 * Simulates individual gas molecule trajectories through a vacuum conduit.
 * Simple implementation: tracks transmission probability via random walk.
 *
 * This models the statistical nature of molecular flow where
 * molecule-wall collisions dominate over molecule-molecule collisions.
 *
 * @param tube_diameter_m    Tube diameter (m)
 * @param tube_length_m      Tube length (m)
 * @param sticking_coefficient Wall sticking coefficient (0..1)
 * @param n_particles        Number of test particles to simulate
 * @return Transmission probability (Monte Carlo estimate, 0..1)
 * Complexity: O(n_particles * L/d)
 * Reference: Davis (1960) J. Appl. Phys. 31, 1169
 */
double gas_flow_monte_carlo_transmission(double tube_diameter_m,
                                          double tube_length_m,
                                          double sticking_coefficient,
                                          size_t n_particles);

/**
 * Compute the effective pumping speed with Monte Carlo
 * correction for non-ideal geometry.
 *
 * Uses the TPMC transmission probability to correct
 * the analytical conductance formula for complex geometries
 * where analytical solutions are not available.
 *
 * @param S_nominal_m3s      Nominal pump speed (m?/s)
 * @param transmission_prob  Transmission probability from MC (0..1)
 * @param orifice_area_m2    Effective orifice area (m?)
 * @param temperature_K      Gas temperature (K)
 * @param molecular_mass_kg  Molecular mass (kg)
 * @return Corrected effective pumping speed (m?/s)
 * Complexity: O(1)
 */
double gas_flow_mc_corrected_speed(double S_nominal_m3s,
                                    double transmission_prob,
                                    double orifice_area_m2,
                                    double temperature_K,
                                    double molecular_mass_kg);

/* ============================================================================
 * L8: Advanced ? Gas Mixture Flow
 * ============================================================================ */

/**
 * Compute effective conductance for a gas mixture.
 * In molecular flow, each species flows independently.
 * The mixture conductance is the mole-fraction-weighted harmonic mean.
 *
 * 1/C_mix = sum(x_i / C_i)   (where C_i is conductance for pure species i)
 *
 * @param mole_fractions    Array of mole fractions (sum to 1.0)
 * @param species           Array of gas species identifiers
 * @param n_species         Number of species in mixture
 * @param tube_diameter_m   Tube diameter (m)
 * @param tube_length_m     Tube length (m)
 * @param temperature_K     Temperature (K)
 * @return Mixture conductance in molecular flow (m?/s)
 * Complexity: O(n_species)
 */
double gas_flow_mixture_conductance(const double *mole_fractions,
                                     const GasSpecies *species,
                                     size_t n_species,
                                     double tube_diameter_m,
                                     double tube_length_m,
                                     double temperature_K);

/**
 * Compute gas separation effect in molecular flow.
 * Lighter species have higher molecular speed ? higher conductance.
 * This creates composition gradients along a vacuum manifold.
 *
 * For species i: C_i ? 1/sqrt(m_i)
 * Separation factor: alpha_ij = sqrt(m_j / m_i)
 *
 * @param species_A  First gas species
 * @param species_B  Second gas species
 * @return Separation factor alpha_AB (ratio of conductances)
 * Complexity: O(1)
 */
double gas_flow_separation_factor(GasSpecies species_A, GasSpecies species_B);

#endif /* VACUUM_GAS_FLOW_H */