/**
 * vacuum_gas_flow.c
 * =================
 * Implementation of gas flow through vacuum conduits:
 * all flow regimes, complex geometries, network analysis,
 * time-dependent flow, Monte Carlo simulation, and gas mixtures.
 *
 * Reference: O'Hanlon, J.F. (2003) "A User's Guide to Vacuum Technology"
 *            Chapter 3 (Gas Flow), Chapter 4 (Design)
 *
 * Knowledge coverage: L4 Conservation Laws, L5 Methods,
 *                     L6 Problems, L8 Advanced Methods
 */

#include "vacuum_gas_flow.h"
#include "vacuum_system.h"
#include <math.h>
#include <stdlib.h>
#include <string.h>

#define BOLTZMANN_CONSTANT  (1.380649e-23)
#define AVOGADRO_NUMBER     (6.02214076e23)
#define UNIVERSAL_GAS_CONST (8.314462618)
#define PI                  3.14159265358979323846
#define SQRT2               1.41421356237309504880
#define EPSILON             1e-15

#ifndef INFINITY
#define INFINITY (1.0/0.0)
#endif

/* ============================================================================
 * L4: Throughput Conservation
 * ============================================================================ */

double gas_flow_throughput(double pressure_Pa, double flow_m3s) {
    return pressure_Pa * flow_m3s;
}

double gas_flow_mass_rate(double throughput_Pam3s, double molar_mass_kgmol,
                           double temperature_K) {
    if (temperature_K <= 0.0 || molar_mass_kgmol <= 0.0) return 0.0;
    /* m_dot = (M/(R*T)) * Q  from ideal gas: pV = nRT, m = n*M */
    return molar_mass_kgmol * throughput_Pam3s
           / (UNIVERSAL_GAS_CONST * temperature_K);
}

double gas_flow_sccm_to_throughput(double sccm) {
    /* 1 sccm = 1 cm?/min at STP (0?C, 1 atm)
     * Throughput = 101325 Pa * 1e-6 m? / 60 s
     *            = 1.68875e-3 Pa?m?/s
     */
    return sccm * 1.68875e-3;
}

double gas_flow_throughput_to_sccm(double throughput_Pam3s) {
    return throughput_Pam3s / 1.68875e-3;
}

/* ============================================================================
 * L4: Gas Ionization Sensitivity
 * ============================================================================ */

double gas_ionization_sensitivity(GasSpecies species) {
    /* Empirical relative sensitivities from O'Hanlon Table 5.1, Appendix B.
     * These are for Bayard-Alpert gauges at 100 eV electron energy.
     * Reference gas: N2 = 1.00
     */
    switch (species) {
        case GAS_N2:      return 1.00;
        case GAS_O2:      return 0.84;
        case GAS_AR:      return 1.29;
        case GAS_HE:      return 0.15;
        case GAS_H2:      return 0.46;
        case GAS_H2O:     return 0.89;
        case GAS_CO2:     return 1.36;
        case GAS_CO:      return 1.05;
        case GAS_CH4:     return 1.40;
        case GAS_NE:      return 0.24;
        case GAS_KR:      return 1.82;
        case GAS_XE:      return 2.60;
        case GAS_SF6:     return 2.50;
        case GAS_CF4:     return 1.80;
        case GAS_DRY_AIR: return 0.98;
        default:          return 1.00;
    }
}

/* ============================================================================
 * L5: Transition Flow ? Knudsen Interpolation
 * ============================================================================ */

double gas_flow_conductance_transition(double C_molecular_m3s,
                                        double C_viscous_m3s,
                                        double knudsen_number,
                                        double tube_diameter_m,
                                        double tube_length_m) {
    if (C_molecular_m3s <= 0.0 || C_viscous_m3s <= 0.0) {
        return (C_molecular_m3s > 0.0) ? C_molecular_m3s : C_viscous_m3s;
    }

    /* Knudsen interpolation formula:
     * C_trans = C_vis + Z * C_mol
     * where Z = (1 + 2*a*Kn) / (1 + 2.47*a*Kn)
     * and a is a geometric shape factor
     */

    /* Shape factor a for cylindrical tubes */
    double a = 1.0;
    if (tube_diameter_m > 0.0 && tube_length_m > 0.0) {
        double Ld = tube_length_m / tube_diameter_m;
        a = 0.9 + 0.1 * exp(-Ld / 10.0);  /* empirical */
    }

    double factor = 2.0 * a * knudsen_number;
    double Z = (1.0 + factor) / (1.0 + 2.47 * a * knudsen_number);

    return C_viscous_m3s + Z * C_molecular_m3s;
}

double gas_flow_conductance_universal_tube(double diameter_m, double length_m,
                                            double pressure_avg_Pa,
                                            double temperature_K,
                                            double molecular_mass_kg,
                                            double viscosity_Pas) {
    if (diameter_m <= 0.0 || length_m <= 0.0) return 0.0;

    /* Compute molecular conductance */
    double C_mol = (1.0 / 6.0)
        * sqrt(2.0 * PI * BOLTZMANN_CONSTANT * temperature_K / molecular_mass_kg)
        * diameter_m * diameter_m * diameter_m / length_m;

    /* Compute viscous conductance */
    double C_vis = PI * pow(diameter_m, 4.0) * pressure_avg_Pa
                   / (128.0 * viscosity_Pas * length_m);

    /* Determine flow regime using approximate collision diameter for air/N2 */
    double collision_diameter = 3.66e-10;  /* N2/air collision diameter (m) */
    double kn = BOLTZMANN_CONSTANT * temperature_K
                / (SQRT2 * PI * collision_diameter * collision_diameter
                   * pressure_avg_Pa * diameter_m);
    if (pressure_avg_Pa <= 0.0 || isinf(kn)) {
        /* Pure molecular flow */
        return C_mol;
    }

    if (kn < 0.01) {
        return C_vis;  /* Viscous flow */
    } else if (kn < 0.5) {
        /* Transition flow: Knudsen interpolation */
        return gas_flow_conductance_transition(C_mol, C_vis, kn,
                                                diameter_m, length_m);
    } else {
        return C_mol;  /* Molecular flow */
    }
}

/* ============================================================================
 * L5: Special Geometry Conductance
 * ============================================================================ */

double gas_flow_conductance_short_tube(double diameter_m, double length_m,
                                        double temperature_K,
                                        double molecular_mass_kg) {
    if (diameter_m <= 0.0 || length_m <= 0.0) return 0.0;

    /* Orifice conductance: entrance */
    double A = PI * diameter_m * diameter_m / 4.0;
    double C_orifice = A * sqrt(BOLTZMANN_CONSTANT * temperature_K
                                / (2.0 * PI * molecular_mass_kg));

    /* Clausing factor */
    double alpha = vacuum_clausing_factor(diameter_m, length_m);

    /* C_short = C_orifice * alpha */
    return C_orifice * alpha;
}

double gas_flow_conductance_annular(double outer_diameter_m,
                                     double inner_diameter_m,
                                     double length_m,
                                     double temperature_K,
                                     double molecular_mass_kg) {
    if (outer_diameter_m <= inner_diameter_m || length_m <= 0.0) return 0.0;

    /* Annular gap area */
    double A_gap = PI * (outer_diameter_m * outer_diameter_m
                         - inner_diameter_m * inner_diameter_m) / 4.0;

    /* Equivalent hydraulic diameter: D_h = 4*A/P_wetted */
    double P_wetted = PI * (outer_diameter_m + inner_diameter_m);
    double D_h = (P_wetted > 0.0) ? 4.0 * A_gap / P_wetted : 0.0;

    /* Shape factor for annulus: K ? D_h / (D_h + L) correction */
    double K = D_h / (D_h + length_m);
    if (K < 0.01) K = 0.01;

    /* Base molecular conductance */
    double C_mol = (1.0 / 6.0)
        * sqrt(2.0 * PI * BOLTZMANN_CONSTANT * temperature_K / molecular_mass_kg)
        * D_h * D_h * D_h / length_m * K;

    return C_mol * A_gap / (PI * D_h * D_h / 4.0);  /* Correct for non-circular */
}

double gas_flow_conductance_rectangular_slit(double width_m, double height_m,
                                              double temperature_K,
                                              double molecular_mass_kg) {
    if (width_m <= 0.0 || height_m <= 0.0) return 0.0;

    double A = width_m * height_m;
    double v_mean = sqrt(8.0 * BOLTZMANN_CONSTANT * temperature_K
                          / (PI * molecular_mass_kg));

    /* Shape factor for rectangular slit.
     * For thin slit (height << width), K ? ln(width/height)
     * Uses approximate formula from O'Hanlon Table 3.2
     */
    double aspect = (width_m > height_m) ? width_m / height_m
                                         : height_m / width_m;
    double K;
    if (aspect < 2.0) {
        K = 0.5;  /* Nearly square */
    } else if (aspect < 10.0) {
        K = 0.5 + 0.1 * log(aspect);
    } else {
        K = 0.5 + 0.23 * log(aspect);  /* Long slit */
    }

    return K * v_mean * A / 4.0;  /* C = K * v_mean * A / 4 */
}

double gas_flow_conductance_elbow(double diameter_m, double centerline_length_m,
                                   double temperature_K,
                                   double molecular_mass_kg) {
    if (diameter_m <= 0.0 || centerline_length_m <= 0.0) return 0.0;

    /* For molecular flow, effective length for a 90? elbow:
     * L_eff = L_centerline + 1.33 * d
     * This accounts for the extra path length molecules take
     * through the bend (momentum change).
     */
    double L_eff = centerline_length_m + 1.33 * diameter_m;

    return (1.0 / 6.0)
        * sqrt(2.0 * PI * BOLTZMANN_CONSTANT * temperature_K / molecular_mass_kg)
        * diameter_m * diameter_m * diameter_m / L_eff;
}

/* ============================================================================
 * L6: Manifold Analysis
 * ============================================================================ */

double gas_flow_network_conductance(const double *conductances, size_t n,
                                     bool is_parallel) {
    if (is_parallel) {
        return vacuum_conductance_parallel(conductances, n);
    } else {
        return vacuum_conductance_series(conductances, n);
    }
}

int gas_flow_manifold_pressure_distribution(
    double length_m, size_t n_segments,
    double inlet_pressure_Pa,
    double S_per_segment_m3s,
    double segment_conductance_m3s,
    double *pressure_profile_Pa) {
    if (!pressure_profile_Pa || n_segments == 0 || length_m <= 0.0)
        return -1;

    size_t n_nodes = n_segments + 1;
    double dx = length_m / (double)n_segments;

    /* Tri-diagonal matrix solve for 1D diffusion-pumping equation:
     * d?p/dx? = alpha * p  where alpha = S / (C * dx)
     *
     * Discretized: p_{i-1} - (2 + alpha*dx?) * p_i + p_{i+1} = 0
     */

    double alpha = (segment_conductance_m3s > 0.0 && dx > 0.0)
                   ? S_per_segment_m3s / (segment_conductance_m3s * dx) : 0.0;

    /* Allocate tri-diagonal arrays */
    double *a = (double*)malloc(n_nodes * sizeof(double));
    double *b = (double*)malloc(n_nodes * sizeof(double));
    double *c = (double*)malloc(n_nodes * sizeof(double));
    double *d = (double*)malloc(n_nodes * sizeof(double));

    if (!a || !b || !c || !d) {
        free(a); free(b); free(c); free(d);
        return -1;
    }

    /* Set up tri-diagonal system */
    double coeff = 2.0 + alpha * dx * dx;

    /* Node 0: Dirichlet BC (inlet pressure) */
    b[0] = 1.0;
    c[0] = 0.0;
    d[0] = inlet_pressure_Pa;

    for (size_t i = 1; i < n_nodes - 1; i++) {
        a[i] = -1.0;
        b[i] = coeff;
        c[i] = -1.0;
        d[i] = 0.0;
    }

    /* Node N: Neumann BC (dp/dx = 0 at far end ? symmetry) */
    a[n_nodes - 1] = -1.0;
    b[n_nodes - 1] = 1.0;
    c[n_nodes - 1] = 0.0;
    d[n_nodes - 1] = 0.0;

    /* Forward elimination (Thomas algorithm) */
    for (size_t i = 1; i < n_nodes; i++) {
        double w = a[i] / b[i - 1];
        b[i] -= w * c[i - 1];
        d[i] -= w * d[i - 1];
    }

    /* Back substitution */
    pressure_profile_Pa[n_nodes - 1] = d[n_nodes - 1] / b[n_nodes - 1];
    for (int i = (int)n_nodes - 2; i >= 0; i--) {
        pressure_profile_Pa[i] = (d[i] - c[i] * pressure_profile_Pa[i + 1]) / b[i];
    }

    free(a); free(b); free(c); free(d);
    return 0;
}

/* ============================================================================
 * L6: Time-Dependent Gas Flow
 * ============================================================================ */

void gas_flow_pulse_response(double volume_m3, double S_eff_m3s,
                              double injection_rate_sccm,
                              double injection_duration_s,
                              size_t n_time_points,
                              double *time_s, double *pressure_Pa) {
    if (!time_s || !pressure_Pa || n_time_points == 0) return;

    double Q_inj_Pam3s = gas_flow_sccm_to_throughput(injection_rate_sccm);
    double tau = (S_eff_m3s > 0.0) ? volume_m3 / S_eff_m3s : INFINITY;
    double p_ss = (S_eff_m3s > 0.0) ? Q_inj_Pam3s / S_eff_m3s : 0.0;

    double t_max = injection_duration_s * 3.0;  /* Show decay */
    if (t_max < injection_duration_s * 1.5) t_max = injection_duration_s * 1.5;

    for (size_t i = 0; i < n_time_points; i++) {
        double t = (double)i / (n_time_points - 1) * t_max;
        time_s[i] = t;

        if (t <= injection_duration_s) {
            /* Injection phase: p(t) = p_ss * (1 - exp(-t/tau)) */
            if (isinf(tau)) {
                /* No pumping: linear rise */
                pressure_Pa[i] = Q_inj_Pam3s * t / volume_m3;
            } else {
                pressure_Pa[i] = p_ss * (1.0 - exp(-t / tau));
            }
        } else {
            /* Pump-out phase */
            double p_at_end_injection;
            if (isinf(tau)) {
                p_at_end_injection = Q_inj_Pam3s * injection_duration_s / volume_m3;
            } else {
                p_at_end_injection = p_ss * (1.0 - exp(-injection_duration_s / tau));
            }
            double t_decay = t - injection_duration_s;
            if (isinf(tau)) {
                pressure_Pa[i] = p_at_end_injection;
            } else {
                pressure_Pa[i] = p_at_end_injection * exp(-t_decay / tau);
            }
        }
    }
}

void gas_flow_soft_start(double volume_m3, double S_final_m3s,
                          double p_initial_Pa, double valve_open_time_s,
                          size_t n_time_points,
                          double *time_s, double *pressure_Pa) {
    if (!time_s || !pressure_Pa || n_time_points == 0) return;

    double t_max = valve_open_time_s * 3.0;

    for (size_t i = 0; i < n_time_points; i++) {
        double t = (double)i / (n_time_points - 1) * t_max;
        time_s[i] = t;

        /* Effective speed ramps linearly from 0 to S_final */
        double S_eff;
        if (t <= 0.0) {
            S_eff = 0.0;
        } else if (t >= valve_open_time_s) {
            S_eff = S_final_m3s;
        } else {
            S_eff = S_final_m3s * t / valve_open_time_s;
        }

        if (S_eff <= 0.0 || volume_m3 <= 0.0) {
            pressure_Pa[i] = p_initial_Pa;
        } else {
            /* Integrated: dp/dt = -S(t)*p/V */
            /* p(t) = p0 * exp(-?S(t)/V dt) */
            /* S(t) = S_final * t/T_open */
            /* ?S(t)dt = S_final * t?/(2*T_open) */
            double integral_S;
            if (t <= valve_open_time_s) {
                integral_S = S_final_m3s * t * t / (2.0 * valve_open_time_s);
            } else {
                /* Half for ramp, full for remainder */
                integral_S = S_final_m3s * valve_open_time_s / 2.0
                             + S_final_m3s * (t - valve_open_time_s);
            }
            pressure_Pa[i] = p_initial_Pa * exp(-integral_S / volume_m3);
        }
    }
}

/* ============================================================================
 * L8: Advanced ? Monte Carlo Molecular Flow
 * ============================================================================ */

/**
 * Simple random number generator (xorshift32) for reproducibility.
 */
static uint32_t mc_rng_state = 123456789;

static uint32_t mc_random_u32(void) {
    mc_rng_state ^= mc_rng_state << 13;
    mc_rng_state ^= mc_rng_state >> 17;
    mc_rng_state ^= mc_rng_state << 5;
    return mc_rng_state;
}

static double mc_random_double(void) {
    return (double)mc_random_u32() / 4294967296.0;  /* [0, 1) */
}

double gas_flow_monte_carlo_transmission(double tube_diameter_m,
                                          double tube_length_m,
                                          double sticking_coefficient,
                                          size_t n_particles) {
    if (tube_diameter_m <= 0.0 || tube_length_m <= 0.0 || n_particles == 0)
        return 0.0;
    if (sticking_coefficient < 0.0) sticking_coefficient = 0.0;
    if (sticking_coefficient > 1.0) sticking_coefficient = 1.0;

    double radius = tube_diameter_m / 2.0;
    size_t transmitted = 0;

    for (size_t i = 0; i < n_particles; i++) {
        /* Start at entrance (z=0), random position on cross-section */
        /* Generate random point in circle using rejection sampling */
        double x, y;
        do {
            x = (2.0 * mc_random_double() - 1.0) * radius;
            y = (2.0 * mc_random_double() - 1.0) * radius;
        } while (x * x + y * y > radius * radius);

        /* Random direction: cos(theta) distribution (Lambert's cosine law) */
        double phi = 2.0 * PI * mc_random_double();
        double cos_theta = sqrt(mc_random_double());  /* Cosine distribution */
        double sin_theta = sqrt(1.0 - cos_theta * cos_theta);

        double dir_x = sin_theta * cos(phi);
        double dir_y = sin_theta * sin(phi);
        double dir_z = cos_theta;  /* Forward direction */

        /* Track particle until it exits or sticks */
        int stuck = 0;
        double z = 0.0;
        int wall_hits = 0;

        while (z >= -EPSILON && z <= tube_length_m + EPSILON && wall_hits < 1000) {
            /* Compute distance to cylinder wall */
            /* Solve: (x + t*dir_x)? + (y + t*dir_y)? = radius? */
            double a = dir_x * dir_x + dir_y * dir_y;
            double b = 2.0 * (x * dir_x + y * dir_y);
            double c = x * x + y * y - radius * radius;

            double t_wall = INFINITY;
            if (a > EPSILON) {
                double disc = b * b - 4.0 * a * c;
                if (disc >= 0.0) {
                    double sqrt_disc = sqrt(disc);
                    double t1 = (-b - sqrt_disc) / (2.0 * a);
                    double t2 = (-b + sqrt_disc) / (2.0 * a);
                    if (t1 > EPSILON) t_wall = t1;
                    else if (t2 > EPSILON) t_wall = t2;
                }
            }

            /* Distance to exit plane (z = L) */
            double t_exit = INFINITY;
            if (dir_z > EPSILON) {
                t_exit = (tube_length_m - z) / dir_z;
            }

            /* Distance to entrance plane (z = 0) */
            double t_entrance = INFINITY;
            if (dir_z < -EPSILON) {
                t_entrance = -z / dir_z;  /* z goes negative */
            }

            /* Which event happens first? */
            if (t_exit < t_wall && t_exit < t_entrance) {
                /* Particle exits forward */
                z = tube_length_m;
                break;
            } else if (t_entrance < t_wall && t_entrance < t_exit) {
                /* Particle returns to entrance */
                z = 0.0;
                break;
            } else if (t_wall < INFINITY) {
                /* Particle hits wall */
                z += dir_z * t_wall;
                double new_x = x + dir_x * t_wall;
                double new_y = y + dir_y * t_wall;

                /* Check for sticking */
                if (mc_random_double() < sticking_coefficient) {
                    stuck = 1;
                    break;
                }

                /* Diffuse reflection (cosine distribution from wall normal).
                 * After hitting the wall, molecule is re-emitted with random
                 * direction following Lambert's cosine law. The sign of the
                 * axial component should be random (50/50 forward/backward)
                 * since the wall locally re-thermalizes the molecule.
                 */
                double norm_phi = atan2(new_y, new_x);
                double cos_theta_wall = sqrt(mc_random_double());
                double sin_theta_wall = sqrt(1.0 - cos_theta_wall * cos_theta_wall);
                double wall_phi = 2.0 * PI * mc_random_double();

                dir_x = sin_theta_wall * cos(wall_phi + norm_phi);
                dir_y = sin_theta_wall * sin(wall_phi + norm_phi);
                dir_z = cos_theta_wall * (mc_random_double() < 0.5 ? 1.0 : -1.0);

                x = new_x;
                y = new_y;
                wall_hits++;
            } else {
                break;  /* Should not happen */
            }
        }

        if (!stuck && z >= tube_length_m - EPSILON) {
            transmitted++;
        }
    }

    return (double)transmitted / (double)n_particles;
}

double gas_flow_mc_corrected_speed(double S_nominal_m3s,
                                    double transmission_prob,
                                    double orifice_area_m2,
                                    double temperature_K,
                                    double molecular_mass_kg) {
    if (transmission_prob <= 0.0 || transmission_prob > 1.0) return S_nominal_m3s;

    /* Clausius formula: 1/S_eff = 1/S_nom + 1/C_orifice - 1/C_orifice/alpha */
    double C_orifice = (orifice_area_m2 > 0.0)
        ? orifice_area_m2 * sqrt(BOLTZMANN_CONSTANT * temperature_K
                                 / (2.0 * PI * molecular_mass_kg))
        : 1e10;  /* Negligible resistance */

    /* Effective conductance of the tube with MC transmission probability */
    double C_eff = C_orifice * transmission_prob;

    /* 1/S_eff = 1/S_nom + 1/C_eff */
    if (S_nominal_m3s <= 0.0 || C_eff <= 0.0) return 0.0;
    return 1.0 / (1.0 / S_nominal_m3s + 1.0 / C_eff);
}

/* ============================================================================
 * L8: Advanced ? Gas Mixture Flow
 * ============================================================================ */

double gas_flow_mixture_conductance(const double *mole_fractions,
                                     const GasSpecies *species,
                                     size_t n_species,
                                     double tube_diameter_m,
                                     double tube_length_m,
                                     double temperature_K) {
    if (!mole_fractions || !species || n_species == 0) return 0.0;
    if (tube_diameter_m <= 0.0 || tube_length_m <= 0.0) return 0.0;

    double inv_sum = 0.0;
    for (size_t i = 0; i < n_species; i++) {
        if (mole_fractions[i] <= 0.0) continue;

        GasProperties props;
        gas_properties_get(species[i], &props);

        /* Conductance for pure species i */
        double C_i = (1.0 / 6.0)
            * sqrt(2.0 * PI * BOLTZMANN_CONSTANT
                   * temperature_K / props.molecular_mass_kg)
            * tube_diameter_m * tube_diameter_m * tube_diameter_m
            / tube_length_m;

        /* Weighted harmonic mean: 1/C_mix = sum(x_i / C_i) */
        inv_sum += mole_fractions[i] / C_i;
    }

    return (inv_sum > 0.0) ? 1.0 / inv_sum : 0.0;
}

double gas_flow_separation_factor(GasSpecies species_A, GasSpecies species_B) {
    GasProperties props_A, props_B;
    gas_properties_get(species_A, &props_A);
    gas_properties_get(species_B, &props_B);

    if (props_A.molecular_mass_kg <= 0.0 || props_B.molecular_mass_kg <= 0.0)
        return 1.0;

    /* alpha_AB = sqrt(m_B / m_A): lighter gas flows faster */
    return sqrt(props_B.molecular_mass_kg / props_A.molecular_mass_kg);
}