/**
 * @file molecular_flux.h
 * @brief Molecular Flux — Hertz-Knudsen, Effusion, Evaporation, Gas Conductance
 *
 * Reference Textbooks:
 *   - O'Hanlon (2003) "A User's Guide to Vacuum Technology" Ch.1-3
 *   - Roth (1994) "Vacuum Technology" Ch.2-4
 *   - Ohring (2002) "Materials Science of Thin Films" Ch.3
 *   - Knudsen (1909) "Die Gesetze der Molekularströmung"
 *
 * Key Equations:
 *   Molecular impingement rate (Hertz-Knudsen):
 *     J = p / √(2π m kT) = (1/4) n ⟨v⟩   [molecules/(m²·s)]
 *
 *   Effusion rate through orifice area A:
 *     Q_eff = A · J = A p / √(2π m kT)  [molecules/s]
 *
 *   Net evaporation rate (Knudsen-Langmuir):
 *     J_net = (α_e / √(2π m kT)) (p_eq - p_ambient)
 *
 *   Cosine emission law:  dJ/dΩ = (J/π) cos(θ)
 *
 *   Molecular flow conductance:
 *     Orifice: C = (1/4) ⟨v⟩ A  [m³/s]
 *     Long tube: C_tube = (π d³ / 12L) ⟨v⟩  [m³/s]
 *     Short tube: 1/C = 1/C_orifice + 1/C_tube
 *
 * Course Mapping:
 *   - MIT 2.005: Molecular transport, gas-surface interactions
 *   - Stanford ME 351A: Rarefied gas flows
 *   - 清华 真空技术: 分子流导计算
 *   - ETH 151-0103: Molecular flow fundamentals
 */

#ifndef MOLECULAR_FLUX_H
#define MOLECULAR_FLUX_H

#include <stddef.h>

/* =========================================================================
 * Data Structures
 * ========================================================================= */

typedef struct {
    double pressure_Pa;
    double temperature_K;
    double mass_kg;
    double mean_speed_m_s;
    double number_density_m3;
    double impingement_rate_m2s;   /**< J [molecules/(m²·s)] */
    double mass_flux_kg_m2s;       /**< Mass flux [kg/(m²·s)] */
    double volumetric_flux_m_s;    /**< pV equivalent flux [m/s] */
} MolecularFluxState;

typedef struct {
    double length_m;
    double diameter_m;
    double conductance_m3_s;
    double transmission_probability;
    double aspect_ratio;
} TubeConductance;

typedef struct {
    double pressure_eq_Pa;     /**< Equilibrium vapor pressure [Pa] */
    double sticking_coefficient; /**< α ∈ (0,1] */
    double net_flux_m2s;       /**< Net molecular flux [m⁻²·s⁻¹] */
    double net_mass_flux_kg_m2s; /**< Net mass flux [kg/(m²·s)] */
    double evaporation_rate_nm_s; /**< Thickness rate [nm/s] */
} EvaporationState;

/* =========================================================================
 * Hertz-Knudsen Impingement — L1 Definitions, L4 Conservation
 * ========================================================================= */

/**
 * @brief Molecular impingement rate (Hertz-Knudsen equation)
 *
 * J = p / √(2π m kT) = (1/4) n ⟨v⟩
 *
 * This is the number of molecules striking a surface per unit area per second,
 * assuming Maxwellian velocity distribution and complete accommodation.
 *
 * @param pressure_Pa    Pressure [Pa]
 * @param mass_kg        Molecular mass [kg]
 * @param temperature_K  Temperature [K]
 * @return J [molecules/(m²·s)]
 *
 * Example: N₂ at 300K, 1 Pa → J ≈ 2.9×10²⁰ m⁻²·s⁻¹
 *
 * Complexity: O(1)
 * Reference: Hertz (1882), Knudsen (1915)
 */
double hertz_knudsen_flux(double pressure_Pa, double mass_kg, double temperature_K);

/**
 * @brief Molecular impingement rate from number density
 *
 * J = (1/4) n ⟨v⟩
 *
 * @param n              Number density [m⁻³]
 * @param mass_kg        Molecular mass [kg]
 * @param temperature_K  Temperature [K]
 * @return J [molecules/(m²·s)]
 *
 * Complexity: O(1)
 */
double impingement_rate_from_density(double n, double mass_kg, double temperature_K);

/**
 * @brief Mass flux to a surface (kg per m² per second)
 *
 * ṁ/A = m·J = p √(m/(2π kT))
 *
 * @param pressure_Pa, mass_kg, temperature_K
 * @return Mass flux [kg/(m²·s)]
 *
 * Complexity: O(1)
 */
double mass_flux_to_surface(double pressure_Pa, double mass_kg, double temperature_K);

/**
 * @brief Volumetric equivalent flux (pV kinetic definition)
 *
 * q = (1/4) ⟨v⟩ — the "volumetric flux per unit area" in kinetic theory.
 * Useful for converting to pumping speeds: S = q·A.
 *
 * @param mass_kg, temperature_K
 * @return Volumetric flux equivalent [m³/(m²·s)] = [m/s]
 *
 * Complexity: O(1)
 */
double volumetric_flux_equivalent(double mass_kg, double temperature_K);

/**
 * @brief Fill comprehensive molecular flux state
 *
 * @param state   Output structure
 * @param pressure_Pa, mass_kg, temperature_K
 * @return 0 on success
 */
int molecular_flux_state_init(MolecularFluxState *state,
                              double pressure_Pa, double mass_kg,
                              double temperature_K);

/* =========================================================================
 * Effusion — L2 Core Concepts
 * ========================================================================= */

/**
 * @brief Effusion rate through an ideal orifice (free molecular flow)
 *
 * Q = A · J = A p / √(2π m kT)  [molecules/s]
 *
 * Assumes: Kn >> 1, ideal orifice (infinitely thin wall),
 * molecules entering never return.
 *
 * @param area_m2        Orifice area A [m²]
 * @param pressure_Pa    Upstream pressure [Pa]
 * @param mass_kg        Molecular mass [kg]
 * @param temperature_K  Temperature [K]
 * @return Effusion rate [molecules/s]
 *
 * Complexity: O(1)
 * Reference: Graham (1846), Knudsen (1909)
 */
double effusion_rate(double area_m2, double pressure_Pa,
                     double mass_kg, double temperature_K);

/**
 * @brief Effusion rate with pressure difference (Δp)
 *
 * Q_net = A (p₁ - p₂) / √(2π m kT)  when both sides are in molecular flow.
 *
 * @param area_m2, p1_Pa, p2_Pa, mass_kg, temperature_K
 * @return Net effusion rate [molecules/s] (positive = p1→p2)
 *
 * Complexity: O(1)
 */
double effusion_rate_net(double area_m2, double p1_Pa, double p2_Pa,
                         double mass_kg, double temperature_K);

/* =========================================================================
 * Evaporation & Sublimation — L5 Engineering Methods, L7 Applications
 * ========================================================================= */

/**
 * @brief Net evaporation flux (Knudsen-Langmuir equation)
 *
 * J_net = α_e (p_eq - p) / √(2π m kT)
 *
 * p_eq = equilibrium vapor pressure at surface temperature
 * p = ambient partial pressure of evaporating species
 * α_e = evaporation coefficient (sticking coefficient)
 *
 * @param p_eq_Pa          Equilibrium vapor pressure [Pa]
 * @param p_ambient_Pa     Ambient partial pressure [Pa]
 * @param mass_kg          Molecular mass [kg]
 * @param temperature_K    Surface temperature [K]
 * @param sticking_coeff   α_e ∈ (0, 1]
 * @return J_net [molecules/(m²·s)]
 *
 * Complexity: O(1)
 * Reference: Langmuir (1913), Knudsen (1915)
 */
double knudsen_langmuir_evaporation(double p_eq_Pa, double p_ambient_Pa,
                                    double mass_kg, double temperature_K,
                                    double sticking_coeff);

/**
 * @brief Evaporation rate in thickness per time
 *
 * dh/dt = J_net · m / ρ_solid  [m/s]
 *
 * @param p_eq_Pa, p_ambient_Pa, mass_kg, temperature_K, sticking_coeff
 * @param solid_density_kg_m3  ρ of deposited film [kg/m³]
 * @return Deposition rate [nm/s]
 *
 * Complexity: O(1)
 */
double evaporation_rate_nm_per_s(double p_eq_Pa, double p_ambient_Pa,
                                 double mass_kg, double temperature_K,
                                 double sticking_coeff,
                                 double solid_density_kg_m3);

/**
 * @brief Full evaporation analysis
 *
 * @param result   Output structure
 * @return 0 on success
 */
int evaporation_analyze(EvaporationState *result,
                        double p_eq_Pa, double p_ambient_Pa,
                        double mass_kg, double temperature_K,
                        double sticking_coeff, double solid_density_kg_m3);

/* =========================================================================
 * Cosine Emission Law — L2 Core Concepts
 * ========================================================================= */

/**
 * @brief Directional flux per solid angle (cosine law)
 *
 * dJ/dΩ = (J/π) cos(θ)  [molecules/(m²·s·sr)]
 *
 * This is the angular distribution of molecules leaving a surface
 * (Knudsen's cosine law of diffuse reflection/emission).
 *
 * @param total_flux_m2s  Total impingement/emission flux J
 * @param theta_rad       Polar angle from surface normal [rad]
 * @return Angular flux density [molecules/(m²·s·sr)]
 *
 * Complexity: O(1)
 * Reference: Knudsen (1909)
 */
double cosine_emission_angular_flux(double total_flux_m2s, double theta_rad);

/**
 * @brief Fraction of total flux within cone half-angle θ
 *
 * F(θ) = ∫₀ᶿ (J/π) cos(θ') · 2π sin(θ') dθ' / J = sin²(θ)
 *
 * @param theta_rad  Cone half-angle [rad]
 * @return Fraction ∈ [0, 1]
 *
 * Complexity: O(1)
 */
double cosine_emission_fraction(double theta_rad);

/* =========================================================================
 * Vacuum Conductance — L5 Engineering Methods
 * ========================================================================= */

/**
 * @brief Orifice conductance in molecular flow
 *
 * C_orifice = (1/4) ⟨v⟩ A = A √(kT/(2π m))
 *           = 11.6 √(T/M) A  [L/s] for A in cm²
 *
 * where M is molar mass in g/mol.
 *
 * @param area_m2        Orifice area [m²]
 * @param mass_kg        Molecular mass [kg]
 * @param temperature_K  Temperature [K]
 * @return Conductance [m³/s]
 *
 * Complexity: O(1)
 * Reference: Knudsen (1909)
 */
double conductance_orifice(double area_m2, double mass_kg, double temperature_K);

/**
 * @brief Long circular tube conductance in molecular flow
 *
 * C_tube = (2π d³ / 3L) √(kT/(2π m))  for L >> d
 *        = (d³/L) √(2π kT/(9m))
 *
 * More precisely (Knudsen):
 * C = (4/3) (d/L) C_orifice = (π d³ / 6L) ⟨v⟩
 *
 * @param diameter_m     Tube diameter [m]
 * @param length_m       Tube length [m]
 * @param mass_kg        Molecular mass [kg]
 * @param temperature_K  Temperature [K]
 * @return Conductance [m³/s]
 *
 * Complexity: O(1)
 * Reference: Knudsen (1909), Dushman (1922)
 */
double conductance_long_tube(double diameter_m, double length_m,
                             double mass_kg, double temperature_K);

/**
 * @brief Short circular tube conductance (general Knudsen formula)
 *
 * Accounts for both orifice (entrance) and tube resistance:
 * 1/C_total = 1/C_orifice + 1/C_tube
 *
 * Equivalent to: C = C_orifice · α where α = transmission probability.
 * Clausing factor α for L/d = aspect ratio:
 *   α ≈ 1/(1 + 0.75 L/d) for L/d < 10 (approximate)
 *   α ≈ 4d/(3L) for L/d >> 1
 *
 * @param diameter_m, length_m, mass_kg, temperature_K
 * @return Conductance [m³/s]
 *
 * Complexity: O(1)
 */
double conductance_short_tube(double diameter_m, double length_m,
                              double mass_kg, double temperature_K);

/**
 * @brief Clausing transmission probability for cylindrical tube
 *
 * α ≈ (1 + 0.25 L/d)⁻¹ · [1 - 0.5/(1 + (L/d)²)]  (approximate fit)
 *
 * More accurate α calculation via Clausing integral equation.
 * This function uses Levenson's empirical fit.
 *
 * @param aspect_ratio  L/d
 * @return α ∈ (0, 1]
 *
 * Complexity: O(1)
 * Reference: Clausing (1932), Levenson et al. (1963)
 */
double clausing_factor(double aspect_ratio);

/**
 * @brief Conductance of rectangular slit in molecular flow
 *
 * C_slit = K · a²b/(a+b)L · ⟨v⟩
 *
 * where a,b are cross-section dimensions, L is length, K ≈ 2/3 geometry factor.
 *
 * @param width_m, height_m, length_m, mass_kg, temperature_K
 * @return Conductance [m³/s]
 *
 * Complexity: O(1)
 */
double conductance_rectangular_slit(double width_m, double height_m,
                                    double length_m, double mass_kg,
                                    double temperature_K);

/**
 * @brief Conductance of annular aperture
 *
 * C = C_orifice(d_outer) - C_orifice(d_inner)
 *
 * @param d_outer_m, d_inner_m, mass_kg, temperature_K
 * @return Conductance [m³/s]
 */
double conductance_annular_orifice(double d_outer_m, double d_inner_m,
                                   double mass_kg, double temperature_K);

/* =========================================================================
 * Series & Parallel Conductance — L5 Engineering Methods
 * ========================================================================= */

/**
 * @brief Series conductance
 *
 * 1/C_total = 1/C₁ + 1/C₂ + ... + 1/C_n
 *
 * @param conductances  Array of conductances [m³/s]
 * @param n             Number of elements
 * @return Total conductance [m³/s]
 */
double conductance_series(const double *conductances, size_t n);

/**
 * @brief Parallel conductance
 *
 * C_total = C₁ + C₂ + ... + C_n
 *
 * @param conductances  Array of conductances [m³/s]
 * @param n             Number of elements
 * @return Total conductance [m³/s]
 */
double conductance_parallel(const double *conductances, size_t n);

/* =========================================================================
 * Effective Pumping Speed — L6 Engineering Problems
 * ========================================================================= */

/**
 * @brief Effective pumping speed at chamber
 *
 * 1/S_eff = 1/S_pump + 1/C_connection
 *
 * The connection (piping, valve, baffle) reduces the effective pumping speed
 * at the chamber. This is the most fundamental equation in vacuum system design.
 *
 * @param S_pump_m3_s        Nominal pump speed [m³/s]
 * @param C_connection_m3_s  Conductance of connection [m³/s]
 * @return S_eff [m³/s]
 *
 * Complexity: O(1)
 * Reference: Dushman (1922), O'Hanlon (2003) Ch.4
 */
double effective_pumping_speed(double S_pump_m3_s, double C_connection_m3_s);

/**
 * @brief Throughput (pV flow) in molecular flow
 *
 * Q = C (p₁ - p₂)  [Pa·m³/s]
 *
 * Throughput is conserved in steady-state molecular flow.
 * Q = S_eff · p_chamber
 *
 * @param conductance_m3_s  C
 * @param p1_Pa, p2_Pa     Upstream/downstream pressure [Pa]
 * @return Throughput [Pa·m³/s]
 *
 * Complexity: O(1)
 */
double throughput_molecular(double conductance_m3_s, double p1_Pa, double p2_Pa);

/**
 * @brief Required pump speed for target pressure given gas load
 *
 * S_req = Q_gas_load / p_target
 *
 * @param Q_gas_load_Pa_m3_s  Total gas load (outgassing + leaks + process) [Pa·m³/s]
 * @param p_target_Pa         Target operating pressure [Pa]
 * @return Required pump speed [m³/s]
 */
double required_pump_speed(double Q_gas_load_Pa_m3_s, double p_target_Pa);

#endif /* MOLECULAR_FLUX_H */
