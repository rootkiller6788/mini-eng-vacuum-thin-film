/**
 * @file transport_coefficients.h
 * @brief Transport Coefficients from Kinetic Theory — Viscosity, Thermal Conductivity, Diffusion
 *
 * Reference Textbooks:
 *   - Bird, Stewart, Lightfoot (2007) "Transport Phenomena" Ch.1, Ch.9, Ch.17
 *   - Chapman & Cowling (1970) "The Mathematical Theory of Non-Uniform Gases"
 *   - Hirschfelder, Curtiss, Bird (1954) "Molecular Theory of Gases and Liquids"
 *   - Incropera & DeWitt (2007) "Fundamentals of Heat and Mass Transfer" Ch.6
 *
 * Key Equations (first-order Chapman-Enskog):
 *
 *   Viscosity:              η = (5/16) √(π m kT) / (π d² Ω^(2,2)*)
 *                              ≈ (1/3) ρ ⟨v⟩ λ  (elementary kinetic theory)
 *
 *   Thermal conductivity:   κ = (25/32) √(π m kT) c_v / (π d² m Ω^(2,2)*)
 *                              ≈ (1/3) ρ c_v ⟨v⟩ λ  (elementary)
 *
 *   Self-diffusion:         D = (3/8) √(π m kT) / (π d² n m Ω^(1,1)*)
 *                              ≈ (1/3) ⟨v⟩ λ  (elementary)
 *
 *   Sutherland viscosity:   η(T) = η_ref (T/T_ref)^(3/2) (T_ref+S)/(T+S)
 *
 * Dimensionless Numbers:
 *   Prandtl:   Pr = η c_p / κ    (momentum/thermal diffusivity ratio)
 *   Schmidt:   Sc = η / (ρ D)    (momentum/mass diffusivity ratio)
 *   Lewis:     Le = α / D = Sc/Pr
 *
 * Course Mapping:
 *   - MIT 2.005: Transport property prediction
 *   - Stanford ME 346A: Gas transport from molecular theory
 *   - Berkeley ME 105: Kinetic theory of transport
 *   - 清华 传热学: 气体导热微观理论
 *   - ETH 151-0111: Transport phenomena fundamentals
 */

#ifndef TRANSPORT_COEFFICIENTS_H
#define TRANSPORT_COEFFICIENTS_H

/* =========================================================================
 * Sutherland Parameters for Common Gases
 * ========================================================================= */

typedef struct {
    const char *name;
    double eta_ref_Pa_s;     /**< Reference viscosity [Pa·s] */
    double T_ref_K;          /**< Reference temperature [K] */
    double S_K;              /**< Sutherland constant [K] */
    double k_ref_W_mK;       /**< Reference thermal conductivity [W/(m·K)] */
    double Pr_ref;           /**< Reference Prandtl number */
} SutherlandParams;

/* =========================================================================
 * Transport Properties Result Structure
 * ========================================================================= */

typedef struct {
    double viscosity_Pa_s;
    double thermal_conductivity_W_mK;
    double self_diffusion_m2_s;
    double thermal_diffusivity_m2_s;
    double kinematic_viscosity_m2_s;
    double prandtl_number;
    double schmidt_number;
    double lewis_number;
    double mean_free_path_m;
    double mean_speed_m_s;
} TransportProperties;

/* =========================================================================
 * Collision Integrals — L4 Conservation Laws, L8 Advanced
 * ========================================================================= */

/**
 * @brief Omega^(2,2)* collision integral (Neufeld empirical fit)
 *
 * Used for viscosity and thermal conductivity calculations.
 * Ω^(2,2)*(T*) from Neufeld, Jantzen, Aziz (1972) correlation.
 *
 * @param T_star  Reduced temperature T* = kT/ε
 * @return Ω^(2,2)* [dimensionless]
 *
 * Complexity: O(1)
 * Reference: Neufeld et al. (1972), J. Chem. Phys. 57, 1100
 */
double omega22_collision_integral(double T_star);

/**
 * @brief Omega^(1,1)* collision integral (Neufeld empirical fit)
 *
 * Used for diffusion coefficient calculations.
 *
 * @param T_star  Reduced temperature T* = kT/ε
 * @return Ω^(1,1)* [dimensionless]
 *
 * Complexity: O(1)
 */
double omega11_collision_integral(double T_star);

/* =========================================================================
 * Viscosity — L1 Definitions, L4 Conservation (Momentum Transfer)
 * ========================================================================= */

/**
 * @brief Viscosity from elementary kinetic theory
 *
 * η = (1/3) n m ⟨v⟩ λ = (1/3) ρ ⟨v⟩ λ
 *
 * Simple estimate, typically within ~20% of experimental values.
 *
 * @param mass_kg        Molecular mass [kg]
 * @param temperature_K  Temperature [K]
 * @param collision_diameter_m  d [m]
 * @return η [Pa·s]
 *
 * Complexity: O(1)
 * Reference: Maxwell (1860) — first kinetic theory of viscosity
 */
double viscosity_elementary(double mass_kg, double temperature_K,
                            double collision_diameter_m);

/**
 * @brief Viscosity from first-order Chapman-Enskog theory
 *
 * η = (5/16) √(π m kT) / (π d² Ω^(2,2)*(T*))
 *
 * More accurate than elementary theory. Uses Neufeld correlation for Ω^(2,2)*.
 * For Lennard-Jones gases, use σ for d and Ω^(2,2)* correction.
 *
 * @param mass_kg        Molecular mass [kg]
 * @param temperature_K  Temperature [K]
 * @param epsilon_K      LJ ε/kB [K]
 * @param sigma_m        LJ σ [m]
 * @return η [Pa·s]
 *
 * Complexity: O(1)
 * Reference: Chapman & Cowling (1970), Eq. 9.3
 */
double viscosity_chapman_enskog(double mass_kg, double temperature_K,
                                double epsilon_K, double sigma_m);

/**
 * @brief Viscosity using Sutherland's law
 *
 * η(T) = η_ref · (T/T_ref)^(3/2) · (T_ref + S) / (T + S)
 *
 * Widely used in aerodynamics and gas dynamics.
 *
 * @param temperature_K  Temperature [K]
 * @param ref            Sutherland parameters (eta_ref, T_ref, S)
 * @return η [Pa·s]
 *
 * Complexity: O(1)
 * Reference: Sutherland (1893), Phil. Mag. 36, 507
 */
double viscosity_sutherland(double temperature_K, const SutherlandParams *ref);

/* =========================================================================
 * Thermal Conductivity — L1 Definitions, L4 Conservation (Energy Transfer)
 * ========================================================================= */

/**
 * @brief Thermal conductivity from elementary kinetic theory
 *
 * κ = (1/3) n m c_v ⟨v⟩ λ = (1/3) ρ c_v ⟨v⟩ λ
 *
 * c_v is specific heat per molecule. For monatomic: c_v = (3/2)k/m per unit mass.
 *
 * @param mass_kg          Molecular mass [kg]
 * @param temperature_K    Temperature [K]
 * @param collision_diameter_m  d [m]
 * @param degrees_of_freedom  f (3 for monatomic, 5 for diatomic...)
 * @return κ [W/(m·K)]
 *
 * Complexity: O(1)
 */
double thermal_conductivity_elementary(double mass_kg, double temperature_K,
                                       double collision_diameter_m,
                                       unsigned int degrees_of_freedom);

/**
 * @brief Thermal conductivity from Chapman-Enskog (monatomic gas)
 *
 * κ = (25/32) √(π m kT) c_v / (π σ² m Ω^(2,2)*)
 *
 * For monatomic: c_v = (3/2)k/m per unit mass. The Eucken correction
 * extends this to polyatomic gases.
 *
 * @param mass_kg, temperature_K, epsilon_K, sigma_m  Gas properties
 * @return κ [W/(m·K)]
 *
 * Complexity: O(1)
 */
double thermal_conductivity_chapman_enskog(double mass_kg, double temperature_K,
                                           double epsilon_K, double sigma_m);

/**
 * @brief Eucken correction for polyatomic thermal conductivity
 *
 * κ = κ_mono · [1 + (9/4 - 5/(2γ))(c_p/c_v - 1)]
 *
 * Accounts for internal degrees of freedom (rotation, vibration)
 * contributing to energy transport.
 *
 * @param k_mono        Monatomic κ [W/(m·K)]
 * @param gamma         Adiabatic index c_p/c_v
 * @return κ_poly [W/(m·K)]
 *
 * Complexity: O(1)
 * Reference: Eucken (1913), Hirschfelder (1957)
 */
double thermal_conductivity_eucken_correction(double k_mono, double gamma);

/**
 * @brief Thermal conductivity from Sutherland parameters
 *
 * Same functional form as viscosity, with different reference values.
 *
 * @param temperature_K  Temperature [K]
 * @param k_ref_W_mK     Reference conductivity at T_ref
 * @param T_ref_K        Reference temperature [K]
 * @param S_K            Sutherland constant [K]
 * @return κ [W/(m·K)]
 */
double thermal_conductivity_sutherland(double temperature_K,
                                       double k_ref_W_mK, double T_ref_K,
                                       double S_K);

/* =========================================================================
 * Diffusion — L1 Definitions, L4 Fick's Law Connection
 * ========================================================================= */

/**
 * @brief Self-diffusion coefficient from elementary kinetic theory
 *
 * D = (1/3) ⟨v⟩ λ
 *
 * @param mass_kg        Molecular mass [kg]
 * @param temperature_K  Temperature [K]
 * @param collision_diameter_m  d [m]
 * @param pressure_Pa    Pressure [Pa] (used for n = p/kT)
 * @return D [m²/s]
 *
 * Complexity: O(1)
 */
double self_diffusion_elementary(double mass_kg, double temperature_K,
                                 double collision_diameter_m,
                                 double pressure_Pa);

/**
 * @brief Self-diffusion from Chapman-Enskog
 *
 * D = (3/8) √(π k³ T³ / m) / (π p σ² Ω^(1,1)*)
 *
 * @param mass_kg, temperature_K, epsilon_K, sigma_m, pressure_Pa
 * @return D [m²/s]
 *
 * Complexity: O(1)
 */
double self_diffusion_chapman_enskog(double mass_kg, double temperature_K,
                                     double epsilon_K, double sigma_m,
                                     double pressure_Pa);

/**
 * @brief Binary diffusion coefficient for gas pair
 *
 * D_AB = (3/16) √(2π k³ T³ / μ_AB) / (π p σ_AB² Ω^(1,1)*_AB)
 *
 * where μ_AB is the reduced mass, σ_AB = (σ_A + σ_B)/2,
 * ε_AB = √(ε_A ε_B) (geometric mean).
 *
 * @param mass_A, mass_B        Molecular masses [kg]
 * @param temperature_K         Temperature [K]
 * @param epsilon_AB_K          ε_AB/kB [K]
 * @param sigma_AB_m            σ_AB [m]
 * @param pressure_Pa           Pressure [Pa]
 * @return D_AB [m²/s]
 *
 * Complexity: O(1)
 */
double binary_diffusion_chapman_enskog(double mass_A, double mass_B,
                                       double temperature_K,
                                       double epsilon_AB_K, double sigma_AB_m,
                                       double pressure_Pa);

/* =========================================================================
 * Dimensionless Transport Numbers — L3 Engineering Quantities
 * ========================================================================= */

/**
 * @brief Prandtl number Pr = η c_p / κ = ν / α
 *
 * Ratio of momentum diffusivity to thermal diffusivity.
 * For monatomic gases: Pr ≈ 2/3 (Eucken).
 * For diatomic gases: Pr ≈ 0.71.
 *
 * @param viscosity_Pa_s     η
 * @param cp_J_kgK           c_p [J/(kg·K)]
 * @param thermal_cond_W_mK  κ [W/(m·K)]
 * @return Pr [dimensionless]
 *
 * Complexity: O(1)
 */
double prandtl_number(double viscosity_Pa_s, double cp_J_kgK,
                      double thermal_cond_W_mK);

/**
 * @brief Schmidt number Sc = η / (ρ D) = ν / D
 *
 * Ratio of momentum diffusivity to mass diffusivity.
 * For gases: Sc ≈ 0.7-0.8.
 *
 * @param viscosity_Pa_s     η
 * @param density_kg_m3      ρ [kg/m³]
 * @param diffusion_m2_s     D [m²/s]
 * @return Sc [dimensionless]
 *
 * Complexity: O(1)
 */
double schmidt_number(double viscosity_Pa_s, double density_kg_m3,
                      double diffusion_m2_s);

/**
 * @brief Lewis number Le = α / D = Sc / Pr
 *
 * Ratio of thermal diffusivity to mass diffusivity.
 * For gases: Le ≈ 1.
 *
 * @param thermal_diffusivity_m2_s  α
 * @param diffusion_m2_s            D
 * @return Le [dimensionless]
 *
 * Complexity: O(1)
 */
double lewis_number(double thermal_diffusivity_m2_s, double diffusion_m2_s);

/**
 * @brief Thermal diffusivity α = κ / (ρ c_p)
 *
 * @param thermal_cond_W_mK  κ
 * @param density_kg_m3      ρ
 * @param cp_J_kgK           c_p
 * @return α [m²/s]
 *
 * Complexity: O(1)
 */
double thermal_diffusivity(double thermal_cond_W_mK, double density_kg_m3,
                           double cp_J_kgK);

/**
 * @brief Kinematic viscosity ν = η / ρ
 *
 * @param viscosity_Pa_s   η
 * @param density_kg_m3    ρ
 * @return ν [m²/s]
 *
 * Complexity: O(1)
 */
double kinematic_viscosity(double viscosity_Pa_s, double density_kg_m3);

/* =========================================================================
 * Comprehensive Transport — L6 Engineering Problems
 * ========================================================================= */

/**
 * @brief Compute all transport properties for a gas in one call
 *
 * Uses Chapman-Enskog with Lennard-Jones parameters for best accuracy.
 *
 * @param mass_kg        Molecular mass [kg]
 * @param temperature_K  Temperature [K]
 * @param pressure_Pa    Pressure [Pa]
 * @param epsilon_K      LJ ε/kB [K]
 * @param sigma_m        LJ σ [m]
 * @param gamma          Adiabatic index (for Eucken correction)
 * @param props          Output structure
 * @return 0 on success, -1 on invalid input
 */
int transport_properties_compute(double mass_kg, double temperature_K,
                                 double pressure_Pa,
                                 double epsilon_K, double sigma_m,
                                 double gamma,
                                 TransportProperties *props);

/**
 * @brief Initialize Sutherland parameters for a common gas
 *
 * @param out    Output params
 * @param name   "N2","O2","Ar","H2","He","CO2","H2O","Air","Xe","CH4"
 * @return 0 on success, -1 if unknown
 */
int sutherland_params_init(SutherlandParams *out, const char *name);

#endif /* TRANSPORT_COEFFICIENTS_H */
