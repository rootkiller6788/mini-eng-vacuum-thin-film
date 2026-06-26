# Knowledge Graph — Mini Kinetic Theory & Mean Free Path

## L1: Definitions

| # | Concept | Definition | C Implementation |
|---|---------|------------|------------------|
| 1 | Maxwell-Boltzmann Distribution | f(v) = 4π(m/(2πkT))^(3/2) v² exp(-mv²/(2kT)) | `mb_speed_pdf()` |
| 2 | Mean Speed | ⟨v⟩ = √(8kT/πm) | `mean_thermal_speed()` |
| 3 | RMS Speed | v_rms = √(3kT/m) | `rms_speed()` |
| 4 | Most Probable Speed | v_mp = √(2kT/m) | `most_probable_speed()` |
| 5 | Mean Free Path | λ = 1/(√2 π d² n) = kT/(√2 π d² p) | `mfp_hard_sphere()` |
| 6 | Collision Cross-Section | σ = πd² | `mfp_hard_sphere()` uses σ |
| 7 | Knudsen Number | Kn = λ/L | `knudsen_number()` |
| 8 | Number Density | n = p/(kT) | `number_density()` |
| 9 | Molecular Impingement Rate | J = p/√(2π m kT) | `hertz_knudsen_flux()` |
| 10 | Collision Frequency | ν = √2 n σ ⟨v⟩ | `collision_frequency_per_molecule()` |
| 11 | Viscosity (kinetic) | η = (1/3)ρ⟨v⟩λ | `viscosity_elementary()` |
| 12 | Thermal Conductivity | κ = (1/3)ρc_v⟨v⟩λ | `thermal_conductivity_elementary()` |
| 13 | Self-Diffusion Coefficient | D = (1/3)⟨v⟩λ | `self_diffusion_elementary()` |
| 14 | Vacuum Regimes | Low/Medium/High/UHV/XHV | `vacuum_level_classify()` |

## L2: Core Concepts

| # | Concept | C Implementation |
|---|---------|------------------|
| 1 | Hard-Sphere Molecular Model | Collision diameters in `kinetic_theory.h` |
| 2 | 3D Velocity Distribution | `mb_velocity_3d_pdf()`, `mb_velocity_3d_sample()` |
| 3 | MB Distribution Moments | `mb_moment()`, `mb_moments_all()` |
| 4 | Cumulative Distribution | `mb_speed_cdf()`, `mb_speed_inv_cdf()` |
| 5 | Energy Distribution g(E) | `mb_energy_pdf()` |
| 6 | Gas-Surface Cosine Emission | `cosine_emission_angular_flux()` |
| 7 | Effusion (Graham/Knudsen) | `effusion_rate()` |
| 8 | Mean Relative Speed | `mean_relative_speed()` |
| 9 | Total Collision Rate Z | `collision_rate_per_volume()` |
| 10 | Continuum vs Molecular Flow | `knudsen_regime_classify()` |

## L3: Engineering Quantities

| # | Quantity | Value/Formula | Implementation |
|---|----------|---------------|----------------|
| 1 | MFP of N₂ at STP | ~68 nm | `mfp_hard_sphere(n_STP, d_N2)` |
| 2 | MFP at 10⁻⁶ Torr | ~50 m | `mfp_from_pressure()` |
| 3 | Loschmidt Constant | 2.687×10²⁵ m⁻³ | `loschmidt_constant()` |
| 4 | Typical η(N₂, 300K) | 1.78×10⁻⁵ Pa·s | `viscosity_sutherland()` |
| 5 | Typical κ(N₂, 300K) | 0.026 W/(m·K) | `thermal_conductivity_sutherland()` |
| 6 | Pr(N₂) ≈ 0.71 | — | `prandtl_number()` |
| 7 | Sc(H₂ in N₂) ≈ 0.7 | — | `schmidt_number()` |
| 8 | Sutherland Constants | N₂: T_ref=300K, S=111K | `sutherland_params_init()` |
| 9 | Vacuum Pressure Boundaries | 100, 0.1, 1e-5, 1e-9 Pa | `vacuum_regime_index()` |
| 10 | Outgassing Rates | SS304: 3×10⁻⁷ Pa·m³/(s·m²) @ 1h | `material_data_init()` |

## L4: Conservation Laws

| # | Law | Kinetic Theory Expression | Implementation |
|---|-----|---------------------------|----------------|
| 1 | Ideal Gas Law | p = nkT (from p = (1/3)nm⟨v²⟩) | `pressure_from_density()` |
| 2 | Energy Equipartition | ⟨E⟩ = (f/2)kT | `mean_kinetic_energy()`, `internal_energy_density()` |
| 3 | Momentum Conservation | η = momentum flux gradient | `viscosity_chapman_enskog()` |
| 4 | Energy Conservation | κ = energy flux gradient | `thermal_conductivity_chapman_enskog()` |
| 5 | Mass Conservation (Fick) | D from gradient transport | `self_diffusion_chapman_enskog()` |
| 6 | Particle Conservation | J_net = J_in - J_out | `effusion_rate_net()` |
| 7 | Boltzmann Equation (BGK) | ∂f/∂t + v·∇f = (f_eq-f)/τ | `bgkRelaxationTime` (Lean) |
| 8 | Elastic Collision Invariants | m₁v₁+m₂v₂ = const, energy const | `elastic_collision_*` (Lean) |

## L5: Engineering Methods

| # | Method | Description | Implementation |
|---|--------|-------------|----------------|
| 1 | MFP from p, T | λ = kT/(√2πd²p) | `mfp_from_pressure()` |
| 2 | Chapman-Enskog Viscosity | η = (5/16)√(πmkT)/(πσ²Ω*) | `viscosity_chapman_enskog()` |
| 3 | Sutherland Viscosity | η(T) = η_ref(T/T_ref)^1.5 (T_ref+S)/(T+S) | `viscosity_sutherland()` |
| 4 | Eucken Correction | κ_poly = κ_mono × factor(γ) | `thermal_conductivity_eucken_correction()` |
| 5 | Pump-Down Equation | p(t) = p₀exp(-St/V) + Q/S | `pumpdown_with_gasload()` |
| 6 | Outgassing Decay | q(t) = q₁(t/t₁)^{-α} | `outgassing_rate_time()` |
| 7 | Vacuum Conductance | C_orifice = A√(kT/(2πm)) | `conductance_orifice()` |
| 8 | Clausing Factor | α(L/d) for tube transmission | `clausing_factor()` |
| 9 | Effective Pumping Speed | 1/S_eff = 1/S + 1/C | `effective_pumping_speed()` |
| 10 | Deposition Throw Distance | L = λ·ln(1/utilization) | `deposition_throw_distance()` |
| 11 | Lennard-Jones MFP | λ_LJ = λ_hs/Ω^(2,2)* | `mfp_lennard_jones()` |
| 12 | Sputtering Yield (Sigmund) | Y(E) = Y_max·(E/E_opt)·exp(1-E/E_opt) | `sputtering_yield_sigmund()` |
| 13 | Knudsen-Langmuir Evaporation | J = α(p_eq-p)/√(2πmkT) | `knudsen_langmuir_evaporation()` |

## L6: Engineering Problems

| # | Problem | Implementation |
|---|---------|----------------|
| 1 | Required vacuum for PVD | `critical_pressure_for_mfp()` |
| 2 | Sputtering process pressure | `process_pressure_recommendation()` |
| 3 | Step coverage estimation | `step_coverage_estimate()`, `bottom_coverage_pvd()` |
| 4 | Film thickness uniformity | `deposition_uniformity()` |
| 5 | Pump sizing for vacuum system | `required_pumping_speed_spec()` |
| 6 | Leak rate detection | `leak_rate_rise()` |
| 7 | Substrate heating from condensation | `condensation_heat_flux()`, `substrate_temperature_rise()` |
| 8 | Multi-source deposition uniformity | `multi_source_thickness()` |

## L7: Applications

| # | Application | Implementation |
|---|-------------|----------------|
| 1 | Semiconductor PVD (Cu seed layer) | `sputter_deposition_rate()` (example 3) |
| 2 | Optical coating (Al evaporation) | `knudsen_cell_beam_flux()` (example 3) |
| 3 | Vacuum system design | `vacuum_system_analyze()` |
| 4 | Plasma etch/reactor MFP | `mfp_electron_neutral()`, `cross_section_e_ar()` |

## L8: Advanced Methods

| # | Topic | Implementation |
|---|-------|----------------|
| 1 | Lennard-Jones collision integrals | `omega22_collision_integral()`, `omega11_collision_integral()` |
| 2 | Variable Hard Sphere (VHS) model | `mfp_variable_hard_sphere()` |
| 3 | Binary gas mixture MFP | `mfp_binary_mixture()`, `mfp_mixture_effective()` |
| 4 | Porous media MFP (Klinkenberg) | `mfp_porous_medium()` |
| 5 | Chapman-Enskog binary diffusion | `binary_diffusion_chapman_enskog()` |
| 6 | Slip/jump boundary conditions | `maxwell_slip_coefficient()`, `temperature_jump_coefficient()` |
| 7 | Wilke mixing rule (formalized) | `wilkeInvMfp` (Lean) |

## L9: Research Frontiers

| # | Topic | Documentation |
|---|-------|---------------|
| 1 | Non-equilibrium VDF / Knudsen layer | `NonEquilibriumVDF`, `bgkRelaxationTime` (Lean) |
| 2 | BGK relaxation-time approximation | `bgkRelaxationTime` (Lean) |
| 3 | Nano-confined gas dynamics | Documented in `kinetic_theory.lean` |
| 4 | Non-Maxwellianity parameter | `nonMaxwellianParameter` (Lean) |
| 5 | Quantum statistical effects (ultracold) | Doc only — see gap-report.md |
