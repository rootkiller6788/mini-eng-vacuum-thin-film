# Knowledge Graph -- Sputtering & Evaporation Deposition

## L1: Definitions

| Term | Symbol | Definition |
|------|--------|------------|
| Sputtering Yield | Y | Average atoms ejected per incident ion |
| Ion Energy | E | Kinetic energy of incident ion [eV] |
| Surface Binding Energy | Us | Energy to remove surface atom [eV] |
| Reduced Energy | epsilon | Lindhard dimensionless energy parameter |
| Nuclear Stopping Cross-section | Sn(epsilon) | Energy loss rate to atomic collisions |
| Energy Transfer Factor | gamma | 4*M1*M2/(M1+M2)^2, max energy fraction transferred |
| Sputter Threshold Energy | E_th | Minimum ion energy to eject an atom [eV] |
| Vapor Pressure | P_vap | Equilibrium pressure of evaporant [Pa] |
| Evaporation Flux | Phi | Mass flux from evaporant surface [kg/(m2*s)] |
| Cosine Emission Law | I(phi)=I0*cos(phi) | Knudsen angular distribution |
| Sticking Coefficient | alpha | Probability incident atom remains on surface |
| Step Coverage | SC | t_bottom/t_top ratio in surface features |
| Conformality | C | min(t)/max(t) in feature cross-section |
| Deposition Rate | R | Film thickness growth rate [m/s] or [A/s] |
| Tooling Factor | TF | QCM/substrate thickness ratio for calibration |

## L2: Core Concepts

| Concept | Description | Implementation |
|---------|-------------|----------------|
| Sigmund Linear Cascade | Theory of sputtering yield from binary collisions | sput_sigmund_yield() |
| Hertz-Knudsen Evaporation | Kinetic theory of free evaporation into vacuum | evap_hertz_knudsen_flux() |
| Cosine Law Deposition | Geometric thickness distribution from point/area sources | prof_cosine_point_source() |
| Sauerbrey QCM | Piezoelectric mass sensing for rate monitoring | dep_qcm_frequency_shift() |
| Z-match Correction | Acoustic impedance correction for thick QCM films | dep_qcm_thickness_z_match() |
| Ballistic Step Coverage | Line-of-sight deposition in trenches | prof_ballistic_step_coverage() |
| Movchan-Demchishin Zones | Film microstructure vs T_sub/T_melt | dep_density_ratio() |
| Magnetron Sputtering | Magnetic confinement for enhanced plasma density | sput_magnetron_rate() |
| Reactive Sputtering | Compound film formation (e.g., TiN) | sput_reactive_critical_flow() |
| Optical Monitoring | Thin-film interference for thickness measurement | optical_reflectance() |

## L3: Engineering Quantities

| Quantity | Typical Range | Context |
|----------|---------------|---------|
| Sputtering yield (Ar+ on Cu, 500 eV) | 1-3 atoms/ion | DC magnetron |
| Sputtering yield (Ar+ on W, 500 eV) | 0.3-0.8 atoms/ion | Low-yield material |
| Evaporation rate (Al, 1400 K) | 1-100 A/s | Thermal boat |
| Evaporation rate (Au, 1700 K) | 10-100 A/s | E-beam |
| Base pressure (thermal evap) | 1e-6 - 1e-4 Pa | High vacuum |
| Process pressure (sputtering) | 0.1 - 1 Pa | Ar working gas |
| QCM sensitivity (6 MHz) | ~0.1 Hz per monolayer | AT-cut quartz |
| Step coverage (AR=1) | 0.5-0.8 | PVD, no collimation |
| Step coverage (AR=5) | 0.05-0.2 | PVD, no collimation |
| Film uniformity (planetary) | < 2% variation | Optical coatings |
| Target utilization | 20-40% | Planar magnetron |

## L4: Conservation Laws

| Law | Equation | Application |
|-----|----------|-------------|
| Energy conservation in cascade | E_damage + E_ionization = E_incident | Sputtering yield |
| Mass conservation in deposition | dm_film/dt = Phi * A_sub * alpha | Film growth |
| Lindhard energy partition | epsilon = f(Z1,Z2,M1,M2,E) | Nuclear stopping |
| Sigmund yield formula | Y = 0.042 * alpha * Sn(eps) / Us | Sputtering |
| Hertz-Knudsen equation | Phi = alpha_v * (P_eq - P) / sqrt(2*pi*M*R*T) | Evaporation |
| Sauerbrey equation | df = -2*f0^2*dm_A / sqrt(rho_q*mu_q) | QCM |
| Clausius-Clapeyron | ln(P2/P1) = -(H_vap/R)*(1/T2 - 1/T1) | Vapor pressure |
| Knudsen cosine law | dI/dOmega = I0 * cos(phi) / pi | Angular emission |
| Kinchin-Pease model | N_d = 0.8 * E_damage / (2*E_d) | Radiation damage |

## L5: Engineering Methods

| Method | Description | Implementation |
|--------|-------------|----------------|
| Linear Arrhenius fit for Ea | (Not sputtering-specific, but analogous) | arrhenius_fit_linear() |
| Antoine vapor pressure | log10(P) = A - B/(T+C) | evap_vapor_pressure_antoine() |
| ZBL nuclear stopping | Universal interatomic potential | sput_nuclear_stopping() |
| Yamamura angular yield | Y(theta) = Y0 * cos(theta)^(-f) * exp(...) | sput_angular_yield() |
| PID rate control | Feedback control for deposition rate | pid_compute() |
| EMA filtering | Exponential moving average for noise reduction | rate_ema_filter() |
| Z-match QCM | Acoustic impedance correction | dep_qcm_thickness_z_match() |
| Planetary rotation averaging | Time-averaged thickness for uniformity | prof_planetary_distribution() |
| Berg reactive sputtering model | Target poisoning dynamics | sput_reactive_critical_flow() |
| Swanepoel envelope method | n,k determination from R,T spectra | optical_determine_n() |

## L6: Engineering Problems

| Problem | Key Physics | Solution Approach |
|---------|-------------|-------------------|
| Target material selection | Sputtering yield vs. binding energy | Sigmund + Matsunami yield comparison |
| Deposition rate calibration | QCM tooling factor | dep_tooling_factor() |
| Thickness uniformity | Cosine law + rotation | prof_planetary_distribution() |
| Step coverage in vias | Ballistic line-of-sight | prof_ballistic_step_coverage() |
| Source temperature setting | Inverse Hertz-Knudsen | evap_source_temperature() |
| Film contamination control | Impingement/deposition flux ratio | dep_contamination_ratio() |
| Target utilization | Erosion profile integration | sput_target_utilization() |
| Optical endpoint detection | Turning point monitoring | optical_monitor_read() |
| Process capability (Cpk) | Statistical process control | dep_process_capability() |

## L7: Applications

| Application | Industry | Key Technologies |
|-------------|----------|------------------|
| Semiconductor metallization | Intel, TSMC, Samsung | DC magnetron sputtering (Al, Cu, Ti, TiN) |
| Optical coatings | Zeiss, Nikon, Leybold | E-beam evaporation + ion assist |
| MEMS structural layers | Bosch, ST Micro | Poly-Si, SiO2 sputtering |
| Hard coatings (TiN, CrN) | Oerlikon Balzers | Reactive magnetron sputtering |
| Transparent conductors (ITO) | Display industry | RF magnetron sputtering |
| Magnetic thin films (Co, NiFe) | Seagate, Western Digital | DC/RF sputtering |
| Solar cell contacts | First Solar, SunPower | Thermal evaporation (Al, Ag) |

## L8: Advanced Methods

| Method | Description |
|--------|-------------|
| Ionized PVD (I-PVD) | Metal ions directed into high-AR features |
| High-Power Impulse Magnetron Sputtering (HiPIMS) | High ionization fraction for dense films |
| Collimated sputtering | Physical collimator for directional flux |
| Ion Beam Sputtering (IBS) | Independent ion source + target |
| Molecular Beam Epitaxy (MBE) | Ultra-pure evaporation in UHV |
| Pulsed Laser Deposition (PLD) | Laser ablation for complex oxides |
| Atomic Layer Deposition (ALD) | Self-limiting surface reactions (comparison) |

## L9: Frontiers

| Topic | Status |
|-------|--------|
| HiPIMS plasma dynamics | Active research |
| Nanoparticle generation by sputtering | Gas aggregation sources |
| In-situ stress monitoring during growth | Wafer curvature + MOSS |
| Machine learning for rate control | Neural network PID |
| Room-temperature superconducting films | MgB2, hydrides by PVD |
