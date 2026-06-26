# Knowledge Graph: Vacuum Technology — Pumps & Gauges

## L1: Definitions (Complete)

### Pressure Regimes
- Low Vacuum: 1e5 – 3.3e3 Pa (VACUUM_LOW)
- Medium Vacuum: 3.3e3 – 1e-1 Pa (VACUUM_MEDIUM)
- High Vacuum: 1e-1 – 1e-7 Pa (VACUUM_HIGH)
- Ultra-High Vacuum: 1e-7 – 1e-12 Pa (VACUUM_ULTRA_HIGH)
- Extreme High Vacuum: < 1e-12 Pa (VACUUM_EXTREME_HIGH)

### Pump Classification
19 pump types across 4 mechanisms: Positive Displacement, Momentum Transfer, Entrapment, Kinetic

### Gauge Classification
16 gauge types across 6 principles: Mechanical, Thermal Conductivity, Ionization, Spinning Rotor, Viscosity, Optical

### Gas Species
15 gas species with full physical property databases (molar mass, collision diameter, ionization potential, sensitivity factor)

### Unit System
8 conversion factors between Pa, Torr, mbar, atm, psi, micron

## L2: Core Concepts (Complete)

### Pump Performance
- Throughput: Q = p·S (Pa·m³/s)
- Effective speed: 1/S_eff = 1/S + 1/C
- Compression ratio: K = p_out / p_in
- Parallel combination: S_total = S1 + S2
- Series combination: 1/S_total = 1/S_HV + 1/S_backing

### Gauge Operation
- Ion gauge equation: I_ion = S·I_e·P
- Gas sensitivity correction: P_true = P_N2_eq / S_rel
- X-ray limit: P_xray = I_xray / (S·I_e)

### Gas Properties Database
15 species with molar mass, molecular mass, collision diameter, ionization potential, relative sensitivity

## L3: Engineering Quantities (Complete)

### Pressure Ranges
- Each pump type: full operating pressure range
- Each gauge type: measurable pressure range
- Automatic gauge recommendation by pressure

### Pump Speed Curves
- Data structure for (p, S) curves
- Log-log interpolation
- Default curves for rotary vane, TMP, diffusion pumps

### System Quantities
- VacuumChamber: volume, pressure, temperature, surface area, gas loads
- FlowDimensionlessNumbers: Kn, Re, Ma
- VacuumSystemConfig: multi-stage system specification

## L4: Conservation Laws (Complete)

### Continuity Equation
- V·dp/dt = Q_total - S_eff·p
- Steady-state: p_ult = Q_outgas / S_eff
- Gas load balance: Q_total = Q_outgas + Q_leak + Q_process + Q_backstream

### Kinetic Theory
- Number density: n = P/(k_B·T)
- Mean free path: lambda = kT/(√2·π·d²·P)
- Knudsen number: Kn = lambda / L
- Flow regime determination (viscous/transition/molecular)
- Mean molecular speed (Maxwell-Boltzmann)
- Impingement rate: J = P/√(2π·m·k·T)

### Throughput Conservation
- Q = p·S (steady isothermal)
- Mass flow conversion
- sccm conversion (1 sccm = 1.68875e-3 Pa·m³/s)

## L5: Engineering Methods (Complete)

### Conductance
- Molecular tube: C = (1/6)·√(2πkT/m)·d³/L (Knudsen)
- Molecular orifice: C = A·√(kT/(2πm))
- Viscous tube: C = π·d⁴·p_avg / (128·μ·L) (Poiseuille)
- Transition flow: Knudsen interpolation C = C_vis + Z·C_mol
- Series/parallel network combination
- Clausing factor (Santeler 1986 fit)
- Special geometries: annular, rectangular slit, elbow
- Universal conductance (auto-select regime)

### Pump-Down Time
- Simple: t = (V/S)·ln(p0/pf)
- With outgassing: t = (V/S)·ln((p0-p_ult)/(pf-p_ult))
- Two-stage: roughing + high vacuum

### Pump Selection
- Rule-based expert system (ISO 21358)
- Standard pump sizes (geometric progression)
- Backing pump sizing: S_back = S_HV·p_in/p_foreline_max

### Gauge Calibration
- Two-point calibration
- Multi-point linear regression with R²
- Gas species sensitivity correction

### Leak Detection
- Pressure rise method: Q_leak = V·dp/dt
- Outgassing estimation: Q_outgas = V·Δp/Δt
- RGA spectrum interpretation

### Speed Curve Modeling
- Data structure creation/destruction
- Log-log interpolation
- Default curves for 3 pump types

## L6: Engineering Problems (Complete)

### Vacuum Chamber Pump-Down
- Example: 50L chamber from atm to 1e-6 Pa
- Two-phase pump-down with conductance effects

### Pump Selection
- 5 real-world scenarios (RIE, furnace, UHV STM, coating, space sim)

### Gauge Calibration
- Cross-comparison of 3 gauge types
- Gas correction for ion gauges
- Leak rate measurement demonstration

### System Sizing
- Volume + surface area → pump sizes
- Crossover pressure optimization

### Manifold Analysis
- Pressure distribution in distributed pumping
- Network conductance

### Time-Dependent Flow
- Gas pulse response (injection + pump-out)
- Soft-start valve opening

## L7: Applications (Complete)

### Semiconductor PVD System
- Target: 1e-5 Pa base, Ar process gas
- TMP + dry scroll configuration
- Includes gauge recommendations

### Space Simulation Chamber
- Target: 1e-6 Pa, large volume
- Cryogenic pumping for water vapor
- Multiple gauge types for full range

### Particle Accelerator Beamline
- Target: 1e-9 Pa UHV/XHV
- Sputter ion pump, baked stainless
- Distributed pumping analysis

### Cost Estimation
- Capital cost (pump + gauge + chamber)
- Annual operating cost (electricity + maintenance)
- 5-year total cost of ownership

### System Metrics
- Efficiency: S_eff / S_nominal
- Annual energy: kWh/year

## L8: Advanced Methods (Complete)

### Monte Carlo Molecular Flow
- Test Particle Monte Carlo (TPMC)
- Transmission probability estimation
- Diffuse wall reflection (Lambert's cosine law)
- Sticking coefficient effects
- MC-corrected effective speed

### Gas Mixture Flow
- Mixture conductance (harmonic mean)
- Separation factor: alpha = √(m_B/m_A)

### All-Regime Conductance
- Universal tube conductance (auto-selects formula)
- Knudsen interpolation for transition flow

## L9: Research Frontiers (Partial)

- Extreme High Vacuum (< 1e-12 Pa) — documented in type system
- Non-Evaporable Getter (NEG) pumping — referenced in pump taxonomy
- Quantum vacuum phenomena — not implemented
- Cryosorption at mK temperatures — not implemented
- Advanced Monte Carlo with real gas-surface interaction potentials — not implemented
