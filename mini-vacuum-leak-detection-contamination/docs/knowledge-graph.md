# Knowledge Graph - Vacuum Leak Detection & Contamination

## L1: Definitions (Complete)
- LeakMechanism enum: 12 leak types
- LeakGeometry enum: 12 geometry types
- FlowRegime enum: 6 flow regimes
- VacuumLevel enum: 6 vacuum levels
- ContaminationType enum: 9 contamination types
- ContaminationSeverity enum: 5 levels
- LeakGeometryDescriptor struct
- LeakSpecification struct
- GasSpecies struct (8 species in DB)
- VacuumChamber struct
- VacuumMaterial struct (8 materials in DB)
- ParticleSizeBin struct
- ParticulateContamination struct
- MolecularSpecies/MolecularContamination structs
- IonicSpecies/IonicContamination structs
- MetallicSpecies/MetallicContamination structs
- CleanroomClass struct (ISO 14644-1)
- LeakDetectionMethod enum: 14 methods
- PumpType enum: 12 types
- GaugeType enum: 11 types

## L2: Core Concepts (Complete)
- Leak detection taxonomy
- Contamination control hierarchy
- Vacuum material selection
- Pump selection and matching
- Gauge selection by pressure range
- RGA analysis methodology
- TDS analysis methodology
- Helium detection modes (vacuum/sniffer)
- Cleanroom classification system
- Bayesian leak localization concept
- Monte Carlo vacuum simulation concept

## L3: Engineering Quantities (Complete)
- Leak rates: torr.L/s, Pa.m3/s, atm.cm3/s, sccs
- Outgassing rates: Pa.m3/(s.m2)
- Conductance: m3/s
- Pumping speed: m3/s
- ISO 14644 particle limits per class
- SEMI F-61 leak limits
- AVS standard leak calibration
- NIST traceable calibration factors
- Gas kinetic diameters (Lennard-Jones sigma)
- Viscosity (Sutherland formula)
- Mean free path (kinetic theory)

## L4: Conservation Laws (Complete)
- Mass conservation in pumpdown
- Gas throughput continuity: Q = C(P1-P2)
- Series/parallel conductance laws
- Knudsen number flow regime determination
- Molecular flow: Kn > 10
- Viscous flow: Kn < 0.01
- Transition flow: 0.01 < Kn < 10

## L5: Engineering Methods (Complete)
- Helium spray probe method
- Helium sniffer probe method
- Pressure rise/decay method
- Bubble test method
- Halogen detector method
- Ultrasonic detection
- RGA spectrum analysis
- TDS spectrum generation
- Cross-correlation location
- Gaussian plume dispersion
- Bayesian posterior update
- Monte Carlo DSMC
- Fuzzy logic classification
- Metropolis-Hastings MCMC

## L6: Engineering Problems (Complete)
- Helium leak detection example
- Contamination control example
- Vacuum chamber design example

## L7: Applications (Complete)
- Semiconductor fab vacuum (TSMC/Samsung 5nm)
- Space simulation (NASA-STD-7002)
- EUV lithography (ASML)
- PEM fuel cell (Toyota Mirai)
- Rocket turbopump seals (SpaceX)
- Battery pack seals (Tesla)
- Maglev vacuum tunnel (Hyperloop)
- Lunar sample storage (NASA Apollo)
- Aircraft fuel tank inerting (Boeing 747)
- Nuclear containment (Fukushima)
- ITER fusion vacuum
- LHC beam pipe (CERN)

## L8: Advanced Methods (Complete)
- Bayesian leak localization
- Monte Carlo DSMC
- Markov chain contamination
- Fuzzy logic classification
- MCMC parameter estimation
- Gaussian process regression
- Game of Life contamination model
- Agent-based spread
- Girvan-Newman network detection
- Time-varying Lyapunov control
- Kalman filter estimation
- Categorical morphisms

## L9: Research Frontiers (Partial)
- Quantum-limited leak detection (shot noise, Heisenberg limit)
- NV center diamond magnetometry
- SQUID-based detection
- Atom interferometry
