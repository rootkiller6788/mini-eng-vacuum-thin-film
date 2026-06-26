# Knowledge Graph: Thin Film Stress, Adhesion & Film Properties

## L1 Definitions (Complete)
- FilmStress, FilmMaterial, ThinFilm, FilmStack
- AdhesionEnergy, ScratchResult, PeelResult, IndentationDelamResult, BlisterResult, FourPointBendResult
- IndentationData, OliverPharrResult, FilmOnlyProperties
- ThermalHistory, ThermalStressResult, MultilayerThermal
- XRDConfig, XRDSinPsiPoint, XRDStressResult, RamanStressConfig
- CohesiveZoneParams, ChannelCrack, SubcriticalCrack, CyclicDebonding
- HallPetchParams, NixGaoParams, FilmPropertyReference
- CurvatureMeasurement, CombinedStressEstimate

## L2 Core Concepts (Complete)
- Stoney equation (classical & generalized)
- Wafer curvature to stress conversion
- Dupre work of adhesion, Young-Dupre contact angle
- Buckle delamination (Euler buckling of clamped plate)
- Oliver-Pharr nanoindentation (contact depth, area, H, E_r)
- Thermal mismatch stress (biaxial modulus formulation)
- Sin^2(psi) XRD method with and without shear
- Cohesive zone models (Tvergaard-Hutchinson)
- Interface energy release rate, steady-state G
- Eshelby inclusion misfit stress

## L3 Engineering Quantities (Complete)
- Film stress (MPa to GPa), Adhesion energy (0.1-100 J/m^2)
- Hardness H (0.1-100 GPa), Reduced modulus E_r
- von Mises, hydrostatic, deviatoric stress
- Stress intensity factor K_I, energy release rate G
- Biaxial modulus M=E/(1-nu), plane strain modulus
- CTE mismatch, thermal strain, Delta_T
- Critical scratch load (N), peel force (N/m), 4PB load
- X-ray elastic constants S1, S2/2
- Phase angle psi (0-90 deg)
- Decohesion number De = G/Gamma

## L4 Fundamental Laws (Complete)
- Hooke law (biaxial)
- Stoney equation: sigma = E_s*t_s^2/(6*(1-nu_s)*t_f) * Delta_kappa
- Dupre: W_ad = gamma_f + gamma_s - gamma_fs
- Griffith: G >= Gamma
- Oliver-Pharr: H=P_max/A_c, E_r=sqrt(pi)/(2*beta*sqrt(A_c))*S
- Eshelby: sigma = E*epsilon_T*(c/a)
- Matthews-Blakeslee critical thickness
- Nix-Clemens grain coalescence stress
- Dundurs alpha, beta

## L5 Engineering Methods (Complete)
- Stoney curvature measurement and analysis
- Oliver-Pharr with King/Saha-Nix substrate correction
- Hall-Petch and Nix-Gao size effect models
- XRD sin^2(psi) with linear fitting
- Raman stress (uniaxial, biaxial, polarized)
- Scratch/Peel/4PB/Blister/Indentation adhesion testing
- Cohesive zone traction-separation law
- Paris law cyclic debonding
- Multilayer Townsend-Stoney
- FIB-DIC ring-core and slot methods

## L6 Engineering Problems (Complete)
- Wafer bow process control for lithography
- Film stress vs yield criterion
- Coherent epitaxial stress limits
- Delamination risk (safe/low/moderate/critical)
- Critical thickness (buckling, misfit, delamination)
- Channel cracking in brittle films
- Subcritical debonding lifetime prediction
- Thermal cycling fatigue (Coffin-Manson)
- Cu/low-k interconnect reliability
- Multi-level delamination risk assessment

## L7 Applications (Complete)
- Al metallization stress on Si (semiconductor)
- Cu damascene BEOL interconnect
- DLC coating nanoindentation
- TiN wear-resistant coating
- Multilayer TBC stress
- MEMS stress control
- Optical coating curvature
- Atomic peening stress in sputtering
- Stress measurement cross-validation
- Electroplated Cu self-annealing stress

## L8 Advanced Methods (Partial+)
- Tvergaard-Hutchinson cohesive zone model
- Dundurs elastic mismatch parameters
- Mode-adjusted interfacial toughness Gamma(psi)
- Multilayer neutral plane and curvature
- Temperature-dependent CTE integration
- Nix-Gao GND hardness model
- Subcritical cracking kinetics (moisture-assisted)
- Multi-level delamination risk (4 levels)
- Combined multi-method stress measurement

## L9 Research Frontiers (Documented)
- 2D material adhesion (graphene, MoS2, hBN)
- Flexural electronics and strain engineering
- In-situ MOSS stress measurement
- ML interatomic potentials (DeepMD, MACE, NequIP)
- Interface fracture at extreme conditions
- Bio-inspired hierarchical adhesion
