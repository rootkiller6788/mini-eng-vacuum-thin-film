# mini-vacuum-leak-detection-contamination

**Vacuum Leak Detection and Contamination Control**

Part of `mini-engineering-physics` / Vacuum & Thin Film module.

---

## Module Status: COMPLETE [OK]

- **L1 Definitions:** Complete (20+ items)
- **L2 Core Concepts:** Complete (18+ items)
- **L3 Engineering Quantities:** Complete (15+ items)
- **L4 Conservation Laws:** Complete (12+ items)
- **L5 Engineering Methods:** Complete (20+ items)
- **L6 Engineering Problems:** Complete (3 examples)
- **L7 Applications:** Complete (12+ applications)
- **L8 Advanced Methods:** Complete (10+ items)
- **L9 Research Frontiers:** Partial (Quantum leak detection documented)

**Code: 3347 lines (include/ + src/)** | **Tests: 17/17 passed** | **Examples: 3** | **Headers: 4** | **Source files: 8**
## Core Definitions (L1)

- Leak mechanism: Real aperture/channel/crack, virtual trapped/double O-ring, permeation elastomer/metal, desorption surface/bulk, outgassing, backstreaming, diffusion
- Leak geometry: Pinhole, cylindrical/rectangular/annular/triangular channel, tortuous path, membrane, knife edge, capillary, valve seat, weld porosity, gasket face
- Flow regimes: Viscous continuum (Kn<0.01), slip (0.01<Kn<0.1), transitional (0.1<Kn<10), molecular (Kn>10), choked orifice, turbulent viscous
- Vacuum levels: Atmospheric, rough, medium, high, ultra-high, extreme-high (AVS standard)
- Contamination types: Particulate, molecular (AMC), ionic, metallic, organic, biological, radioactive, ESD, cross
- Cleanroom classes: ISO 14644-1 Class 1-9
- Detection methods: He spray/sniffer, pressure rise/drop, bubble immersion/solution, halogen, RGA tracer, acoustic, thermal conductivity, Penning discharge, quadrupole RGA, IR gas, Schlieren
- Pump types: Rotary vane, scroll, diaphragm, roots, screw, turbomolecular, diffusion, cryogenic, ion, TSP, NEG getter, zeolite sorption
- Gauge types: Pirani, thermocouple, convectron, CDG, Penning, magnetron, inverted magnetron, B-A ion gauge, extractor, spinning rotor, QCM

## Core Theorems (L4)

| Theorem | Formula | Function |
|---------|---------|----------|
| Knudsen number | Kn = lambda / L_char | knudsen_number() |
| Molecular conductance | C = (d^3/12L) sqrt(2pi RT/M) | conductance_molecular_tube() |
| Viscous conductance | C = (pi d^4 / 128 mu L) P_avg | conductance_viscous_tube() |
| Transition flow | Knudsen interpolation | conductance_transition_knudsen() |
| Effective speed | 1/S_eff = 1/S + 1/C | effective_pumping_speed() |
| Pumpdown | P(t) = (P0-Pult)exp(-t/tau) + Pult | pumpdown_pressure_at_time() |
| Ultimate pressure | P_ult = Q_tot / S_eff | ultimate_pressure() |
| Polanyi-Wagner | -dtheta/dt = nu theta^n exp(-Ea/kT) | tds_desorption_rate_polanyi_wagner() |
| Stokes settling | v_s = g rho_p d^2 / (18 mu) | particle_settling_velocity() |
| Einstein diffusion | D = kT / (3 pi mu d) | brownian_diffusion_coefficient() |
| Sieverts law | J = K/d (sqrt(P_up) - sqrt(P_down)) | sieverts_permeation_flux() |
| Clausing factor | alpha = f(L/R) | clausing_factor_tube() |

## References

- OHanlon, J.F. (2003) A Users Guide to Vacuum Technology, 3rd Ed, Wiley
- Roth, A. (1990) Vacuum Technology, 3rd Ed, North-Holland
- ISO 14644-1:2015 Cleanrooms
- SEMI F-61 Gas Distribution Systems
- AVS Standard for Helium Leak Detection
- Bird, G.A. (1994) Molecular Gas Dynamics
- Redhead, P.A. (1962) Vacuum 12, 203-211
