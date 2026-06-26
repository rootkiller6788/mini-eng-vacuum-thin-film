# mini-vacuum-technology-pump-gauge

**Vacuum Technology: Pumps and Gauges**

Part of `mini-engineering-physics` / Vacuum & Thin Film module.

---

## Module Status: COMPLETE ✅

- **L1 Definitions:** Complete (34 items: 5 regimes, 19 pump types, 16 gauge types, 15 gas species, 8 unit conversions)
- **L2 Core Concepts:** Complete (12 items: pump performance, gauge operation, gas database)
- **L3 Engineering Quantities:** Complete (8 items: pressure ranges, speed curves, chamber state)
- **L4 Conservation Laws:** Complete (12 items: continuity, kinetic theory, flow regime)
- **L5 Engineering Methods:** Complete (26 items: 9 conductance formulas, 3 pump-down, selection, calibration)
- **L6 Engineering Problems:** Complete (6 items: pump-down, selection, calibration, sizing)
- **L7 Applications:** Complete (5 items: PVD, space sim, accelerator, cost, metrics)
- **L8 Advanced Methods:** Complete (5 items: MC TPMC, mixture flow, universal conductance, separation)
- **L9 Research Frontiers:** Partial (2 items documented: XHV, NEG)

**Code: 4384 lines (include/ + src/)** | **Tests: 40/40 passed** | **Examples: 3** | **Score: 17/18**

---

## Core Definitions (L1)

- **Vacuum Pressure Regimes**: Low, Medium, High (HV), Ultra-High (UHV), Extreme High (XHV) — DIN 28400 / ISO 3529-1
- **Pump Classification**: 19 types across 4 mechanisms (positive displacement, momentum transfer, entrapment, kinetic)
- **Gauge Classification**: 16 types across 6 principles (mechanical, thermal conductivity, ionization, spinning rotor, viscosity, optical)
- **Gas Species Database**: 15 species (N2, O2, Ar, He, H2, H2O, CO2, CO, CH4, Ne, Kr, Xe, SF6, CF4, dry air) with full physical properties
- **Unit Conversions**: Pa, Torr, mbar, atm, psi, micron

## Core Theorems (L4)

| Theorem | Formula | Implementation |
|---------|---------|---------------|
| Pump continuity | Q = p · S | `pump_throughput()` |
| Effective speed | 1/S_eff = 1/S + 1/C | `pump_effective_speed()` |
| Mean free path | λ = kT/(√2·π·d²·P) | `vacuum_mean_free_path()` |
| Knudsen number | Kn = λ / L | `vacuum_knudsen_number()` |
| Molecular impingement | J = P/√(2π·m·k·T) | `vacuum_impingement_rate()` |
| Pump-down time | t = (V/S)·ln(p₀/p) | `pump_down_time_simple()` |
| Ion gauge equation | I_ion = S·I_e·P | `gauge_ion_current()` |
| Knudsen conductance | C = (1/6)·√(2πkT/m)·d³/L | `vacuum_conductance_tube_molecular()` |
| Poiseuille conductance | C = π·d⁴·p_avg/(128·μ·L) | `vacuum_conductance_tube_viscous()` |
| Clausing factor | α (Santeler 1986) | `vacuum_clausing_factor()` |

## Core Algorithms (L5)

| Algorithm | Source | Implementation |
|-----------|--------|---------------|
| Knudsen interpolation | Knudsen (1909) | `gas_flow_conductance_transition()` |
| Universal conductance (all regimes) | O'Hanlon §3.7 | `gas_flow_conductance_universal_tube()` |
| Pump-down with outgassing | O'Hanlon §3.4 | `pump_down_time_with_outgassing()` |
| Two-stage pump-down | O'Hanlon §4.4 | `pump_down_time_two_stage()` |
| Pump selection expert system | ISO 21358 | `pump_select_system()` |
| Gauge linear regression calibration | — | `gauge_calibrate_linear_regression()` |
| Manifold pressure distribution (Thomas) | — | `gas_flow_manifold_pressure_distribution()` |
| Test Particle Monte Carlo | Davis (1960) | `gas_flow_monte_carlo_transmission()` |
| Gas mixture conductance | — | `gas_flow_mixture_conductance()` |

## Classic Problems (L6)

1. **Vacuum chamber pump-down** — 50L chamber from atm to 1e-6 Pa with conductance
2. **Pump selection for applications** — RIE etcher, furnace, UHV STM, coating, space sim
3. **Gauge calibration and cross-comparison** — Pirani vs CDG vs B-A with gas correction
4. **System sizing** — volume + surface area → pump sizes
5. **Manifold pressure distribution** — distributed pumping along beamline
6. **Gas pulse response** — injection and pump-out dynamics

## Engineering Applications (L7)

1. **Semiconductor PVD System** — TMP + dry scroll, 1e-5 Pa base, Ar process gas
2. **Space Simulation Chamber** — Cryogenic pumping, 1e-6 Pa, thermal cycling
3. **Particle Accelerator Beamline** — Ion pump, distributed pumping, UHV/XHV
4. **System Cost Estimation** — Capital, annual operating, 5-year TCO
5. **System Performance Metrics** — Efficiency, annual energy

## Advanced Topics (L8)

1. **Monte Carlo TPMC** — Molecular flow simulation with diffuse wall reflection
2. **Gas Mixture Flow** — Harmonic mean conductance, separation factors
3. **All-Regime Conductance** — Auto-switching between viscous, transition, molecular formulas
4. **MC-Corrected Pumping Speed** — Non-ideal geometry correction
5. **Knudsen Transition Flow** — Empirical interpolation for 0.01 < Kn < 0.5

## Research Frontiers (L9)

- Extreme High Vacuum (XHV): < 1e-12 Pa — documented in type system
- Non-Evaporable Getter (NEG) pumping — referenced in pump taxonomy
- Quantum vacuum phenomena (Casimir) — not implemented

## Nine-School Curriculum Mapping

| School | Course | Key Topics Covered |
|--------|--------|-------------------|
| MIT | 2.005 Thermal-Fluids | Vacuum systems |
| Stanford | ME 346A Heat Transfer | Thermal gauges, cryogenics |
| Berkeley | ME 105 Thermodynamics | Gas laws, vacuum regimes |
| Michigan | ME 320 Fluid Mechanics | Rarefied gas dynamics |
| Purdue | ME 505 Heat Transfer | Vacuum heat transfer |
| TU Munich | MW 0798 Thermodynamics | Vakuumtechnik |
| ETH | 151-0111 Heat Transfer | Conductance networks |
| Tsinghua | 工程热力学/传热学 | 真空技术基础 |

## Building

```bash
make clean   # Clean build artifacts
make all     # Build tests and examples
make test    # Run all tests (40 tests)
make lines   # Count code lines
```

## File Structure

```
mini-vacuum-technology-pump-gauge/
  Makefile              — Build system
  README.md             — This file
  include/
    vacuum_types.h      — Types, enums, structs (L1-L3)
    vacuum_pump.h       — Pump models (L2, L5)
    vacuum_gauge.h      — Gauge models, calibration (L2, L5)
    vacuum_system.h     — System design, conductance (L4-L7)
    vacuum_gas_flow.h   — Gas flow, MC, mixtures (L4-L8)
  src/
    vacuum_types.c      — Type implementations, gas database
    vacuum_pump.c       — Pump performance, pump-down, selection
    vacuum_gauge.c      — Gauge operation, calibration, RGA
    vacuum_system.c     — Conductance, system sizing, applications
    vacuum_gas_flow.c   — Gas flow, MC simulation, mixtures
  tests/
    test_vacuum.c       — 40 tests covering L1-L8
  examples/
    example_vacuum_chamber_pumpdown.c  — Full pump-down analysis
    example_pump_selection.c           — 5 application scenarios
    example_gauge_calibration.c        — Multi-gauge calibration
  docs/
    knowledge-graph.md  — L1-L9 knowledge map
    coverage-report.md  — Coverage assessment
    gap-report.md       — Gap analysis
    course-alignment.md — Textbook mapping
    course-tree.md      — Prerequisites and downstream
```

## References

- O'Hanlon, J.F. (2003) *A User's Guide to Vacuum Technology*, 3rd ed., Wiley
- Roth, A. (1994) *Vacuum Technology*, 3rd ed., North-Holland
- Jousten, K. (2016) *Handbook of Vacuum Technology*, 2nd ed., Wiley-VCH
- Bird, Stewart, Lightfoot (2007) *Transport Phenomena*, 2nd ed., Wiley
