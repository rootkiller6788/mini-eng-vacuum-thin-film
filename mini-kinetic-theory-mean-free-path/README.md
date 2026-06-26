# Mini Kinetic Theory & Mean Free Path

**Kinetic theory of gases, mean free path, transport coefficients, molecular flux, and vacuum regimes — full engineering implementation.**

## Module Status: COMPLETE ✅

- **L1-L6**: Complete (all core definitions, concepts, quantities, laws, methods, problems)
- **L7**: Complete (4 applications: semiconductor PVD, optical coatings, vacuum systems, plasma MFP)
- **L8**: Complete (7 advanced topics: LJ integrals, VHS, mixtures, porous MFP, CE diffusion, slip/jump BC, Wilke rule)
- **L9**: Partial (4/5 documented: non-equilibrium VDF, BGK model, nano-confined dynamics; quantum effects documented only)

**Code**: `include/` + `src/` ≥ 4000 lines (C + Lean 4) | **Score**: 17/18

---

## Nine-Level Knowledge Coverage

| Level | Name | Status | Items |
|-------|------|--------|-------|
| L1 | Definitions | ✅ Complete | 14 definitions: MB PDF, ⟨v⟩, v_rms, v_mp, MFP, Kn, σ, n, J, ν, η, κ, D, vacuum regimes |
| L2 | Core Concepts | ✅ Complete | 10 concepts: 3D VDF, moments, energy dist, cosine emission, effusion, flow regimes |
| L3 | Engineering Quantities | ✅ Complete | 10 quantities: MFP values, transport refs, Pr/Sc/Le, Sutherland DB, outgassing DB |
| L4 | Conservation Laws | ✅ Complete | 8 laws: p=nkT, equipartition, CE transport, pump-down, collision invariants, BGK |
| L5 | Engineering Methods | ✅ Complete | 13 methods: 6 MFP variants, 3 η/κ methods, 4 conductance formulas, pump-down |
| L6 | Engineering Problems | ✅ Complete | 8 problems: critical pressure, step coverage, uniformity, pump sizing, leak detection |
| L7 | Applications | ✅ Complete | 4 apps: Cu PVD, Al evaporation, vacuum design, plasma MFP |
| L8 | Advanced Methods | ✅ Complete | 7 topics: LJ integrals, VHS, mixtures, porous MFP, CE diffusion, slip/jump, Wilke |
| L9 | Frontiers | ⚠️ Partial | 4/5: Knudsen layer, BGK, non-Maxwellianity, nano-confinement; quantum stats doc-only |

---

## Core Definitions

| Symbol | Name | Formula | Unit |
|--------|------|---------|------|
| f(v) | MB speed distribution | 4π(m/2πkT)^(3/2)·v²·exp(-mv²/2kT) | s/m |
| ⟨v⟩ | Mean speed | √(8kT/πm) | m/s |
| v_rms | RMS speed | √(3kT/m) | m/s |
| v_mp | Most probable speed | √(2kT/m) | m/s |
| λ | Mean free path | kT/(√2πd²p) | m |
| Kn | Knudsen number | λ/L | — |
| J | Impingement rate | p/√(2πmkT) | m⁻²·s⁻¹ |
| η | Viscosity (kinetic) | (5/16)√(πmkT)/(πσ²Ω*) | Pa·s |
| κ | Thermal conductivity | (25/32)√(πkT)cᵥ/(πσ²mΩ*) | W/(m·K) |
| D | Self-diffusion | (3/8)√(πk³T³/m)/(πpσ²Ω*) | m²/s |

---

## Core Theorems

1. **Speed Ratio Ordering**: v_mp < ⟨v⟩ < v_rms for all m > 0, T > 0. Ratios: 1 : 2/√π : √(3/2)
2. **Kinetic Pressure = Thermal Pressure**: p = (1/3)nm⟨v²⟩ = nkT
3. **Equipartition**: ⟨E⟩ = (f/2)kT per molecule; c_v = (f/2)R per mole
4. **Beer-Lambert for Deposition**: I/I₀ = exp(-L/λ) → arrival fraction
5. **Pump-Down Decay**: p(t) = p₀exp(-St/V) + (Q/S)(1-exp(-St/V))
6. **Effective Pumping Speed (Dushman)**: 1/S_eff = 1/S_pump + 1/C_connection
7. **Knudsen Cosine Law**: dJ/dΩ = (J/π)cos(θ), fraction in cone = sin²(θ)
8. **Wilke Mixing Rule**: 1/λ_mix = Σ(x_i/λ_i)
9. **Elastic Collision Invariants**: momentum and energy conserved (Lean-formalized)
10. **Eucken Correction**: κ_poly = κ_mono·[1 + (9/4 - 5/(2γ))(γ-1)]

---

## Core Algorithms

| Algorithm | Function | Complexity |
|-----------|----------|------------|
| MB PDF evaluation | `mb_speed_pdf()` | O(1) |
| MB CDF via erf | `mb_speed_cdf()` | O(1) |
| Inverse CDF (Newton) | `mb_speed_inv_cdf()` | O(~5 iterations) |
| Box-Muller velocity sampling | `mb_velocity_component_sample()` | O(1) |
| Chapman-Enskog η | `viscosity_chapman_enskog()` | O(1) |
| Neufeld Ω integrals | `omega22_collision_integral()` | O(1) |
| Pump-down trajectory | `pumpdown_trajectory()` | O(n_points) |
| Multi-source deposition | `multi_source_thickness()` | O(n_sources) |
| MFP analysis (comprehensive) | `mfp_analyze()` | O(1) |

---

## Classic Problems

1. **MFP at vacuum levels**: At 1 Pa, λ ≈ 6.8 mm; at 10⁻⁴ Pa, λ ≈ 68 m. See `example_mfp_vacuum.c`.
2. **Transport properties of gases**: N₂ viscosity 1.78×10⁻⁵ Pa·s, Pr ≈ 0.71. See `example_transport_properties.c`.
3. **Thin film deposition**: Cu sputtering at 500 eV Ar⁺: Y ≈ 2.2, rate ~0.5 nm/s. See `example_thin_film_deposition.c`.
4. **Source-substrate design**: 95% uniformity on 100mm wafer requires h ≥ 0.22 m for cosine emitter.
5. **Process pressure**: For 0.3 m throw with <5% scattering: p < 8×10⁻³ Pa.

---

## Nine-School Course Mapping

| School | Course | Topics Covered |
|--------|--------|----------------|
| MIT | 2.005, 2.25 | Kinetic theory, rarefied gas dynamics |
| Stanford | ME 346A, ME 351A | Molecular transport, DSMC intro |
| Berkeley | ME 105, ME 106 | Statistical thermo, gas kinetics |
| Michigan | ME 320, ME 420 | Molecular transport, low-pressure HT |
| Purdue | ME 505, ME 597 | Transport phenomena, plasma kinetics |
| TU Munich | MW 0798, MW 0854 | Gas theory, conduction |
| ETH | 151-0103, 151-0111 | Gas kinetics, micro/nano HT |
| 清华 | 工程热力学, 传热学, 真空技术 | 分子运动论, 稀薄气体, 流导 |

---

## File Structure

```
mini-kinetic-theory-mean-free-path/
├── Makefile                     # make test — build & run all tests
├── README.md                    # This file
├── include/
│   ├── kinetic_theory.h         # MB distribution, characteristic speeds
│   ├── mean_free_path.h         # MFP, Kn, flow regimes
│   ├── transport_coefficients.h # η, κ, D, Pr, Sc, Le
│   ├── molecular_flux.h         # Hertz-Knudsen, effusion, conductance
│   ├── vacuum_regimes.h         # Pump-down, outgassing, vacuum analysis
│   └── thin_film_kinetics.h     # Deposition uniformity, step coverage
├── src/
│   ├── kinetic_theory.c         # MB distribution implementation
│   ├── mean_free_path.c         # MFP & Knudsen number implementation
│   ├── transport_coefficients.c # Transport properties implementation
│   ├── molecular_flux.c         # Flux & conductance implementation
│   ├── vacuum_regimes.c         # Vacuum system implementation
│   ├── thin_film_kinetics.c     # Thin film deposition kinetics
│   └── kinetic_theory.lean      # Lean 4 formal verification
├── tests/
│   ├── test_kinetic_theory.c    # 27 tests for kinetic theory
│   ├── test_mfp.c               # 15 tests for MFP module
│   └── test_transport.c         # 10 tests for transport coefficients
├── examples/
│   ├── example_mfp_vacuum.c     # MFP at vacuum levels (end-to-end)
│   ├── example_transport_properties.c  # Gas transport properties
│   └── example_thin_film_deposition.c  # PVD process modeling
├── demos/
├── benches/
└── docs/
    ├── knowledge-graph.md       # L1-L9 knowledge graph
    ├── coverage-report.md       # Detailed coverage assessment
    ├── gap-report.md            # Gap analysis & priority
    ├── course-alignment.md      # 9-school curriculum mapping
    └── course-tree.md           # Prerequisite dependency tree
```

## Build & Test

```bash
make          # Build all core objects
make test     # Build and run all unit tests (52 tests total)
make examples # Build all example programs
make clean    # Remove build artifacts
```

## References

- Bird, Stewart, Lightfoot (2007) *Transport Phenomena*
- O'Hanlon (2003) *A User's Guide to Vacuum Technology*
- Ohring (2002) *Materials Science of Thin Films*
- Chapman & Cowling (1970) *The Mathematical Theory of Non-Uniform Gases*
- Roth (1994) *Vacuum Technology*
- Cengel & Boles (2014) *Thermodynamics: An Engineering Approach*
- Lieberman & Lichtenberg (2005) *Principles of Plasma Discharges*
- Present (1958) *Kinetic Theory of Gases*

---

*Knowledge First. Code as Knowledge Carrier. No Filler, No Stubs.*
