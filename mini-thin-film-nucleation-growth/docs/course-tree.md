# Course Tree — Thin Film Nucleation and Growth

## Prerequisites (dependency graph)

```
                    ┌──────────────────────┐
                    │ Statistical Mechanics │
                    │ (partition functions, │
                    │  kB, T, entropy)      │
                    └──────────┬───────────┘
                               │
              ┌────────────────┼────────────────┐
              ▼                ▼                ▼
    ┌─────────────┐   ┌─────────────┐   ┌──────────────┐
    │Thermodynamics│   │  Kinetics   │   │  Solid State │
    │ (ΔG, Δμ,    │   │ (Arrhenius, │   │  Physics     │
    │  surface γ) │   │  rate eqs)  │   │ (crystal     │
    └──────┬──────┘   └──────┬──────┘   │  structure)  │
           │                 │           └──────┬───────┘
           └────────┬────────┘                  │
                    │                           │
           ┌────────▼───────────────────────────▼──┐
           │   Thin Film Nucleation & Growth        │
           │                                        │
           │ ┌────────────────────────────────────┐ │
           │ │ L1-L2: Core Definitions & Concepts │ │
           │ │ - Adatom, Nucleus, Island          │ │
           │ │ - Growth modes (FM, VW, SK)        │ │
           │ │ - Wetting, Surface energy          │ │
           │ └──────────────┬─────────────────────┘ │
           │                │                       │
           │ ┌──────────────▼─────────────────────┐ │
           │ │ L3-L4: Quantities & Laws           │ │
           │ │ - CNT rate, Walton relation        │ │
           │ │ - Rate equations (Zinsmeister)     │ │
           │ │ - Gibbs-Thomson effect             │ │
           │ │ - LSW ripening                    │ │
           │ └──────────────┬─────────────────────┘ │
           │                │                       │
           │ ┌──────────────▼─────────────────────┐ │
           │ │ L5: Engineering Methods            │ │
           │ │ - Nucleation rate computation      │ │
           │ │ - Capture numbers & diffusion      │ │
           │ │ - Critical thickness (MB, PB)      │ │
           │ │ - Strain relaxation kinetics       │ │
           │ └──────────────┬─────────────────────┘ │
           │                │                       │
           │ ┌──────────────▼─────────────────────┐ │
           │ │ L6: Engineering Problems           │ │
           │ │ - Island growth simulation         │ │
           │ │ - T-R nucleation rate analysis     │ │
           │ │ - Ostwald ripening prediction      │ │
           │ └──────────────┬─────────────────────┘ │
           │                │                       │
           │ ┌──────────────▼─────────────────────┐ │
           │ │ L7-L9: Applications & Frontiers    │ │
           │ │ - Semiconductor epitaxy            │ │
           │ │ - Catalyst stability               │ │
           │ │ - Quantum dot self-assembly        │ │
           │ └────────────────────────────────────┘ │
           └────────────────────────────────────────┘
```

## Sub-module Dependencies

This module depends on:
1. **mini-eng-thermodynamics** — Free energy, chemical potential, phase equilibria
2. **mini-eng-solid-mechanics-vibration** — Elasticity, strain, dislocations
3. **mini-eng-transport-phenomena** — Diffusion, mass transport
4. **mini-eng-vacuum-technology-pump-gauge** — Deposition environment
5. **mini-sputtering-evaporation-deposition** — Deposition sources and rates

## Learning Path

1. Start with **L1 core definitions**: Understand adatom, nucleus, island, growth modes
2. Master **Young's equation** and wetting → growth mode determination
3. Study **Classical Nucleation Theory** (ΔG*, critical size, Zeldovich factor)
4. Learn **Rate equation approach** (Zinsmeister → Venables hierarchy)
5. Apply **LSW theory** for ripening prediction
6. Analyze **Critical thickness** models for epitaxial strain
7. Explore **Advanced topics** (ES instability, quantum dots, anisotropic diffusion)
