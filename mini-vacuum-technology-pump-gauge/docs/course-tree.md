# Course Tree: Vacuum Technology — Pumps & Gauges

## Prerequisites

This module depends on knowledge from:

| Prerequisite | Topic | Dependency |
|-------------|-------|-----------|
| Kinetic Theory (mini-kinetic-theory-mean-free-path) | Mean free path, gas kinetics | L4 Kinetic theory |
| Thermodynamics (mini-eng-thermodynamics) | Ideal gas law, PV=nRT | L4 Gas properties |
| Fluid Mechanics (mini-eng-fluid-mechanics) | Viscous flow, Poiseuille | L5 Viscous conductance |
| Transport Phenomena (mini-eng-transport-phenomena) | Diffusion, continuum mechanics | L5 Conductance |
| Heat Transfer (mini-eng-heat-mass-transfer) | Thermal conductivity, convection | L2 Thermal gauge physics |
| Electromagnetics (mini-eng-electromagnetics) | Ion optics, Penning discharge | L2 Ion gauge physics |

## Knowledge Flow

```
L1: Definitions (pressure regimes, pump/gauge taxonomy, gas species)
  └→ L2: Core Concepts (pump performance, gauge operation)
      └→ L3: Engineering Quantities (ranges, database)
          └→ L4: Conservation Laws (continuity, kinetic theory)
              └→ L5: Engineering Methods (conductance, pump-down, calibration)
                  ├→ L6: Problems (chamber pump-down, selection, calibration)
                  ├→ L7: Applications (PVD, space sim, accelerator)
                  └→ L8: Advanced (MC TPMC, mixtures)
                      └→ L9: Frontiers (XHV, NEG, quantum vacuum)
```

## Downstream Dependencies

This module enables:

| Module | How |
|--------|-----|
| mini-sputtering-evaporation-deposition | Vacuum requirements for PVD |
| mini-thin-film-nucleation-growth | Vacuum environment for film growth |
| mini-vacuum-leak-detection-contamination | Leak detection builds on gauge knowledge |
| mini-stress-adhesion-film-properties | Film stress measurement in vacuum |
| mini-plasma-basics | Plasma requires vacuum environment |
E OF
echo "course-tree.md written"
