# Course Tree: Prerequisites and Dependencies

## Prerequisites
- Solid Mechanics: stress, strain, Hooke law, Poisson ratio
- Materials Science: crystal structure, grain boundaries, dislocations
- Thermodynamics: thermal expansion, free energy
- Fracture Mechanics: K, G, crack tip fields
- Contact Mechanics: Hertz, elastic-plastic indentation

## Internal Dependencies
```
thin_film_stress.h (base definitions, L1-L2)
  +-- adhesion_mechanics.h (dep: thin_film_stress.h)
  +-- film_properties.h (dep: thin_film_stress.h)
  +-- thermal_stress.h (dep: thin_film_stress.h)
  +-- stress_measurement.h (dep: thin_film_stress.h)
  +-- interface_fracture.h (dep: thin_film_stress + adhesion)
```

## Learning Path
1. `thin_film_stress.c` — stress definitions, Stoney equation
2. `adhesion_mechanics.c` — adhesion concepts, measurement
3. `film_properties.c` — nanoindentation, Hall-Petch, Nix-Gao
4. `thermal_stress.c` — thermal mismatch, multilayers
5. `stress_measurement.c` — curvature, XRD, Raman, FIB-DIC
6. `interface_fracture.c` — cohesive zones, delamination reliability
