# Vacuum and Thin Film Physics

A collection of **from-scratch, zero-dependency C implementations** of vacuum technology and thin film physics for semiconductor processing, MEMS fabrication, and materials science. Each module maps to MIT and Stanford courses, bridging textbook equations to runnable C code.

## Sub-Modules

| Sub-Module | Topics | Key Courses |
|------------|--------|-------------|
| [mini-kinetic-theory-mean-free-path](mini-kinetic-theory-mean-free-path/) | Maxwell-Boltzmann statistics, collision theory, Knudsen number, molecular flux, transport coefficients, vacuum regimes | MIT 22.63, MIT 5.62 |
| [mini-sputtering-evaporation-deposition](mini-sputtering-evaporation-deposition/) | Sigmund linear cascade sputtering, Hertz-Knudsen evaporation, deposition rate/uniformity, film thickness profile, step coverage, QCM monitoring | MIT 6.152J/3.155J, Stanford MSE 318 |
| [mini-stress-adhesion-film-properties](mini-stress-adhesion-film-properties/) | Stoney equation, thermal stress, adhesion mechanics, interface fracture, nanoindentation, film hardness/modulus, stress measurement (XRD, curvature, Raman) | Stanford MSE 318, MIT 3.14 |
| [mini-thin-film-nucleation-growth](mini-thin-film-nucleation-growth/) | Classical nucleation theory, atomistic nucleation, growth modes (FM/SK/VW), coalescence, epitaxy (Matthews-Blakeslee), surface diffusion | Stanford MSE 321, MIT 3.14 |
| [mini-vacuum-leak-detection-contamination](mini-vacuum-leak-detection-contamination/) | Leak detection strategies, leak rate statistics/trend analysis, surface cleanliness (IEST-STD-CC1246), contamination control, system integrity | MIT 22.63 |
| [mini-vacuum-technology-pump-gauge](mini-vacuum-technology-pump-gauge/) | Vacuum pumps (rotary, turbomolecular, cryogenic, ion), pressure gauges (Pirani, ionization, capacitance), gas flow/conductance, pump-down analysis, system design | MIT 22.63 |

## Design Philosophy

- **Zero external dependencies** — pure C (C99/C11), only `libc` and `libm`
- **Self-contained modules** — each directory has its own `Makefile`, `include/`, `src/`, `examples/`, `demos/`, `tests/`
- **Theory-to-code mapping** — every module includes `docs/` with course-alignment notes and textbook references
- **Engineering practice** — sputter yield calculators, pump-down simulators, stress analyzers, nucleation rate models, and more

## Building

Each module is standalone. Navigate to a module directory and run:

```bash
cd mini-kinetic-theory-mean-free-path
make all    # build everything
make test   # run tests
```

Requires **GCC** and **GNU Make**.

## Project Structure

```
mini-eng-vacuum-thin-film/
├── mini-kinetic-theory-mean-free-path/    # Kinetic theory, MFP, transport coefficients
├── mini-sputtering-evaporation-deposition/ # PVD: sputtering, evaporation, rate monitoring
├── mini-stress-adhesion-film-properties/   # Film stress, adhesion, mechanical properties
├── mini-thin-film-nucleation-growth/       # Nucleation theory, growth modes, epitaxy
├── mini-vacuum-leak-detection-contamination/ # Leak detection, contamination control
└── mini-vacuum-technology-pump-gauge/      # Vacuum pumps, gauges, system design
```

## License

MIT
