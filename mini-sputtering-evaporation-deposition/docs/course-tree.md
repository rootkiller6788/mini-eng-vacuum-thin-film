# Course Tree -- Sputtering & Evaporation Deposition

## Prerequisite Knowledge

```
mini-eng-vacuum-thin-film/mini-sputtering-evaporation-deposition
|
+-- mini-eng-vacuum-thin-film/mini-vacuum-technology-pump-gauge
|   (Vacuum fundamentals: mean free path, pressure regimes, pumping)
|
+-- mini-eng-vacuum-thin-film/mini-kinetic-theory-mean-free-path
|   (Gas kinetics: impingement rate, molecular flow, transmission probability)
|
+-- mini-eng-plasma-basics/ (External)
|   (Plasma fundamentals: sheath, ion energy, electron temperature)
|
+-- mini-eng-heat-mass-transfer/ (External)
|   (Heat transfer: radiation, conduction in source and substrate)
|
+-- mini-eng-solid-mechanics-vibration/ (External)
    (Film stress, adhesion, mechanical properties)
```

## Downstream Dependencies

```
mini-sputtering-evaporation-deposition (this module)
|
+-- mini-thin-film-nucleation-growth
|   (Nucleation theory builds on deposition flux models)
|
+-- mini-stress-adhesion-film-properties
|   (Film stress is process-dependent, needs rate and energy inputs)
|
+-- mini-vacuum-leak-detection-contamination
|   (Contamination analysis uses impingement/deposition flux ratios)
```

## Topic Dependency Graph

```
Vacuum Basics -> Kinetic Theory -> Evaporation Flux -> Deposition Rate
                  |
                  +-> Sputtering Yield -> Magnetron Rate -> Film Uniformity
                  |
                  +-> Step Coverage Model -> Conformality
                  |
                  +-> QCM Theory -> Rate Monitoring -> PID Control
                  |
                  +-> Optical Monitoring -> Endpoint Detection
```

## Learning Path
1. Start with vacuum technology and kinetic theory (mean free path)
2. Understand physical sputtering (Sigmund theory)
3. Learn thermal evaporation (Hertz-Knudsen)
4. Master geometric deposition profiles (cosine law)
5. Study QCM and optical monitoring for process control
6. Integrate step coverage and uniformity for manufacturing
