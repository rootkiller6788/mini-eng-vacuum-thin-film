# Mini Sputtering & Evaporation Deposition

**Physical Vapor Deposition (PVD) physics — sputtering, evaporation, deposition rate, step coverage, and in-situ monitoring.**

## Module Status: COMPLETE

- **L1-L6**: Complete
- **L7**: Complete (7 applications)
- **L8**: Partial+ (7/10 advanced topics)
- **L9**: Partial (documented)

**include/ + src/ total**: 4676 lines (threshold: 3000)

---

## Core Definitions

| Term | Symbol | Definition |
|------|--------|------------|
| Sputtering yield | Y | Y = 0.042 * alpha * Sn(epsilon) / Us [atoms/ion] |
| Reduced energy | epsilon | Lindhard dimensionless energy: eps = a_L * M2 * E / (Z1*Z2*e^2*(M1+M2)) |
| Nuclear stopping | Sn(eps) | ZBL universal: ln(1+1.1383*eps) / (2*(eps+0.01321*eps^0.21226+0.19593*eps^0.5)) |
| Energy transfer factor | gamma | 4*M1*M2/(M1+M2)^2 |
| Threshold energy | E_th | Us/(gamma*(1-gamma)) for light ions |
| Vapor pressure (Antoine) | P_vap | log10(P) = A - B/(T + C) [bar] |
| Hertz-Knudsen flux | Phi | alpha_v * (P_eq - P_amb) / sqrt(2*pi*M*R*T) [kg/(m2*s)] |
| Cosine emission law | I(phi) | I0 * cos(phi) (Knudsen) |
| Sauerbrey equation | df | -2 * f0^2 * dm_A / sqrt(rho_q * mu_q) [Hz] |
| Step coverage | SC | t_bottom / t_top |
| Conformality | C | min(t) / max(t) in feature |
| Sticking coefficient | alpha | Probability of incident atom sticking |
| Deposition rate | R | d_film / dt [m/s] or [Angstrom/s] |
| Tooling factor | TF | d_QCM / d_substrate |

## Core Theorems

1. **Sigmund Sputtering Yield**: Y(E) = 0.042 * alpha(M2/M1) * Sn(epsilon) / Us
   — Relates yield to reduced energy, nuclear stopping, and surface binding energy.
2. **Hertz-Knudsen Equation**: Phi = alpha_v * P_eq * sqrt(M/(2*pi*R*T))
   — Maximum free evaporation rate into vacuum from kinetic theory.
3. **Cosine Law Distribution**: d(r)/d0 = 1/(1+(r/h)^2)^(3/2) (point source)
   — Geometric thickness profile from a point evaporant source.
4. **Sauerbrey Equation**: df = -2*f0^2*dm_A/sqrt(rho_q*mu_q)
   — Linear relationship between QCM frequency shift and mass loading.
5. **Energy Transfer Bounds**: 0 < gamma <= 1 for positive M1, M2
   — The energy transfer factor is always in (0, 1].
6. **Z-match Correction**: Thick-film QCM accuracy up to 40% df/f0
   — Acoustic impedance mismatch correction beyond Sauerbrey limit.
7. **Ballistic Step Coverage**: SC ~ 1/sqrt(1+AR^2) for rectangular trenches
   — Geometric view factor determines bottom coverage.
8. **Knudsen Cosine Law**: I(phi) = I0 * cos(phi)
   — Angular distribution of free molecular effusion.

## Core Algorithms

| Algorithm | Function | Complexity |
|-----------|----------|------------|
| Sigmund yield computation | `sput_sigmund_yield()` | O(1) |
| Nuclear stopping (ZBL) | `sput_nuclear_stopping()` | O(1) |
| Antoine vapor pressure | `evap_vapor_pressure_antoine()` | O(1) |
| Clausius-Clapeyron pressure | `evap_vapor_pressure_clausius()` | O(1) |
| Hertz-Knudsen flux | `evap_hertz_knudsen_flux()` | O(1) |
| Thickness profile (stationary) | `evap_thickness_profile()` | O(n) |
| Planetary rotation profile | `evap_planetary_profile()` | O(n_steps * n_radial) |
| Extended source integration | `evap_extended_source_profile()` | O(n_radial^2 * n_angular) |
| Ballistic step coverage | `prof_ballistic_step_coverage()` | O(1) |
| Sauerbrey QCM shift | `qcm_sauerbrey_shift()` | O(1) |
| Z-match QCM correction | `qcm_zmatch_mass()` | O(1) |
| Optical reflectance | `optical_reflectance()` | O(1) |
| PID rate control | `pid_compute()` | O(1) |
| Rate stability (CV%) | `rate_stability()` | O(n) |
| Endpoint detection | `rate_endpoint_detect()` | O(n) |

## Classic Problems

1. **Target Material Selection** — Compare sputtering yields to optimize deposition rate
2. **Source Temperature Design** — Find required temperature for target evaporation rate
3. **Thickness Uniformity Optimization** — Source-substrate distance and planetary rotation
4. **Step Coverage Assessment** — Predict bottom coverage in high-aspect-ratio trenches
5. **QCM Rate Monitoring** — Real-time deposition rate with Z-match correction
6. **Optical Endpoint Detection** — Quarter-wave turning point monitoring
7. **Process Capability (Cpk)** — Statistical uniformity compliance for manufacturing

## Nine-School Curriculum Mapping

| School | Course | Coverage |
|--------|--------|----------|
| MIT | 6.630 EM, 2.072 Mechanics | L1-L4, L7 |
| Stanford | EE 347 EM Fields, MATSCI 343 | L1-L6 |
| Berkeley | EE 117 EM Waves, MSE 223 | L1-L6 |
| Michigan | ME 420 Heat Transfer, MSE 510 | L1-L5 |
| Purdue | ME 597 Plasma, MSE 640 | L1-L7 |
| TU Munich | PH 2014 Plasma, MW 0854 | L1-L5 |
| ETH | 227-0455 EM, 151-0111 | L1-L8 |
| Tsinghua | Engineering Physics, Thin Film Physics | L1-L6 |

## Key References

- Ohring, M. (2002) *Materials Science of Thin Films*, 2nd Ed, Academic Press.
- Sigmund, P. (1969) *Phys. Rev.* 184, 383. "Theory of Sputtering I."
- O'Hanlon, J.F. (2003) *A User's Guide to Vacuum Technology*, 3rd Ed, Wiley.
- Lieberman & Lichtenberg (2005) *Principles of Plasma Discharges*, Wiley.
- Sauerbrey, G. (1959) *Z. Phys.* 155, 206. "Use of quartz vibrator for weighing thin films."
- Lu & Lewis (1972) *J. Appl. Phys.* 43, 4385. "Z-match technique for QCM."
- Macleod, H.A. (2010) *Thin-Film Optical Filters*, 4th Ed, CRC Press.
- Matsunami et al. (1984) *Atomic Data and Nuclear Data Tables* 31, 1.
- Yamamura & Tawara (1996) *Atomic Data and Nuclear Data Tables* 62, 149.
- Movchan & Demchishin (1969) *Fiz. Met. Metalloved.* 28, 653.
- Ziegler, Biersack & Littmark (1985) *The Stopping and Range of Ions in Solids*, Pergamon.

## Building

```bash
make          # Build library
make test     # Run all tests
make examples # Build examples
make bench    # Run benchmarks
make clean    # Clean build artifacts
make lines    # Count lines (include/ + src/)
```

## File Structure

```
mini-sputtering-evaporation-deposition/
  Makefile
  README.md                         <-- This file
  include/
    sputtering.h                     Sigmund theory, yields, magnetron
    evaporation.h                    Hertz-Knudsen, vapor pressure, sources
    deposition.h                     Rates, QCM, uniformity, growth modes
    film_profile.h                   Step coverage, shadowing, rotation
    rate_monitor.h                   QCM, optical monitoring, PID
  src/
    sputtering.c                     (~702 lines)
    evaporation.c                    (~831 lines)
    deposition.c                     (~504 lines)
    film_profile.c                   (~652 lines)
    rate_monitor.c                   (~808 lines)
    thin_film_dep.lean               Lean 4 formalization
  tests/
    test_sputtering.c                18 tests (sputtering + evaporation)
    test_deposition.c                33 tests (deposition + profile + monitor)
  examples/
    example_sputter_yield.c          Sputtering yield for common materials
    example_evaporation_rate.c       Evaporation process design
    example_uniformity.c             Uniformity, step coverage, QCM, optical
  demos/
    sputter_demo.py                  Yield vs energy visualization
  benches/
    bench_deposition.c               Performance benchmarks
  docs/
    knowledge-graph.md               L1-L9 coverage map
    coverage-report.md               Status assessment
    gap-report.md                    Missing topics
    course-alignment.md              Nine-school mapping
    course-tree.md                   Prerequisites and dependencies
```
