# Knowledge Graph — Thin Film Nucleation and Growth

## L1: Definitions
- Adatom: single adsorbed atom on a surface
- Nucleus: aggregate of adatoms (subcritical, critical, supercritical)
- Critical nucleus size i*: size at which ΔG reaches maximum
- Island: macroscopic surface cluster
- Growth modes: FM (layer-by-layer), VW (3D islands), SK (layer+island)
- Coalescence: merging of contacting islands
- Ostwald ripening: large islands grow at expense of small ones
- Ehrlich-Schwoebel barrier: extra energy for step-edge descent
- Epitaxy: oriented crystalline growth on substrate
- Lattice mismatch: ε = (a_f - a_s)/a_s
- Misfit dislocation: relieves lattice mismatch strain
- Pseudomorphic growth: coherent, strain-accommodating growth
- Step-flow growth: adatoms attach to existing steps
- Surface diffusion: thermally activated adatom hopping
- Supersaturation: S = R/R_eq, driving force for nucleation

## L2: Core Concepts
- Classical nucleation theory (CNT) applied to surfaces
- Atomistic nucleation theory (Walton relation)
- Young's equation: γ_sub = γ_int + γ_film·cosθ
- Capillarity (Gibbs-Thomson) model for critical nucleus
- Diffusion-limited aggregation (DLA) for island shapes
- Ehrlich-Schwoebel instability → mound formation
- Rate equation approach (Zinsmeister, Venables)
- Critical thickness for strain relaxation (Matthews-Blakeslee)
- LSW theory of Ostwald ripening
- Smoluchowski ripening (cluster diffusion + coalescence)
- Percolation threshold for film continuity
- Wulff construction for equilibrium island shape
- Sabatier principle analog for nucleation kinetics

## L3: Engineering Quantities
- Critical nucleus size i*: 1–100 atoms
- Adatom diffusion coefficient: 10⁻¹³–10⁻⁹ cm²/s
- Island density at saturation: 10⁸–10¹² cm⁻²
- Supersaturation ratio: 1–10⁶
- Surface energy: 1–3 J/m²
- Film-substrate interfacial energy: 0.1–1 J/m²
- Ehrlich-Schwoebel barrier: 0.1–1.0 eV
- Deposition rate: 0.01–10 ML/s (10¹³–10¹⁶ atoms/(cm²·s))
- Adatom lifetime: 10⁻⁶–10³ s
- Diffusion length: 10 nm–100 μm
- Lattice mismatch: 0–16% typical
- Critical thickness: 0.3–1000 nm
- Dislocation density: 10⁴–10¹² cm⁻¹
- Nucleation barrier ΔG*: 0.1–10 eV
- Zeldovich factor Z: 0.001–0.5

## L4: Conservation Laws
- Site balance: θ_vacant + Σ θ_i = 1
- Adatom rate equation: dn₁/dt = R − n₁/τ_des − σ₁Dn₁² − σDn₁N
- Island density rate: dN/dt = J − κN²
- Coverage rate: dθ/dt = F/N₀ + σDn₁N/N₀ − θF/N₀
- Nucleation rate: J = ω*·Z·N₀·exp(−ΔG*/kT)
- Walton relation: J ∝ R^(i*+1)·exp(E_bind/kT)
- Arrhenius diffusion: D(T) = D₀·exp(−E_diff/kT)
- Gibbs-Thomson: n_eq(R) = n_eq(∞)·exp(2γΩ/(RkT))
- Mass conservation in ripening: Σ V_i = constant
- LSW ripening: ⟨R⟩³ − ⟨R₀⟩³ = K·t
- Strain energy density: U/V = 2G·ε²·(1+ν)/(1−ν)
- Sticking coefficient: S(θ) = S₀·(1−θ) (Langmuir) or Kisliuk model

## L5: Engineering Methods
- CNT nucleation rate calculation
- Atomistic nucleation rate (Walton)
- Zeldovich factor computation
- Capture number (BKL, geometric)
- Rate equation integration (Zinsmeister)
- LSW ripening rate and distribution
- Gibbs-Thomson adatom density
- Critical thickness: Matthews-Blakeslee, People-Bean, energy balance
- Arrhenius D(T) fitting to extract E_diff
- Step velocity from adatom gradient
- RHEED oscillation simulation
- Island aspect ratio (kinetic + Wulff)
- Percolation threshold detection
- Smoluchowski coalescence rate
- Cluster diffusion coefficient
- Dislocation spacing (equilibrium + kinetic)
- Strain relaxation (Dodson-Tsao)
- Log-normal size distribution
- Anisotropic diffusion tensor

## L6: Engineering Problems
- Island growth and coalescence during deposition
- Nucleation rate vs T and R (extract i*)
- Ostwald ripening of island ensemble
- Critical thickness determination for epitaxy
- Growth mode transition (FM→SK, VW→... )
- Submonolayer island size distribution (Amar-Family)

## L7: Applications
- Semiconductor epitaxy (MBE for quantum wells/dots)
- Catalytic nanoparticle synthesis and stability
- Magnetic thin film media (CoPt, FePt L1₀ ordering)
- Optical coatings (layer uniformity)
- Barrier layers for Cu interconnects (TaN/Ta)
- Transparent conducting oxides (ITO, AZO)
- 2D material growth (graphene, MoS₂)
- ALD nucleation for high-k dielectrics
- Automotive catalytic converter washcoat stability

## L8: Advanced Methods
- Coverage-dependent nucleation barrier
- Binary/compound nucleation (alloy thin films)
- Ehrlich-Schwoebel mound instability
- Kinetic Monte Carlo (kMC) for island growth
- Phase-field modeling of thin film growth
- Dislocation dynamics (glide velocity)
- Elastic interaction between coherent islands
- Quantum dot self-assembly (SK mode)
- Anomalous ripening with elastic stress
- Anisotropic ripening on vicinal surfaces
- Tracer/correlated diffusion

## L9: Research Frontiers
- Single-atom manipulation for quantum devices
- 2D material nucleation (graphene, hBN, TMDs)
- Machine learning for growth optimization
- In situ TEM observation of nucleation
- Atomic-layer-controlled epitaxy
- Plasmon-enhanced growth
- Topological insulator thin films
- Ferroelectric/multiferroic epitaxy
