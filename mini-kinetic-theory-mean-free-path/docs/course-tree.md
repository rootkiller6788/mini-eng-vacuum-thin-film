# Course Tree — Prerequisites & Dependencies

## Prerequisites for This Module

### Immediate Prerequisites (must know)
1. **Classical Mechanics** — Newton's laws, energy, momentum
2. **Calculus** — Integration, differentiation, differential equations
3. **Probability & Statistics** — PDF, CDF, moments, Gaussian distribution
4. **Thermodynamics** — Temperature, pressure, ideal gas law, degrees of freedom
5. **Basic Chemistry** — Atomic/molecular masses, Avogadro's number

### Helpful Background
1. **Statistical Mechanics** — Partition functions, Boltzmann factor
2. **Fluid Mechanics** — Continuum hypothesis, viscosity concept
3. **Vacuum Technology** — Pressure ranges, pump types (can be learned in parallel)
4. **Numerical Methods** — Monte Carlo sampling, numerical integration

## Module Dependency Tree (within mini-engineering-physics)

```
mini-eng-thermodynamics (0)
  └─> mini-kinetic-theory-mean-free-path (this module)
        ├─> mini-eng-fluid-mechanics (1) — uses viscosity models
        ├─> mini-eng-heat-mass-transfer (2) — uses κ, Pr, Le
        ├─> mini-eng-plasma-basics (6) — uses electron MFP
        ├─> mini-eng-vacuum-thin-film/sputtering (sibling) — uses MFP, flux
        └─> mini-eng-transport-phenomena (8) — uses CE theory
```

## Knowledge Flow Within This Module

```
L1: Definitions
├── MB Distribution, Speeds, MFP, Kn, Flux, η/κ/D
│
├── L2: Core Concepts
│   ├── 3D velocity distribution
│   ├── Collision statistics
│   ├── Effusion, cosine emission
│   └── Flow regime classification
│
├── L3: Engineering Quantities
│   ├── MFP at STP / vacuum levels
│   ├── Transport property references
│   └── Dimensionless numbers (Pr,Sc,Le)
│
├── L4: Conservation Laws
│   ├── p = nkT (momentum → pressure)
│   ├── Equipartition (energy)
│   └── Chapman-Enskog (Boltzmann → transport)
│
├── L5: Engineering Methods
│   ├── 6 MFP computation variants
│   ├── 3 viscosity/conductivity methods
│   ├── Conductance formulas
│   └── Pump-down, outgassing
│
├── L6: Engineering Problems
│   ├── Process pressure requirements
│   ├── Step coverage / uniformity
│   └── System sizing
│
├── L7: Applications
│   ├── Semiconductor PVD
│   ├── Optical coatings
│   └── Vacuum system design
│
├── L8: Advanced Methods
│   ├── LJ collision integrals
│   ├── VHS model
│   ├── Binary mixture transport
│   └── Slip/jump boundary conditions
│
└── L9: Research Frontiers
    ├── Knudsen layer / non-equilibrium VDF
    ├── BGK relaxation model
    └── Nano-confined gas dynamics
```

## Key Equations Flow

```
Maxwell-Boltzmann Distribution
  f(v) = 4π(m/2πkT)^(3/2) v² exp(-mv²/2kT)
    │
    ├── Characteristic Speeds
    │   ⟨v⟩ = √(8kT/πm),  v_rms = √(3kT/m),  v_mp = √(2kT/m)
    │
    ├── Collision Frequency  ν = √2 n σ ⟨v⟩
    │   │
    │   └── Mean Free Path  λ = ⟨v⟩/ν = 1/(√2 n σ)
    │       │
    │       ├── Knudsen Number  Kn = λ/L
    │       │
    │       ├── Flux  J = (1/4)n⟨v⟩
    │       │   └── Conductance  C = (1/4)⟨v⟩A
    │       │
    │       └── Transport Coefficients
    │           η = (1/3)ρ⟨v⟩λ (viscosity)
    │           κ = (1/3)ρcᵥ⟨v⟩λ (thermal conductivity)
    │           D = (1/3)⟨v⟩λ (diffusion)
    │
    └── Chapman-Enskog Refinement
        η = (5/16)√(πmkT) / (πσ²Ω^(2,2)*)
        κ = (25/32)√(πkT)cᵥ / (πσ²mΩ^(2,2)*)
        D = (3/8)√(πk³T³/m) / (πpσ²Ω^(1,1)*)
```
