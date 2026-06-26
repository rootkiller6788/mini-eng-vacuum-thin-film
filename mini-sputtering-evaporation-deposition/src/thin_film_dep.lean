/-
  Formalization: Thin Film Deposition Physics
  Module: mini-sputtering-evaporation-deposition

  Provides Lean 4 formal definitions and theorems for:
  - Sputtering yield (Sigmund theory)
  - Evaporation flux (Hertz-Knudsen)
  - Cosine law thickness distribution
  - Step coverage and conformality

  References:
    Sigmund (1969) Phys. Rev. 184, 383
    Ohring (2002) Materials Science of Thin Films
-/

structure SputterMaterial where
  Z1 : Nat
  Z2 : Nat
  M1 : Float
  M2 : Float
  Us : Float
  rho : Float
  E_th : Float
deriving Repr

structure IonBeam where
  energy          : Float
  theta           : Float
  current_density : Float
deriving Repr

structure SputterYield where
  Y_total   : Float
  Y_energy  : Float
  Y_angular : Float
  eps_reduced : Float
deriving Repr

structure Evaporant where
  molar_mass : Float
  density    : Float
  H_vap      : Float
  T_melt     : Float
  T_boil     : Float
  alpha_stick : Float
deriving Repr

structure DepositionParams where
  base_pressure    : Float
  process_pressure : Float
  substrate_temp   : Float
  target_thickness : Float
  film_density     : Float
  molar_mass       : Float
  sticking_coeff   : Float
deriving Repr

/-- Energy transfer factor: gamma = 4*M1*M2/(M1+M2)^2 -/
def energyTransferFactor (M1 M2 : Float) : Float :=
  4.0 * M1 * M2 / ((M1 + M2) * (M1 + M2))

/-- Lindhard screening length -/
def lindhardScreeningLength (Z1 Z2 : Float) : Float :=
  let a0 : Float := 0.529177e-10
  0.8853 * a0 / ((Z1 ^ (2.0/3.0) + Z2 ^ (2.0/3.0)).sqrt)

/-- Sigmund sputtering yield: Y = 0.042 * alpha * Sn(eps) / Us -/
def sigmundYield (alpha Sn Us : Float) : Float :=
  0.042 * alpha * Sn / Us

/-- Cosine emission law: I(phi) = I0 * cos(phi) (Knudsen law) -/
def cosineEmission (I0 phi : Float) : Float :=
  I0 * phi.cos

/-- Point source thickness ratio at radial distance r, height h -/
def pointSourceThicknessRatio (r h : Float) : Float :=
  let rr := r / h
  1.0 / ((1.0 + rr * rr) ^ 1.5)

/-- Small area source thickness ratio -/
def smallAreaSourceThicknessRatio (r h : Float) : Float :=
  let rr := r / h
  1.0 / ((1.0 + rr * rr) * (1.0 + rr * rr))

/-- Hertz-Knudsen evaporation flux -/
def hertzKnudsenFlux (alphaV Peq Pamb M R T : Float) : Float :=
  let Pnet := Peq - Pamb
  let pi : Float := 3.14159265358979323846
  if Pnet <= 0.0 then 0.0
  else alphaV * Pnet * (M / (2.0 * pi * R * T)).sqrt

/-- Sauerbrey equation -/
def sauerbreyShift (f0 dmA rhoq muq : Float) : Float :=
  let Zq := (rhoq * muq).sqrt
  -2.0 * f0 * f0 * dmA / Zq

/-- Step coverage ratio -/
def stepCoverage (tBottom tTop : Float) : Float :=
  if tTop <= 0.0 then 0.0 else tBottom / tTop

/-- Conformality: min thickness / max thickness in feature -/
def conformality (tTop tSidewall tBottom : Float) : Float :=
  let tMin := min (min tTop tSidewall) tBottom
  let tMax := max (max tTop tSidewall) tBottom
  if tMax <= 0.0 then 0.0 else tMin / tMax

/-- Energy transfer factor is in (0, 1] for positive masses (Nat domain) -/
theorem energyTransferBoundsNat (M1 M2 : Nat) (h1 : M1 > 0) (h2 : M2 > 0) :
    (4 * M1 * M2) <= ((M1 + M2) * (M1 + M2)) := by
  have hsq : (M1 - M2) * (M1 - M2) >= 0 := by
    apply Nat.zero_le
  have h_expand : (M1 + M2) * (M1 + M2) = 4 * M1 * M2 + (M1 - M2) * (M1 - M2) := by
    ring
  rw [h_expand]
  omega

/-- Point source at center (r=0) gives thickness ratio = 1 -/
theorem pointSourceCenter (h : Float) (hh : h > 0) : pointSourceThicknessRatio 0.0 h = 1.0 := by
  unfold pointSourceThicknessRatio
  have hzero : (0.0 : Float) / h = 0.0 := by
    field_simp [ne_of_gt hh]
  rw [hzero]
  norm_num

/-- Step coverage non-negative for positive thicknesses -/
theorem stepCoverageNonneg (tBottom tTop : Float) (hBot : tBottom >= 0) (hTop : tTop > 0) :
    stepCoverage tBottom tTop >= 0 := by
  unfold stepCoverage
  simp [ne_of_gt hTop]
  apply div_nonneg hBot (by linarith)

/-- Conformality symmetry: swapping top and bottom does not change result -/
theorem conformalitySymm (t1 t2 t3 : Float) :
    conformality t1 t2 t3 = conformality t3 t2 t1 := by
  unfold conformality
  have h_min : min (min t1 t2) t3 = min (min t3 t2) t1 := by
    simp [min_comm, min_assoc, min_left_comm]
  have h_max : max (max t1 t2) t3 = max (max t3 t2) t1 := by
    simp [max_comm, max_assoc, max_left_comm]
  rw [h_min, h_max]

inductive StructureZone where
  | zone1
  | zone2
  | zone3
deriving Repr

def classifyZone (Tsub Tmelt : Float) : StructureZone :=
  let ratio := Tsub / Tmelt
  if ratio < 0.3 then StructureZone.zone1
  else if ratio < 0.5 then StructureZone.zone2
  else StructureZone.zone3

theorem zone1Condition (Tsub Tmelt : Float) (hpos : Tmelt > 0) (h : Tsub / Tmelt < 0.3) :
    classifyZone Tsub Tmelt = StructureZone.zone1 := by
  unfold classifyZone
  simp [h]

theorem zone3Condition (Tsub Tmelt : Float) (hpos : Tmelt > 0) (h : Tsub / Tmelt >= 0.5) :
    classifyZone Tsub Tmelt = StructureZone.zone3 := by
  unfold classifyZone
  have h1 : -. (Tsub / Tmelt < 0.3) := by linarith
  have h2 : -. (Tsub / Tmelt < 0.5) := by linarith
  simp [h1, h2]

inductive GrowthMode where
  | volmerWeber
  | frankVanDerMerwe
  | stranskiKrastanov
deriving Repr

def classifyGrowthMode (gammaFilm gammaInterface gammaSubstrate : Float) : GrowthMode :=
  let wetting := gammaSubstrate - gammaFilm - gammaInterface
  if wetting >= 0.0 then GrowthMode.frankVanDerMerwe
  else if wetting > -0.5 * gammaFilm then GrowthMode.stranskiKrastanov
  else GrowthMode.volmerWeber

theorem wettingImpliesFM (gf gi gs : Float) (h : gs - gf - gi >= 0) :
    classifyGrowthMode gf gi gs = GrowthMode.frankVanDerMerwe := by
  unfold classifyGrowthMode
  simp [h]
