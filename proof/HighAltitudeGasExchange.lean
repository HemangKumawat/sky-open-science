/-!
# HighAltitudeGasExchange — Coupled Alveolar Gas Equation, Hypoxia–Alkalosis Trade-Off & Collapse Ceiling

Formalizes the exact coupled pulmonary gas-exchange laws underlying our high-altitude
biophysics analysis (`code/biophysics/simulate_high_altitude_and_modalities.py`, motivated by
SSIAR's Leh Ladakh 3,500 m high-altitude SKY/AMP studies: PMID 36743761, Brain Behav 2020,
Annals of Neurosciences 2022) over the rationals `ℚ` with **zero Mathlib dependencies**
(Lean 4 core `Init` only):

1. `pAO2_strict_mono_in_vt`        — above dead space, increasing tidal volume `V_T` strictly
                                     INCREASES alveolar `PAO₂` (exact opposite sign to `PaCO₂`).
2. `pAO2_strict_mono_in_pb`        — rising altitude (lower barometric pressure `P_B2 < P_B1`)
                                     strictly REDUCES `PAO₂` at fixed ventilation.
3. `hypoxic_floor_iff_min_vt`      — exact closed-form lower tidal-volume bound `V_min(P_B)`:
                                     `PAO₂ ≥ P_O2_min ↔ V_min(P_B) ≤ V_T` whenever `PIO₂ > P_O2_min`.
4. `feasible_corridor_iff`         — exact two-sided `iff` safety corridor:
                                     `(PaCO₂ ≥ P_CO2_min ∧ PAO₂ ≥ P_O2_min) ↔ (V_min(P_B) ≤ V_T ≤ V_max)`.
5. `altitude_narrows_corridor`     — rising altitude (`P_B2 < P_B1`) strictly raises `V_min(P_B)`
                                     while leaving `V_max` invariant, strictly narrowing the safe corridor.
6. `corridor_collapse_ceiling`     — **Exact Altitude Collapse Theorem**: whenever inspired oxygen
                                     satisfies `PIO₂ < P_O2_min + P_CO2_min / RQ`, NO tidal volume
                                     `V_T > V_D` can simultaneously prevent hypoxia (`PAO₂ ≥ P_O2_min`)
                                     and hypocapnic alkalosis (`PaCO₂ ≥ P_CO2_min`).
7. `leh_3500m_vs_everest_corridor` — exact rational instantiation at Leh (`3,500 m`, `P_B = 4933/10 mmHg`,
                                     `FiO₂ = 2093/10000`, `PH₂O = 47`, `RQ = 4/5`, `K = 863/4`,
                                     `f = 57/60`, `V_D = 15/100`): at Leh, sea-level shallow SKY
                                     (`0.255 L`) falls strictly below `PAO₂ = 50 mmHg`, while `+30 mL`
                                     (`0.285 L`) sits strictly inside BOTH safety bounds; at Everest
                                     Base Camp (`P_B = 3859/10 mmHg`), the corridor is mathematically empty.

## Explicit Non-Goals (Honest Boundary Ledger)
- Proves exact equilibrium alveolar gas-exchange inequalities over `ℚ`; does NOT prove
  Severinghaus nonlinear `SpO₂` hemoglobin saturation curves, renal bicarbonate compensation
  during multi-week acclimatization, or clinical efficacy at high altitude.

Checked with Lean 4 (zero sorry, standard axioms only).
-/

namespace HighAltitudeGasExchange

/-- Effective alveolar ventilation `V_A` (L/min) above anatomical dead space `V_D`. -/
def alveolarVent (f vt vd : Rat) : Rat :=
  if vt ≤ vd then 0 else 60 * f * (vt - vd)

/-- Steady-state arterial `PaCO₂ = K / V_A` (mmHg). -/
def eqPaCO2 (K f vt vd : Rat) : Rat :=
  K / alveolarVent f vt vd

/-- Inspired tracheal oxygen partial pressure `PIO₂ = FiO₂ * (P_B - P_H2O)` (mmHg). -/
def inspiredPO2 (fiO2 pb ph2o : Rat) : Rat :=
  fiO2 * (pb - ph2o)

/-- Coupled Alveolar Gas Equation `PAO₂ = PIO₂ - PaCO₂ / RQ` (mmHg). -/
def eqPAO2 (fiO2 pb ph2o rq K f vt vd : Rat) : Rat :=
  inspiredPO2 fiO2 pb ph2o - eqPaCO2 K f vt vd / rq

/-- Lower tidal-volume bound `V_min(P_B)` needed to maintain `PAO₂ ≥ P_O2_min`. -/
def minVtHypoxia (fiO2 pb ph2o rq K f vd pO2Min : Rat) : Rat :=
  vd + K / (60 * f * rq * (inspiredPO2 fiO2 pb ph2o - pO2Min))

/-- Upper tidal-volume bound `V_max` needed to maintain `PaCO₂ ≥ P_CO2_min`. -/
def maxVtAlkalosis (K f vd pCO2Min : Rat) : Rat :=
  vd + K / (60 * f * pCO2Min)

private theorem div_mul_cancel_rat {x y : Rat} (hy : y ≠ 0) : (x / y) * y = x := by
  rw [Rat.div_def]
  have h := Rat.inv_mul_cancel y hy
  grind

private theorem mul_div_cancel_rat {x y : Rat} (hy : y ≠ 0) : (x * y) / y = x := by
  rw [Rat.div_def]
  have h := Rat.mul_inv_cancel y hy
  grind

private theorem div_le_div_of_pos_right {x y c : Rat} (hxy : x ≤ y) (hc : 0 < c) :
    x / c ≤ y / c := by
  rw [Rat.div_def, Rat.div_def]
  have hinv : 0 < c⁻¹ := Rat.inv_pos.mpr hc
  exact Rat.mul_le_mul_of_nonneg_right hxy (by grind)

private theorem div_lt_div_of_pos_left {K a b : Rat} (hK : 0 < K) (ha : 0 < a) (hab : a < b) :
    K / b < K / a := by
  have hb : 0 < b := by grind
  have ha0 : a ≠ 0 := by grind
  have hb0 : b ≠ 0 := by grind
  have ha_inv : 0 < a⁻¹ := Rat.inv_pos.mpr ha
  have hb_inv : 0 < b⁻¹ := Rat.inv_pos.mpr hb
  have hpos : 0 < K * ((b - a) * (a⁻¹ * b⁻¹)) :=
    Rat.mul_pos hK (Rat.mul_pos (by grind) (Rat.mul_pos ha_inv hb_inv))
  have ha1 := Rat.mul_inv_cancel a ha0
  have hb1 := Rat.mul_inv_cancel b hb0
  have heq : K * ((b - a) * (a⁻¹ * b⁻¹)) = K * a⁻¹ - K * b⁻¹ := by grind
  rw [heq] at hpos
  rw [Rat.div_def, Rat.div_def]
  grind

private theorem div_lt_div_of_pos_right {a b c : Rat} (hab : a < b) (hc : 0 < c) :
    a / c < b / c := by
  rw [Rat.div_def, Rat.div_def]
  have hinv : 0 < c⁻¹ := Rat.inv_pos.mpr hc
  have hpos : 0 < (b - a) * c⁻¹ := Rat.mul_pos (by grind) hinv
  grind

/-- Theorem 1 (Opposing Monotonicity of `PAO₂` in `V_T`):
Above dead space, increasing tidal volume strictly INCREASES alveolar `PAO₂`
(whereas `PaCO₂` strictly decreases). -/
theorem pAO2_strict_mono_in_vt (fiO2 pb ph2o rq K f v1 v2 vd : Rat)
    (hrq : 0 < rq) (hK : 0 < K) (hf : 0 < f) (h1 : vd < v1) (h12 : v1 < v2) :
    eqPAO2 fiO2 pb ph2o rq K f v1 vd < eqPAO2 fiO2 pb ph2o rq K f v2 vd := by
  unfold eqPAO2 eqPaCO2 alveolarVent
  have hn1 : ¬ (v1 ≤ vd) := by grind
  have hn2 : ¬ (v2 ≤ vd) := by grind
  simp [hn1, hn2]
  have h60f : 0 < 60 * f := by grind
  have hva1 : 0 < 60 * f * (v1 - vd) := Rat.mul_pos h60f (by grind)
  have hdiff : 0 < 60 * f * (v2 - v1) := Rat.mul_pos h60f (by grind)
  have hv12 : 60 * f * (v1 - vd) < 60 * f * (v2 - vd) := by grind
  have hco2 : K / (60 * f * (v2 - vd)) < K / (60 * f * (v1 - vd)) :=
    div_lt_div_of_pos_left hK hva1 hv12
  have hdiv : (K / (60 * f * (v2 - vd))) / rq < (K / (60 * f * (v1 - vd))) / rq :=
    div_lt_div_of_pos_right hco2 hrq
  grind

/-- Theorem 2 (Barometric Altitude Penalty):
Lower barometric pressure (`pb2 < pb1`, i.e. higher altitude) strictly reduces `PAO₂`
at any fixed ventilation. -/
theorem pAO2_strict_mono_in_pb (fiO2 pb1 pb2 ph2o rq K f vt vd : Rat)
    (hfi : 0 < fiO2) (hpb : pb2 < pb1) :
    eqPAO2 fiO2 pb2 ph2o rq K f vt vd < eqPAO2 fiO2 pb1 ph2o rq K f vt vd := by
  unfold eqPAO2 inspiredPO2
  have hpos : 0 < fiO2 * (pb1 - pb2) := Rat.mul_pos hfi (by grind)
  grind

/-- Theorem 3 (Exact Closed-Form Hypoxia Floor `V_min(P_B)`):
Above dead space (`V_T > V_D`) with inspired oxygen margin `PIO₂ > P_O2_min`,
`PAO₂ ≥ P_O2_min` holds IF AND ONLY IF `V_min(P_B) ≤ V_T`. -/
theorem hypoxic_floor_iff_min_vt (fiO2 pb ph2o rq K f vt vd pO2Min : Rat)
    (hrq : 0 < rq) (hf : 0 < f) (hvt : vd < vt)
    (hmargin : pO2Min < inspiredPO2 fiO2 pb ph2o) :
    pO2Min ≤ eqPAO2 fiO2 pb ph2o rq K f vt vd ↔
      minVtHypoxia fiO2 pb ph2o rq K f vd pO2Min ≤ vt := by
  unfold eqPAO2 eqPaCO2 minVtHypoxia alveolarVent
  have hnot : ¬ (vt ≤ vd) := by grind
  simp [hnot]
  let M := inspiredPO2 fiO2 pb ph2o - pO2Min
  have hM : 0 < M := by dsimp only [M]; grind
  have h60f : 0 < 60 * f := by grind
  have hva : 0 < 60 * f * (vt - vd) := Rat.mul_pos h60f (by grind)
  have hden : 0 < 60 * f * rq * M := Rat.mul_pos (Rat.mul_pos h60f hrq) hM
  have hrq0 : rq ≠ 0 := by grind
  have hva0 : 60 * f * (vt - vd) ≠ 0 := by grind
  have hden0 : 60 * f * rq * M ≠ 0 := by grind
  constructor
  · intro hle
    have h1 : (K / (60 * f * (vt - vd))) / rq ≤ M := by dsimp only [M]; grind
    have h2 := Rat.mul_le_mul_of_nonneg_right h1 (by grind : (0 : Rat) ≤ rq)
    rw [div_mul_cancel_rat hrq0] at h2
    have h3 := Rat.mul_le_mul_of_nonneg_right h2 (by grind : (0 : Rat) ≤ 60 * f * (vt - vd))
    rw [div_mul_cancel_rat hva0] at h3
    have h4 : K ≤ (vt - vd) * (60 * f * rq * M) := by grind
    have h5 := div_le_div_of_pos_right h4 hden
    rw [mul_div_cancel_rat hden0] at h5
    dsimp only [M] at h5
    grind
  · intro hvt_ge
    have h1 : K / (60 * f * rq * M) ≤ vt - vd := by dsimp only [M]; grind
    have h2 := Rat.mul_le_mul_of_nonneg_right h1 (by grind : (0 : Rat) ≤ 60 * f * rq * M)
    rw [div_mul_cancel_rat hden0] at h2
    have h3 : K ≤ (M * rq) * (60 * f * (vt - vd)) := by grind
    have h4 := div_le_div_of_pos_right h3 hva
    rw [mul_div_cancel_rat hva0] at h4
    have h5 := div_le_div_of_pos_right h4 hrq
    rw [mul_div_cancel_rat hrq0] at h5
    dsimp only [M] at h5
    grind

private theorem alkalosis_iff_max_vt (K f vt vd pCO2Min : Rat)
    (hf : 0 < f) (hvt : vd < vt) (hp : 0 < pCO2Min) :
    pCO2Min ≤ eqPaCO2 K f vt vd ↔ vt ≤ maxVtAlkalosis K f vd pCO2Min := by
  unfold eqPaCO2 maxVtAlkalosis alveolarVent
  have hnot : ¬ (vt ≤ vd) := by grind
  simp [hnot]
  have h60f : 0 < 60 * f := by grind
  have hva : 0 < 60 * f * (vt - vd) := Rat.mul_pos h60f (by grind)
  have hden : 0 < 60 * f * pCO2Min := Rat.mul_pos h60f hp
  have hva0 : 60 * f * (vt - vd) ≠ 0 := by grind
  have hden0 : 60 * f * pCO2Min ≠ 0 := by grind
  constructor
  · intro hle
    have h1 := Rat.mul_le_mul_of_nonneg_right hle (by grind : (0 : Rat) ≤ 60 * f * (vt - vd))
    rw [div_mul_cancel_rat hva0] at h1
    have h2 : (vt - vd) * (60 * f * pCO2Min) ≤ K := by grind
    have h3 := div_le_div_of_pos_right h2 hden
    rw [mul_div_cancel_rat hden0] at h3
    grind
  · intro hvt_le
    have h1 : vt - vd ≤ K / (60 * f * pCO2Min) := by grind
    have h2 := Rat.mul_le_mul_of_nonneg_right h1 (by grind : (0 : Rat) ≤ 60 * f * pCO2Min)
    rw [div_mul_cancel_rat hden0] at h2
    have h3 : pCO2Min * (60 * f * (vt - vd)) ≤ K := by grind
    have h4 := div_le_div_of_pos_right h3 hva
    rw [mul_div_cancel_rat hva0] at h4
    exact h4

/-- Theorem 4 (Exact Two-Sided Safe Acclimatization Corridor):
Simultaneous hypoxic safety (`PAO₂ ≥ P_O2_min`) AND hypocapnic safety (`PaCO₂ ≥ P_CO2_min`)
hold IF AND ONLY IF `V_T` lies inside the closed corridor `[V_min(P_B), V_max]`. -/
theorem feasible_corridor_iff (fiO2 pb ph2o rq K f vt vd pO2Min pCO2Min : Rat)
    (hrq : 0 < rq) (hf : 0 < f) (hvt : vd < vt) (hpCO2 : 0 < pCO2Min)
    (hmargin : pO2Min < inspiredPO2 fiO2 pb ph2o) :
    (pCO2Min ≤ eqPaCO2 K f vt vd ∧ pO2Min ≤ eqPAO2 fiO2 pb ph2o rq K f vt vd) ↔
      (minVtHypoxia fiO2 pb ph2o rq K f vd pO2Min ≤ vt ∧ vt ≤ maxVtAlkalosis K f vd pCO2Min) := by
  have hA := alkalosis_iff_max_vt K f vt vd pCO2Min hf hvt hpCO2
  have hH := hypoxic_floor_iff_min_vt fiO2 pb ph2o rq K f vt vd pO2Min hrq hf hvt hmargin
  exact ⟨fun ⟨a, b⟩ => ⟨hH.mp b, hA.mp a⟩, fun ⟨a, b⟩ => ⟨hA.mpr b, hH.mpr a⟩⟩

/-- Theorem 5 (Altitude Narrowing of the Safe Tidal-Volume Corridor):
As altitude rises (`pb2 < pb1`), the hypoxia floor `V_min(P_B)` strictly rises while `V_max`
stays constant, strictly shrinking the safe breathing corridor width `V_max - V_min(P_B)`. -/
theorem altitude_narrows_corridor (fiO2 pb1 pb2 ph2o rq K f vd pO2Min pCO2Min : Rat)
    (hfi : 0 < fiO2) (hrq : 0 < rq) (hK : 0 < K) (hf : 0 < f)
    (hpb : pb2 < pb1) (hm2 : pO2Min < inspiredPO2 fiO2 pb2 ph2o) :
    maxVtAlkalosis K f vd pCO2Min - minVtHypoxia fiO2 pb2 ph2o rq K f vd pO2Min <
      maxVtAlkalosis K f vd pCO2Min - minVtHypoxia fiO2 pb1 ph2o rq K f vd pO2Min := by
  unfold minVtHypoxia maxVtAlkalosis inspiredPO2 at *
  have h60frq : 0 < 60 * f * rq := Rat.mul_pos (by grind) hrq
  have ha : 0 < 60 * f * rq * (fiO2 * (pb2 - ph2o) - pO2Min) := Rat.mul_pos h60frq (by grind)
  have hdp : 0 < fiO2 * (pb1 - pb2) := Rat.mul_pos hfi (by grind)
  have hdiff : 0 < 60 * f * rq * (fiO2 * (pb1 - pb2)) := Rat.mul_pos h60frq hdp
  have hab : 60 * f * rq * (fiO2 * (pb2 - ph2o) - pO2Min) <
      60 * f * rq * (fiO2 * (pb1 - ph2o) - pO2Min) := by grind
  have hlt := div_lt_div_of_pos_left hK ha hab
  grind

/-- Theorem 6 (Exact Unacclimatized Altitude Collapse Ceiling):
Whenever inspired oxygen falls strictly below `P_O2_min + P_CO2_min / RQ` (at sea-level RQ=0.8,
`PIO₂ < 50 + 24/0.8 = 80 mmHg`, corresponding to ~4,566 m), NO tidal volume `V_T` can
simultaneously satisfy `PAO₂ ≥ P_O2_min` and `PaCO₂ ≥ P_CO2_min`. -/
theorem corridor_collapse_ceiling (fiO2 pb ph2o rq K f vt vd pO2Min pCO2Min : Rat)
    (hrq : 0 < rq) (hceil : inspiredPO2 fiO2 pb ph2o < pO2Min + pCO2Min / rq) :
    ¬ (pCO2Min ≤ eqPaCO2 K f vt vd ∧ pO2Min ≤ eqPAO2 fiO2 pb ph2o rq K f vt vd) := by
  intro ⟨hco2, ho2⟩
  unfold eqPAO2 at ho2
  have hdiv : pCO2Min / rq ≤ eqPaCO2 K f vt vd / rq := div_le_div_of_pos_right hco2 hrq
  grind

/-- Theorem 7 (Leh 3,500 m vs Everest Base Camp Concrete Instantiation):
At Leh Ladakh (`3,500 m`, `P_B = 4933/10 mmHg`, `FiO₂ = 2093/10000`, `PH₂O = 47`, `RQ = 4/5`,
`K = 863/4`, `f = 57/60`, `V_D = 15/100`):
  (a) Sea-level shallow SKY (`0.255 L`) drops strictly below `PAO₂ = 50 mmHg` (`48.34 mmHg`),
  (b) Adding `+30 mL` (`0.285 L`) sits strictly inside BOTH bounds (`PAO₂ > 50 ∧ PaCO₂ > 24`),
  (c) At Everest Base Camp (`5,364 m`, `P_B = 3859/10 mmHg`), NO `V_T` can satisfy both bounds. -/
theorem leh_3500m_vs_everest_corridor (vtAny : Rat) :
    eqPAO2 (2093 / 10000) (4933 / 10) 47 (4 / 5) (863 / 4) (57 / 60) (255 / 1000) (15 / 100) < 50 ∧
    (24 < eqPaCO2 (863 / 4) (57 / 60) (285 / 1000) (15 / 100) ∧
     50 < eqPAO2 (2093 / 10000) (4933 / 10) 47 (4 / 5) (863 / 4) (57 / 60) (285 / 1000) (15 / 100)) ∧
    ¬ (24 ≤ eqPaCO2 (863 / 4) (57 / 60) vtAny (15 / 100) ∧
       50 ≤ eqPAO2 (2093 / 10000) (3859 / 10) 47 (4 / 5) (863 / 4) (57 / 60) vtAny (15 / 100)) := by
  refine ⟨?_, ⟨?_, ?_⟩, ?_⟩
  · -- (a) Leh 0.255 L: PAO2 = 2093/10000 * 4463/10 - (863/4 / 5985/1000) / (4/5) < 50
    unfold eqPAO2 eqPaCO2 inspiredPO2 alveolarVent
    have hnot : ¬ ((255 : Rat) / 1000 ≤ 15 / 100) := by grind
    simp [hnot]
    have hva : (60 : Rat) * (57 / 60) * (255 / 1000 - 15 / 100) = 5985 / 1000 := by grind
    rw [hva]
    have hden_pos : 0 < ((5985 : Rat) / 1000) * (4 / 5) := by grind
    have hinv : 0 < (((5985 : Rat) / 1000) * (4 / 5))⁻¹ := Rat.inv_pos.mpr hden_pos
    have hmul1 : (863 / 4 : Rat) / (5985 / 1000) / (4 / 5) =
        (863 / 4) * (((5985 : Rat) / 1000) * (4 / 5))⁻¹ := by
      rw [Rat.div_def, Rat.div_def]
      have h1 := Rat.mul_inv_cancel ((5985 : Rat) / 1000) (by grind)
      have h2 := Rat.mul_inv_cancel ((4 : Rat) / 5) (by grind)
      have h3 := Rat.mul_inv_cancel (((5985 : Rat) / 1000) * (4 / 5)) (by grind)
      grind
    rw [hmul1]
    have hcancel := Rat.mul_inv_cancel (((5985 : Rat) / 1000) * (4 / 5)) (by grind)
    have hpos : 0 < ((863 : Rat) / 4 - ((2093 / 10000) * (4933 / 10 - 47) - 50) * (((5985 : Rat) / 1000) * (4 / 5))) *
        (((5985 : Rat) / 1000) * (4 / 5))⁻¹ := Rat.mul_pos (by grind) hinv
    have heq : ((863 : Rat) / 4 - ((2093 / 10000) * (4933 / 10 - 47) - 50) * (((5985 : Rat) / 1000) * (4 / 5))) *
        (((5985 : Rat) / 1000) * (4 / 5))⁻¹ =
        (863 / 4) * (((5985 : Rat) / 1000) * (4 / 5))⁻¹ - ((2093 / 10000) * (4933 / 10 - 47) - 50) := by grind
    rw [heq] at hpos
    grind
  · -- (b1) Leh 0.285 L: PaCO2 = (863/4) / (7695/1000) > 24
    unfold eqPaCO2 alveolarVent
    have hnot : ¬ ((285 : Rat) / 1000 ≤ 15 / 100) := by grind
    simp [hnot]
    have hva : (60 : Rat) * (57 / 60) * (285 / 1000 - 15 / 100) = 7695 / 1000 := by grind
    rw [hva]
    have hinv : 0 < ((7695 : Rat) / 1000)⁻¹ := Rat.inv_pos.mpr (by grind)
    have hcancel := Rat.mul_inv_cancel ((7695 : Rat) / 1000) (by grind)
    have hpos : 0 < ((863 : Rat) / 4 - 24 * (7695 / 1000)) * ((7695 : Rat) / 1000)⁻¹ :=
      Rat.mul_pos (by grind) hinv
    have heq : ((863 : Rat) / 4 - 24 * (7695 / 1000)) * ((7695 : Rat) / 1000)⁻¹ =
        (863 / 4) * ((7695 : Rat) / 1000)⁻¹ - 24 := by grind
    rw [heq] at hpos
    rw [Rat.div_def]
    grind
  · -- (b2) Leh 0.285 L: PAO2 > 50
    unfold eqPAO2 eqPaCO2 inspiredPO2 alveolarVent
    have hnot : ¬ ((285 : Rat) / 1000 ≤ 15 / 100) := by grind
    simp [hnot]
    have hva : (60 : Rat) * (57 / 60) * (285 / 1000 - 15 / 100) = 7695 / 1000 := by grind
    rw [hva]
    have hden_pos : 0 < ((7695 : Rat) / 1000) * (4 / 5) := by grind
    have hinv : 0 < (((7695 : Rat) / 1000) * (4 / 5))⁻¹ := Rat.inv_pos.mpr hden_pos
    have hmul1 : (863 / 4 : Rat) / (7695 / 1000) / (4 / 5) =
        (863 / 4) * (((7695 : Rat) / 1000) * (4 / 5))⁻¹ := by
      rw [Rat.div_def, Rat.div_def]
      have h1 := Rat.mul_inv_cancel ((7695 : Rat) / 1000) (by grind)
      have h2 := Rat.mul_inv_cancel ((4 : Rat) / 5) (by grind)
      have h3 := Rat.mul_inv_cancel (((7695 : Rat) / 1000) * (4 / 5)) (by grind)
      grind
    rw [hmul1]
    have hcancel := Rat.mul_inv_cancel (((7695 : Rat) / 1000) * (4 / 5)) (by grind)
    have hpos : 0 < (((2093 / 10000) * (4933 / 10 - 47) - 50) * (((7695 : Rat) / 1000) * (4 / 5)) - (863 : Rat) / 4) *
        (((7695 : Rat) / 1000) * (4 / 5))⁻¹ := Rat.mul_pos (by grind) hinv
    have heq : (((2093 / 10000) * (4933 / 10 - 47) - 50) * (((7695 : Rat) / 1000) * (4 / 5)) - (863 : Rat) / 4) *
        (((7695 : Rat) / 1000) * (4 / 5))⁻¹ =
        ((2093 / 10000) * (4933 / 10 - 47) - 50) - (863 / 4) * (((7695 : Rat) / 1000) * (4 / 5))⁻¹ := by grind
    rw [heq] at hpos
    grind
  · -- (c) Everest Base Camp (385.9 mmHg): PIO2 = 70.93 < 50 + 24/(4/5) = 80 -> corridor collapsed!
    exact corridor_collapse_ceiling (2093 / 10000) (3859 / 10) 47 (4 / 5)
      (863 / 4) (57 / 60) vtAny (15 / 100) 50 24 (by grind) (by unfold inspiredPO2; grind)

end HighAltitudeGasExchange
