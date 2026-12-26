/-!
# BiophysicsDeadspace — Alveolar Dead-Space Cutoff, PaCO₂ Monotonicity & Safety Cliff (Guard G14)

Equilibrium gas-exchange laws behind `code/biophysics/simulate_sky_dynamics.py` over `ℚ`,
Lean 4 core only.

`eqPaCO2` returns `Option Rat`: there is no equilibrium PaCO₂ at or below dead space or with no
breathing. The old total quotient is kept as `eqPaCO2Raw` to state its hazard exactly:
`K / 0 = 0` in Lean, which reads as extreme hypocapnia where the physiology is CO₂ retention.

## Explicit Non-Goals (Honest Boundary Ledger)
- Bulk-flow model only: `V_A = 60 f (V_T − V_D)` with a fixed anatomical `V_D`. Near and below
  `V_D` this is not valid physiology. High-frequency ventilation clears CO₂ with tidal volumes
  under dead space through convective (Taylor) dispersion, pendelluft and diffusion. Fast Kriya
  at `V_T = 0.255 L` sits 0.105 L above `V_D = 0.15 L`, so every verdict here is conditional on
  the model. `safety_floor_iff_crit_deadspace` gives the exact margin: the shallow-SKY verdict
  holds if and only if effective dead space is at least 13309/136800 L (about 0.0973 L).
- Equilibrium statements, plus one relaxation-step lemma (`eulerStep_preserves_floor`). Does NOT
  prove the full coupled ODE trajectory, breath-hold dynamics or cerebrovascular reactivity.
- Does NOT prove clinical efficacy.

Checked with Lean 4 (`0 sorry`, standard axioms only).
-/

namespace BiophysicsDeadspace

/-- Effective alveolar ventilation `V_A` (L/min). -/
def alveolarVent (f vt vd : Rat) : Rat :=
  if vt ≤ vd then 0 else 60 * f * (vt - vd)

/-- Total quotient `K / V_A`. Meaningful only for `f > 0` and `V_T > V_D`. -/
def eqPaCO2Raw (K f vt vd : Rat) : Rat :=
  K / alveolarVent f vt vd

/-- Steady-state arterial PaCO₂ (mmHg), defined only with breathing above dead space. -/
def eqPaCO2 (K f vt vd : Rat) : Option Rat :=
  if 0 < f ∧ vd < vt then some (eqPaCO2Raw K f vt vd) else none

/-- Critical tidal volume at which steady-state PaCO₂ equals `P_min`. -/
def critTidalVolume (K f vd pMin : Rat) : Rat :=
  vd + K / (60 * f * pMin)

/-- Critical effective dead space at which steady-state PaCO₂ equals `P_min`. -/
def critDeadSpace (K f vt pMin : Rat) : Rat :=
  vt - K / (60 * f * pMin)

/-- One explicit relaxation step `c ↦ c + (p_eq − c) λ`, with `λ = dt / τ`. -/
def eulerStep (lam c peq : Rat) : Rat :=
  c + (peq - c) * lam

/-- Theorem 1 (Dead-Space Cutoff). -/
theorem alveolarVent_zero_le_deadspace (f vt vd : Rat) (h : vt ≤ vd) :
    alveolarVent f vt vd = 0 := by
  unfold alveolarVent
  simp [h]

/-- Theorem 2: above dead space with positive cadence, alveolar ventilation is positive. -/
theorem alveolarVent_pos_gt_deadspace (f vt vd : Rat) (hf : 0 < f) (hvt : vd < vt) :
    0 < alveolarVent f vt vd := by
  unfold alveolarVent
  have hnot : ¬ (vt ≤ vd) := by grind
  simp [hnot]
  have hdiff : 0 < vt - vd := by grind
  have h60f : 0 < 60 * f := by grind
  exact Rat.mul_pos h60f hdiff

/-- Theorem 3: above dead space, `V_A` is strictly increasing in `V_T`. -/
theorem alveolarVent_strict_mono (f v1 v2 vd : Rat) (hf : 0 < f) (h1 : vd < v1) (h12 : v1 < v2) :
    alveolarVent f v1 vd < alveolarVent f v2 vd := by
  unfold alveolarVent
  have hn1 : ¬ (v1 ≤ vd) := by grind
  have hn2 : ¬ (v2 ≤ vd) := by grind
  simp [hn1, hn2]
  have h60f : 0 < 60 * f := by grind
  have hsub : v1 - vd < v2 - vd := by grind
  have hpos : 0 < (60 * f) * ((v2 - vd) - (v1 - vd)) := Rat.mul_pos h60f (by grind)
  grind

private theorem div_pos_rat {x y : Rat} (hx : 0 < x) (hy : 0 < y) : 0 < x / y := by
  rw [Rat.div_def]
  exact Rat.mul_pos hx (Rat.inv_pos.mpr hy)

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

/-- Theorem 4 (raw form): above dead space the quotient is strictly decreasing in `V_T`. -/
theorem eqPaCO2Raw_strict_antimono (K f v1 v2 vd : Rat)
    (hK : 0 < K) (hf : 0 < f) (h1 : vd < v1) (h12 : v1 < v2) :
    eqPaCO2Raw K f v2 vd < eqPaCO2Raw K f v1 vd := by
  unfold eqPaCO2Raw
  have ha := alveolarVent_pos_gt_deadspace f v1 vd hf h1
  have hab := alveolarVent_strict_mono f v1 v2 vd hf h1 h12
  exact div_lt_div_of_pos_left hK ha hab

/-- Theorem 5 (raw form): above dead space, `PaCO₂ ≥ P_min ↔ V_T ≤ V_crit`. -/
theorem eqPaCO2Raw_safety_floor_iff_crit_vt (K f vt vd pMin : Rat)
    (hf : 0 < f) (hvt : vd < vt) (hp : 0 < pMin) :
    pMin ≤ eqPaCO2Raw K f vt vd ↔ vt ≤ critTidalVolume K f vd pMin := by
  unfold eqPaCO2Raw critTidalVolume alveolarVent
  have hnot : ¬ (vt ≤ vd) := by grind
  simp [hnot]
  have h60f : 0 < 60 * f := by grind
  have hdiff : 0 < vt - vd := by grind
  have hva : 0 < 60 * f * (vt - vd) := Rat.mul_pos h60f hdiff
  have hden : 0 < 60 * f * pMin := Rat.mul_pos h60f hp
  have hva0 : 60 * f * (vt - vd) ≠ 0 := by grind
  have hden0 : 60 * f * pMin ≠ 0 := by grind
  constructor
  · intro hle
    have hmul : pMin * (60 * f * (vt - vd)) ≤ (K / (60 * f * (vt - vd))) * (60 * f * (vt - vd)) :=
      Rat.mul_le_mul_of_nonneg_right hle (by grind)
    rw [div_mul_cancel_rat hva0] at hmul
    have hrew : (vt - vd) * (60 * f * pMin) ≤ K := by grind
    have hdiv := div_le_div_of_pos_right hrew hden
    rw [mul_div_cancel_rat hden0] at hdiv
    grind
  · intro hvt_le
    have hle2 : vt - vd ≤ K / (60 * f * pMin) := by grind
    have hmul : (vt - vd) * (60 * f * pMin) ≤ (K / (60 * f * pMin)) * (60 * f * pMin) :=
      Rat.mul_le_mul_of_nonneg_right hle2 (by grind)
    rw [div_mul_cancel_rat hden0] at hmul
    have hrew : pMin * (60 * f * (vt - vd)) ≤ K := by grind
    have hdiv := div_le_div_of_pos_right hrew hva
    rw [mul_div_cancel_rat hva0] at hdiv
    exact hdiv

/-- Theorem 6: a faster cadence strictly shrinks the safe tidal-volume ceiling. -/
theorem crit_vt_strict_antimono_in_freq (K f1 f2 vd pMin : Rat)
    (hK : 0 < K) (hf1 : 0 < f1) (hf12 : f1 < f2) (hp : 0 < pMin) :
    critTidalVolume K f2 vd pMin < critTidalVolume K f1 vd pMin := by
  unfold critTidalVolume
  have ha : 0 < 60 * f1 * pMin := Rat.mul_pos (by grind) hp
  have hdiff : 0 < 60 * (f2 - f1) * pMin := Rat.mul_pos (by grind) hp
  have hab : 60 * f1 * pMin < 60 * f2 * pMin := by grind
  have hlt := div_lt_div_of_pos_left hK ha hab
  grind

/-- Theorem 7 (raw form) at the simulator's fast-Kriya constants. -/
theorem shallow_sky_safe_vs_deep_breach_raw :
    (24 : Rat) < eqPaCO2Raw (863 / 4) (57 / 60) (255 / 1000) (15 / 100) ∧
    eqPaCO2Raw (863 / 4) (57 / 60) (36 / 100) (15 / 100) < (24 : Rat) ∧
    eqPaCO2Raw (863 / 4) (57 / 60) (58 / 100) (15 / 100) < (24 : Rat) := by
  unfold eqPaCO2Raw alveolarVent
  have h1 : ¬ ((255 : Rat) / 1000 ≤ 15 / 100) := by grind
  have h2 : ¬ ((36 : Rat) / 100 ≤ 15 / 100) := by grind
  have h3 : ¬ ((58 : Rat) / 100 ≤ 15 / 100) := by grind
  simp [h1, h2, h3]
  refine ⟨?_, ?_, ?_⟩
  · have hva : (60 : Rat) * (57 / 60) * (255 / 1000 - 15 / 100) = 5985 / 1000 := by grind
    rw [hva]
    have hinv : 0 < ((5985 : Rat) / 1000)⁻¹ := Rat.inv_pos.mpr (by grind)
    have hpos : 0 < ((863 : Rat) / 4 - 24 * (5985 / 1000)) * ((5985 : Rat) / 1000)⁻¹ :=
      Rat.mul_pos (by grind) hinv
    have hcancel := Rat.mul_inv_cancel ((5985 : Rat) / 1000) (by grind)
    have heq : ((863 : Rat) / 4 - 24 * (5985 / 1000)) * ((5985 : Rat) / 1000)⁻¹ =
        (863 / 4) * ((5985 : Rat) / 1000)⁻¹ - 24 := by grind
    rw [heq] at hpos
    rw [Rat.div_def]
    grind
  · have hva : (60 : Rat) * (57 / 60) * (36 / 100 - 15 / 100) = 1197 / 100 := by grind
    rw [hva]
    have hinv : 0 < ((1197 : Rat) / 100)⁻¹ := Rat.inv_pos.mpr (by grind)
    have hpos : 0 < (24 * ((1197 : Rat) / 100) - 863 / 4) * ((1197 : Rat) / 100)⁻¹ :=
      Rat.mul_pos (by grind) hinv
    have hcancel := Rat.mul_inv_cancel ((1197 : Rat) / 100) (by grind)
    have heq : (24 * ((1197 : Rat) / 100) - 863 / 4) * ((1197 : Rat) / 100)⁻¹ =
        24 - (863 / 4) * ((1197 : Rat) / 100)⁻¹ := by grind
    rw [heq] at hpos
    rw [Rat.div_def]
    grind
  · have hva : (60 : Rat) * (57 / 60) * (58 / 100 - 15 / 100) = 2451 / 100 := by grind
    rw [hva]
    have hinv : 0 < ((2451 : Rat) / 100)⁻¹ := Rat.inv_pos.mpr (by grind)
    have hpos : 0 < (24 * ((2451 : Rat) / 100) - 863 / 4) * ((2451 : Rat) / 100)⁻¹ :=
      Rat.mul_pos (by grind) hinv
    have hcancel := Rat.mul_inv_cancel ((2451 : Rat) / 100) (by grind)
    have heq : (24 * ((2451 : Rat) / 100) - 863 / 4) * ((2451 : Rat) / 100)⁻¹ =
        24 - (863 / 4) * ((2451 : Rat) / 100)⁻¹ := by grind
    rw [heq] at hpos
    rw [Rat.div_def]
    grind

/-! ## Fence 8: the `Option` result -/

/-- Theorem 8: with breathing above dead space the equilibrium exists. -/
theorem eqPaCO2_some (K f vt vd : Rat) (hf : 0 < f) (hvt : vd < vt) :
    eqPaCO2 K f vt vd = some (eqPaCO2Raw K f vt vd) := by
  unfold eqPaCO2
  first | exact ite_eq_left ⟨hf, hvt⟩ | simp [hf, hvt]

/-- Theorem 9: at or below dead space there is no equilibrium value. -/
theorem eqPaCO2_none_of_deadspace (K f vt vd : Rat) (h : vt ≤ vd) :
    eqPaCO2 K f vt vd = none := by
  unfold eqPaCO2
  have hnot : ¬ (0 < f ∧ vd < vt) := by
    intro hc
    have h2 := hc.2
    grind
  first | exact ite_eq_right hnot | simp [hnot]

/-- Theorem 10: with no breathing there is no equilibrium value. -/
theorem eqPaCO2_none_of_no_breathing (K f vt vd : Rat) (h : f ≤ 0) :
    eqPaCO2 K f vt vd = none := by
  unfold eqPaCO2
  have hnot : ¬ (0 < f ∧ vd < vt) := by
    intro hc
    have h1 := hc.1
    grind
  first | exact ite_eq_right hnot | simp [hnot]

/-- Theorem 11 (specification of `some`). -/
theorem eqPaCO2_some_iff (K f vt vd p : Rat) :
    eqPaCO2 K f vt vd = some p ↔ (0 < f ∧ vd < vt ∧ p = eqPaCO2Raw K f vt vd) := by
  constructor
  · intro h
    unfold eqPaCO2 at h
    by_cases hc : 0 < f ∧ vd < vt
    · rw [ite_eq_left hc] at h
      exact ⟨hc.1, hc.2, (Option.some.inj h).symm⟩
    · rw [ite_eq_right hc] at h
      first | cases h | simp at h
  · intro h
    rw [eqPaCO2_some K f vt vd h.1 h.2.1, h.2.2]

/-- Theorem 12 (specification of `none`). -/
theorem eqPaCO2_none_iff (K f vt vd : Rat) :
    eqPaCO2 K f vt vd = none ↔ (f ≤ 0 ∨ vt ≤ vd) := by
  constructor
  · intro h
    by_cases hf : 0 < f
    · by_cases hvt : vd < vt
      · rw [eqPaCO2_some K f vt vd hf hvt] at h
        first | cases h | simp at h
      · right
        first | grind | exact Rat.not_lt.mp hvt
    · left
      first | grind | exact Rat.not_lt.mp hf
  · intro h
    rcases h with h | h
    · exact eqPaCO2_none_of_no_breathing K f vt vd h
    · exact eqPaCO2_none_of_deadspace K f vt vd h

/-- Theorem 13: every defined equilibrium is strictly positive. -/
theorem eqPaCO2_some_pos (K f vt vd p : Rat) (hK : 0 < K)
    (h : eqPaCO2 K f vt vd = some p) : 0 < p := by
  obtain ⟨hf, hvt, hp⟩ := (eqPaCO2_some_iff K f vt vd p).mp h
  rw [hp]
  unfold eqPaCO2Raw
  exact div_pos_rat hK (alveolarVent_pos_gt_deadspace f vt vd hf hvt)

/-- Theorem 14 (PaCO₂ monotonicity law): both equilibria exist and the deeper breath is lower. -/
theorem eqPaCO2_strict_antimono (K f v1 v2 vd : Rat)
    (hK : 0 < K) (hf : 0 < f) (h1 : vd < v1) (h12 : v1 < v2) :
    ∃ p1 p2, eqPaCO2 K f v1 vd = some p1 ∧ eqPaCO2 K f v2 vd = some p2 ∧ p2 < p1 := by
  have h2 : vd < v2 := by grind
  exact ⟨eqPaCO2Raw K f v1 vd, eqPaCO2Raw K f v2 vd,
    eqPaCO2_some K f v1 vd hf h1, eqPaCO2_some K f v2 vd hf h2,
    eqPaCO2Raw_strict_antimono K f v1 v2 vd hK hf h1 h12⟩

/-- Theorem 15 (closed-form safety threshold): a defined equilibrium at or above `P_min` exists
if and only if `V_T ≤ V_D + K / (60 f P_min)`. -/
theorem safety_floor_iff_crit_vt (K f vt vd pMin : Rat)
    (hf : 0 < f) (hvt : vd < vt) (hp : 0 < pMin) :
    (∃ p, eqPaCO2 K f vt vd = some p ∧ pMin ≤ p) ↔ vt ≤ critTidalVolume K f vd pMin := by
  have hraw := eqPaCO2Raw_safety_floor_iff_crit_vt K f vt vd pMin hf hvt hp
  constructor
  · intro ⟨p, hsome, hle⟩
    have hspec := (eqPaCO2_some_iff K f vt vd p).mp hsome
    rw [hspec.2.2] at hle
    exact hraw.mp hle
  · intro h
    exact ⟨eqPaCO2Raw K f vt vd, eqPaCO2_some K f vt vd hf hvt, hraw.mpr h⟩

/-- Theorem 16 (fast-Kriya instantiation): shallow SKY (`V_T = 0.255 L`) stays above 24 mmHg;
`0.36 L` and `0.58 L` fall below it. -/
theorem shallow_sky_safe_vs_deep_breach :
    (∃ p, eqPaCO2 (863 / 4) (57 / 60) (255 / 1000) (15 / 100) = some p ∧ (24 : Rat) < p) ∧
    (∃ p, eqPaCO2 (863 / 4) (57 / 60) (36 / 100) (15 / 100) = some p ∧ p < (24 : Rat)) ∧
    (∃ p, eqPaCO2 (863 / 4) (57 / 60) (58 / 100) (15 / 100) = some p ∧ p < (24 : Rat)) := by
  have hraw := shallow_sky_safe_vs_deep_breach_raw
  have hf : (0 : Rat) < 57 / 60 := by grind
  have h1 : (15 : Rat) / 100 < 255 / 1000 := by grind
  have h2 : (15 : Rat) / 100 < 36 / 100 := by grind
  have h3 : (15 : Rat) / 100 < 58 / 100 := by grind
  exact ⟨⟨eqPaCO2Raw (863 / 4) (57 / 60) (255 / 1000) (15 / 100),
            eqPaCO2_some _ _ _ _ hf h1, hraw.1⟩,
         ⟨eqPaCO2Raw (863 / 4) (57 / 60) (36 / 100) (15 / 100),
            eqPaCO2_some _ _ _ _ hf h2, hraw.2.1⟩,
         ⟨eqPaCO2Raw (863 / 4) (57 / 60) (58 / 100) (15 / 100),
            eqPaCO2_some _ _ _ _ hf h3, hraw.2.2⟩⟩

/-! ## The hazard the `Option` removes -/

/-- Theorem 17: the total quotient reads exactly 0 at or below dead space. -/
theorem eqPaCO2Raw_zero_at_deadspace (K f vt vd : Rat) (h : vt ≤ vd) :
    eqPaCO2Raw K f vt vd = 0 := by
  unfold eqPaCO2Raw
  rw [alveolarVent_zero_le_deadspace f vt vd h]
  first
    | exact Rat.div_zero K
    | (rw [Rat.div_def, Rat.inv_zero, Rat.mul_zero])
    | simp
    | grind

/-- Theorem 18: so the total quotient would certify dead-space breathing as below any floor. -/
theorem eqPaCO2Raw_deadspace_reads_below_any_floor (K f vt vd pMin : Rat)
    (h : vt ≤ vd) (hp : 0 < pMin) : eqPaCO2Raw K f vt vd < pMin := by
  rw [eqPaCO2Raw_zero_at_deadspace K f vt vd h]
  exact hp

/-- Theorem 19: with the `Option` result dead-space breathing gets no verdict at all. -/
theorem deadspace_has_no_verdict (K f vt vd pMin : Rat) (h : vt ≤ vd) :
    ¬ (∃ p, eqPaCO2 K f vt vd = some p ∧ pMin ≤ p) ∧
    ¬ (∃ p, eqPaCO2 K f vt vd = some p ∧ p < pMin) := by
  have hnone := eqPaCO2_none_of_deadspace K f vt vd h
  constructor
  · intro ⟨_, hsome, _⟩
    rw [hnone] at hsome
    first | cases hsome | simp at hsome
  · intro ⟨_, hsome, _⟩
    rw [hnone] at hsome
    first | cases hsome | simp at hsome

/-! ## Exact thresholds and the dead-space margin -/

/-- Theorem 20: the fast-Kriya critical tidal volume is exactly 8419/27360 L (about 0.30771 L). -/
theorem fast_kriya_crit_vt_exact :
    critTidalVolume (863 / 4) (57 / 60) (15 / 100) 24 = 8419 / 27360 := by
  unfold critTidalVolume
  have hden : (60 : Rat) * (57 / 60) * 24 = 1368 := by grind
  rw [hden]
  first | grind | decide

/-- Theorem 21 (dead-space margin): the floor holds if and only if effective dead space is at
least `V_T − K / (60 f P_min)`. -/
theorem safety_floor_iff_crit_deadspace (K f vt vd pMin : Rat)
    (hf : 0 < f) (hvt : vd < vt) (hp : 0 < pMin) :
    pMin ≤ eqPaCO2Raw K f vt vd ↔ critDeadSpace K f vt pMin ≤ vd := by
  have h := eqPaCO2Raw_safety_floor_iff_crit_vt K f vt vd pMin hf hvt hp
  unfold critTidalVolume at h
  unfold critDeadSpace
  constructor
  · intro hle
    have h2 := h.mp hle
    grind
  · intro hle
    exact h.mpr (by grind)

/-- Theorem 22: for shallow fast Kriya that margin is exactly 13309/136800 L (about 0.0973 L),
against the model's 0.15 L. -/
theorem fast_kriya_crit_deadspace_exact :
    critDeadSpace (863 / 4) (57 / 60) (255 / 1000) 24 = 13309 / 136800 := by
  unfold critDeadSpace
  have hden : (60 : Rat) * (57 / 60) * 24 = 1368 := by grind
  rw [hden]
  first | grind | decide

/-- Theorem 23 (bridge to the transient): one relaxation step with `0 ≤ λ ≤ 1` never drops
below a floor that both the current value and the equilibrium target respect. -/
theorem eulerStep_preserves_floor (lam c peq pMin : Rat)
    (hl0 : 0 ≤ lam) (hl1 : lam ≤ 1) (hc : pMin ≤ c) (hpeq : pMin ≤ peq) :
    pMin ≤ eulerStep lam c peq := by
  unfold eulerStep
  have h1 : (0 : Rat) * (c - pMin) ≤ (1 - lam) * (c - pMin) :=
    Rat.mul_le_mul_of_nonneg_right (by grind) (by grind)
  have h2 : (0 : Rat) * lam ≤ (peq - pMin) * lam :=
    Rat.mul_le_mul_of_nonneg_right (by grind) hl0
  grind

end BiophysicsDeadspace
