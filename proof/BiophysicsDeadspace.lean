/-!
# BiophysicsDeadspace — Alveolar Dead-Space Cutoff, PaCO₂ Monotonicity & Safety Cliff (Guard G14)

Formalizes the exact cardiopulmonary conservation laws underlying the coupled SKY
biophysical ODE model (`code/biophysics/simulate_sky_dynamics.py`, Guard `G14`)
over the rationals `ℚ` with **zero Mathlib dependencies** (Lean 4 core `Init` only):

1. `alveolarVent_zero_le_deadspace`  — when `V_T ≤ V_D`, effective alveolar ventilation `V_A = 0`.
2. `alveolarVent_pos_gt_deadspace`   — when `f > 0` and `V_T > V_D`, `V_A > 0`.
3. `alveolarVent_strict_mono`        — above dead space, `V_A` is strictly increasing in `V_T`.
4. `eqPaCO2_strict_antimono`         — equilibrium `PaCO₂ = K / V_A` is strictly decreasing in `V_T`
                                       (exact proof of the 0% monotonicity-violation law).
5. `safety_floor_iff_crit_vt`        — closed-form safety threshold `V_crit = V_D + K / (60 f P_min)`:
                                       `PaCO₂ ≥ P_min ↔ V_T ≤ V_crit`.
6. `crit_vt_strict_antimono_in_freq` — increasing breathing cadence `f₁ < f₂` strictly shrinks the
                                       safe tidal-volume ceiling `V_crit(f₂) < V_crit(f₁)` (proving
                                       why SKY's Slow → Medium → Fast progression requires shallower V_T).
7. `shallow_sky_safe_vs_deep_breach` — at the exact `simulate_sky_dynamics.py` fast-Kriya constants
                                       (`f = 0.95 Hz = 57/60`, `V_D = 0.15 L`, `K = 863 * 0.25 = 863/4`,
                                       `P_min = 24 mmHg`): trained shallow SKY (`V_T = 0.255 L`) stays
                                       strictly above 24 mmHg (`≈ 36.05 mmHg`), while deeper fast
                                       breathing (`V_T = 0.36 L` and naive `0.58 L`) strictly breaches
                                       the 24 mmHg alkalosis/tetany floor.

## Explicit Non-Goals (Honest Boundary Ledger)
- Proves exact equilibrium alveolar gas-exchange monotonicity and threshold geometry;
  does NOT prove transient 3×30 s washout ODE trajectories or cerebrovascular CBF reactivity
  parameters (those are tested numerically against empirical capnography in Trial 3).
- Does NOT prove clinical efficacy of SKY over 0.1 Hz breathing (empirically tested in Trial 1).

Checked with Lean 4 (`0 sorry`, standard axioms only).
-/

namespace BiophysicsDeadspace

/-- Effective alveolar ventilation `V_A` (L/min) from breathing frequency `f` (Hz),
tidal volume `V_T` (L), and anatomical dead space `V_D` (L). -/
def alveolarVent (f vt vd : Rat) : Rat :=
  if vt ≤ vd then 0 else 60 * f * (vt - vd)

/-- Steady-state arterial `PaCO₂` (mmHg) given metabolic CO₂ load `K = 863 * V_CO2` (mmHg·L/min). -/
def eqPaCO2 (K f vt vd : Rat) : Rat :=
  K / alveolarVent f vt vd

/-- Closed-form critical tidal volume `V_crit` (L) at which steady-state `PaCO₂` hits floor `P_min`. -/
def critTidalVolume (K f vd pMin : Rat) : Rat :=
  vd + K / (60 * f * pMin)

/-- Theorem 1 (Dead-Space Cutoff): Any tidal volume at or below anatomical dead space delivers
zero alveolar ventilation. -/
theorem alveolarVent_zero_le_deadspace (f vt vd : Rat) (h : vt ≤ vd) :
    alveolarVent f vt vd = 0 := by
  unfold alveolarVent
  simp [h]

/-- Theorem 2: Strictly above dead space with positive cadence, alveolar ventilation is positive. -/
theorem alveolarVent_pos_gt_deadspace (f vt vd : Rat) (hf : 0 < f) (hvt : vd < vt) :
    0 < alveolarVent f vt vd := by
  unfold alveolarVent
  have hnot : ¬ (vt ≤ vd) := by grind
  simp [hnot]
  have hdiff : 0 < vt - vd := by grind
  have h60f : 0 < 60 * f := by grind
  exact Rat.mul_pos h60f hdiff

/-- Theorem 3 (Strict Monotonicity of Alveolar Ventilation above Dead Space). -/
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

/-- Theorem 4 (Exact PaCO₂ Monotonicity Law — 0% Monotonicity Violation):
For positive metabolic CO₂ production `K > 0` and cadence `f > 0`, increasing tidal volume
above dead space strictly decreases steady-state arterial `PaCO₂`. -/
theorem eqPaCO2_strict_antimono (K f v1 v2 vd : Rat)
    (hK : 0 < K) (hf : 0 < f) (h1 : vd < v1) (h12 : v1 < v2) :
    eqPaCO2 K f v2 vd < eqPaCO2 K f v1 vd := by
  unfold eqPaCO2
  have ha := alveolarVent_pos_gt_deadspace f v1 vd hf h1
  have hab := alveolarVent_strict_mono f v1 v2 vd hf h1 h12
  exact div_lt_div_of_pos_left hK ha hab

/-- Theorem 5 (Exact Closed-Form Safety Floor Threshold):
Above dead space (`V_T > V_D`), steady-state `PaCO₂ ≥ P_min` holds IF AND ONLY IF
`V_T ≤ V_D + K / (60 * f * P_min)`. -/
theorem safety_floor_iff_crit_vt (K f vt vd pMin : Rat)
    (hf : 0 < f) (hvt : vd < vt) (hp : 0 < pMin) :
    pMin ≤ eqPaCO2 K f vt vd ↔ vt ≤ critTidalVolume K f vd pMin := by
  unfold eqPaCO2 critTidalVolume alveolarVent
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

/-- Theorem 6 (Cadence-Shrinking Safe Tidal-Volume Law):
Increasing breathing frequency `0 < f₁ < f₂` strictly shrinks the maximum safe tidal volume
`V_crit = V_D + K / (60 * f * P_min)`, proving mathematically why SKY's Slow → Medium → Fast
cadence ramp requires proportionally shallower breathing amplitude to stay above `P_min`. -/
theorem crit_vt_strict_antimono_in_freq (K f1 f2 vd pMin : Rat)
    (hK : 0 < K) (hf1 : 0 < f1) (hf12 : f1 < f2) (hp : 0 < pMin) :
    critTidalVolume K f2 vd pMin < critTidalVolume K f1 vd pMin := by
  unfold critTidalVolume
  have ha : 0 < 60 * f1 * pMin := Rat.mul_pos (by grind) hp
  have hdiff : 0 < 60 * (f2 - f1) * pMin := Rat.mul_pos (by grind) hp
  have hab : 60 * f1 * pMin < 60 * f2 * pMin := by grind
  have hlt := div_lt_div_of_pos_left hK ha hab
  grind

/-- Theorem 7 (Fast-Kriya Safety Instantiation at exact `simulate_sky_dynamics.py` constants:
`f = 0.95 Hz = 57/60`, `V_D = 0.15 L`, `K = 863 * 0.25 = 863/4`, `P_min = 24 mmHg`):
Trained shallow SKY (`V_T = 0.255 L`) strictly stays above the 24 mmHg tetany floor
(`PaCO₂ = 215.75 / 5.985 ≈ 36.05 mmHg`), while deeper fast breathing (`V_T = 0.36 L`,
`≈ 18.02 mmHg`, and untrained `V_T = 0.58 L`, `≈ 8.80 mmHg`) strictly breaches below 24 mmHg. -/
theorem shallow_sky_safe_vs_deep_breach :
    (24 : Rat) < eqPaCO2 (863 / 4) (57 / 60) (255 / 1000) (15 / 100) ∧
    eqPaCO2 (863 / 4) (57 / 60) (36 / 100) (15 / 100) < (24 : Rat) ∧
    eqPaCO2 (863 / 4) (57 / 60) (58 / 100) (15 / 100) < (24 : Rat) := by
  unfold eqPaCO2 alveolarVent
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

end BiophysicsDeadspace
