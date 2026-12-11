/-!
# NeuralFieldVortexCoupling — Formal Lean 4 Proofs of Frontier F4

Formalizes the exact resonance & coupling monotonicity laws governing our coupled
0D baroreflex/vagal -> 2D BioSemi-64 spherical Kuramoto-Sakaguchi neural-field PDE
(`code/eeg_topology/run_f4_coupled_breath_cortex_pde.py`) over the rationals `ℚ`
with **zero Mathlib dependencies** (Lean 4 core `Init` only, zero `sorry`):

1. `baroreflex_denom_pos` — strict positivity of the squared baroreflex resonance
   denominator `(1 - r^2)^2 + (r / q)^2` for all `r > 0, q > 0` (no singularity).
2. `baroreflex_peak_beats_dc_and_fast` — whenever `q > 1`, squared gain at exact
   Mayer-wave resonance (`r = 1`) strictly beats BOTH DC (`r = 0`) AND high-frequency
   breathing (`r ≥ 2`).
3. `effective_coupling_strict_mono_in_gain` — exact `iff` strict monotonicity of
   effective cortical coupling `K_eff = K0 * (1 + beta * a)` in baroreflex gain `a`.
4. `effective_coupling_beats_uncoupled` — any positive baroreflex gain strictly
   raises `K_eff` above the uncoupled baseline `K0`.
5. `sync_noise_ratio_strict_mono` — effective synchronization-to-noise ratio
   `K_eff / d` strictly increases with vagal gain `a`.
6. `sky_resonance_vs_rest_and_fast_kriya` — exact rational cadence ordering at
   Frontier F4 constants (`f0 = 0.10 Hz, Q = 13/5`):
   `Fast Kriya (0.95 Hz) < Normal Rest (0.25 Hz) < Nadi Shodhan (0.08 Hz) < Resonant Slow (0.10 Hz)`.

## Explicit Non-Goals (Honest Boundary Ledger)
- Proves exact algebraic resonance & coupling ordering over `ℚ`; does NOT prove
  existence of unique stochastic PDE stationary measures or wet-lab clinical efficacy.
-/

namespace NeuralFieldVortexCoupling

/-- Squared denominator of the 2nd-order baroreflex resonance transfer function
    at frequency ratio `r = f / f0` and quality factor `q`. -/
def baroDenomSq (r q : Rat) : Rat :=
  (1 - r * r) * (1 - r * r) + (r / q) * (r / q)

/-- Squared unnormalized baroreflex transfer gain `G^2(r, q) = 1 / D2(r, q)`. -/
def baroGainSq (r q : Rat) : Rat :=
  1 / baroDenomSq r q

/-- Effective thalamocortical Kuramoto coupling `K_eff = K0 * (1 + beta * a)`. -/
def effectiveCoupling (k0 beta a : Rat) : Rat :=
  k0 * (1 + beta * a)

/-- Synchronization-to-noise ratio `S = K_eff / d`. -/
def syncNoiseRatio (k0 beta a d : Rat) : Rat :=
  effectiveCoupling k0 beta a / d

private theorem rat_sq_nonneg (x : Rat) : 0 ≤ x * x := by
  by_cases hx : 0 ≤ x
  · exact Rat.mul_nonneg hx hx
  · have hneg : 0 < -x := by grind
    have hp : 0 < (-x) * (-x) := Rat.mul_pos hneg hneg
    grind

private theorem rat_div_pos {a b : Rat} (ha : 0 < a) (hb : 0 < b) : 0 < a / b := by
  rw [Rat.div_def]
  exact Rat.mul_pos ha (Rat.inv_pos.mpr hb)

private theorem rat_inv_lt_inv {a b : Rat} (ha : 0 < a) (hab : a < b) : 1 / b < 1 / a := by
  have hb : 0 < b := by grind
  have ha0 : a ≠ 0 := by grind
  have hb0 : b ≠ 0 := by grind
  have hpos : 0 < (b - a) * (a⁻¹ * b⁻¹) :=
    Rat.mul_pos (by grind) (Rat.mul_pos (Rat.inv_pos.mpr ha) (Rat.inv_pos.mpr hb))
  have ha1 := Rat.mul_inv_cancel a ha0
  have hb1 := Rat.mul_inv_cancel b hb0
  have hdiff : (b - a) * (a⁻¹ * b⁻¹) = a⁻¹ - b⁻¹ := by grind
  rw [Rat.div_def, Rat.div_def]
  grind

/-- Theorem 1 (No Resonance Singularity):
    For every `r > 0` and `q > 0`, `baroDenomSq r q > 0`. -/
theorem baroreflex_denom_pos (r q : Rat) (hr : 0 < r) (hq : 0 < q) :
    0 < baroDenomSq r q := by
  unfold baroDenomSq
  have h1 : 0 ≤ (1 - r * r) * (1 - r * r) := rat_sq_nonneg (1 - r * r)
  have hq_div : 0 < r / q := rat_div_pos hr hq
  have h2 : 0 < (r / q) * (r / q) := Rat.mul_pos hq_div hq_div
  grind

/-- Theorem 2 (Mayer-Wave Peak Selectivity over DC & High-Frequency Breathing):
    Whenever `1 < q` and `2 ≤ r`, squared gain at exact resonance (`r = 1`) strictly beats
    BOTH DC (`r = 0`) AND high-frequency breathing (`r ≥ 2`). -/
theorem baroreflex_peak_beats_dc_and_fast (q r : Rat) (hq : 1 < q) (hr : 2 ≤ r) :
    baroGainSq 0 q < baroGainSq 1 q ∧ baroGainSq r q < baroGainSq 1 q := by
  have hq0 : 0 < q := by grind
  have hd1_pos : 0 < baroDenomSq 1 q := baroreflex_denom_pos 1 q (by grind) hq0
  have hinv_pos : 0 < 1 / q := rat_div_pos (by grind) hq0
  have hinv_lt1 : 1 / q < 1 := by
    have h := rat_inv_lt_inv (by grind : (0 : Rat) < 1) hq
    grind
  have hinv_sq_lt1 : (1 / q) * (1 / q) < 1 := by
    have h1 : (1 / q) * (1 / q) < (1 / q) * 1 := Rat.mul_lt_mul_of_pos_left hinv_lt1 hinv_pos
    grind
  have hd1_lt_1 : baroDenomSq 1 q < 1 := by
    unfold baroDenomSq
    grind
  have hdc : baroGainSq 0 q < baroGainSq 1 q := by
    unfold baroGainSq
    have hd0 : baroDenomSq 0 q = 1 := by
      unfold baroDenomSq
      rw [Rat.div_def]
      grind
    rw [hd0]
    exact rat_inv_lt_inv hd1_pos hd1_lt_1
  have hfast : baroGainSq r q < baroGainSq 1 q := by
    unfold baroGainSq
    have hrr : 4 ≤ r * r := by
      have h1 : 2 * 2 ≤ 2 * r := Rat.mul_le_mul_of_nonneg_left hr (by grind)
      have h2 : 2 * r ≤ r * r := Rat.mul_le_mul_of_nonneg_right hr (by grind)
      grind
    have h3 : 3 ≤ r * r - 1 := by grind
    have hsq : 9 ≤ (1 - r * r) * (1 - r * r) := by
      have h1 : 3 * 3 ≤ 3 * (r * r - 1) := Rat.mul_le_mul_of_nonneg_left h3 (by grind)
      have h2 : 3 * (r * r - 1) ≤ (r * r - 1) * (r * r - 1) :=
        Rat.mul_le_mul_of_nonneg_right h3 (by grind)
      grind
    have hdr_ge_9 : 9 ≤ baroDenomSq r q := by
      unfold baroDenomSq
      have hnn : 0 ≤ (r / q) * (r / q) := rat_sq_nonneg (r / q)
      grind
    have hd1_lt_dr : baroDenomSq 1 q < baroDenomSq r q := by grind
    exact rat_inv_lt_inv hd1_pos hd1_lt_dr
  exact ⟨hdc, hfast⟩

/-- Theorem 3 (Effective Cortical Coupling Strict Monotonicity):
    For `k0 > 0` and `beta > 0`, `a1 < a2 ↔ K_eff(a1) < K_eff(a2)`. -/
theorem effective_coupling_strict_mono_in_gain (k0 beta a1 a2 : Rat)
    (hk0 : 0 < k0) (hb : 0 < beta) :
    a1 < a2 ↔ effectiveCoupling k0 beta a1 < effectiveCoupling k0 beta a2 := by
  unfold effectiveCoupling
  constructor
  · intro h
    have h1 : beta * a1 < beta * a2 := Rat.mul_lt_mul_of_pos_left h hb
    exact Rat.mul_lt_mul_of_pos_left (by grind) hk0
  · intro h
    by_cases hle : a2 ≤ a1
    · have h1 : beta * a2 ≤ beta * a1 := Rat.mul_le_mul_of_nonneg_left hle (by grind)
      have h2 : k0 * (1 + beta * a2) ≤ k0 * (1 + beta * a1) :=
        Rat.mul_le_mul_of_nonneg_left (by grind) (by grind)
      grind
    · grind

/-- Theorem 4 (Vagal Drive Strictly Strengthens Cortical Coupling Over Uncoupled Null). -/
theorem effective_coupling_beats_uncoupled (k0 beta a : Rat)
    (hk0 : 0 < k0) (hb : 0 < beta) (ha : 0 < a) :
    k0 < effectiveCoupling k0 beta a := by
  have h0 : effectiveCoupling k0 beta 0 = k0 := by
    unfold effectiveCoupling
    grind
  have h := (effective_coupling_strict_mono_in_gain k0 beta 0 a hk0 hb).mp ha
  rw [h0] at h
  exact h

/-- Theorem 5 (Synchronization-to-Noise Vortex Binding Law):
    For fixed cortical noise `d > 0`, raising baroreflex gain strictly increases `K_eff / d`. -/
theorem sync_noise_ratio_strict_mono (k0 beta a1 a2 d : Rat)
    (hk0 : 0 < k0) (hb : 0 < beta) (hd : 0 < d) (ha : a1 < a2) :
    syncNoiseRatio k0 beta a1 d < syncNoiseRatio k0 beta a2 d := by
  unfold syncNoiseRatio
  have hk : effectiveCoupling k0 beta a1 < effectiveCoupling k0 beta a2 :=
    (effective_coupling_strict_mono_in_gain k0 beta a1 a2 hk0 hb).mp ha
  rw [Rat.div_def, Rat.div_def]
  exact Rat.mul_lt_mul_of_pos_right hk (Rat.inv_pos.mpr hd)

/-- Theorem 6 (Concrete Frontier F4 Cadence Ordering at Q = 2.6, f0 = 0.10 Hz):
    `Fast Kriya (0.95 Hz) < Normal Rest (0.25 Hz) < Nadi Shodhan (0.08 Hz) < Resonant Slow (0.10 Hz)`
    in squared baroreflex transfer gain. -/
theorem sky_resonance_vs_rest_and_fast_kriya :
    baroGainSq (19 / 2) (13 / 5) < baroGainSq (5 / 2) (13 / 5) ∧
    baroGainSq (5 / 2) (13 / 5) < baroGainSq (4 / 5) (13 / 5) ∧
    baroGainSq (4 / 5) (13 / 5) < baroGainSq 1 (13 / 5) := by
  unfold baroGainSq baroDenomSq
  grind

end NeuralFieldVortexCoupling
