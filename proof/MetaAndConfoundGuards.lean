/-!
# MetaAndConfoundGuards — Formal Algebraic Proofs of Anti-Confound Guards (G1, G16, G20, Zo-1)

Formalizes the core mathematical invariance and bias-cancellation properties of our
anti-confound discovery guards (`engine/test_discovery_guards.py`) over `ℚ` with
**zero Mathlib dependencies** (Lean 4 core `Init` only):

1. `globin_confound_false_drop`     — Guard G1: equal true non-globin counts `c > 0` with higher
                                      globin burden `g₁ > g₀` strictly produces false naive CPM
                                      downregulation on every non-globin gene.
2. `globin_depletion_restores_null` — Guard G1: in-silico globin depletion before library
                                      normalization restores exact group equality.
3. `decoy_selectivity_cancels_mw`   — Guard G20: subtracting a low-curvature surface decoy box
                                      (`ΔΔG = ΔG_pocket - ΔG_decoy`) cancels any uniform per-heavy-atom
                                      stickiness bias `-b * N_heavy` identically.
4. `ligand_efficiency_size_invar`   — Guard G20: if affinity scales linearly with heavy atoms
                                      (`ΔG = -k * N`), ligand efficiency `LE = -ΔG / N = k` is
                                      identically independent of molecular size `N`.
5. `zo1_identity_transport`         — Zo-1 Eq. 11 (`arXiv:2612.04139`): when target baseline equals
                                      source baseline (`μ_B = μ_A > 0`), multiplicative transport
                                      reduces identically to the source perturbation `Δ_A`.
6. `zo1_transport_transitive`       — Zo-1 Eq. 11 groupoid consistency: sequential baseline transport
                                      `A → B → C` equals direct transport `A → C` identically.
7. `simonsohn_pp_strict_mono`       — Guard G16: Simonsohn P-curve `pp(p) = p / α` strictly
                                      preserves order (`p₁ < p₂ → pp(p₁) < pp(p₂)`).
8. `simonsohn_half_curve_iff`       — Guard G16: exact half-curve boundary `p < α/2 ↔ pp(p) < 1/2`.

## Explicit Non-Goals (Honest Boundary Ledger)
- Does NOT prove that empirical AutoDock Vina force-field errors are strictly linear in `N_heavy`
  (Guard G20 uses BOTH `LE` and empirical decoy-box subtraction to hedge non-linear size bias).
- Does NOT prove clinical significance of `XAF1/ISG15/IFITM3` or Simonsohn P-curve evidential value
  (those are empirical statistical findings verified on public datasets).

Checked with Lean 4 (`0 sorry`, standard axioms only).
-/

namespace MetaAndConfoundGuards

/-! ## Part 1: Guard G1 — Compositional Globin Confound in Whole-Blood RNA-seq -/

/-- Counts-per-million (CPM) normalization over a given library size `L`. -/
def cpm (c L : Rat) : Rat :=
  (c * 1000000) / L

/-- In-silico globin-depleted CPM: strips sample globin reads `g` from total library `L_tot = T + g`. -/
def depletedCpm (c T g : Rat) : Rat :=
  cpm c ((T + g) - g)

private theorem div_pos_rat {x y : Rat} (hx : 0 < x) (hy : 0 < y) : 0 < x / y := by
  rw [Rat.div_def]
  exact Rat.mul_pos hx (Rat.inv_pos.mpr hy)

/-- Theorem 1 (Compositional Globin Poisoning):
If two samples have identical non-globin transcript count `c > 0` and identical non-globin
library total `T > 0`, but sample 1 carries higher globin counts `g1 > g0 ≥ 0`, then naive
total-library CPM strictly reports false downregulation (`cpm(c, T+g1) < cpm(c, T+g0)`). -/
theorem globin_confound_false_drop (c T g0 g1 : Rat)
    (hc : 0 < c) (hT : 0 < T) (hg0 : 0 ≤ g0) (hgt : g0 < g1) :
    cpm c (T + g1) < cpm c (T + g0) := by
  unfold cpm
  have hnum : 0 < c * 1000000 := by grind
  have hL0 : 0 < T + g0 := by grind
  have hL1 : 0 < T + g1 := by grind
  have hL0n : T + g0 ≠ 0 := by grind
  have hL1n : T + g1 ≠ 0 := by grind
  have hinv0 : 0 < (T + g0)⁻¹ := Rat.inv_pos.mpr hL0
  have hinv1 : 0 < (T + g1)⁻¹ := Rat.inv_pos.mpr hL1
  have hpos : 0 < (c * 1000000) * ((g1 - g0) * ((T + g0)⁻¹ * (T + g1)⁻¹)) :=
    Rat.mul_pos hnum (Rat.mul_pos (by grind) (Rat.mul_pos hinv0 hinv1))
  have h01 := Rat.mul_inv_cancel (T + g0) hL0n
  have h11 := Rat.mul_inv_cancel (T + g1) hL1n
  have heq : (c * 1000000) * ((g1 - g0) * ((T + g0)⁻¹ * (T + g1)⁻¹)) =
      (c * 1000000) * (T + g0)⁻¹ - (c * 1000000) * (T + g1)⁻¹ := by grind
  rw [heq] at hpos
  rw [Rat.div_def, Rat.div_def]
  grind

/-- Theorem 2 (Guard G1 Restoration): Removing sample-specific globin reads `g0, g1` from total
libraries `T + g0, T + g1` before CPM normalization restores exact equality across arbitrary
globin burdens AND recovers exact true non-globin `cpm c T`. -/
theorem globin_depletion_restores_null (c T g0 g1 : Rat) :
    depletedCpm c T g0 = depletedCpm c T g1 ∧ depletedCpm c T g0 = cpm c T := by
  unfold depletedCpm cpm
  constructor <;> grind

/-! ## Part 2: Guard G20 — Decoy-Box Selectivity & Ligand Efficiency Size Invariance -/

/-- Observed docking score perturbed by uniform per-heavy-atom background stickiness `-b * n`. -/
def biasedScore (dGTrue b nHeavy : Rat) : Rat :=
  dGTrue - b * nHeavy

/-- Guard G20 decoy-box selectivity `ΔΔG = ΔG_pocket - ΔG_decoy`. -/
def decoySelectivity (dGPocket dGDecoy : Rat) : Rat :=
  dGPocket - dGDecoy

/-- Ligand Efficiency `LE = -ΔG / N_heavy`. -/
def ligandEfficiency (dG nHeavy : Rat) : Rat :=
  (-dG) / nHeavy

/-- Theorem 3 (Exact Cancellation of Uniform Heavy-Atom Bias):
Subtracting a same-protein decoy surface box cancels any additive heavy-atom stickiness
term `-b * N_heavy` identically. -/
theorem decoy_selectivity_cancels_mw (dGPocketTrue dGDecoyTrue b nHeavy : Rat) :
    decoySelectivity (biasedScore dGPocketTrue b nHeavy) (biasedScore dGDecoyTrue b nHeavy) =
      decoySelectivity dGPocketTrue dGDecoyTrue := by
  unfold decoySelectivity biasedScore
  grind

/-- Theorem 4 (Ligand Efficiency Size-Scaling Invariance):
For any purely size-proportional binding score `ΔG = -k * N_heavy` with `N_heavy > 0`,
`LE` equals `k` identically regardless of heavy-atom count (exposing MW inflation). -/
theorem ligand_efficiency_size_invar (k nHeavy : Rat) (hn : 0 < nHeavy) :
    ligandEfficiency (-(k * nHeavy)) nHeavy = k := by
  unfold ligandEfficiency
  have hn0 : nHeavy ≠ 0 := by grind
  rw [Rat.div_def]
  have h1 := Rat.mul_inv_cancel nHeavy hn0
  grind

/-! ## Part 3: Zo-1 Eq. 11 Multiplicative Baseline-Rescaling Identity Invariance -/

/-- Exact Zo-1 Eq. 11 linear-exponent (`γ = 1`) multiplicative transport `Δ_A * (μ_B / μ_A)`. -/
def zo1Transport (deltaA muA muB : Rat) : Rat :=
  deltaA * (muB / muA)

/-- Theorem 5: When target baseline matches source baseline (`μ_B = μ_A > 0`),
Zo-1 transport is the exact identity map. -/
theorem zo1_identity_transport (deltaA mu : Rat) (hmu : 0 < mu) :
    zo1Transport deltaA mu mu = deltaA := by
  unfold zo1Transport
  have h0 : mu ≠ 0 := by grind
  rw [Rat.div_def]
  have h1 := Rat.mul_inv_cancel mu h0
  grind

/-- Theorem 6 (Zo-1 Transitivity / Groupoid Composition):
Transporting perturbation `Δ_A` from cell type `A → B` and then `B → C` equals direct
transport `A → C` identically for any intermediate baseline `μ_B > 0`. -/
theorem zo1_transport_transitive (deltaA muA muB muC : Rat) (hB : 0 < muB) :
    zo1Transport (zo1Transport deltaA muA muB) muB muC = zo1Transport deltaA muA muC := by
  unfold zo1Transport
  have hB0 : muB ≠ 0 := by grind
  rw [Rat.div_def, Rat.div_def, Rat.div_def]
  have h1 := Rat.mul_inv_cancel muB hB0
  grind

/-! ## Part 4: Guard G16 — Simonsohn P-Curve `pp`-Value Strict Monotonicity -/

/-- Simonsohn continuous P-curve `pp`-value on significant threshold `α > 0`. -/
def simonsohnPP (p alpha : Rat) : Rat :=
  p / alpha

/-- Theorem 7: For `α > 0`, `pp(p)` strictly preserves order (`p1 < p2 → pp(p1) < pp(p2)`). -/
theorem simonsohn_pp_strict_mono (p1 p2 alpha : Rat) (halpha : 0 < alpha) (hlt : p1 < p2) :
    simonsohnPP p1 alpha < simonsohnPP p2 alpha := by
  unfold simonsohnPP
  have hpos : 0 < (p2 - p1) / alpha := div_pos_rat (by grind) halpha
  rw [Rat.div_def, Rat.div_def] at *
  grind

/-- Theorem 8 (Exact Half-Curve Boundary): `p < α / 2 ↔ pp(p) < 1 / 2`. -/
theorem simonsohn_half_curve_iff (p alpha : Rat) (halpha : 0 < alpha) :
    p < alpha / 2 ↔ simonsohnPP p alpha < (1 : Rat) / 2 := by
  unfold simonsohnPP
  have ha0 : alpha ≠ 0 := by grind
  have h1 := Rat.mul_inv_cancel alpha ha0
  have h2 := Rat.inv_mul_cancel alpha ha0
  constructor
  · intro h
    have hpos : 0 < (alpha / 2 - p) * alpha⁻¹ :=
      Rat.mul_pos (by grind) (Rat.inv_pos.mpr halpha)
    have heq : (alpha / 2 - p) * alpha⁻¹ = (1 : Rat) / 2 - p * alpha⁻¹ := by
      rw [Rat.div_def, Rat.div_def]
      grind
    rw [heq] at hpos
    rw [Rat.div_def]
    grind
  · intro h
    have hpos : 0 < ((1 : Rat) / 2 - p / alpha) * alpha :=
      Rat.mul_pos (by grind) halpha
    have heq : ((1 : Rat) / 2 - p / alpha) * alpha = alpha / 2 - p := by
      rw [Rat.div_def, Rat.div_def, Rat.div_def]
      grind
    rw [heq] at hpos
    grind

end MetaAndConfoundGuards
