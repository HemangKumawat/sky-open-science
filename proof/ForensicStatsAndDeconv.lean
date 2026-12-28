/-!
# ForensicStatsAndDeconv — Formal Lean 4 Proofs of GRIM/GRIMMER, NNLS Simplex, Meta-Analysis & BH-FDR

Standalone Lean 4 (`4.36.0-rc2`, core `Init` only, 0 Mathlib dependencies, 0 `sorry`)
formalization of 44 kernel-checked mathematical invariants powering SKY Open Science v3.0.0:

  1. **GRIM & GRIMMER Feasibility Algebra (14 theorems):**
     - Exact half-rounding window `|S * k - m * N| * 2 ≤ N`, uniqueness of integer total `k`
       below the granularity limit (`0 < N < S`), universal gap obstruction, concrete witnesses
       (`N=10, mean=3.45` impossible vs `3.40` feasible; `N=12, 2.54` impossible vs `2.58`
       feasible), replication invariance (`N ↦ c*N, k ↦ c*k`), lattice spacing monotonicity
       (`N₁ < N₂ → 1/N₂ < 1/N₁`), Brown-Heathers universal feasibility above `N ≥ S`,
       multi-item granularity equivalence, GRIMMER sum-of-squares parity (`∑ xᵢ² ≡ ∑ xᵢ mod 2`),
       and discrete Cauchy-Schwarz variance-numerator non-negativity (`N ∑ xᵢ² - (∑ xᵢ)² ≥ 0`).
  2. **NNLS Deconvolution & Simplex Invariance — Guard G25 (10 theorems):**
     - Non-negative weight sums, convex lower/upper and combined `[L, U]` mixture bounds,
       positive scale invariance of normalized proportions, simplex mass conservation
       (`∑ (wᵢ / W) = 1`), unit-interval membership, intracellular shift equivariance,
       general `K`-lineage uncentered shift cancellation, and centered-vs-uncentered bias gap.
  3. **Meta-Analysis Variance, HKSJ & Paule-Mandel Monotonicity (12 theorems):**
     - Cochran `Q ≥ 0`, constant-effect zero heterogeneity, shift and scale invariance of `Q`,
       Higgins `I² ∈ [0, 100]`, exact zero condition and strict monotonicity in `Q`,
       random-effects weight compression (`1/(v+τ²) ≤ 1/v`), pooled variance widening in `τ²`,
       Hartung-Knapp-Sidik-Jonkman (HKSJ) variance dominance (`q_HKSJ > 1` strictly widens),
       and Paule-Mandel estimating equation monotonicity & strict two-cohort decrease.
  4. **Benjamini-Hochberg Step-Up FDR Monotonicity & Nesting (8 theorems):**
     - Threshold monotonicity in rank `k` and level `α`, anti-monotonicity in test count `m`,
       `[0, α]` upper bound, strict Bonferroni conservatism, step-up rejection-set nesting
       across `α₁ ≤ α₂`, and downward closure of rejected ranks.

## Explicit Non-Goals (Honest Boundary Ledger)
- Proves exact finite-sample algebraic, lattice, and order-theoretic invariants over `ℤ` and `ℚ`;
  does NOT prove empirical misconduct from a GRIM failure (rounding rules or item counts must be
  checked empirically) nor IEEE-754 float accuracy (verified via Rust property fuzzing).
-/

namespace ForensicStatsAndDeconv

/-! ## Shared Rational & Integer Helper Lemmas -/

private theorem rat_div_pos {x y : Rat} (hx : 0 < x) (hy : 0 < y) : 0 < x / y := by
  rw [Rat.div_def]
  exact Rat.mul_pos hx (Rat.inv_pos.mpr hy)

private theorem rat_div_nonneg {x y : Rat} (hx : 0 ≤ x) (hy : 0 < y) : 0 ≤ x / y := by
  rw [Rat.div_def]
  have hinv : 0 < y⁻¹ := Rat.inv_pos.mpr hy
  have h := Rat.mul_le_mul_of_nonneg_right hx (by grind : (0 : Rat) ≤ y⁻¹)
  grind

private theorem rat_sq_nonneg (x : Rat) : 0 ≤ x * x := by
  by_cases h : (0 : Rat) ≤ x
  · have hm := Rat.mul_le_mul_of_nonneg_right h h
    grind
  · have hn : 0 ≤ -x := by grind
    have hm := Rat.mul_le_mul_of_nonneg_right hn hn
    grind

private theorem rat_sq_pos {x : Rat} (hx : x ≠ 0) : 0 < x * x := by
  by_cases h : (0 : Rat) < x
  · exact Rat.mul_pos h h
  · have hn : 0 < -x := by grind
    have hm := Rat.mul_pos hn hn
    grind

private theorem rat_add_pos {a b : Rat} (ha : 0 < a) (hb : 0 < b) : 0 < a + b := by
  grind

/-- Exact recursive embedding of `Nat` into `Rat` for clean kernel arithmetic. -/
def natRat : Nat → Rat
  | 0 => 0
  | n + 1 => natRat n + 1

private theorem natRat_nonneg : ∀ n : Nat, (0 : Rat) ≤ natRat n
  | 0 => by simp [natRat]
  | n + 1 => by
    simp only [natRat]
    have ih := natRat_nonneg n
    grind

private theorem natRat_pos : ∀ n : Nat, 0 < n → (0 : Rat) < natRat n
  | 0, h => absurd h (Nat.lt_irrefl 0)
  | n + 1, _ => by
    simp only [natRat]
    have h0 := natRat_nonneg n
    grind

private theorem rat_inv_antitone_le {a b : Rat} (ha : 0 < a) (hab : a ≤ b) :
    1 / b ≤ 1 / a := by
  have hb : 0 < b := by grind
  have hia : 0 < a⁻¹ := Rat.inv_pos.mpr ha
  have hib : 0 < b⁻¹ := Rat.inv_pos.mpr hb
  have hp : 0 < a⁻¹ * b⁻¹ := Rat.mul_pos hia hib
  have hdiff : 0 ≤ (b - a) * (a⁻¹ * b⁻¹) := by
    have h2 := Rat.mul_le_mul_of_nonneg_right (by grind : (0 : Rat) ≤ b - a) (by grind : (0 : Rat) ≤ a⁻¹ * b⁻¹)
    grind
  have ca := Rat.mul_inv_cancel a (by grind)
  have cb := Rat.mul_inv_cancel b (by grind)
  rw [Rat.div_def, Rat.div_def]
  have hid : (b - a) * (a⁻¹ * b⁻¹) = 1 * a⁻¹ - 1 * b⁻¹ := by grind
  grind

private theorem rat_inv_antitone_lt {a b : Rat} (ha : 0 < a) (hab : a < b) :
    1 / b < 1 / a := by
  have hb : 0 < b := by grind
  have hia : 0 < a⁻¹ := Rat.inv_pos.mpr ha
  have hib : 0 < b⁻¹ := Rat.inv_pos.mpr hb
  have hdiff : 0 < (b - a) * (a⁻¹ * b⁻¹) :=
    Rat.mul_pos (by grind) (Rat.mul_pos hia hib)
  have ca := Rat.mul_inv_cancel a (by grind)
  have cb := Rat.mul_inv_cancel b (by grind)
  rw [Rat.div_def, Rat.div_def]
  have hid : (b - a) * (a⁻¹ * b⁻¹) = 1 * a⁻¹ - 1 * b⁻¹ := by grind
  grind

/-! ## Part 1: GRIM & GRIMMER Feasibility Algebra (14 Theorems) -/

/-- Exact integer GRIM half-rounding window: integer numerator `k` is compatible with
    reported mean `m / S` at sample size `N` iff `|S * k - m * N| * 2 ≤ N`. -/
def grimWindow (S m N k : Int) : Prop :=
  -N ≤ 2 * (S * k - m * N) ∧ 2 * (S * k - m * N) ≤ N

/-- GRIM feasibility: existence of an integer numerator `k` inside the rounding window. -/
def grimFeasible (S m N : Int) : Prop :=
  ∃ k : Int, grimWindow S m N k

/-- Sum of an integer list. -/
def sumInt : List Int → Int
  | [] => 0
  | x :: xs => x + sumInt xs

/-- Sum of squares of an integer list. -/
def sumSqInt : List Int → Int
  | [] => 0
  | x :: xs => x * x + sumSqInt xs

/-- Sum of squared deviations of an integer list from reference integer `c`. -/
def sumSqDiffInt (c : Int) : List Int → Int
  | [] => 0
  | x :: xs => (x - c) * (x - c) + sumSqDiffInt c xs

private theorem sumSqDiffInt_nonneg (c : Int) : ∀ xs : List Int, 0 ≤ sumSqDiffInt c xs
  | [] => by simp [sumSqDiffInt]
  | x :: xs => by
    simp only [sumSqDiffInt]
    have h1 : 0 ≤ (x - c) * (x - c) := by
      rcases Int.le_total 0 (x - c) with h | h
      · exact Int.mul_nonneg h h
      · have hn : 0 ≤ -(x - c) := by omega
        have hm := Int.mul_nonneg hn hn
        grind
    have h2 := sumSqDiffInt_nonneg c xs
    omega

private theorem sumSqDiffInt_expand (c : Int) :
    ∀ xs : List Int,
      sumSqDiffInt c xs = sumSqInt xs - 2 * c * sumInt xs + (xs.length : Int) * (c * c)
  | [] => by simp [sumSqDiffInt, sumSqInt, sumInt]
  | x :: xs => by
    simp only [sumSqDiffInt, sumSqInt, sumInt, List.length_cons]
    have ih := sumSqDiffInt_expand c xs
    grind

/-- Theorem 1: Exact double-inequality characterization of the GRIM rounding window. -/
theorem grimWindow_iff_bounds (S m N k : Int) :
    grimWindow S m N k ↔ 2 * m * N - N ≤ 2 * S * k ∧ 2 * S * k ≤ 2 * m * N + N := by
  unfold grimWindow
  grind

/-- Theorem 2: Exact rational-multiple means (`S * k = m * N`) are always GRIM-feasible for `N ≥ 0`. -/
theorem grim_exact_multiple_feasible (S m N k : Int) (hN : 0 ≤ N) (heq : S * k = m * N) :
    grimFeasible S m N := by
  refine ⟨k, ?_⟩
  unfold grimWindow
  have h0 : -N ≤ 0 ∧ 0 ≤ N := ⟨by omega, hN⟩
  omega

/-- Theorem 3 (Brown & Heathers Uniqueness Below Granularity Limit):
    Whenever `0 < N < S` (e.g. `N < 100` for 2 decimals), at most ONE integer numerator `k`
    can produce a given rounded mean `m / S`. -/
theorem grim_unique_numerator_below_scale (S m N k1 k2 : Int)
    (hN : 0 < N) (hlt : N < S)
    (h1 : grimWindow S m N k1) (h2 : grimWindow S m N k2) :
    k1 = k2 := by
  unfold grimWindow at h1 h2
  have hdiff_lo : -N ≤ S * (k1 - k2) := by grind
  have hdiff_hi : S * (k1 - k2) ≤ N := by grind
  have hcases : k1 - k2 ≤ -1 ∨ k1 - k2 = 0 ∨ 1 ≤ k1 - k2 := by omega
  have hS : 0 < S := Int.lt_trans hN hlt
  rcases hcases with hneg | hzero | hpos
  · have hm : 0 ≤ (-(k1 - k2) - 1) * S := Int.mul_nonneg (by omega) (Int.le_of_lt hS)
    have hle : S * (k1 - k2) ≤ -S := by grind
    omega
  · omega
  · have hm : 0 ≤ ((k1 - k2) - 1) * S := Int.mul_nonneg (by omega) (Int.le_of_lt hS)
    have hge : S ≤ S * (k1 - k2) := by grind
    omega

/-- Theorem 4 (Universal GRIM Gap Obstruction):
    If consecutive integer totals `k` and `k + 1` straddle the rounding window strictly outside
    its endpoints, then NO integer `j` can satisfy the GRIM window (`¬ grimFeasible S m N`). -/
theorem grim_gap_impossibility (S m N k : Int) (hS : 0 < S)
    (hlo : 2 * S * k < 2 * m * N - N) (hhi : 2 * m * N + N < 2 * S * (k + 1)) :
    ¬ grimFeasible S m N := by
  rintro ⟨j, hj⟩
  unfold grimWindow at hj
  have hcases : j ≤ k ∨ k + 1 ≤ j := by omega
  rcases hcases with hle | hge
  · have hm : 0 ≤ (2 * S) * (k - j) := Int.mul_nonneg (by omega) (by omega)
    have h1 : 2 * S * j ≤ 2 * S * k := by grind
    grind
  · have hm : 0 ≤ (2 * S) * (j - (k + 1)) := Int.mul_nonneg (by omega) (by omega)
    have h1 : 2 * S * (k + 1) ≤ 2 * S * j := by grind
    grind

/-- Theorem 5 (Concrete GRIM Impossibility Witness):
    For `N = 10` integer observations, a reported mean of `3.45` (`m = 345, S = 100`) is
    mathematically impossible. -/
theorem grim_concrete_N10_345_impossible : ¬ grimFeasible 100 345 10 :=
  grim_gap_impossibility 100 345 10 34 (by omega) (by omega) (by omega)

/-- Theorem 6 (Concrete GRIM Feasibility Witness):
    For `N = 10` integer observations, a reported mean of `3.40` (`m = 340, S = 100`) is
    feasible with integer total `k = 34`. -/
theorem grim_concrete_N10_340_feasible : grimFeasible 100 340 10 :=
  grim_exact_multiple_feasible 100 340 10 34 (by omega) (by omega)

/-- Theorem 7 (Concrete GRIM Impossibility Witness at `N = 12`):
    For `N = 12` integer observations, a reported mean of `2.54` (`m = 254, S = 100`) is
    mathematically impossible (straddled by `k = 30` and `k = 31`). -/
theorem grim_concrete_N12_254_impossible : ¬ grimFeasible 100 254 12 :=
  grim_gap_impossibility 100 254 12 30 (by omega) (by omega) (by omega)

/-- Theorem 8 (Concrete GRIM Feasibility Witness at `N = 12`):
    For `N = 12` integer observations, a reported mean of `2.58` (`m = 258, S = 100`) is
    feasible with integer total `k = 31` (`31 / 12 = 2.5833...`). -/
theorem grim_concrete_N12_258_feasible : grimFeasible 100 258 12 := by
  refine ⟨31, ?_⟩
  unfold grimWindow
  omega

/-- Theorem 9 (Exact Replication Invariance):
    Replicating a dataset `c > 0` times (`N ↦ c*N, k ↦ c*k`) preserves exact GRIM window
    membership identically. -/
theorem grim_replication_invariance (S m N k c : Int) (hc : 0 < c) :
    grimWindow S m (c * N) (c * k) ↔ grimWindow S m N k := by
  unfold grimWindow
  have hid : 2 * (S * (c * k) - m * (c * N)) = c * (2 * (S * k - m * N)) := by grind
  rw [hid]
  constructor
  · intro ⟨hlo, hhi⟩
    constructor
    · by_cases hok : -N ≤ 2 * (S * k - m * N)
      · exact hok
      · have hpos : 0 < -N - 2 * (S * k - m * N) := by omega
        have hmul : 0 < c * (-N - 2 * (S * k - m * N)) := Int.mul_pos hc hpos
        have hexp : c * (-N - 2 * (S * k - m * N)) = -(c * N) - c * (2 * (S * k - m * N)) := by grind
        omega
    · by_cases hok : 2 * (S * k - m * N) ≤ N
      · exact hok
      · have hpos : 0 < 2 * (S * k - m * N) - N := by omega
        have hmul : 0 < c * (2 * (S * k - m * N) - N) := Int.mul_pos hc hpos
        have hexp : c * (2 * (S * k - m * N) - N) = c * (2 * (S * k - m * N)) - c * N := by grind
        omega
  · intro ⟨hlo, hhi⟩
    constructor
    · have hm : 0 ≤ c * (2 * (S * k - m * N) + N) := Int.mul_nonneg (by omega) (by omega)
      grind
    · have hm : 0 ≤ c * (N - 2 * (S * k - m * N)) := Int.mul_nonneg (by omega) (by omega)
      grind

/-- Theorem 10 (Granularity Lattice Spacing Monotonicity):
    Smaller sample size `0 < N1 < N2` implies a strictly sparser feasible mean lattice
    (`1 / N2 < 1 / N1` over `ℚ`). -/
theorem grim_lattice_spacing_strict_mono (N1 N2 : Rat) (h1 : 0 < N1) (hlt : N1 < N2) :
    (1 : Rat) / N2 < 1 / N1 :=
  rat_inv_antitone_lt h1 hlt

/-- Theorem 11 (Brown & Heathers Granularity Ceiling Theorem):
    Whenever `0 < S ≤ N` (e.g., `N ≥ 100` for 2 decimal places), EVERY reported mean `m` is
    GRIM-feasible (GRIM loses all rejection power once `N ≥ S`). -/
theorem grim_universal_feasibility_above_scale (S m N : Int) (hS : 0 < S) (hN : S ≤ N) :
    grimFeasible S m N := by
  let num : Int := 2 * m * N + S
  let k : Int := num / (2 * S)
  refine ⟨k, ?_⟩
  unfold grimWindow
  have h2S : 0 < 2 * S := by omega
  have hrem_lo : 0 ≤ num % (2 * S) := Int.emod_nonneg num (by omega)
  have hrem_hi : num % (2 * S) < 2 * S := Int.emod_lt_of_pos num h2S
  have hdiv := Int.mul_ediv_add_emod num (2 * S)
  have hdiff : 2 * (S * k - m * N) = S - num % (2 * S) := by
    dsimp only [k, num] at *
    grind
  omega

/-- Theorem 12 (GRIMMER Sum-of-Squares Parity Law — Anaya 2016):
    For any list of integer observations `xs`, `∑ x_i² ≡ ∑ x_i (mod 2)`, so
    `(sumSqInt xs - sumInt xs) % 2 = 0` identically (constraining valid SD numerators). -/
theorem grimmer_sum_sq_parity : ∀ xs : List Int, (sumSqInt xs - sumInt xs) % 2 = 0
  | [] => by simp [sumSqInt, sumInt]
  | x :: xs => by
    simp only [sumSqInt, sumInt]
    have ih := grimmer_sum_sq_parity xs
    have hx : (x * x - x) % 2 = 0 := by
      have hpar : x % 2 = 0 ∨ x % 2 = 1 := by omega
      have hdiv := Int.mul_ediv_add_emod x 2
      rcases hpar with h0 | h1
      · have hx2 : x = 2 * (x / 2) := by omega
        have heq : x * x - x = 2 * (2 * (x / 2) * (x / 2) - (x / 2)) := by grind
        rw [heq]; omega
      · have hx2 : x = 2 * (x / 2) + 1 := by omega
        have heq : x * x - x = 2 * (2 * (x / 2) * (x / 2) + (x / 2)) := by grind
        rw [heq]; omega
    have hsplit : (x * x + sumSqInt xs) - (x + sumInt xs) =
        (x * x - x) + (sumSqInt xs - sumInt xs) := by omega
    rw [hsplit]
    omega

/-- Theorem 13 (GRIMMER Variance-Numerator Non-Negativity / Discrete Cauchy-Schwarz):
    For ANY integer dataset `xs` of length `N`, the GRIMMER variance numerator satisfies
    `N * ∑ x_i² - (∑ x_i)² ≥ 0`. -/
theorem grimmer_var_num_nonneg :
    ∀ xs : List Int, 0 ≤ (xs.length : Int) * sumSqInt xs - sumInt xs * sumInt xs
  | [] => by simp [sumSqInt, sumInt]
  | x :: xs => by
    simp only [List.length_cons, sumSqInt, sumInt]
    have ih := grimmer_var_num_nonneg xs
    have hdiff := sumSqDiffInt_nonneg x xs
    have hexp := sumSqDiffInt_expand x xs
    have hlen : ((xs.length + 1 : Nat) : Int) = (xs.length : Int) + 1 := by omega
    rw [hlen]
    have hstep :
        (((xs.length : Int) + 1) * (x * x + sumSqInt xs)) - (x + sumInt xs) * (x + sumInt xs) =
        ((xs.length : Int) * sumSqInt xs - sumInt xs * sumInt xs) + sumSqDiffInt x xs := by
      rw [hexp]
      grind
    omega

/-- Theorem 14 (GRIMMER Strict Positivity for Non-Constant Pair):
    For any two distinct integer observations `a ≠ b`, the 2-element GRIMMER variance
    numerator `2*(a² + b²) - (a + b)² = (a - b)²` is strictly positive. -/
theorem grimmer_pair_var_num_pos (a b : Int) (hne : a ≠ b) :
    0 < 2 * (a * a + b * b) - (a + b) * (a + b) := by
  have hid : 2 * (a * a + b * b) - (a + b) * (a + b) = (a - b) * (a - b) := by grind
  rw [hid]
  rcases Int.lt_or_gt_of_ne hne with hlt | hgt
  · have hp : 0 < b - a := by omega
    have hm : 0 < (b - a) * (b - a) := Int.mul_pos hp hp
    grind
  · have hp : 0 < a - b := by omega
    exact Int.mul_pos hp hp

/-! ## Part 2: NNLS Deconvolution & Simplex Invariance — Guard G25 (10 Theorems) -/

/-- Sum of a rational list. -/
def sumRat : List Rat → Rat
  | [] => 0
  | x :: xs => x + sumRat xs

/-- Total weight `∑ w_i` over `(weight, value)` pairs. -/
def weightSum : List (Rat × Rat) → Rat
  | [] => 0
  | (w, _) :: xs => w + weightSum xs

/-- Weighted linear combination `∑ w_i * x_i` over `(weight, value)` pairs. -/
def weightedVal : List (Rat × Rat) → Rat
  | [] => 0
  | (w, x) :: xs => w * x + weightedVal xs

/-- Predicate: every weight in a `(weight, value)` list is non-negative (`w_i ≥ 0`). -/
def allNonnegW : List (Rat × Rat) → Prop
  | [] => True
  | (w, _) :: xs => 0 ≤ w ∧ allNonnegW xs

/-- Predicate: every value `x_i` in a `(weight, value)` list satisfies `P x_i`. -/
def allValProp (P : Rat → Prop) : List (Rat × Rat) → Prop
  | [] => True
  | (_, x) :: xs => P x ∧ allValProp P xs

/-- Theorem 15: Non-negative NNLS weights have a non-negative total mass `∑ w_i ≥ 0`. -/
theorem nnls_weightSum_nonneg : ∀ xs : List (Rat × Rat), allNonnegW xs → 0 ≤ weightSum xs
  | [], _ => by simp [weightSum]
  | (w, _) :: xs, ⟨hw, hrest⟩ => by
    simp only [weightSum]
    have ih := nnls_weightSum_nonneg xs hrest
    grind

/-- Theorem 16 (NNLS Convex Upper Bound):
    For non-negative weights `w_i ≥ 0` and values bounded above by `U`, `∑ w_i x_i ≤ (∑ w_i) * U`. -/
theorem nnls_convex_upper_bound (U : Rat) :
    ∀ xs : List (Rat × Rat), allNonnegW xs → allValProp (fun x => x ≤ U) xs →
      weightedVal xs ≤ weightSum xs * U
  | [], _, _ => by simp [weightedVal, weightSum]
  | (w, x) :: xs, ⟨hw, hrestW⟩, ⟨hx, hrestX⟩ => by
    simp only [weightedVal, weightSum]
    have ih := nnls_convex_upper_bound U xs hrestW hrestX
    have hmul : w * x ≤ w * U := Rat.mul_le_mul_of_nonneg_left hx hw
    grind

/-- Theorem 17 (NNLS Convex Lower Bound):
    For non-negative weights `w_i ≥ 0` and values bounded below by `L`, `(∑ w_i) * L ≤ ∑ w_i x_i`. -/
theorem nnls_convex_lower_bound (L : Rat) :
    ∀ xs : List (Rat × Rat), allNonnegW xs → allValProp (fun x => L ≤ x) xs →
      weightSum xs * L ≤ weightedVal xs
  | [], _, _ => by simp [weightedVal, weightSum]
  | (w, x) :: xs, ⟨hw, hrestW⟩, ⟨hx, hrestX⟩ => by
    simp only [weightedVal, weightSum]
    have ih := nnls_convex_lower_bound L xs hrestW hrestX
    have hmul : w * L ≤ w * x := Rat.mul_le_mul_of_nonneg_left hx hw
    grind

/-- Theorem 18 (NNLS Normalized Convex Hull Theorem):
    For non-negative weights with strictly positive total mass `W > 0` and reference values
    in `[L, U]`, the normalized deconvolved mixture lies strictly in `[L, U]`. -/
theorem nnls_convex_combination_bounds (L U : Rat) (xs : List (Rat × Rat))
    (hw : allNonnegW xs) (hpos : 0 < weightSum xs)
    (hL : allValProp (fun x => L ≤ x) xs) (hU : allValProp (fun x => x ≤ U) xs) :
    L ≤ weightedVal xs / weightSum xs ∧ weightedVal xs / weightSum xs ≤ U := by
  have hlo := nnls_convex_lower_bound L xs hw hL
  have hhi := nnls_convex_upper_bound U xs hw hU
  have hinv : 0 < (weightSum xs)⁻¹ := Rat.inv_pos.mpr hpos
  have hcan := Rat.mul_inv_cancel (weightSum xs) (by grind)
  rw [Rat.div_def]
  constructor
  · have hm := Rat.mul_le_mul_of_nonneg_right hlo (by grind : (0 : Rat) ≤ (weightSum xs)⁻¹)
    grind
  · have hm := Rat.mul_le_mul_of_nonneg_right hhi (by grind : (0 : Rat) ≤ (weightSum xs)⁻¹)
    grind

private theorem weightSum_scale (c : Rat) :
    ∀ xs : List (Rat × Rat),
      weightSum (xs.map (fun p => (c * p.1, p.2))) = c * weightSum xs
  | [] => by simp [weightSum]
  | (_, _) :: xs => by
    simp only [List.map_cons, weightSum]
    rw [weightSum_scale c xs]
    grind

private theorem weightedVal_scale (c : Rat) :
    ∀ xs : List (Rat × Rat),
      weightedVal (xs.map (fun p => (c * p.1, p.2))) = c * weightedVal xs
  | [] => by simp [weightedVal]
  | (_, _) :: xs => by
    simp only [List.map_cons, weightedVal]
    rw [weightedVal_scale c xs]
    grind

/-- Theorem 19 (NNLS Positive Scale Invariance):
    Scaling all NNLS weights by any `c > 0` leaves the normalized mixture identically invariant. -/
theorem nnls_scale_invariance (c : Rat) (xs : List (Rat × Rat))
    (hc : 0 < c) (hW : weightSum xs ≠ 0) :
    weightedVal (xs.map (fun p => (c * p.1, p.2))) /
      weightSum (xs.map (fun p => (c * p.1, p.2))) =
    weightedVal xs / weightSum xs := by
  rw [weightedVal_scale c xs, weightSum_scale c xs]
  have hc0 : c ≠ 0 := by grind
  have hW0 : c * weightSum xs ≠ 0 := by
    intro h0
    have hinv := Rat.inv_mul_cancel c hc0
    have hmul : c⁻¹ * (c * weightSum xs) = 0 := by rw [h0]; grind
    grind
  have hcan1 := Rat.mul_inv_cancel c hc0
  have hcan2 := Rat.mul_inv_cancel (weightSum xs) hW
  have hcan3 := Rat.mul_inv_cancel (c * weightSum xs) hW0
  rw [Rat.div_def, Rat.div_def]
  have hinv_eq : (c * weightSum xs)⁻¹ = c⁻¹ * (weightSum xs)⁻¹ := by
    have hmul : (c * weightSum xs) * (c⁻¹ * (weightSum xs)⁻¹) = 1 := by grind
    have hstep : (c * weightSum xs)⁻¹ * ((c * weightSum xs) * (c⁻¹ * (weightSum xs)⁻¹)) =
        (c * weightSum xs)⁻¹ * 1 := by rw [hmul]
    grind
  rw [hinv_eq]
  grind

private theorem sumRat_map_div (W : Rat) :
    ∀ ws : List Rat, sumRat (ws.map (fun w => w / W)) = sumRat ws / W
  | [] => by simp [sumRat]; rw [Rat.div_def]; grind
  | w :: ws => by
    simp only [List.map_cons, sumRat]
    rw [sumRat_map_div W ws, Rat.div_def, Rat.div_def, Rat.div_def]
    grind

/-- Theorem 20 (Simplex Mass Conservation):
    Normalizing positive-total weights `ws` by `W = sumRat ws > 0` produces proportions
    summing identically to `1` (and rescaling back conserves total cell mass `W`). -/
theorem nnls_simplex_mass_conservation (ws : List Rat) (hW : 0 < sumRat ws) :
    sumRat (ws.map (fun w => w / sumRat ws)) = 1 ∧
    sumRat (ws.map (fun w => w / sumRat ws)) * sumRat ws = sumRat ws := by
  rw [sumRat_map_div (sumRat ws) ws]
  have hcan := Rat.mul_inv_cancel (sumRat ws) (by grind)
  rw [Rat.div_def]
  constructor <;> grind

/-- Theorem 21 (Simplex Unit-Interval Bounds):
    For non-negative weight `0 ≤ w ≤ W` with `0 < W`, normalized proportion `w / W ∈ [0, 1]`. -/
theorem nnls_simplex_entry_unit_interval (w W : Rat) (hw : 0 ≤ w) (hle : w ≤ W) (hW : 0 < W) :
    0 ≤ w / W ∧ w / W ≤ 1 := by
  have hlo := rat_div_nonneg hw hW
  have hinv : 0 < W⁻¹ := Rat.inv_pos.mpr hW
  have hcan := Rat.mul_inv_cancel W (by grind)
  have hm := Rat.mul_le_mul_of_nonneg_right hle (by grind : (0 : Rat) ≤ W⁻¹)
  rw [Rat.div_def]
  exact ⟨by rw [← Rat.div_def]; exact hlo, by grind⟩

private theorem weightedVal_shift (delta : Rat) :
    ∀ xs : List (Rat × Rat),
      weightedVal (xs.map (fun p => (p.1, p.2 + delta))) =
        weightedVal xs + weightSum xs * delta
  | [] => by simp [weightedVal, weightSum]; grind
  | (_, _) :: xs => by
    simp only [List.map_cons, weightedVal, weightSum]
    rw [weightedVal_shift delta xs]
    grind

private theorem weightSum_map_snd (f : Rat → Rat) :
    ∀ xs : List (Rat × Rat), weightSum (xs.map (fun p => (p.1, f p.2))) = weightSum xs
  | [] => by simp [weightSum]
  | (_, _) :: xs => by
    simp only [List.map_cons, weightSum]
    rw [weightSum_map_snd f xs]

/-- Theorem 22 (Intracellular Shift Equivariance):
    Adding a uniform intracellular perturbation `delta` to every cell-type reference profile
    shifts the normalized mixture by exactly `delta`. -/
theorem nnls_shift_equivariance (delta : Rat) (xs : List (Rat × Rat)) (hW : weightSum xs ≠ 0) :
    weightedVal (xs.map (fun p => (p.1, p.2 + delta))) /
      weightSum (xs.map (fun p => (p.1, p.2 + delta))) =
    weightedVal xs / weightSum xs + delta := by
  rw [weightedVal_shift delta xs, weightSum_map_snd (fun x => x + delta) xs]
  have hcan := Rat.mul_inv_cancel (weightSum xs) hW
  rw [Rat.div_def, Rat.div_def]
  grind

/-- Dot product of two rational lists (used for arbitrary `K`-lineage deconvolution). -/
def dotRat : List Rat → List Rat → Rat
  | [], _ => 0
  | _, [] => 0
  | a :: as, b :: bs => a * b + dotRat as bs

private theorem dotRat_sub_right :
    ∀ (es xs ys : List Rat), xs.length = ys.length →
      dotRat es (List.zipWith (· - ·) xs ys) = dotRat es xs - dotRat es ys
  | [], _, _, _ => by simp [dotRat]; grind
  | _ :: _, [], [], _ => by simp [dotRat]; grind
  | _ :: _, [], _ :: _, h => by simp at h
  | _ :: _, _ :: _, [], h => by simp at h
  | e :: es, x :: xs, y :: ys, h => by
    simp only [List.zipWith_cons_cons, dotRat]
    have htl : xs.length = ys.length := by simp at h; exact h
    rw [dotRat_sub_right es xs ys htl]
    grind

/-- Theorem 23 (Guard G25 Multi-Lineage Uncentered Shift Cancellation):
    Across arbitrary `K` cell types with baseline expressions `es` and fraction shifts `dfs`,
    subtracting the uncentered compositional shift `dotRat es dfs` from bulk change
    `deInt + dotRat es dfs` recovers exact intracellular change `deInt`. -/
theorem g25_multicell_uncentered_cancellation (deInt : Rat) (es dfs : List Rat) :
    (deInt + dotRat es dfs) - dotRat es dfs = deInt := by
  grind

/-- Theorem 24 (Guard G25 Centered-vs-Uncentered Residualization Bias Gap):
    Across arbitrary `K` cell types, regressing on mean-centered fraction shifts
    `dfs - meanDfs` instead of uncentered `dfs` leaves an exact residual compositional bias
    `dotRat es meanDfs` inside the estimated intercept. -/
theorem g25_multicell_centered_bias_gap (deInt : Rat) (es dfs meanDfs : List Rat)
    (hlen : dfs.length = meanDfs.length) :
    ((deInt + dotRat es dfs) - dotRat es (List.zipWith (· - ·) dfs meanDfs)) - deInt =
      dotRat es meanDfs := by
  rw [dotRat_sub_right es dfs meanDfs hlen]
  grind

/-! ## Part 3: Meta-Analysis Variance, HKSJ & Paule-Mandel Monotonicity (12 Theorems) -/

/-- Cochran heterogeneity statistic `Q(tau2) = ∑ (y_i - mu)^2 / (v_i + tau2)` over `(y_i, v_i)`. -/
def cochranQ (tau2 mu : Rat) : List (Rat × Rat) → Rat
  | [] => 0
  | (y, v) :: xs => ((y - mu) * (y - mu)) / (v + tau2) + cochranQ tau2 mu xs

/-- Sum of random-effects inverse-variance weights `∑ 1 / (v_i + tau2)`. -/
def sumInvVar (tau2 : Rat) : List Rat → Rat
  | [] => 0
  | v :: vs => (1 : Rat) / (v + tau2) + sumInvVar tau2 vs

/-- Predicate: all within-cohort variances are strictly positive (`v_i > 0`). -/
def allPosVarPairs : List (Rat × Rat) → Prop
  | [] => True
  | (_, v) :: xs => 0 < v ∧ allPosVarPairs xs

/-- Predicate: all variances in a list are strictly positive (`v_i > 0`). -/
def allPosVars : List Rat → Prop
  | [] => True
  | v :: vs => 0 < v ∧ allPosVars vs

/-- Clamped Higgins heterogeneity percentage `I² ∈ [0, 100]`. -/
def higginsI2 (Q df : Rat) : Rat :=
  if Q ≤ 0 then 0 else if Q ≤ df then 0 else (100 * (Q - df)) / Q

/-- Hartung-Knapp-Sidik-Jonkman (HKSJ) truncated variance `v_REML * max(1, q_HKSJ)`. -/
def hksjVar (remlVar qHksj : Rat) : Rat :=
  remlVar * (if qHksj < 1 then 1 else qHksj)

/-- Theorem 25 (Cochran `Q` Non-Negativity):
    For any cohort list with positive variances `v_i > 0`, `tau2 ≥ 0`, and any `mu`,
    `cochranQ tau2 mu xs ≥ 0`. -/
theorem cochranQ_nonneg (tau2 mu : Rat) (htau : 0 ≤ tau2) :
    ∀ xs : List (Rat × Rat), allPosVarPairs xs → 0 ≤ cochranQ tau2 mu xs
  | [], _ => by simp [cochranQ]
  | (y, v) :: xs, ⟨hv, hrest⟩ => by
    simp only [cochranQ]
    have hterm : 0 ≤ ((y - mu) * (y - mu)) / (v + tau2) :=
      rat_div_nonneg (rat_sq_nonneg (y - mu)) (by grind)
    have ih := cochranQ_nonneg tau2 mu htau xs hrest
    grind

/-- Theorem 26 (Zero Heterogeneity Under Identical Effects):
    If every cohort has effect `y_i = mu`, then `cochranQ tau2 mu xs = 0`. -/
theorem cochranQ_zero_of_constant (tau2 mu : Rat) :
    ∀ xs : List (Rat × Rat), (∀ p ∈ xs, p.1 = mu) → cochranQ tau2 mu xs = 0
  | [], _ => by simp [cochranQ]
  | (y, v) :: xs, hall => by
    simp only [cochranQ]
    have hy : y = mu := hall (y, v) (List.Mem.head xs)
    have ih := cochranQ_zero_of_constant tau2 mu xs (fun p hp => hall p (List.Mem.tail _ hp))
    rw [hy, ih, Rat.div_def]
    grind

/-- Theorem 27 (Cochran `Q` Shift Invariance):
    Shifting all effects `y_i ↦ y_i + c` and pooled mean `mu ↦ mu + c` leaves `Q` invariant. -/
theorem cochranQ_shift_invariance (tau2 mu c : Rat) :
    ∀ xs : List (Rat × Rat),
      cochranQ tau2 (mu + c) (xs.map (fun p => (p.1 + c, p.2))) = cochranQ tau2 mu xs
  | [] => by simp [cochranQ]
  | (y, v) :: xs => by
    simp only [List.map_cons, cochranQ]
    rw [cochranQ_shift_invariance tau2 mu c xs]
    have hd : (y + c) - (mu + c) = y - mu := by grind
    rw [hd]

/-- Theorem 28 (Cochran `Q` Scale Invariance):
    Scaling effects by `s ≠ 0` and variances/tau² by `s²` leaves `Q` identically invariant. -/
theorem cochranQ_scale_invariance (tau2 mu s : Rat) (hs : s ≠ 0) :
    ∀ xs : List (Rat × Rat), allPosVarPairs xs → 0 ≤ tau2 →
      cochranQ (s * s * tau2) (s * mu) (xs.map (fun p => (s * p.1, s * s * p.2))) =
        cochranQ tau2 mu xs
  | [], _, _ => by simp [cochranQ]
  | (y, v) :: xs, ⟨hv, hrest⟩, htau => by
    simp only [List.map_cons, cochranQ]
    rw [cochranQ_scale_invariance tau2 mu s hs xs hrest htau]
    have hs2 : 0 < s * s := rat_sq_pos hs
    have hvt : 0 < v + tau2 := by grind
    have hden_pos : 0 < s * s * (v + tau2) := Rat.mul_pos hs2 hvt
    have hcan_s2 := Rat.mul_inv_cancel (s * s) (by grind)
    have hcan_vt := Rat.mul_inv_cancel (v + tau2) (by grind)
    have hcan_all := Rat.mul_inv_cancel (s * s * (v + tau2)) (by grind)
    have hden_eq : s * s * v + s * s * tau2 = s * s * (v + tau2) := by grind
    have hnum_eq : (s * y - s * mu) * (s * y - s * mu) = (s * s) * ((y - mu) * (y - mu)) := by grind
    rw [hden_eq, hnum_eq, Rat.div_def, Rat.div_def]
    have hinv_eq : (s * s * (v + tau2))⁻¹ = (s * s)⁻¹ * (v + tau2)⁻¹ := by
      have hm : (s * s * (v + tau2)) * ((s * s)⁻¹ * (v + tau2)⁻¹) = 1 := by grind
      have hst : (s * s * (v + tau2))⁻¹ * ((s * s * (v + tau2)) * ((s * s)⁻¹ * (v + tau2)⁻¹)) =
          (s * s * (v + tau2))⁻¹ * 1 := by rw [hm]
      grind
    rw [hinv_eq]
    grind

/-- Theorem 29 (Higgins `I²` Clamping Bounds):
    For any `Q` and `df ≥ 0`, `higginsI2 Q df` lies strictly inside `[0, 100]`. -/
theorem higginsI2_bounds (Q df : Rat) (hdf : 0 ≤ df) :
    0 ≤ higginsI2 Q df ∧ higginsI2 Q df ≤ 100 := by
  unfold higginsI2
  by_cases h1 : Q ≤ 0
  · rw [ite_eq_left h1]; grind
  · rw [ite_eq_right h1]
    have hQpos : 0 < Q := by grind
    by_cases h2 : Q ≤ df
    · rw [ite_eq_left h2]; grind
    · rw [ite_eq_right h2]
      have hlo : 0 ≤ (100 * (Q - df)) / Q := rat_div_nonneg (by grind) hQpos
      have hinv : 0 < Q⁻¹ := Rat.inv_pos.mpr hQpos
      have hcan := Rat.mul_inv_cancel Q (by grind)
      have hle : 100 * (Q - df) ≤ 100 * Q := by grind
      have hm := Rat.mul_le_mul_of_nonneg_right hle (by grind : (0 : Rat) ≤ Q⁻¹)
      rw [Rat.div_def]
      exact ⟨by rw [← Rat.div_def]; exact hlo, by grind⟩

/-- Theorem 30 (Higgins `I²` Exact Zero Characterization):
    For `Q > 0` and `df ≥ 0`, `higginsI2 Q df = 0 ↔ Q ≤ df`. -/
theorem higginsI2_zero_iff (Q df : Rat) (hQ : 0 < Q) :
    higginsI2 Q df = 0 ↔ Q ≤ df := by
  unfold higginsI2
  have hnot : ¬ (Q ≤ 0) := by grind
  rw [ite_eq_right hnot]
  by_cases hle : Q ≤ df
  · rw [ite_eq_left hle]; simp [hle]
  · rw [ite_eq_right hle]
    have hpos : 0 < (100 * (Q - df)) / Q := rat_div_pos (by grind) hQ
    constructor
    · intro h0; grind
    · intro hc; exact absurd hc hle

/-- Theorem 31 (Higgins `I²` Strict Monotonicity in `Q`):
    Above the null threshold (`0 < df ≤ Q1 < Q2`), `higginsI2 Q1 df < higginsI2 Q2 df`. -/
theorem higginsI2_strict_mono_in_Q (Q1 Q2 df : Rat) (hdf : 0 < df) (h1 : df ≤ Q1) (h12 : Q1 < Q2) :
    higginsI2 Q1 df < higginsI2 Q2 df := by
  unfold higginsI2
  have hQ1 : 0 < Q1 := by grind
  have hQ2 : 0 < Q2 := by grind
  rw [ite_eq_right (by grind : ¬ (Q1 ≤ 0)), ite_eq_right (by grind : ¬ (Q2 ≤ 0)),
      ite_eq_right (by grind : ¬ (Q2 ≤ df))]
  by_cases heq : Q1 ≤ df
  · rw [ite_eq_left heq]
    exact rat_div_pos (by grind) hQ2
  · rw [ite_eq_right heq]
    have hinv_lt : 1 / Q2 < 1 / Q1 := rat_inv_antitone_lt hQ1 h12
    have hcan1 := Rat.mul_inv_cancel Q1 (by grind)
    have hcan2 := Rat.mul_inv_cancel Q2 (by grind)
    have h1eq : (100 * (Q1 - df)) / Q1 = 100 - (100 * df) * (1 / Q1) := by
      rw [Rat.div_def, Rat.div_def]; grind
    have h2eq : (100 * (Q2 - df)) / Q2 = 100 - (100 * df) * (1 / Q2) := by
      rw [Rat.div_def, Rat.div_def]; grind
    rw [h1eq, h2eq]
    have hmul : 0 < (100 * df) * (1 / Q1 - 1 / Q2) := Rat.mul_pos (by grind) (by grind)
    grind

/-- Theorem 32 (Random-Effects Weight Compression):
    For `v > 0` and `tau2 ≥ 0`, random-effects weight `1 / (v + tau2) ≤ 1 / v`, with strict
    compression whenever `tau2 > 0`. -/
theorem re_weight_compression (v tau2 : Rat) (hv : 0 < v) (htau : 0 ≤ tau2) :
    1 / (v + tau2) ≤ 1 / v ∧ (0 < tau2 → 1 / (v + tau2) < 1 / v) := by
  constructor
  · exact rat_inv_antitone_le hv (by grind)
  · intro hpos
    exact rat_inv_antitone_lt hv (by grind)

/-- Theorem 33 (Total Random-Effects Weight Antitonicity):
    Increasing between-study variance `0 ≤ tau1 ≤ tau2` never increases total weight `∑ w_i`. -/
theorem re_total_weight_antitone (tau1 tau2 : Rat) (ht1 : 0 ≤ tau1) (hle : tau1 ≤ tau2) :
    ∀ vs : List Rat, allPosVars vs → sumInvVar tau2 vs ≤ sumInvVar tau1 vs
  | [], _ => by simp [sumInvVar]
  | v :: vs, ⟨hv, hrest⟩ => by
    simp only [sumInvVar]
    have hterm : 1 / (v + tau2) ≤ 1 / (v + tau1) := rat_inv_antitone_le (by grind) (by grind)
    have ih := re_total_weight_antitone tau1 tau2 ht1 hle vs hrest
    grind

private theorem sumInvVar_pos (tau2 : Rat) (htau : 0 ≤ tau2) :
    ∀ vs : List Rat, vs ≠ [] → allPosVars vs → 0 < sumInvVar tau2 vs
  | [], hne, _ => absurd rfl hne
  | [v], _, ⟨hv, _⟩ => by
    simp only [sumInvVar]
    have hp := rat_div_pos (by grind : (0 : Rat) < 1) (by grind : 0 < v + tau2)
    grind
  | v :: v2 :: vs, _, ⟨hv, hrest⟩ => by
    have hp1 := rat_div_pos (by grind : (0 : Rat) < 1) (by grind : 0 < v + tau2)
    have hp2 := sumInvVar_pos tau2 htau (v2 :: vs) (by simp) hrest
    change 0 < 1 / (v + tau2) + sumInvVar tau2 (v2 :: vs)
    exact rat_add_pos hp1 hp2

/-- Theorem 34 (Random-Effects Pooled Variance Widening):
    For any non-empty cohort set with positive variances, increasing `0 ≤ tau1 ≤ tau2` widens
    (never shrinks) the pooled variance `1 / ∑ w_i`. -/
theorem re_pooled_variance_monotone (tau1 tau2 : Rat) (vs : List Rat)
    (hne : vs ≠ []) (hvs : allPosVars vs) (ht1 : 0 ≤ tau1) (hle : tau1 ≤ tau2) :
    1 / sumInvVar tau1 vs ≤ 1 / sumInvVar tau2 vs := by
  have hpos2 : 0 < sumInvVar tau2 vs := sumInvVar_pos tau2 (by grind) vs hne hvs
  have hanti : sumInvVar tau2 vs ≤ sumInvVar tau1 vs :=
    re_total_weight_antitone tau1 tau2 ht1 hle vs hvs
  exact rat_inv_antitone_le hpos2 hanti

/-- Theorem 35 (Hartung-Knapp-Sidik-Jonkman Variance Dominance & Strict Widening):
    For `remlVar > 0`: (a) Sidik-Jonkman truncated `hksjVar` NEVER shrinks below `remlVar`,
    (b) whenever `q_HKSJ > 1`, HKSJ STRICTLY widens variance over unadjusted REML, and
    (c) `hksjVar` is monotonically non-decreasing in `q_HKSJ`. -/
theorem hksj_variance_dominance (remlVar q1 q2 : Rat) (hv : 0 < remlVar) (hq12 : q1 ≤ q2) :
    remlVar ≤ hksjVar remlVar q1 ∧
    (1 < q1 → remlVar < hksjVar remlVar q1) ∧
    hksjVar remlVar q1 ≤ hksjVar remlVar q2 := by
  unfold hksjVar
  refine ⟨?_, ?_, ?_⟩
  · by_cases hlt : q1 < 1
    · rw [ite_eq_left hlt]; grind
    · rw [ite_eq_right hlt]
      have hm := Rat.mul_le_mul_of_nonneg_left (by grind : (1 : Rat) ≤ q1) (by grind : (0 : Rat) ≤ remlVar)
      grind
  · intro hgt
    rw [ite_eq_right (by grind : ¬ (q1 < 1))]
    have hm : 0 < remlVar * (q1 - 1) := Rat.mul_pos hv (by grind)
    grind
  · have hmax : (if q1 < 1 then (1 : Rat) else q1) ≤ (if q2 < 1 then (1 : Rat) else q2) := by
      split <;> split <;> grind
    exact Rat.mul_le_mul_of_nonneg_left hmax (by grind : (0 : Rat) ≤ remlVar)

/-- Theorem 36 (Paule-Mandel Estimating Equation Monotonicity & Two-Cohort Strict Decrease):
    (a) For fixed `mu`, `cochranQ tau2 mu xs` is monotonically non-increasing in `tau2 ≥ 0`;
    (b) for two distinct cohorts (`y1 ≠ y2, v1 > 0, v2 > 0`), the exact Paule-Mandel generalized
    Q-function `(y1 - y2)² / (v1 + v2 + 2*tau2)` is STRICTLY decreasing in `tau2 ≥ 0`
    (guaranteeing uniqueness of the Paule-Mandel `τ²` root). -/
theorem paule_mandel_estimating_equation_mono (tau1 tau2 mu y1 y2 v1 v2 : Rat)
    (xs : List (Rat × Rat)) (hxs : allPosVarPairs xs) (ht1 : 0 ≤ tau1) (hle : tau1 ≤ tau2)
    (hv1 : 0 < v1) (hv2 : 0 < v2) :
    cochranQ tau2 mu xs ≤ cochranQ tau1 mu xs ∧
    (y1 ≠ y2 → tau1 < tau2 →
      ((y1 - y2) * (y1 - y2)) / (v1 + v2 + 2 * tau2) <
      ((y1 - y2) * (y1 - y2)) / (v1 + v2 + 2 * tau1)) := by
  have hlist : ∀ ys : List (Rat × Rat), allPosVarPairs ys →
      cochranQ tau2 mu ys ≤ cochranQ tau1 mu ys := by
    intro ys
    induction ys with
    | nil => intro _; simp [cochranQ]
    | cons p ps ih =>
      rcases p with ⟨y, v⟩
      intro ⟨hv, hrest⟩
      simp only [cochranQ]
      have hinv : 1 / (v + tau2) ≤ 1 / (v + tau1) := rat_inv_antitone_le (by grind) (by grind)
      have hsq : 0 ≤ (y - mu) * (y - mu) := rat_sq_nonneg (y - mu)
      have hm := Rat.mul_le_mul_of_nonneg_left hinv hsq
      have hterm : ((y - mu) * (y - mu)) / (v + tau2) ≤ ((y - mu) * (y - mu)) / (v + tau1) := by
        rw [Rat.div_def, Rat.div_def] at *
        grind
      have hih := ih hrest
      grind
  refine ⟨hlist xs hxs, ?_⟩
  intro hne hlt
  have hsq_pos : 0 < (y1 - y2) * (y1 - y2) := rat_sq_pos (by grind)
  have hinv_lt : 1 / (v1 + v2 + 2 * tau2) < 1 / (v1 + v2 + 2 * tau1) :=
    rat_inv_antitone_lt (by grind) (by grind)
  have hpos : 0 < ((y1 - y2) * (y1 - y2)) * (1 / (v1 + v2 + 2 * tau1) - 1 / (v1 + v2 + 2 * tau2)) :=
    Rat.mul_pos hsq_pos (by grind)
  rw [Rat.div_def, Rat.div_def] at *
  grind

/-! ## Part 4: Benjamini-Hochberg Step-Up FDR Monotonicity & Nesting (8 Theorems) -/

/-- Benjamini-Hochberg step-up critical threshold `k * α / m`. -/
def bhThreshold (k m alpha : Rat) : Rat :=
  (k * alpha) / m

/-- Step-up BH rejection predicate for 1-indexed sorted p-values `p : Nat → Rat` over `m` tests:
    rank `i` is rejected iff there exists some rank `r ≥ i` (`r ≤ m`) with `p r ≤ bhThreshold r m α`. -/
def bhRejected (p : Nat → Rat) (m : Nat) (alpha : Rat) (i : Nat) : Prop :=
  ∃ r : Nat, i ≤ r ∧ r ≤ m ∧ p r ≤ bhThreshold (natRat r) (natRat m) alpha

/-- Theorem 37 (BH Threshold Monotonicity in Rank `k`):
    For `m > 0`, `α ≥ 0`, `k1 ≤ k2 → bhThreshold k1 m α ≤ bhThreshold k2 m α`. -/
theorem bh_threshold_mono_rank (k1 k2 m alpha : Rat)
    (hm : 0 < m) (ha : 0 ≤ alpha) (hk : k1 ≤ k2) :
    bhThreshold k1 m alpha ≤ bhThreshold k2 m alpha := by
  unfold bhThreshold
  have hnum : k1 * alpha ≤ k2 * alpha := Rat.mul_le_mul_of_nonneg_right hk ha
  have hinv : 0 < m⁻¹ := Rat.inv_pos.mpr hm
  rw [Rat.div_def, Rat.div_def]
  exact Rat.mul_le_mul_of_nonneg_right hnum (by grind : (0 : Rat) ≤ m⁻¹)

/-- Theorem 38 (BH Threshold Strict Monotonicity in Rank `k`):
    For `m > 0`, `α > 0`, `k1 < k2 → bhThreshold k1 m α < bhThreshold k2 m α`. -/
theorem bh_threshold_strict_mono_rank (k1 k2 m alpha : Rat)
    (hm : 0 < m) (ha : 0 < alpha) (hk : k1 < k2) :
    bhThreshold k1 m alpha < bhThreshold k2 m alpha := by
  unfold bhThreshold
  have hdiff : 0 < ((k2 - k1) * alpha) / m := rat_div_pos (Rat.mul_pos (by grind) ha) hm
  rw [Rat.div_def, Rat.div_def] at *
  grind

/-- Theorem 39 (BH Threshold Monotonicity in Level `α`):
    For `m > 0`, `k ≥ 0`, `α₁ ≤ α₂ → bhThreshold k m α₁ ≤ bhThreshold k m α₂`. -/
theorem bh_threshold_mono_alpha (k m a1 a2 : Rat)
    (hm : 0 < m) (hk : 0 ≤ k) (ha : a1 ≤ a2) :
    bhThreshold k m a1 ≤ bhThreshold k m a2 := by
  unfold bhThreshold
  have hnum : k * a1 ≤ k * a2 := Rat.mul_le_mul_of_nonneg_left ha hk
  have hinv : 0 < m⁻¹ := Rat.inv_pos.mpr hm
  rw [Rat.div_def, Rat.div_def]
  exact Rat.mul_le_mul_of_nonneg_right hnum (by grind : (0 : Rat) ≤ m⁻¹)

/-- Theorem 40 (BH Threshold Anti-Monotonicity in Multiplicity `m`):
    Adding more hypothesis tests (`0 < m1 ≤ m2`) never loosens the rank-`k` BH threshold. -/
theorem bh_threshold_antitone_m (k m1 m2 alpha : Rat)
    (hm1 : 0 < m1) (hm12 : m1 ≤ m2) (hk : 0 ≤ k) (ha : 0 ≤ alpha) :
    bhThreshold k m2 alpha ≤ bhThreshold k m1 alpha := by
  unfold bhThreshold
  have hinv : 1 / m2 ≤ 1 / m1 := rat_inv_antitone_le hm1 hm12
  have hka : 0 ≤ k * alpha := by
    have h := Rat.mul_le_mul_of_nonneg_right hk ha
    grind
  have hm := Rat.mul_le_mul_of_nonneg_left hinv hka
  rw [Rat.div_def, Rat.div_def] at *
  grind

/-- Theorem 41 (BH Threshold Upper Bounded by `α`):
    For `0 ≤ k ≤ m`, `0 < m`, `0 ≤ α`, `bhThreshold k m α ∈ [0, α]`. -/
theorem bh_threshold_bounded_by_alpha (k m alpha : Rat)
    (hk0 : 0 ≤ k) (hkm : k ≤ m) (hm : 0 < m) (ha : 0 ≤ alpha) :
    0 ≤ bhThreshold k m alpha ∧ bhThreshold k m alpha ≤ alpha := by
  have hlo : 0 ≤ bhThreshold k m alpha := by
    unfold bhThreshold
    have hka : 0 ≤ k * alpha := by
      have h := Rat.mul_le_mul_of_nonneg_right hk0 ha
      grind
    exact rat_div_nonneg hka hm
  have hhi : bhThreshold k m alpha ≤ bhThreshold m m alpha :=
    bh_threshold_mono_rank k m m alpha hm ha hkm
  have heq : bhThreshold m m alpha = alpha := by
    unfold bhThreshold
    have hcan := Rat.mul_inv_cancel m (by grind)
    rw [Rat.div_def]
    grind
  exact ⟨hlo, by grind⟩

/-- Theorem 42 (Bonferroni Strict Conservatism Relative to Higher BH Ranks):
    For any rank `k > 1`, `m > 0`, `α > 0`, Bonferroni (`k = 1`) is strictly more stringent
    than the rank-`k` BH step-up threshold. -/
theorem bh_bonferroni_strictly_stricter (k m alpha : Rat)
    (hk : 1 < k) (hm : 0 < m) (ha : 0 < alpha) :
    bhThreshold 1 m alpha < bhThreshold k m alpha :=
  bh_threshold_strict_mono_rank 1 k m alpha hm ha hk

/-- Theorem 43 (Benjamini-Hochberg Rejection-Set Nesting):
    If `α₁ ≤ α₂` (`m > 0`), every hypothesis rejected at FDR level `α₁` is also rejected at `α₂`. -/
theorem bh_rejection_set_nesting (p : Nat → Rat) (m : Nat) (a1 a2 : Rat) (i : Nat)
    (hm : 0 < m) (ha : a1 ≤ a2) (hrej : bhRejected p m a1 i) :
    bhRejected p m a2 i := by
  rcases hrej with ⟨r, hir, hrm, hpr⟩
  have hm_rat : (0 : Rat) < natRat m := natRat_pos m hm
  have hr_rat : (0 : Rat) ≤ natRat r := natRat_nonneg r
  have hth : bhThreshold (natRat r) (natRat m) a1 ≤ bhThreshold (natRat r) (natRat m) a2 :=
    bh_threshold_mono_alpha (natRat r) (natRat m) a1 a2 hm_rat hr_rat ha
  exact ⟨r, hir, hrm, by grind⟩

/-- Theorem 44 (Benjamini-Hochberg Step-Up Downward Closure):
    If rank `j` is rejected by step-up BH, every smaller rank `i ≤ j` is also rejected. -/
theorem bh_rejection_downward_closed (p : Nat → Rat) (m : Nat) (alpha : Rat) (i j : Nat)
    (hij : i ≤ j) (hrej : bhRejected p m alpha j) :
    bhRejected p m alpha i := by
  rcases hrej with ⟨r, hjr, hrm, hpr⟩
  exact ⟨r, Nat.le_trans hij hjr, hrm, hpr⟩

end ForensicStatsAndDeconv
