/-!
# DiscreteHelmholtzAndMR — Formal Lean 4 Proofs of Helmholtz-Hodge DEC, Wakefield ABF/MR & MM-GBSA ANOVA

Standalone Lean 4 (`4.36.0-rc2`, core `Init` only, 0 Mathlib dependencies, 0 `sorry`)
formalization of 44 kernel-checked mathematical invariants powering SKY Open Science v3.0.0:

  1. **Discrete Exterior Calculus, Helmholtz-Hodge Orthogonality & Gauss-Bonnet (16 theorems):**
     - Coboundary nilpotency `d1 (d0 f) = 0`, linearity of `d0` and `d1`, inner-product symmetry
       and non-negativity, **Discrete Green / Adjoint Identity** (`⟨d0 f, c⟩ = ⟨f, δ₁ c⟩` on
       arbitrary finite graphs/meshes with duplicate-free vertex sets), **Helmholtz-Hodge
       Exact-vs-Coexact Orthogonality** (`div c = 0 → ⟨d0 f, c⟩ = 0`), **Pythagorean Hodge
       Energy Decomposition** (`‖d0 f + c‖² = ‖d0 f‖² + ‖c‖²`), triangle cycle divergence-freeness
       and orthogonality, **Closed-Surface Zero Total Curvature** on tetrahedron and octahedron,
       **Euler-Poincaré Stellar Subdivision Invariance** (`V - E + F`) with sphere (`χ = 2`)
       and 7-vertex torus (`χ = 0`) witnesses, exact closed-loop vanishing on arbitrary loops,
       and **Local Large U(1) Gauge Shift Invariance** across arbitrary closed face loops.
  2. **Bayesian Colocalization (Wakefield ABF) & Mendelian Randomization — G28/G31 (16 theorems):**
     - Posterior simplex conservation (`∑ PP.H_i = 1`), `[0, 1]` probability bounds, exact
       `PP.H4 ≥ 3 * PP.H3 ↔ w4 ≥ 3 * w3` dominance criterion, `PP.H4 ≥ 3/4 → PP.H3 ≤ 1/4`,
       strict monotonicity of `PP.H4` in `w4`, Wakefield shrinkage factor `r = W / (V + W)`
       unit-interval bounds and variance anti-monotonicity, **Steiger Directionality Asymmetry,
       Irreflexivity, Transitivity & Equal-N Z² Equivalence**, Wald ratio exact sign preservation
       for `β_exp > 0`, Stock-Yogo cross-multiplied `F ≥ 10 ↔ β² ≥ 10 σ²`, and weak-instrument
       attenuation bias toward zero & monotonic attenuation reduction in `F`.
  3. **MM-GBSA Multi-Replica Variance Decomposition — Law of Total Variance (12 theorems):**
     - Sum-of-squares non-negativity, zero sum of centered deviations, **Parallel-Axis / Steiner
       Identity** (`SS(c) = SS(μ) + n(μ - c)²`), optimality of the sample mean, additivity over
       flattened pooled replicas, **Exact Multi-Replica Law of Total Variance**
       (`SS_total = SS_within + SS_between`), lower bounds by within- and between-replica SS,
       **Strict Positivity of Between-Replica Variance / Inter-Replica SEM** whenever replica
       means diverge (`μ₁ ≠ μ₂`), exact two-replica `SEM² = (μ₁ - μ₂)² / 4`, proof that naive
       within-replica SS strictly underestimates pooled uncertainty under divergent replicas,
       and exact snapshot zero-point shift invariance of within/between/total variance.

## Explicit Non-Goals (Honest Boundary Ledger)
- Proves exact finite-dimensional algebraic, topological, Bayesian-simplex, and variance
  decomposition laws over `ℤ` and `ℚ`; does NOT prove biological absence of LD/pleiotropy
  or molecular dynamics force-field accuracy against wet-lab calorimetry.
-/

namespace DiscreteHelmholtzAndMR

/-! ## Shared Rational Helpers -/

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

/-! ## Part 1: Discrete Exterior Calculus, Helmholtz-Hodge & Gauss-Bonnet (16 Theorems) -/

/-- Discrete coboundary `d0` mapping a 0-cochain `f` to an edge 1-cochain `f(v) - f(u)`. -/
def d0 (f : Nat → Rat) (u v : Nat) : Rat :=
  f v - f u

/-- Discrete exterior derivative `d1` mapping a 1-cochain `ω` to triangle circulation. -/
def d1 (omega : Nat → Nat → Rat) (a b c : Nat) : Rat :=
  omega a b + omega b c + omega c a

/-- Pointwise sum of two 1-cochains. -/
def add1 (a b : Nat → Nat → Rat) (u v : Nat) : Rat :=
  a u v + b u v

/-- Discrete L2 inner product on 1-cochains over an oriented edge list. -/
def inner1 : List (Nat × Nat) → (Nat → Nat → Rat) → (Nat → Nat → Rat) → Rat
  | [], _, _ => 0
  | (u, v) :: es, a, b => a u v * b u v + inner1 es a b

/-- Discrete L2 inner product on 0-cochains over a vertex list. -/
def inner0 : List Nat → (Nat → Rat) → (Nat → Rat) → Rat
  | [], _, _ => 0
  | x :: xs, f, g => f x * g x + inner0 xs f g

/-- Discrete codifferential (adjoint divergence) `δ₁ c` evaluated at vertex `x`:
    net incoming minus outgoing flow of `c` along edges incident to `x`. -/
def div1 : List (Nat × Nat) → (Nat → Nat → Rat) → Nat → Rat
  | [], _, _ => 0
  | (u, v) :: es, c, x =>
      ((if v = x then c u v else 0) - (if u = x then c u v else 0)) + div1 es c x

/-- Predicate: every edge endpoint belongs to vertex list `verts`. -/
def edgesInVerts (verts : List Nat) : List (Nat × Nat) → Prop
  | [] => True
  | (u, v) :: es => u ∈ verts ∧ v ∈ verts ∧ edgesInVerts verts es

private theorem inner0_zero_right (f : Nat → Rat) :
    ∀ verts : List Nat, inner0 verts f (fun _ => 0) = 0
  | [] => by simp [inner0]
  | x :: xs => by
    simp only [inner0]
    rw [inner0_zero_right f xs]
    grind

private theorem inner0_add_right (f g1 g2 : Nat → Rat) :
    ∀ verts : List Nat,
      inner0 verts f (fun x => g1 x + g2 x) = inner0 verts f g1 + inner0 verts f g2
  | [] => by simp [inner0]; grind
  | x :: xs => by
    simp only [inner0]
    rw [inner0_add_right f g1 g2 xs]
    grind

private theorem inner0_sub_right (f g1 g2 : Nat → Rat) :
    ∀ verts : List Nat,
      inner0 verts f (fun x => g1 x - g2 x) = inner0 verts f g1 - inner0 verts f g2
  | [] => by simp [inner0]; grind
  | x :: xs => by
    simp only [inner0]
    rw [inner0_sub_right f g1 g2 xs]
    grind

private theorem inner0_indicator_absent (f : Nat → Rat) (t : Nat) (val : Rat) :
    ∀ verts : List Nat, t ∉ verts →
      inner0 verts f (fun x => if t = x then val else 0) = 0
  | [], _ => by simp [inner0]
  | x :: xs, hnot => by
    simp only [inner0]
    have hne : t ≠ x := fun h => hnot (h ▸ List.Mem.head xs)
    have hrest : t ∉ xs := fun h => hnot (List.Mem.tail x h)
    rw [ite_eq_right hne, inner0_indicator_absent f t val xs hrest]
    grind

private theorem inner0_indicator_present (f : Nat → Rat) (t : Nat) (val : Rat) :
    ∀ verts : List Nat, verts.Nodup → t ∈ verts →
      inner0 verts f (fun x => if t = x then val else 0) = f t * val
  | [], _, hmem => absurd hmem List.not_mem_nil
  | x :: xs, hnd, hmem => by
    simp only [inner0]
    have hparts := List.nodup_cons.mp hnd
    by_cases heq : t = x
    · subst heq
      rw [ite_eq_left rfl, inner0_indicator_absent f t val xs hparts.1]
      grind
    · rw [ite_eq_right heq]
      have htail : t ∈ xs := by
        cases hmem with
        | head => exact absurd rfl heq
        | tail _ ht => exact ht
      rw [inner0_indicator_present f t val xs hparts.2 htail]
      grind

/-- Theorem 1 (Coboundary Nilpotency `d1 ∘ d0 = 0`):
    Every exact 1-form `d0 f` has identically zero triangle circulation `d1 (d0 f) = 0`. -/
theorem d1_d0_nilpotent (f : Nat → Rat) (a b c : Nat) :
    d1 (d0 f) a b c = 0 := by
  unfold d1 d0
  grind

/-- Theorem 2 (Additivity of `d0`): `d0 (f + g) = d0 f + d0 g`. -/
theorem d0_linear_add (f g : Nat → Rat) (u v : Nat) :
    d0 (fun x => f x + g x) u v = d0 f u v + d0 g u v := by
  unfold d0
  grind

/-- Theorem 3 (Homogeneity of `d0`): `d0 (s * f) = s * d0 f`. -/
theorem d0_linear_scale (s : Rat) (f : Nat → Rat) (u v : Nat) :
    d0 (fun x => s * f x) u v = s * d0 f u v := by
  unfold d0
  grind

/-- Theorem 4 (Additivity of `d1`): `d1 (a + b) = d1 a + d1 b`. -/
theorem d1_linear_add (a b : Nat → Nat → Rat) (i j k : Nat) :
    d1 (add1 a b) i j k = d1 a i j k + d1 b i j k := by
  unfold d1 add1
  grind

/-- Theorem 5 (Symmetry of Discrete 1-Cochain Inner Product): `⟨a, b⟩ = ⟨b, a⟩`. -/
theorem inner1_symm (a b : Nat → Nat → Rat) :
    ∀ edges : List (Nat × Nat), inner1 edges a b = inner1 edges b a
  | [] => by simp [inner1]
  | (u, v) :: es => by
    simp only [inner1]
    rw [inner1_symm a b es]
    grind

/-- Theorem 6 (Positive Semi-Definiteness of Discrete 1-Cochain Inner Product): `⟨a, a⟩ ≥ 0`. -/
theorem inner1_nonneg (a : Nat → Nat → Rat) :
    ∀ edges : List (Nat × Nat), 0 ≤ inner1 edges a a
  | [] => by simp [inner1]
  | (u, v) :: es => by
    simp only [inner1]
    have hsq := rat_sq_nonneg (a u v)
    have ih := inner1_nonneg a es
    grind

/-- Theorem 7 (Discrete Green / Adjoint Divergence Identity):
    For any duplicate-free vertex list `verts` covering all endpoints of `edges`,
    `⟨d0 f, c⟩₁ = ⟨f, δ₁ c⟩₀` identically. -/
theorem discrete_green_adjoint (verts : List Nat) (hnd : verts.Nodup)
    (f : Nat → Rat) (c : Nat → Nat → Rat) :
    ∀ edges : List (Nat × Nat), edgesInVerts verts edges →
      inner1 edges (d0 f) c = inner0 verts f (div1 edges c)
  | [], _ => by
    simp only [inner1, div1]
    exact (inner0_zero_right f verts).symm
  | (u, v) :: es, ⟨hu, hv, hrest⟩ => by
    simp only [inner1, div1, d0]
    rw [inner0_add_right, inner0_sub_right]
    rw [inner0_indicator_present f v (c u v) verts hnd hv]
    rw [inner0_indicator_present f u (c u v) verts hnd hu]
    rw [discrete_green_adjoint verts hnd f c es hrest]
    grind

private theorem inner0_eq_zero_of_all_zero (f g : Nat → Rat) :
    ∀ verts : List Nat, (∀ x ∈ verts, g x = 0) → inner0 verts f g = 0
  | [], _ => by simp [inner0]
  | x :: xs, hall => by
    simp only [inner0]
    have hx : g x = 0 := hall x (List.Mem.head xs)
    have ih := inner0_eq_zero_of_all_zero f g xs (fun y hy => hall y (List.Mem.tail x hy))
    rw [hx, ih]
    grind

/-- Theorem 8 (Fundamental Discrete Helmholtz-Hodge Orthogonality Theorem):
    Every exact 1-form `d0 f` is strictly orthogonal to every divergence-free 1-form `c`
    (`∀ x ∈ verts, δ₁ c x = 0 → ⟨d0 f, c⟩ = 0`). -/
theorem helmholtz_exact_orthogonal_divfree (verts : List Nat) (hnd : verts.Nodup)
    (edges : List (Nat × Nat)) (hcov : edgesInVerts verts edges)
    (f : Nat → Rat) (c : Nat → Nat → Rat) (hdiv : ∀ x ∈ verts, div1 edges c x = 0) :
    inner1 edges (d0 f) c = 0 := by
  rw [discrete_green_adjoint verts hnd f c edges hcov]
  exact inner0_eq_zero_of_all_zero f (div1 edges c) verts hdiv

private theorem inner1_add_expand (a b : Nat → Nat → Rat) :
    ∀ edges : List (Nat × Nat),
      inner1 edges (add1 a b) (add1 a b) =
        inner1 edges a a + 2 * inner1 edges a b + inner1 edges b b
  | [] => by simp [inner1]; grind
  | (u, v) :: es => by
    simp only [inner1, add1]
    rw [inner1_add_expand a b es]
    grind

/-- Theorem 9 (Discrete Helmholtz-Hodge Pythagorean Energy Decomposition):
    When `c` is divergence-free, the total 1-cochain energy splits orthogonally with zero
    cross-term: `‖d0 f + c‖² = ‖d0 f‖² + ‖c‖²`. -/
theorem helmholtz_pythagorean_energy (verts : List Nat) (hnd : verts.Nodup)
    (edges : List (Nat × Nat)) (hcov : edgesInVerts verts edges)
    (f : Nat → Rat) (c : Nat → Nat → Rat) (hdiv : ∀ x ∈ verts, div1 edges c x = 0) :
    inner1 edges (add1 (d0 f) c) (add1 (d0 f) c) =
      inner1 edges (d0 f) (d0 f) + inner1 edges c c := by
  rw [inner1_add_expand (d0 f) c edges]
  rw [helmholtz_exact_orthogonal_divfree verts hnd edges hcov f c hdiv]
  grind

/-- Theorem 10 (Triangle Cycle Divergence-Freeness):
    A constant circulation `k` around any oriented triangle `[(a,b), (b,c), (c,a)]` has
    identically zero discrete divergence at EVERY vertex `x`. -/
theorem triangle_cycle_is_divfree (a b c x : Nat) (k : Rat) :
    div1 [(a, b), (b, c), (c, a)] (fun _ _ => k) x = 0 := by
  simp only [div1]
  split <;> split <;> split <;> grind

/-- Theorem 11 (Exact-vs-Cycle Orthogonality on Any Triangle):
    For any potential `f` and constant circulation `k`, `⟨d0 f, cycle_k⟩ = 0` on `[(a,b),(b,c),(c,a)]`. -/
theorem helmholtz_exact_orthogonal_triangle_cycle (f : Nat → Rat) (a b c : Nat) (k : Rat) :
    inner1 [(a, b), (b, c), (c, a)] (d0 f) (fun _ _ => k) = 0 := by
  simp only [inner1, d0]
  grind

/-- Theorem 12 (Closed-Surface Zero Total Curvature — Tetrahedron):
    For ANY antisymmetric 1-form `ω`, the sum of discrete curvature 2-forms `d1 ω` over the
    4 outward-oriented faces of a tetrahedron vanishes identically (net vortex charge = 0). -/
theorem closed_tetrahedron_zero_total_curvature (omega : Nat → Nat → Rat)
    (hanti : ∀ u v, omega v u = -omega u v) (v0 v1 v2 v3 : Nat) :
    d1 omega v0 v2 v1 + d1 omega v0 v1 v3 + d1 omega v0 v3 v2 + d1 omega v1 v2 v3 = 0 := by
  unfold d1
  have e01 := hanti v0 v1
  have e02 := hanti v0 v2
  have e03 := hanti v0 v3
  have e12 := hanti v1 v2
  have e13 := hanti v1 v3
  have e23 := hanti v2 v3
  grind

/-- Theorem 13 (Closed-Surface Zero Total Curvature — Octahedron):
    For ANY antisymmetric 1-form `ω`, the sum of discrete curvature 2-forms `d1 ω` over the
    8 outward-oriented faces of a closed octahedron vanishes identically. -/
theorem closed_octahedron_zero_total_curvature (omega : Nat → Nat → Rat)
    (hanti : ∀ u v, omega v u = -omega u v) (t b n e s w : Nat) :
    d1 omega t n e + d1 omega t e s + d1 omega t s w + d1 omega t w n +
    d1 omega b e n + d1 omega b s e + d1 omega b w s + d1 omega b n w = 0 := by
  unfold d1
  have h1 := hanti t n; have h2 := hanti t e; have h3 := hanti t s; have h4 := hanti t w
  have h5 := hanti b n; have h6 := hanti b e; have h7 := hanti b s; have h8 := hanti b w
  have h9 := hanti n e; have h10 := hanti e s; have h11 := hanti s w; have h12 := hanti w n
  grind

/-- Euler-Poincaré characteristic `χ = V - E + F`. -/
def eulerChar (V E F : Int) : Int :=
  V - E + F

/-- Theorem 14 (Euler-Poincaré Stellar Subdivision Invariance & Canonical Surface Witnesses):
    Inserting a vertex inside any triangle (`V ↦ V+1, E ↦ E+3, F ↦ F+2`) leaves `χ = V - E + F`
    identically invariant, with concrete sphere (tetrahedron `χ=2`, octahedron `χ=2`) and
    7-vertex Möbius-Császár torus (`χ=0`) witnesses. -/
theorem euler_char_stellar_subdivision_invariant (V E F : Int) :
    eulerChar (V + 1) (E + 3) (F + 2) = eulerChar V E F ∧
    eulerChar 4 6 4 = 2 ∧
    eulerChar 6 12 8 = 2 ∧
    eulerChar 7 21 14 = 0 := by
  unfold eulerChar
  omega

/-- Path integral of a 1-form `ω` along a directed path from `cur` through `rest` back to `start`. -/
def pathSum (omega : Nat → Nat → Rat) (start : Nat) : Nat → List Nat → Rat
  | cur, [] => omega cur start
  | cur, next :: rest => omega cur next + pathSum omega start next rest

/-- Theorem 15 (Exact 1-Form Vanishes Around Any Closed Loop):
    For ANY scalar potential `f` and ANY arbitrary-length closed loop `(start, rest)`,
    the discrete loop integral of `d0 f` is identically `0`. -/
theorem closed_loop_exact_vanishes (f : Nat → Rat) (start : Nat) (rest : List Nat) :
    pathSum (d0 f) start start rest = 0 := by
  have hgen : ∀ (cur : Nat) (xs : List Nat), pathSum (d0 f) start cur xs = f start - f cur := by
    intro cur xs
    induction xs generalizing cur with
    | nil => simp [pathSum, d0]
    | cons nxt tl ih =>
      simp only [pathSum, d0]
      rw [ih nxt]
      grind
  rw [hgen start rest]
  grind

/-- Principal-branch integer angle wrap in `(-M, M]` for period `2M`. -/
def wrapInt (M d : Int) : Int :=
  let r := (d + M - 1) % (2 * M)
  r - M + 1

/-- Oriented branch-cut integer wrap: `+M` when `i < j`, `-M` when `i ≥ j` on the cut. -/
def wrapOriented (M : Int) (i j : Nat) (d : Int) : Int :=
  if wrapInt M d = M then (if i < j then M else -M) else wrapInt M d

/-- Wrapped integer path integral around a closed face loop from `cur` through `rest` back to `start`. -/
def wrappedPathSum (M : Int) (phi : Nat → Int) (start : Nat) : Nat → List Nat → Int
  | cur, [] => wrapOriented M cur start (phi start - phi cur)
  | cur, next :: rest =>
      wrapOriented M cur next (phi next - phi cur) + wrappedPathSum M phi start next rest

private theorem wrapInt_add_period (M d n : Int) (hM : 0 < M) :
    wrapInt M (d + 2 * M * n) = wrapInt M d := by
  unfold wrapInt
  dsimp only
  have h2M : 0 < 2 * M := by omega
  have heq : d + 2 * M * n + M - 1 = (d + M - 1) + (2 * M) * n := by grind
  rw [heq, Int.add_mul_emod_self_left]

/-- Theorem 16 (Local Per-Vertex Large U(1) Gauge Shift Invariance on Arbitrary Face Loops):
    Shifting EVERY vertex `v` independently by its own integer multiple of the period
    `φ'(v) = φ(v) + 2M * n(v)` leaves the wrapped discrete loop holonomy around ANY
    arbitrary-length closed face loop `(start, rest)` identically invariant! -/
theorem local_large_gauge_preserves_arbitrary_loop
    (M : Int) (phi n : Nat → Int) (start : Nat) (rest : List Nat) (hM : 0 < M) :
    wrappedPathSum M (fun v => phi v + 2 * M * n v) start start rest =
      wrappedPathSum M phi start start rest := by
  have hstep : ∀ u v : Nat,
      wrapOriented M u v ((phi v + 2 * M * n v) - (phi u + 2 * M * n u)) =
        wrapOriented M u v (phi v - phi u) := by
    intro u v
    unfold wrapOriented
    have hd : (phi v + 2 * M * n v) - (phi u + 2 * M * n u) =
        (phi v - phi u) + 2 * M * (n v - n u) := by grind
    rw [hd, wrapInt_add_period M (phi v - phi u) (n v - n u) hM]
  have hgen : ∀ (cur : Nat) (xs : List Nat),
      wrappedPathSum M (fun v => phi v + 2 * M * n v) start cur xs =
        wrappedPathSum M phi start cur xs := by
    intro cur xs
    induction xs generalizing cur with
    | nil =>
      simp only [wrappedPathSum]
      exact hstep cur start
    | cons nxt tl ih =>
      simp only [wrappedPathSum]
      rw [hstep cur nxt, ih nxt]
  exact hgen start rest

/-! ## Part 2: Bayesian Colocalization (Wakefield ABF) & Mendelian Randomization (16 Theorems) -/

/-- Posterior probability `PP.H_k = w_k / W` from unnormalized Wakefield ABF hypothesis weight `w_k`. -/
def colocPP (wk W : Rat) : Rat :=
  wk / W

/-- Wakefield ABF shrinkage factor `r = W_prior / (V + W_prior)`. -/
def wakefieldR (V Wp : Rat) : Rat :=
  Wp / (V + Wp)

/-- Steiger variance explained `R² = z² / (z² + n)`. -/
def steigerR2 (z2 n : Rat) : Rat :=
  z2 / (z2 + n)

/-- Two-sample weak-instrument attenuation factor `F / (F + 1)`. -/
def weakAtten (F : Rat) : Rat :=
  F / (F + 1)

/-- Theorem 17 (Wakefield Colocalization Posterior Simplex Conservation):
    For total weight `W = w0 + w1 + w2 + w3 + w4 > 0`, the 5 posterior probabilities
    sum identically to `1` and unnormalized weights sum to `W`. -/
theorem coloc_posterior_simplex_sum (w0 w1 w2 w3 w4 : Rat)
    (hW : 0 < w0 + w1 + w2 + w3 + w4) :
    let W := w0 + w1 + w2 + w3 + w4
    colocPP w0 W + colocPP w1 W + colocPP w2 W + colocPP w3 W + colocPP w4 W = 1 := by
  dsimp only
  unfold colocPP
  have hcan := Rat.mul_inv_cancel (w0 + w1 + w2 + w3 + w4) (by grind)
  simp only [Rat.div_def]
  grind

/-- Theorem 18 (Colocalization Posterior Unit-Interval Bounds):
    If all five weights are non-negative and `W > 0`, `PP.H4 ∈ [0, 1]` (and similarly for each `H_k`). -/
theorem coloc_posterior_bounds (wk W : Rat) (hwk : 0 ≤ wk) (hle : wk ≤ W) (hW : 0 < W) :
    0 ≤ colocPP wk W ∧ colocPP wk W ≤ 1 := by
  unfold colocPP
  have hlo := rat_div_nonneg hwk hW
  have hinv : 0 < W⁻¹ := Rat.inv_pos.mpr hW
  have hcan := Rat.mul_inv_cancel W (by grind)
  have hm := Rat.mul_le_mul_of_nonneg_right hle (by grind : (0 : Rat) ≤ W⁻¹)
  rw [Rat.div_def]
  exact ⟨by rw [← Rat.div_def]; exact hlo, by grind⟩

/-- Theorem 19 (Guard G28 Colocalization Dominance Equivalence):
    For `W > 0`, `PP.H4 ≥ 3 * PP.H3 ↔ w4 ≥ 3 * w3`. -/
theorem coloc_h4_dominance_iff_weights (w3 w4 W : Rat) (hW : 0 < W) :
    3 * colocPP w3 W ≤ colocPP w4 W ↔ 3 * w3 ≤ w4 := by
  unfold colocPP
  have hinv : 0 < W⁻¹ := Rat.inv_pos.mpr hW
  have hcan := Rat.mul_inv_cancel W (by grind)
  rw [Rat.div_def, Rat.div_def]
  constructor
  · intro h
    have hm := Rat.mul_le_mul_of_nonneg_right h (by grind : (0 : Rat) ≤ W)
    grind
  · intro h
    have hm := Rat.mul_le_mul_of_nonneg_right h (by grind : (0 : Rat) ≤ W⁻¹)
    grind

/-- Theorem 20 (High-Confidence Colocalization Caps LD Confounding `PP.H3`):
    If all five hypothesis weights are non-negative (`W > 0`) and `PP.H4 ≥ 3/4` (`0.75`),
    then `PP.H3 ≤ 1/4` (`0.25`) AND `PP.H4 ≥ 3 * PP.H3` automatically. -/
theorem coloc_h4_threshold_implies_h3_cap (w0 w1 w2 w3 w4 : Rat)
    (h0 : 0 ≤ w0) (h1 : 0 ≤ w1) (h2 : 0 ≤ w2) (h3 : 0 ≤ w3)
    (hW : 0 < w0 + w1 + w2 + w3 + w4)
    (hge : (3 : Rat) / 4 ≤ colocPP w4 (w0 + w1 + w2 + w3 + w4)) :
    0 ≤ colocPP w3 (w0 + w1 + w2 + w3 + w4) ∧
    colocPP w3 (w0 + w1 + w2 + w3 + w4) ≤ (1 : Rat) / 4 ∧
    3 * colocPP w3 (w0 + w1 + w2 + w3 + w4) ≤ colocPP w4 (w0 + w1 + w2 + w3 + w4) := by
  have hsum := coloc_posterior_simplex_sum w0 w1 w2 w3 w4 hW
  dsimp only at hsum
  have hp0 := rat_div_nonneg h0 hW
  have hp1 := rat_div_nonneg h1 hW
  have hp2 := rat_div_nonneg h2 hW
  have hp3 := rat_div_nonneg h3 hW
  unfold colocPP at *
  refine ⟨hp3, ?_, ?_⟩ <;> grind

/-- Theorem 21 (Strict Monotonicity of `PP.H4` in Shared-Causal Weight `w4`):
    Holding background mass `B = w0 + w1 + w2 + w3 > 0` fixed, increasing `w4 < w4'`
    strictly increases `PP.H4`. -/
theorem coloc_h4_strict_mono_in_w4 (B w4 w4' : Rat)
    (hB : 0 < B) (hw : 0 ≤ w4) (hlt : w4 < w4') :
    colocPP w4 (B + w4) < colocPP w4' (B + w4') := by
  unfold colocPP
  have hd1 : 0 < B + w4 := by grind
  have hd2 : 0 < B + w4' := by grind
  have hinv := Rat.mul_pos (Rat.inv_pos.mpr hd1) (Rat.inv_pos.mpr hd2)
  have hpos : 0 < (B * (w4' - w4)) * ((B + w4)⁻¹ * (B + w4')⁻¹) :=
    Rat.mul_pos (Rat.mul_pos hB (by grind)) hinv
  have c1 := Rat.mul_inv_cancel (B + w4) (by grind)
  have c2 := Rat.mul_inv_cancel (B + w4') (by grind)
  rw [Rat.div_def, Rat.div_def]
  have hid : w4' * (B + w4')⁻¹ - w4 * (B + w4)⁻¹ = (B * (w4' - w4)) * ((B + w4)⁻¹ * (B + w4')⁻¹) := by
    grind
  grind

/-- Theorem 22 (Wakefield Shrinkage Factor Bounds & Variance Anti-Monotonicity):
    For sampling variance `V > 0` and prior variance `Wp > 0`, `r = Wp / (V + Wp) ∈ (0, 1)`,
    and larger sampling variance `V1 < V2` strictly shrinks `r`. -/
theorem wakefield_shrinkage_bounds_and_antitone (V1 V2 Wp : Rat)
    (hV1 : 0 < V1) (hWp : 0 < Wp) (h12 : V1 < V2) :
    0 < wakefieldR V1 Wp ∧ wakefieldR V1 Wp < 1 ∧ wakefieldR V2 Wp < wakefieldR V1 Wp := by
  unfold wakefieldR
  have hd1 : 0 < V1 + Wp := by grind
  have hpos := rat_div_pos hWp hd1
  have hlt1 : Wp / (V1 + Wp) < 1 := by
    have hrem : 0 < V1 * (V1 + Wp)⁻¹ := Rat.mul_pos hV1 (Rat.inv_pos.mpr hd1)
    have c1 := Rat.mul_inv_cancel (V1 + Wp) (by grind)
    rw [Rat.div_def]
    grind
  have hinv_lt : 1 / (V2 + Wp) < 1 / (V1 + Wp) := rat_inv_antitone_lt hd1 (by grind)
  have hanti : Wp / (V2 + Wp) < Wp / (V1 + Wp) := by
    have hp : 0 < Wp * (1 / (V1 + Wp) - 1 / (V2 + Wp)) := Rat.mul_pos hWp (by grind)
    rw [Rat.div_def, Rat.div_def] at *
    grind
  exact ⟨hpos, hlt1, hanti⟩

/-- Theorem 23 (Steiger Directionality Strict Asymmetry):
    `R²_exp > R²_out` strictly precludes `R²_out > R²_exp` (causal direction cannot pass both ways). -/
theorem steiger_asymmetry (r2Exp r2Out : Rat) (h : r2Out < r2Exp) :
    ¬ (r2Exp < r2Out) := by
  grind

/-- Theorem 24 (Steiger Directionality Irreflexivity):
    Equal variance explained can never assert a directional causal arrow. -/
theorem steiger_irreflexive (r2 : Rat) : ¬ (r2 < r2) := by
  grind

/-- Theorem 25 (Steiger Causal Ordering Transitivity):
    If `R²_A > R²_B` and `R²_B > R²_C`, then `R²_A > R²_C`. -/
theorem steiger_transitive (r2A r2B r2C : Rat) (hAB : r2B < r2A) (hBC : r2C < r2B) :
    r2C < r2A := by
  grind

/-- Theorem 26 (Steiger Equal-Sample-Size Equivalence):
    When exposure and outcome GWAS share sample size `n > 0` (`z1, z2 ≥ 0`),
    `steigerR2 z1 n < steigerR2 z2 n ↔ z1 < z2`. -/
theorem steiger_equal_n_iff_z2 (z1 z2 n : Rat) (hn : 0 < n) (hz1 : 0 ≤ z1) (hz2 : 0 ≤ z2) :
    steigerR2 z1 n < steigerR2 z2 n ↔ z1 < z2 := by
  unfold steigerR2
  have hd1 : 0 < z1 + n := by grind
  have hd2 : 0 < z2 + n := by grind
  have c1 := Rat.mul_inv_cancel (z1 + n) (by grind)
  have c2 := Rat.mul_inv_cancel (z2 + n) (by grind)
  have hinv := Rat.mul_pos (Rat.inv_pos.mpr hd1) (Rat.inv_pos.mpr hd2)
  have hid : z2 / (z2 + n) - z1 / (z1 + n) = (n * (z2 - z1)) * ((z1 + n)⁻¹ * (z2 + n)⁻¹) := by
    rw [Rat.div_def, Rat.div_def]
    grind
  constructor
  · intro hlt
    by_cases hok : z1 < z2
    · exact hok
    · have hle : 0 ≤ z1 - z2 := by grind
      have hprod : 0 ≤ (n * (z1 - z2)) * ((z1 + n)⁻¹ * (z2 + n)⁻¹) := by
        have h1 : 0 ≤ n * (z1 - z2) := by
          have hm := Rat.mul_le_mul_of_nonneg_left hle (by grind : (0 : Rat) ≤ n)
          grind
        have hm := Rat.mul_le_mul_of_nonneg_right h1 (by grind : (0 : Rat) ≤ (z1 + n)⁻¹ * (z2 + n)⁻¹)
        grind
      grind
  · intro hlt
    have hpos : 0 < (n * (z2 - z1)) * ((z1 + n)⁻¹ * (z2 + n)⁻¹) :=
      Rat.mul_pos (Rat.mul_pos hn (by grind)) hinv
    grind

/-- Theorem 27 (Wald Ratio Positive Sign Preservation):
    If `β_exp > 0` and `β_out > 0`, then `β_MR = β_out / β_exp > 0`. -/
theorem wald_ratio_sign_pos (bExp bOut : Rat) (he : 0 < bExp) (ho : 0 < bOut) :
    0 < bOut / bExp :=
  rat_div_pos ho he

/-- Theorem 28 (Wald Ratio Negative Sign Preservation):
    If `β_exp > 0` and `β_out < 0`, then `β_MR = β_out / β_exp < 0`. -/
theorem wald_ratio_sign_neg (bExp bOut : Rat) (he : 0 < bExp) (ho : bOut < 0) :
    bOut / bExp < 0 := by
  have hp : 0 < (-bOut) / bExp := rat_div_pos (by grind) he
  rw [Rat.div_def] at *
  grind

/-- Theorem 29 (Complete Wald Ratio Sign Characterization for Positive Exposure Effect):
    For `β_exp > 0`, `β_out / β_exp` has the exact sign (`> 0`, `< 0`, or `= 0`) of `β_out`. -/
theorem wald_ratio_sign_iff_pos_exp (bExp bOut : Rat) (he : 0 < bExp) :
    (0 < bOut / bExp ↔ 0 < bOut) ∧
    (bOut / bExp < 0 ↔ bOut < 0) ∧
    (bOut / bExp = 0 ↔ bOut = 0) := by
  have hcan := Rat.mul_inv_cancel bExp (by grind)
  refine ⟨?_, ?_, ?_⟩
  · constructor
    · intro h
      have hp : 0 < (bOut / bExp) * bExp := Rat.mul_pos h he
      rw [Rat.div_def] at hp
      grind
    · exact wald_ratio_sign_pos bExp bOut he
  · constructor
    · intro h
      have hp : 0 < (-(bOut / bExp)) * bExp := Rat.mul_pos (by grind) he
      have hneg : (-(bOut / bExp)) * bExp = -bOut := by
        rw [Rat.div_def]
        grind
      rw [hneg] at hp
      grind
    · exact wald_ratio_sign_neg bExp bOut he
  · constructor
    · intro h
      have hm : (bOut / bExp) * bExp = 0 := by rw [h]; grind
      rw [Rat.div_def] at hm
      grind
    · intro h; rw [h, Rat.div_def]; grind

/-- Theorem 30 (Stock-Yogo Exact Cross-Multiplied `F ≥ 10` Criterion):
    For `se > 0`, `(b / se)² ≥ 10 ↔ b² ≥ 10 * se²`. -/
theorem mr_fstat_ge_10_cross_mult (b se : Rat) (hse : 0 < se) :
    10 ≤ (b / se) * (b / se) ↔ 10 * (se * se) ≤ b * b := by
  have hse2 : 0 < se * se := Rat.mul_pos hse hse
  have hcan := Rat.mul_inv_cancel se (by grind)
  have hprod : ((b / se) * (b / se)) * (se * se) = b * b := by
    rw [Rat.div_def]
    grind
  constructor
  · intro h
    have hm := Rat.mul_le_mul_of_nonneg_right h (by grind : (0 : Rat) ≤ se * se)
    grind
  · intro h
    have hinv : 0 < (se * se)⁻¹ := Rat.inv_pos.mpr hse2
    have hcan2 := Rat.mul_inv_cancel (se * se) (by grind)
    have hm := Rat.mul_le_mul_of_nonneg_right h (by grind : (0 : Rat) ≤ (se * se)⁻¹)
    have hrhs : (b * b) * (se * se)⁻¹ = (b / se) * (b / se) := by
      rw [← hprod]
      grind
    grind

/-- Theorem 31 (Two-Sample Weak-Instrument Attenuation Bias Direction):
    For any finite instrument strength `F > 0`, expected two-sample weak-instrument slope
    `θ_att = θ * F / (F + 1)` strictly attenuates toward zero regardless of the sign of `θ`. -/
theorem weak_instrument_attenuation_direction (theta F : Rat) (hF : 0 < F) :
    (0 < theta → 0 < theta * weakAtten F ∧ theta * weakAtten F < theta) ∧
    (theta < 0 → theta < theta * weakAtten F ∧ theta * weakAtten F < 0) := by
  unfold weakAtten
  have hd : 0 < F + 1 := by grind
  have hpos : 0 < F / (F + 1) := rat_div_pos hF hd
  have hlt1 : F / (F + 1) < 1 := by
    have hrem : 0 < 1 * (F + 1)⁻¹ := Rat.mul_pos (by grind) (Rat.inv_pos.mpr hd)
    have c1 := Rat.mul_inv_cancel (F + 1) (by grind)
    rw [Rat.div_def]
    grind
  constructor
  · intro ht
    refine ⟨Rat.mul_pos ht hpos, ?_⟩
    have hg : 0 < theta * (1 - F / (F + 1)) := Rat.mul_pos ht (by grind)
    grind
  · intro ht
    have hnt : 0 < -theta := by grind
    have hp1 : 0 < (-theta) * (F / (F + 1)) := Rat.mul_pos hnt hpos
    have hp2 : 0 < (-theta) * (1 - F / (F + 1)) := Rat.mul_pos hnt (by grind)
    constructor <;> grind

/-- Theorem 32 (Stronger Instrument Strictly Reduces Weak-Instrument Attenuation Bias):
    For `θ > 0` and `0 < F1 < F2`, `θ * F1 / (F1 + 1) < θ * F2 / (F2 + 1)`. -/
theorem weak_instrument_attenuation_monotone_in_F (theta F1 F2 : Rat)
    (ht : 0 < theta) (hF1 : 0 < F1) (h12 : F1 < F2) :
    theta * weakAtten F1 < theta * weakAtten F2 := by
  unfold weakAtten
  have hlt : steigerR2 F1 1 < steigerR2 F2 1 :=
    (steiger_equal_n_iff_z2 F1 F2 1 (by grind) (by grind) (by grind)).mpr h12
  unfold steigerR2 at hlt
  have hg : 0 < theta * (F2 / (F2 + 1) - F1 / (F1 + 1)) := Rat.mul_pos ht (by grind)
  grind

/-! ## Part 3: MM-GBSA Multi-Replica Variance Decomposition — Law of Total Variance (12 Theorems) -/

/-- Sum of a rational list. -/
def sumR : List Rat → Rat
  | [] => 0
  | x :: xs => x + sumR xs

/-- Rational length of a list (recursive for clean `Rat` positivity). -/
def lenR : List Rat → Rat
  | [] => 0
  | _ :: xs => lenR xs + 1

/-- Sample mean of a list of rational snapshots. -/
def meanR (xs : List Rat) : Rat :=
  sumR xs / lenR xs

/-- Sum of squared deviations `∑ (x_i - c)²` about reference `c`. -/
def ssAbout (c : Rat) : List Rat → Rat
  | [] => 0
  | x :: xs => (x - c) * (x - c) + ssAbout c xs

/-- Within-replica sum of squares `∑_r ∑_j (x_{r,j} - μ_r)²`. -/
def withinSS : List (List Rat) → Rat
  | [] => 0
  | r :: rs => ssAbout (meanR r) r + withinSS rs

/-- Between-replica sum of squares `∑_r n_r (μ_r - c)²` about grand mean `c`. -/
def betweenSS (c : Rat) : List (List Rat) → Rat
  | [] => 0
  | r :: rs => lenR r * ((meanR r - c) * (meanR r - c)) + betweenSS c rs

/-- Predicate: every replica in a list of replicas is non-empty. -/
def allNonempty : List (List Rat) → Prop
  | [] => True
  | r :: rs => r ≠ [] ∧ allNonempty rs

private theorem lenR_nonneg : ∀ xs : List Rat, 0 ≤ lenR xs
  | [] => by simp [lenR]
  | _ :: xs => by
    simp only [lenR]
    have ih := lenR_nonneg xs
    grind

private theorem lenR_pos {xs : List Rat} (hne : xs ≠ []) : 0 < lenR xs := by
  cases xs with
  | nil => exact absurd rfl hne
  | cons _ tl =>
    simp only [lenR]
    have h0 := lenR_nonneg tl
    grind

private theorem sumR_append (xs ys : List Rat) :
    sumR (xs ++ ys) = sumR xs + sumR ys := by
  induction xs with
  | nil => simp [sumR]; grind
  | cons x tl ih =>
    simp only [List.cons_append, sumR]
    rw [ih]
    grind

private theorem ssAbout_append (c : Rat) (xs ys : List Rat) :
    ssAbout c (xs ++ ys) = ssAbout c xs + ssAbout c ys := by
  induction xs with
  | nil => simp [ssAbout]; grind
  | cons x tl ih =>
    simp only [List.cons_append, ssAbout]
    rw [ih]
    grind

private theorem sum_dev_eq (c : Rat) :
    ∀ xs : List Rat, sumR (xs.map (fun x => x - c)) = sumR xs - lenR xs * c
  | [] => by simp [sumR, lenR]; grind
  | x :: xs => by
    simp only [List.map_cons, sumR, lenR]
    have ih := sum_dev_eq c xs
    grind

private theorem ssAbout_expand_shift (mu c : Rat) :
    ∀ xs : List Rat,
      ssAbout c xs =
        ssAbout mu xs + 2 * (mu - c) * sumR (xs.map (fun x => x - mu)) +
          lenR xs * ((mu - c) * (mu - c))
  | [] => by simp [ssAbout, sumR, lenR]; grind
  | x :: xs => by
    simp only [ssAbout, List.map_cons, sumR, lenR]
    have ih := ssAbout_expand_shift mu c xs
    grind

/-- Theorem 33 (Sum-of-Squares Non-Negativity): `ssAbout c xs ≥ 0` for all `xs` and `c`. -/
theorem ssAbout_nonneg (c : Rat) : ∀ xs : List Rat, 0 ≤ ssAbout c xs
  | [] => by simp [ssAbout]
  | x :: xs => by
    simp only [ssAbout]
    have hsq := rat_sq_nonneg (x - c)
    have ih := ssAbout_nonneg c xs
    grind

/-- Theorem 34 (Centered Deviations Sum to Exact Zero):
    For any non-empty replica `xs`, `∑ (x_i - meanR xs) = 0`. -/
theorem sum_centered_deviations_zero (xs : List Rat) (hne : xs ≠ []) :
    sumR (xs.map (fun x => x - meanR xs)) = 0 := by
  rw [sum_dev_eq (meanR xs) xs]
  unfold meanR
  have hpos := lenR_pos hne
  have hcan := Rat.mul_inv_cancel (lenR xs) (by grind)
  rw [Rat.div_def]
  grind

/-- Theorem 35 (Parallel-Axis / Steiner Sum-of-Squares Identity):
    For any non-empty replica `xs` and any reference value `c`,
    `∑ (x_i - c)² = ∑ (x_i - μ)² + n * (μ - c)²`. -/
theorem parallel_axis_ss_decomp (xs : List Rat) (c : Rat) (hne : xs ≠ []) :
    ssAbout c xs = ssAbout (meanR xs) xs + lenR xs * ((meanR xs - c) * (meanR xs - c)) := by
  rw [ssAbout_expand_shift (meanR xs) c xs, sum_centered_deviations_zero xs hne]
  grind

/-- Theorem 36 (Sample Mean Optimality):
    The replica mean `meanR xs` globally minimizes sum-of-squared deviations across all `c`. -/
theorem mean_minimizes_ss (xs : List Rat) (c : Rat) (hne : xs ≠ []) :
    ssAbout (meanR xs) xs ≤ ssAbout c xs := by
  rw [parallel_axis_ss_decomp xs c hne]
  have hpos := lenR_pos hne
  have hsq := rat_sq_nonneg (meanR xs - c)
  have hm := Rat.mul_le_mul_of_nonneg_left hsq (by grind : (0 : Rat) ≤ lenR xs)
  grind

/-- Theorem 37 (Additivity of Pooled Snapshot Sum-of-Squares):
    Sum-of-squares over pooled flattened replicas equals the sum of per-replica sums-of-squares. -/
theorem pooled_flatten_ss_eq_sum (c : Rat) :
    ∀ reps : List (List Rat), ssAbout c reps.flatten = sumR (reps.map (ssAbout c))
  | [] => by simp [ssAbout, sumR]
  | r :: rs => by
    simp only [List.flatten_cons, List.map_cons, sumR]
    rw [ssAbout_append c r rs.flatten, pooled_flatten_ss_eq_sum c rs]

/-- Theorem 38 (Exact Multi-Replica Law of Total Variance):
    For ANY collection of non-empty MD replicas `reps` and any grand reference `muAll`
    (in particular `muAll = meanR reps.flatten`),
    `SS_total(muAll) = SS_within + SS_between(muAll)` identically. -/
theorem law_of_total_variance_replicas (muAll : Rat) :
    ∀ reps : List (List Rat), allNonempty reps →
      ssAbout muAll reps.flatten = withinSS reps + betweenSS muAll reps
  | [], _ => by simp [ssAbout, withinSS, betweenSS]; grind
  | r :: rs, ⟨hr, hrest⟩ => by
    simp only [List.flatten_cons, withinSS, betweenSS]
    rw [ssAbout_append muAll r rs.flatten]
    rw [parallel_axis_ss_decomp r muAll hr]
    rw [law_of_total_variance_replicas muAll rs hrest]
    grind

private theorem withinSS_nonneg : ∀ reps : List (List Rat), 0 ≤ withinSS reps
  | [] => by simp [withinSS]
  | r :: rs => by
    simp only [withinSS]
    have h1 := ssAbout_nonneg (meanR r) r
    have h2 := withinSS_nonneg rs
    grind

private theorem betweenSS_nonneg (c : Rat) : ∀ reps : List (List Rat), 0 ≤ betweenSS c reps
  | [] => by simp [betweenSS]
  | r :: rs => by
    simp only [betweenSS]
    have hlen : 0 ≤ lenR r := lenR_nonneg r
    have hsq := rat_sq_nonneg (meanR r - c)
    have h1 := Rat.mul_le_mul_of_nonneg_left hsq hlen
    have h2 := betweenSS_nonneg c rs
    grind

/-- Theorem 39 (Total Pooled Variance Bounds Within-Replica Variance Below):
    `withinSS reps ≤ ssAbout muAll reps.flatten`. -/
theorem total_ss_ge_within_ss (muAll : Rat) (reps : List (List Rat)) (h : allNonempty reps) :
    withinSS reps ≤ ssAbout muAll reps.flatten := by
  rw [law_of_total_variance_replicas muAll reps h]
  have hb := betweenSS_nonneg muAll reps
  grind

/-- Theorem 40 (Total Pooled Variance Bounds Between-Replica Variance Below):
    `betweenSS muAll reps ≤ ssAbout muAll reps.flatten`. -/
theorem total_ss_ge_between_ss (muAll : Rat) (reps : List (List Rat)) (h : allNonempty reps) :
    betweenSS muAll reps ≤ ssAbout muAll reps.flatten := by
  rw [law_of_total_variance_replicas muAll reps h]
  have hw := withinSS_nonneg reps
  grind

/-- Theorem 41 (Between-Replica Variance Cannot Vanish When Replica Means Diverge):
    For any two non-empty replicas `r1, r2` with distinct means `meanR r1 ≠ meanR r2`,
    `betweenSS c [r1, r2] > 0` for EVERY reference `c` (including the grand pooled mean!). -/
theorem between_ss_pos_when_replicas_diverge (r1 r2 : List Rat) (c : Rat)
    (h1 : r1 ≠ []) (h2 : r2 ≠ []) (hne : meanR r1 ≠ meanR r2) :
    0 < betweenSS c [r1, r2] := by
  simp only [betweenSS]
  have hn1 := lenR_pos h1
  have hn2 := lenR_pos h2
  have hsq1 := rat_sq_nonneg (meanR r1 - c)
  have hsq2 := rat_sq_nonneg (meanR r2 - c)
  have ht1 : 0 ≤ lenR r1 * ((meanR r1 - c) * (meanR r1 - c)) := by
    have hm := Rat.mul_le_mul_of_nonneg_left hsq1 (by grind : (0 : Rat) ≤ lenR r1)
    grind
  have ht2 : 0 ≤ lenR r2 * ((meanR r2 - c) * (meanR r2 - c)) := by
    have hm := Rat.mul_le_mul_of_nonneg_left hsq2 (by grind : (0 : Rat) ≤ lenR r2)
    grind
  by_cases hc1 : meanR r1 = c
  · have hc2 : meanR r2 - c ≠ 0 := by grind
    have hp2 : 0 < lenR r2 * ((meanR r2 - c) * (meanR r2 - c)) :=
      Rat.mul_pos hn2 (rat_sq_pos hc2)
    grind
  · have hc1' : meanR r1 - c ≠ 0 := by grind
    have hp1 : 0 < lenR r1 * ((meanR r1 - c) * (meanR r1 - c)) :=
      Rat.mul_pos hn1 (rat_sq_pos hc1')
    grind

/-- Theorem 42 (Exact Two-Replica Inter-Replica Squared SEM Identity):
    For two independent replicas with means `m1 ≠ m2`, the sample inter-replica `SEM²`
    (with `ddof = 1`, `n_rep = 2`) equals `(m1 - m2)² / 4 > 0`. -/
theorem two_replica_sem_sq_exact (m1 m2 : Rat) (hne : m1 ≠ m2) :
    let grand := (m1 + m2) / 2
    let varRep := (m1 - grand) * (m1 - grand) + (m2 - grand) * (m2 - grand)
    varRep / 2 = ((m1 - m2) * (m1 - m2)) / 4 ∧ 0 < varRep / 2 := by
  dsimp only
  have hid :
      (((m1 - (m1 + m2) / 2) * (m1 - (m1 + m2) / 2) +
        (m2 - (m1 + m2) / 2) * (m2 - (m1 + m2) / 2)) / 2) =
      ((m1 - m2) * (m1 - m2)) / 4 := by
    simp only [Rat.div_def]
    grind
  refine ⟨hid, ?_⟩
  rw [hid]
  exact rat_div_pos (rat_sq_pos (by grind)) (by grind)

/-- Theorem 43 (Naive Within-Replica Variance Strictly Underestimates Total Uncertainty):
    Whenever two non-empty MM-GBSA replicas have divergent means (`meanR r1 ≠ meanR r2`),
    the pooled sum of squares strictly exceeds within-replica sum of squares. -/
theorem pooled_ss_strictly_exceeds_within_when_divergent (r1 r2 : List Rat) (c : Rat)
    (h1 : r1 ≠ []) (h2 : r2 ≠ []) (hne : meanR r1 ≠ meanR r2) :
    withinSS [r1, r2] < ssAbout c ([r1, r2].flatten) := by
  have hall : allNonempty [r1, r2] := ⟨h1, h2, trivial⟩
  rw [law_of_total_variance_replicas c [r1, r2] hall]
  have hpos := between_ss_pos_when_replicas_diverge r1 r2 c h1 h2 hne
  grind

private theorem lenR_map (f : Rat → Rat) : ∀ xs : List Rat, lenR (xs.map f) = lenR xs
  | [] => by simp [lenR]
  | _ :: xs => by
    simp only [List.map_cons, lenR]
    rw [lenR_map f xs]

private theorem sumR_shift (delta : Rat) :
    ∀ xs : List Rat, sumR (xs.map (· + delta)) = sumR xs + lenR xs * delta
  | [] => by simp [sumR, lenR]; grind
  | x :: xs => by
    simp only [List.map_cons, sumR, lenR]
    have ih := sumR_shift delta xs
    grind

private theorem meanR_shift (delta : Rat) (xs : List Rat) (hne : xs ≠ []) :
    meanR (xs.map (· + delta)) = meanR xs + delta := by
  unfold meanR
  rw [lenR_map (· + delta) xs, sumR_shift delta xs]
  have hpos := lenR_pos hne
  have hcan := Rat.mul_inv_cancel (lenR xs) (by grind)
  rw [Rat.div_def, Rat.div_def]
  grind

private theorem ssAbout_shift (delta c : Rat) :
    ∀ xs : List Rat, ssAbout (c + delta) (xs.map (· + delta)) = ssAbout c xs
  | [] => by simp [ssAbout]
  | x :: xs => by
    simp only [List.map_cons, ssAbout]
    rw [ssAbout_shift delta c xs]
    have hd : (x + delta) - (c + delta) = x - c := by grind
    rw [hd]

/-- Theorem 44 (MM-GBSA Zero-Point Shift Invariance of Multi-Replica Decomposition):
    Adding a constant reference energy shift `delta` to every snapshot shifts every replica
    mean by `delta` and leaves `withinSS` and `betweenSS` identically invariant. -/
theorem mmgbsa_variance_decomp_shift_invariance (delta c : Rat) :
    ∀ reps : List (List Rat), allNonempty reps →
      withinSS (reps.map (fun r => r.map (· + delta))) = withinSS reps ∧
      betweenSS (c + delta) (reps.map (fun r => r.map (· + delta))) = betweenSS c reps
  | [], _ => by simp [withinSS, betweenSS]
  | r :: rs, ⟨hr, hrest⟩ => by
    simp only [List.map_cons, withinSS, betweenSS]
    obtain ⟨ihw, ihb⟩ := mmgbsa_variance_decomp_shift_invariance delta c rs hrest
    have hm := meanR_shift delta r hr
    have hl := lenR_map (· + delta) r
    rw [hm, hl, ssAbout_shift delta (meanR r) r, ihw, ihb]
    have hd : (meanR r + delta) - (c + delta) = meanR r - c := by grind
    rw [hd]
    exact ⟨rfl, rfl⟩

end DiscreteHelmholtzAndMR
