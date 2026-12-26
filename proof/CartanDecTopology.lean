/-!
# CartanDecTopology — Discrete Exterior Calculus (U(1) Gauge & Stokes Conservation) & BioSemi64 Bijection

Formalizes the exact discrete differential-geometric invariants of our scalp EEG
`Cartan-DEC` traveling-wave engine (`code/eeg_topology/cartan_dec_eeg_engine.py`,
Guards `G17` & `G21`) with **zero Mathlib dependencies** (Lean 4 core `Init` only):

1. `edgeForm_antisymm`          — discrete 1-form antisymmetry: `ω(j, i) = -ω(i, j)`.
2. `edgeForm_gauge_invariant`   — global U(1) reference-gauge invariance: shifting `φ ↦ φ + θ₀`
                                  leaves every edge 1-form `ω_ij` identically unchanged.
3. `curv2Form_gauge_invariant`  — global U(1) gauge invariance of triangle curvature 2-form `Ω_f`.
4. `curv2Form_orientation_flip` — orientation reversal `(i, j, k) ↦ (i, k, j)` negates `Ω_f`.
5. `stokes_adjacent_triangles`  — discrete Stokes' theorem (`d² = 0`): summing `Ω` over two
                                  adjacent counter-clockwise triangles cancels the shared
                                  interior edge identically, leaving boundary circulation.
6. `wrapInt_small`              — principal-branch identity on `-M < d ≤ M`.
7. `small_step_zero_vorticity`  — planar/small-step phase fields (`-M < φ_j - φ_i ≤ M`) have
                                  identically zero wrapped winding number `Ω_f = 0`.
8. `wrapInt_gauge_invariant`    — exact global U(1) gauge invariance of wrapped edge 1-form.
9. `wrapped_holonomy_quantized` — **Lattice U(1) Topological Charge Quantization**: for ANY
                                  arbitrary discrete phase field `(φ_i, φ_j, φ_k)`, the wrapped
                                  triangle holonomy `Ω_f` is quantized exclusively to
                                  `{-2M, 0, +2M}` (vortex charge `q ∈ {-1, 0, +1}`).
10. `biosemi64_bijection`       — exact 64-to-64 bijection proof of the BioSemi `A1..B32 → 10-20`
                                  electrode montage (64 distinct inputs, 64 distinct outputs,
                                  exact landmarks `A1 = Fp1`, `B16 = Cz`, `A31 = Pz`).

## Explicit Non-Goals (Honest Boundary Ledger)
- Does NOT prove empirical absence of meditation EEG effects (`0/49` FDR is an empirical
  finding on OpenNeuro `ds003969` & `ds001787`, not a mathematical theorem).
- Does NOT prove floating-point Hilbert transform numerical accuracy in SciPy.
- Does NOT formalize Lie-group `SO(3)` Baker–Campbell–Hausdorff convergence for protein frames.

Checked with Lean 4 (`0 sorry`, standard axioms only).
-/

namespace CartanDecTopology

/-! ## Part 1: Unwrapped Discrete 1-Forms, Gauge Invariance & Discrete Stokes' Theorem -/

/-- Unwrapped discrete U(1) connection 1-form on directed edge `(i, j)`. -/
def edgeForm (phi : Nat → Rat) (i j : Nat) : Rat :=
  phi j - phi i

/-- Discrete curvature 2-form on oriented triangle `(i, j, k)` from arbitrary edge 1-form `ω`. -/
def triSum (omega : Nat → Nat → Rat) (i j k : Nat) : Rat :=
  omega i j + omega j k + omega k i

/-- Theorem 1: Edge connection 1-form is strictly antisymmetric. -/
theorem edgeForm_antisymm (phi : Nat → Rat) (i j : Nat) :
    edgeForm phi j i = -edgeForm phi i j := by
  unfold edgeForm
  grind

/-- Theorem 2: Shifting every channel by any global reference phase `θ₀` leaves `ω_ij` invariant. -/
theorem edgeForm_gauge_invariant (phi : Nat → Rat) (theta0 : Rat) (i j : Nat) :
    edgeForm (fun v => phi v + theta0) i j = edgeForm phi i j := by
  unfold edgeForm
  grind

/-- Theorem 3: Triangle curvature 2-form is identically invariant under global U(1) gauge shift. -/
theorem curv2Form_gauge_invariant (phi : Nat → Rat) (theta0 : Rat) (i j k : Nat) :
    triSum (edgeForm (fun v => phi v + theta0)) i j k = triSum (edgeForm phi) i j k := by
  unfold triSum edgeForm
  grind

/-- Theorem 4: Reversing triangle orientation `(i, j, k) ↦ (i, k, j)` negates any antisymmetric 2-form. -/
theorem curv2Form_orientation_flip (omega : Nat → Nat → Rat)
    (hanti : ∀ u v, omega v u = -omega u v) (i j k : Nat) :
    triSum omega i k j = -triSum omega i j k := by
  unfold triSum
  have h1 := hanti i k
  have h2 := hanti k j
  have h3 := hanti j i
  grind

/-- Theorem 5 (Discrete Stokes / Simplicial Conservation, `d² = 0`):
Summing any antisymmetric 1-form over two adjacent counter-clockwise triangles `(a, b, c)`
and `(a, c, d)` cancels the shared interior edge `(a, c)` identically, yielding the
4-edge exterior boundary circulation `(a → b → c → d → a)`. -/
theorem stokes_adjacent_triangles (omega : Nat → Nat → Rat)
    (hanti : ∀ u v, omega v u = -omega u v) (a b c d : Nat) :
    triSum omega a b c + triSum omega a c d =
      omega a b + omega b c + omega c d + omega d a := by
  unfold triSum
  have hca := hanti a c
  grind

/-! ## Part 2: Wrapped Principal-Branch Winding Number (Exact Integer Period `2M`) -/

/-- Exact integer-scaled wrapped angle in `(-M, M]` for period `2M` (representing `(-π, π]`). -/
def wrapInt (M d : Int) : Int :=
  let r := (d + M - 1) % (2 * M)
  r - M + 1

/-- Theorem 6: On any small-step phase difference `-M < d ≤ M`, `wrapInt M d = d` identically. -/
theorem wrapInt_small (M d : Int) (hlo : -M < d) (hhi : d ≤ M) :
    wrapInt M d = d := by
  unfold wrapInt
  dsimp only
  have h1 : 0 ≤ d + M - 1 := by omega
  have h2 : d + M - 1 < 2 * M := by omega
  rw [Int.emod_eq_of_lt h1 h2]
  omega

/-- Theorem 7 (Planar / Coherent Wave Zero-Vorticity Law):
If all three edge phase steps of triangle `(i, j, k)` satisfy `-M < φ_v - φ_u ≤ M` (no branch wrap),
then the discrete wrapped holonomy `wrap(φ_j - φ_i) + wrap(φ_k - φ_j) + wrap(φ_i - φ_k) = 0`
identically (exact zero topological vortex density). -/
theorem small_step_zero_vorticity (M pi pj pk : Int)
    (h1lo : -M < pj - pi) (h1hi : pj - pi ≤ M)
    (h2lo : -M < pk - pj) (h2hi : pk - pj ≤ M)
    (h3lo : -M < pi - pk) (h3hi : pi - pk ≤ M) :
    wrapInt M (pj - pi) + wrapInt M (pk - pj) + wrapInt M (pi - pk) = 0 := by
  rw [wrapInt_small M (pj - pi) h1lo h1hi]
  rw [wrapInt_small M (pk - pj) h2lo h2hi]
  rw [wrapInt_small M (pi - pk) h3lo h3hi]
  omega

/-- Theorem 8 (Exact Gauge Invariance of Wrapped Edge Connection):
Global phase shift `φ ↦ φ + c` leaves `wrapInt M ((φ_j + c) - (φ_i + c))` identical. -/
theorem wrapInt_gauge_invariant (M pi pj c : Int) :
    wrapInt M ((pj + c) - (pi + c)) = wrapInt M (pj - pi) := by
  have h : (pj + c) - (pi + c) = pj - pi := by omega
  rw [h]

/-- Theorem 9 (Lattice U(1) Topological Charge Quantization):
For ANY arbitrary integer phase field `(φ_i, φ_j, φ_k)` and half-period `M > 0`,
the wrapped discrete triangle holonomy `Ω_f = wrap(φ_j - φ_i) + wrap(φ_k - φ_j) + wrap(φ_i - φ_k)`
is strictly quantized to topological charge `q ∈ {-1, 0, +1}`, i.e. `Ω_f ∈ {-2M, 0, +2M}`. -/
theorem wrapped_holonomy_quantized (M pi pj pk : Int) (hM : 0 < M) :
    let omega := wrapInt M (pj - pi) + wrapInt M (pk - pj) + wrapInt M (pi - pk)
    omega = -(2 * M) ∨ omega = 0 ∨ omega = 2 * M := by
  unfold wrapInt
  dsimp only
  have h2M : 0 < 2 * M := by omega
  have r1_lo : 0 ≤ (pj - pi + M - 1) % (2 * M) := Int.emod_nonneg _ (by omega)
  have r1_hi : (pj - pi + M - 1) % (2 * M) < 2 * M := Int.emod_lt_of_pos _ h2M
  have r2_lo : 0 ≤ (pk - pj + M - 1) % (2 * M) := Int.emod_nonneg _ (by omega)
  have r2_hi : (pk - pj + M - 1) % (2 * M) < 2 * M := Int.emod_lt_of_pos _ h2M
  have r3_lo : 0 ≤ (pi - pk + M - 1) % (2 * M) := Int.emod_nonneg _ (by omega)
  have r3_hi : (pi - pk + M - 1) % (2 * M) < 2 * M := Int.emod_lt_of_pos _ h2M
  have d1 := Int.mul_ediv_add_emod (pj - pi + M - 1) (2 * M)
  have d2 := Int.mul_ediv_add_emod (pk - pj + M - 1) (2 * M)
  have d3 := Int.mul_ediv_add_emod (pi - pk + M - 1) (2 * M)
  let Q : Int :=
    (pj - pi + M - 1) / (2 * M) + (pk - pj + M - 1) / (2 * M) + (pi - pk + M - 1) / (2 * M)
  -- Summing the three Euclidean division identities yields:
  -- omega = (r1 - M + 1) + (r2 - M + 1) + (r3 - M + 1) = -(2 * M) * Q
  have hsum :
      ((pj - pi + M - 1) % (2 * M) - M + 1) +
      ((pk - pj + M - 1) % (2 * M) - M + 1) +
      ((pi - pk + M - 1) % (2 * M) - M + 1) = -(2 * M) * Q := by
    dsimp only [Q]
    grind
  have hbound_lo : -(3 * M) < -(2 * M) * Q := by omega
  have hbound_hi : -(2 * M) * Q ≤ 3 * M := by omega
  have hQ_ge : -1 ≤ Q := by
    rcases Int.le_total (-1) Q with h | h
    · exact h
    · have hcase : Q = -1 ∨ Q ≤ -2 := by omega
      rcases hcase with hEq | hle
      · omega
      · have hnn : 0 ≤ (-(Q + 2)) * (2 * M) := Int.mul_nonneg (by omega) (by omega)
        have hmul : 4 * M ≤ -(2 * M) * Q := by grind
        omega
  have hQ_le : Q ≤ 1 := by
    rcases Int.le_total Q 1 with h | h
    · exact h
    · have hcase : Q = 1 ∨ 2 ≤ Q := by omega
      rcases hcase with hEq | hge
      · omega
      · have hnn : 0 ≤ (Q - 2) * (2 * M) := Int.mul_nonneg (by omega) (by omega)
        have hmul : -(2 * M) * Q ≤ -(4 * M) := by grind
        omega
  have hQ_cases : Q = -1 ∨ Q = 0 ∨ Q = 1 := by omega
  rcases hQ_cases with h | h | h
  · right; right; rw [hsum, h]; grind
  · right; left; rw [hsum, h]; grind
  · left; rw [hsum, h]; grind

/-! ## Part 3: Guard G17 — Kernel-Verified 64-Channel BioSemi ABC → 10-20 Bijection -/

/-- Exact BioSemi 64-channel ABC to 10-20 electrode lookup table used in `cartan_dec_eeg_engine.py`. -/
def biosemi64Table : List (String × String) :=
  [ ("A1", "Fp1"), ("A2", "AF7"), ("A3", "AF3"), ("A4", "F1"),  ("A5", "F3"),  ("A6", "F5"),  ("A7", "F7"),  ("A8", "FT7"),
    ("A9", "FC5"), ("A10", "FC3"),("A11", "FC1"),("A12", "C1"), ("A13", "C3"), ("A14", "C5"), ("A15", "T7"), ("A16", "TP7"),
    ("A17", "CP5"),("A18", "CP3"),("A19", "CP1"),("A20", "P1"), ("A21", "P3"), ("A22", "P5"), ("A23", "P7"), ("A24", "P9"),
    ("A25", "PO7"),("A26", "PO3"),("A27", "O1"), ("A28", "Iz"), ("A29", "Oz"), ("A30", "POz"),("A31", "Pz"), ("A32", "CPz"),
    ("B1", "Fpz"), ("B2", "Fp2"), ("B3", "AF8"), ("B4", "AF4"), ("B5", "AFz"), ("B6", "Fz"),  ("B7", "F2"),  ("B8", "F4"),
    ("B9", "F6"),  ("B10", "F8"), ("B11", "FT8"),("B12", "FC6"),("B13", "FC4"),("B14", "FC2"),("B15", "FCz"),("B16", "Cz"),
    ("B17", "C2"), ("B18", "C4"), ("B19", "C6"), ("B20", "T8"), ("B21", "TP8"),("B22", "CP6"),("B23", "CP4"),("B24", "CP2"),
    ("B25", "P2"), ("B26", "P4"), ("B27", "P6"), ("B28", "P8"), ("B29", "P10"),("B30", "PO8"),("B31", "PO4"),("B32", "O2") ]

/-- Decidable duplicate-free checker for string lists. -/
def noDupStrings : List String → Bool
  | [] => true
  | x :: xs => !(xs.contains x) && noDupStrings xs

/-- Theorem 10: BioSemi64 table has exact cardinality 64, unique ABC keys, unique 10-20 values,
and exact published landmarks (`A1=Fp1`, `B16=Cz`, `A31=Pz`). -/
theorem biosemi64_bijection :
    biosemi64Table.length = 64 ∧
    noDupStrings (biosemi64Table.map Prod.fst) = true ∧
    noDupStrings (biosemi64Table.map Prod.snd) = true ∧
    biosemi64Table.lookup "A1" = some "Fp1" ∧
    biosemi64Table.lookup "B16" = some "Cz" ∧
    biosemi64Table.lookup "A31" = some "Pz" := by
  decide


/-! ## Part 4: Fence 7 — Genuine Wrapped-1-Form Gauge Invariance and the Branch-Cut Boundary -/

/-- Theorem 11 (honest label for Theorem 3): the unwrapped curvature of an exact 1-form is
identically zero, so its gauge invariance carries no information. The wrapped statements
below are the ones with content. -/
theorem unwrapped_curvature_identically_zero (phi : Nat → Rat) (i j k : Nat) :
    triSum (edgeForm phi) i j k = 0 := by
  unfold triSum edgeForm
  grind

private theorem mul_window_zero (m k : Int) (hlo : -m < m * k) (hhi : m * k < m) : k = 0 := by
  have hcase : k ≤ -1 ∨ k = 0 ∨ 1 ≤ k := by omega
  rcases hcase with h | h | h
  · have hnn : 0 ≤ (-(k + 1)) * m := Int.mul_nonneg (by omega) (by omega)
    have hmul : m * k ≤ -m := by grind
    omega
  · exact h
  · have hnn : 0 ≤ (k - 1) * m := Int.mul_nonneg (by omega) (by omega)
    have hmul : m ≤ m * k := by grind
    omega

/-- Winding quotient of the principal branch. -/
def wrapQuot (M d : Int) : Int :=
  (d + M - 1) / (2 * M)

/-- Theorem 12: every phase step is its principal value plus whole periods. -/
theorem wrapInt_decomp (M d : Int) :
    d = wrapInt M d + 2 * M * wrapQuot M d := by
  unfold wrapInt wrapQuot
  dsimp only
  have e := Int.mul_ediv_add_emod (d + M - 1) (2 * M)
  first | omega | grind

/-- Theorem 13: the principal value lies in `(-M, M]`. -/
theorem wrapInt_range (M d : Int) (hM : 0 < M) :
    -M < wrapInt M d ∧ wrapInt M d ≤ M := by
  unfold wrapInt
  dsimp only
  have h2M : 0 < 2 * M := by omega
  have hlo : 0 ≤ (d + M - 1) % (2 * M) := Int.emod_nonneg _ (by omega)
  have hhi : (d + M - 1) % (2 * M) < 2 * M := Int.emod_lt_of_pos _ h2M
  constructor <;> omega

/-- Theorem 14 (uniqueness of the principal branch): a value in `(-M, M]` congruent to `d`
modulo the period is `wrapInt M d`. -/
theorem wrapInt_unique (M d w q : Int) (hM : 0 < M)
    (hlo : -M < w) (hhi : w ≤ M) (hcong : d = w + 2 * M * q) :
    wrapInt M d = w := by
  obtain ⟨hrlo, hrhi⟩ := wrapInt_range M d hM
  have hd := wrapInt_decomp M d
  have hk : 2 * M * (q - wrapQuot M d) = wrapInt M d - w := by grind
  have hzero : q - wrapQuot M d = 0 :=
    mul_window_zero (2 * M) (q - wrapQuot M d) (by omega) (by omega)
  have hq : wrapQuot M d = q := by omega
  rw [hq] at hd
  omega

/-- Theorem 15: adding whole periods does not change the principal value. -/
theorem wrapInt_periodic (M d n : Int) (hM : 0 < M) :
    wrapInt M (d + 2 * M * n) = wrapInt M d := by
  obtain ⟨hlo, hhi⟩ := wrapInt_range M d hM
  have hd := wrapInt_decomp M d
  exact wrapInt_unique M (d + 2 * M * n) (wrapInt M d) (wrapQuot M d + n) hM hlo hhi (by grind)

/-- Theorem 16: wrapping is idempotent. -/
theorem wrapInt_idem (M d : Int) (hM : 0 < M) :
    wrapInt M (wrapInt M d) = wrapInt M d := by
  obtain ⟨hlo, hhi⟩ := wrapInt_range M d hM
  exact wrapInt_small M (wrapInt M d) hlo hhi

/-- Theorem 17 (large gauge invariance): shifting each vertex by its own whole number of
periods leaves the wrapped edge form unchanged. -/
theorem wrapInt_large_gauge_invariant (M pi pj ni nj : Int) (hM : 0 < M) :
    wrapInt M ((pj + 2 * M * nj) - (pi + 2 * M * ni)) = wrapInt M (pj - pi) := by
  have h : (pj + 2 * M * nj) - (pi + 2 * M * ni) = (pj - pi) + 2 * M * (nj - ni) := by grind
  rw [h]
  exact wrapInt_periodic M (pj - pi) (nj - ni) hM

/-- Theorem 18 (genuine wrapped gauge invariance): phases are stored wrapped, so a global
shift `c` re-wraps every vertex differently. The wrapped edge form is still unchanged. -/
theorem wrapInt_rewrapped_gauge_invariant (M pi pj c : Int) (hM : 0 < M) :
    wrapInt M (wrapInt M (pj + c) - wrapInt M (pi + c)) = wrapInt M (pj - pi) := by
  have hj := wrapInt_decomp M (pj + c)
  have hi := wrapInt_decomp M (pi + c)
  have h : wrapInt M (pj + c) - wrapInt M (pi + c) =
      (pj - pi) + 2 * M * (wrapQuot M (pi + c) - wrapQuot M (pj + c)) := by grind
  rw [h]
  exact wrapInt_periodic M (pj - pi) (wrapQuot M (pi + c) - wrapQuot M (pj + c)) hM

/-- Wrapped triangle holonomy. -/
def wrappedCurv (M pi pj pk : Int) : Int :=
  wrapInt M (pj - pi) + wrapInt M (pk - pj) + wrapInt M (pi - pk)

/-- Theorem 19: the wrapped holonomy is invariant under a global shift of re-wrapped phases. -/
theorem wrappedCurv_rewrapped_gauge_invariant (M pi pj pk c : Int) (hM : 0 < M) :
    wrappedCurv M (wrapInt M (pi + c)) (wrapInt M (pj + c)) (wrapInt M (pk + c)) =
      wrappedCurv M pi pj pk := by
  unfold wrappedCurv
  rw [wrapInt_rewrapped_gauge_invariant M pi pj c hM,
      wrapInt_rewrapped_gauge_invariant M pj pk c hM,
      wrapInt_rewrapped_gauge_invariant M pk pi c hM]

/-- Theorem 20: off the branch cut the wrapped form is antisymmetric. -/
theorem wrapInt_neg_off_cut (M d : Int) (hM : 0 < M) (hoff : wrapInt M d ≠ M) :
    wrapInt M (-d) = -wrapInt M d := by
  obtain ⟨hlo, hhi⟩ := wrapInt_range M d hM
  have hd := wrapInt_decomp M d
  exact wrapInt_unique M (-d) (-wrapInt M d) (-wrapQuot M d) hM (by omega) (by omega) (by grind)

/-- Theorem 21: on the branch cut (step equal to half a period) both directions wrap to `+M`. -/
theorem wrapInt_neg_on_cut (M d : Int) (hM : 0 < M) (hcut : wrapInt M d = M) :
    wrapInt M (-d) = M := by
  have hd := wrapInt_decomp M d
  rw [hcut] at hd
  exact wrapInt_unique M (-d) M (-wrapQuot M d - 1) hM (by omega) (Int.le_refl M) (by grind)

/-- Theorem 22 (exact antisymmetry boundary): antisymmetry holds if and only if the step is
off the cut. -/
theorem wrapInt_antisymm_iff_off_cut (M d : Int) (hM : 0 < M) :
    wrapInt M (-d) = -wrapInt M d ↔ wrapInt M d ≠ M := by
  constructor
  · intro h hcut
    have hneg := wrapInt_neg_on_cut M d hM hcut
    omega
  · exact wrapInt_neg_off_cut M d hM

/-- Theorem 23: at step `M` the form is symmetric, not antisymmetric. -/
theorem wrapInt_symmetric_at_cut (M : Int) (hM : 0 < M) :
    wrapInt M M = M ∧ wrapInt M (-M) = M ∧ wrapInt M (-M) ≠ -wrapInt M M := by
  have h1 : wrapInt M M = M := wrapInt_small M M (by omega) (Int.le_refl M)
  have h2 : wrapInt M (-M) = M := wrapInt_neg_on_cut M M hM h1
  refine ⟨h1, h2, ?_⟩
  rw [h1, h2]
  omega

/-- Theorem 24: with all three edges off the cut, reversing orientation negates the holonomy. -/
theorem wrappedCurv_orientation_flip_off_cut (M pi pj pk : Int) (hM : 0 < M)
    (h1 : wrapInt M (pj - pi) ≠ M) (h2 : wrapInt M (pk - pj) ≠ M)
    (h3 : wrapInt M (pi - pk) ≠ M) :
    wrappedCurv M pi pk pj = -wrappedCurv M pi pj pk := by
  have e1 := wrapInt_neg_off_cut M (pj - pi) hM h1
  have e2 := wrapInt_neg_off_cut M (pk - pj) hM h2
  have e3 := wrapInt_neg_off_cut M (pi - pk) hM h3
  have r1 : -(pj - pi) = pi - pj := by omega
  have r2 : -(pk - pj) = pj - pk := by omega
  have r3 : -(pi - pk) = pk - pi := by omega
  rw [r1] at e1
  rw [r2] at e2
  rw [r3] at e3
  unfold wrappedCurv
  omega

/-- Theorem 25 (counterexample on the cut, period 4): both orientations give `+4`. -/
theorem branch_cut_breaks_orientation_flip :
    wrappedCurv 2 0 2 4 = 4 ∧ wrappedCurv 2 0 4 2 = 4 := by
  first | decide | simp [wrappedCurv, wrapInt]

/-- Theorem 26 (genuine vortex off the cut, period 6): charge `+1` flips to `-1`. -/
theorem offcut_vortex_flips_sign :
    wrappedCurv 3 0 2 4 = 6 ∧ wrappedCurv 3 0 4 2 = -6 := by
  first | decide | simp [wrappedCurv, wrapInt]

/-- Theorem 27 (Stokes fails on the cut): square with phases `0, 1, 2, 1` (period 4) split
along the diagonal. The two triangles sum to one vortex while the boundary circulation is 0. -/
theorem unoriented_wrap_breaks_stokes_on_cut :
    wrappedCurv 2 0 1 2 + wrappedCurv 2 0 2 1 = 4 ∧
    wrapInt 2 (1 - 0) + wrapInt 2 (2 - 1) + wrapInt 2 (1 - 2) + wrapInt 2 (0 - 1) = 0 := by
  first | decide | simp [wrappedCurv, wrapInt]

/-- The engine's float convention `(d + pi) % (2 pi) - pi`, range `[-M, M)`. -/
def wrapPy (M d : Int) : Int :=
  (d + M) % (2 * M) - M

/-- Theorem 28: the engine's convention is the mirror image of `wrapInt`. -/
theorem wrapPy_eq_neg_wrapInt_neg (M d : Int) (hM : 0 < M) :
    wrapPy M d = -wrapInt M (-d) := by
  have h2M : 0 < 2 * M := by omega
  have hlo : 0 ≤ (d + M) % (2 * M) := Int.emod_nonneg _ (by omega)
  have hhi : (d + M) % (2 * M) < 2 * M := Int.emod_lt_of_pos _ h2M
  have e := Int.mul_ediv_add_emod (d + M) (2 * M)
  have hu : wrapInt M (-d) = -((d + M) % (2 * M) - M) :=
    wrapInt_unique M (-d) (-((d + M) % (2 * M) - M)) (-((d + M) / (2 * M))) hM
      (by omega) (by omega) (by grind)
  unfold wrapPy
  omega

/-- Theorem 29: the engine's convention is symmetric on the cut too (both give `-M`). -/
theorem wrapPy_symmetric_at_cut (M : Int) (hM : 0 < M) :
    wrapPy M M = -M ∧ wrapPy M (-M) = -M := by
  obtain ⟨h1, h2, _⟩ := wrapInt_symmetric_at_cut M hM
  have hnn : -(-M) = M := by omega
  constructor
  · rw [wrapPy_eq_neg_wrapInt_neg M M hM, h2]
  · rw [wrapPy_eq_neg_wrapInt_neg M (-M) hM, hnn, h1]

/-- Oriented wrap: on the cut the sign follows vertex order, `+M` from lower to higher index. -/
def wrapOriented (M : Int) (i j : Nat) (d : Int) : Int :=
  if wrapInt M d = M then (if i < j then M else -M) else wrapInt M d

/-- Theorem 30: the oriented wrap is antisymmetric everywhere, cut included. -/
theorem wrapOriented_antisymm (M : Int) (i j : Nat) (d : Int) (hM : 0 < M) (hij : i ≠ j) :
    wrapOriented M j i (-d) = -wrapOriented M i j d := by
  obtain ⟨hlo, _⟩ := wrapInt_range M d hM
  unfold wrapOriented
  by_cases hcut : wrapInt M d = M
  · have hneg := wrapInt_neg_on_cut M d hM hcut
    rw [ite_eq_left hneg, ite_eq_left hcut]
    by_cases hlt : i < j
    · have hnot : ¬ (j < i) := by omega
      rw [ite_eq_right hnot, ite_eq_left hlt]
    · have hji : j < i := by omega
      rw [ite_eq_left hji, ite_eq_right hlt] <;> omega
  · have hneg := wrapInt_neg_off_cut M d hM hcut
    have hoff : ¬ (wrapInt M (-d) = M) := by omega
    rw [ite_eq_right hoff, ite_eq_right hcut]
    exact hneg

/-- Theorem 31 (wrapped Stokes): with the oriented wrap the shared edge `(a, c)` cancels for
every phase field, cut included. -/
theorem wrapped_stokes_adjacent_triangles (M : Int) (phi : Nat → Int) (a b c d : Nat)
    (hM : 0 < M) (hac : a ≠ c) :
    (wrapOriented M a b (phi b - phi a) + wrapOriented M b c (phi c - phi b)
        + wrapOriented M c a (phi a - phi c))
      + (wrapOriented M a c (phi c - phi a) + wrapOriented M c d (phi d - phi c)
        + wrapOriented M d a (phi a - phi d))
      = wrapOriented M a b (phi b - phi a) + wrapOriented M b c (phi c - phi b)
        + wrapOriented M c d (phi d - phi c) + wrapOriented M d a (phi a - phi d) := by
  have h := wrapOriented_antisymm M a c (phi c - phi a) hM hac
  have r : -(phi c - phi a) = phi a - phi c := by omega
  rw [r] at h
  omega

theorem noDupStrings_sound : ∀ (l : List String), noDupStrings l = true → l.Nodup
  | [], _ => List.nodup_nil
  | x :: xs, h => by
    simp [noDupStrings] at h
    exact List.nodup_cons.mpr ⟨h.1, noDupStrings_sound xs h.2⟩

end CartanDecTopology
