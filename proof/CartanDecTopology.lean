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

end CartanDecTopology
