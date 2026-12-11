/-!
# DeconvolutionConfoundGuard — Formal Lean 4 Proofs of Guard G25 (Frontier F1)

Formalizes the exact algebraic laws governing bulk peripheral-blood transcriptomics
deconvolution vs leukocyte demargination (`code/blood_genomics/audit_f1_blood_deconvolution_N709.py`,
N = 711 human blood samples across 6 GEO cohorts) over the rationals `ℚ` with
**zero Mathlib dependencies** (Lean 4 core `Init` only, zero `sorry`):

1. `bulk_mixture_eq_baseline_plus_shift` — exact algebraic decomposition of bulk expression
   delta into intracellular transcription plus lineage-differential × fraction shift.
2. `zero_intracellular_false_positive` — under zero intracellular change (`deInt = 0`), a pure
   leukocyte shift (`dfM > 0`) on any lineage-enriched gene (`eM > eL`) strictly produces a
   false-positive bulk signal (`> 0`).
3. `masking_suppression_theorem` — proves mathematically why Frontier F1's `+2.30%` neutrophil
   shift in GSE174083 MASKED true intracellular `TLR2` downregulation (`Z: -3.92 -> -4.53`).
4. `uncentered_ols_recovers_intracellular` — subtracting `(eM - eL) * dfM` using UNCENTERED
   fraction shift recovers `deInt` identically for every `dfM`.
5. `centered_covariate_fails_to_remove_mean_shift` — proves the centered-covariate trap:
   regressing on mean-centered `(dfM - meanDf)` leaves `(eM - eL) * meanDf` inside the intercept,
   failing to cancel systematic leukocyte demargination.
6. `g25_planted_shift_exact_cancellation` — exact rational instantiation at Guard G25 parameters
   (`eM = 4`, `eL = 1`, `dfM = 3/20`, `deInt = 0`).

## Explicit Non-Goals (Honest Boundary Ledger)
- Proves exact linear mixture & regression cancellation algebra over `ℚ`; does NOT prove
  nonlinear saturation of microarray probes or single-cell sub-lineage heterogeneity.
-/

namespace DeconvolutionConfoundGuard

/-- Exact 2-lineage bulk blood expression delta under uniform intracellular shift `deInt`
    and cell-proportion shift `dfM` (lineage 1 baseline `eM`, lineage 2 baseline `eL`). -/
def bulkDelta (deInt eM eL dfM : Rat) : Rat :=
  deInt + (eM - eL) * dfM

/-- Uncentered cell-adjusted intercept estimate at slope `beta = eM - eL`. -/
def uncenteredAdjusted (dBulk beta dfM : Rat) : Rat :=
  dBulk - beta * dfM

/-- Centered-covariate intercept estimate: subtracting `beta * (dfM - meanDf)` leaves
    `beta * meanDf` absorbed inside the intercept. -/
def centeredAdjusted (dBulk beta dfM meanDf : Rat) : Rat :=
  dBulk - beta * (dfM - meanDf)

/-- Theorem 1: Exact algebraic decomposition of bulk expression change from pre/post
    two-lineage linear mixtures under shared intracellular shift `deInt`. -/
theorem bulk_mixture_eq_baseline_plus_shift (eM eL deInt fPre fPost : Rat) :
    ((eM + deInt) * fPost + (eL + deInt) * (1 - fPost))
      - (eM * fPre + eL * (1 - fPre))
      = bulkDelta deInt eM eL (fPost - fPre) := by
  unfold bulkDelta
  grind

/-- Theorem 2 (False-Positive Demargination Law): Under zero intracellular regulation
    (`deInt = 0`), a strictly positive cell-fraction shift (`dfM > 0`) on any lineage-enriched
    gene (`eL < eM`) strictly produces a spurious positive bulk signal (`bulkDelta > 0`). -/
theorem zero_intracellular_false_positive (eM eL dfM : Rat)
    (henrich : eL < eM) (hshift : 0 < dfM) :
    0 < bulkDelta 0 eM eL dfM := by
  unfold bulkDelta
  have hmul : 0 < (eM - eL) * dfM := Rat.mul_pos (by grind) hshift
  grind

/-- Theorem 3 (Masking Suppression Theorem — explains Frontier F1 TLR2 sharpening):
    If a gene is downregulated intracellularly (`deInt`), enriched in an expanding lineage
    (`eL < eN`), and that lineage expands (`0 < dfN`), raw bulk delta is strictly higher
    (less negative) than true intracellular `deInt`. -/
theorem masking_suppression_theorem (deInt eN eL dfN : Rat)
    (henrich : eL < eN) (hshift : 0 < dfN) :
    deInt < bulkDelta deInt eN eL dfN := by
  unfold bulkDelta
  have hmul : 0 < (eN - eL) * dfN := Rat.mul_pos (by grind) hshift
  grind

/-- Theorem 4 (Exact Uncentered Deconvolution Recovery):
    Subtracting `(eM - eL) * dfM` using UNCENTERED fraction shift recovers `deInt` identically. -/
theorem uncentered_ols_recovers_intracellular (deInt eM eL dfM : Rat) :
    uncenteredAdjusted (bulkDelta deInt eM eL dfM) (eM - eL) dfM = deInt := by
  unfold uncenteredAdjusted bulkDelta
  grind

/-- Theorem 5 (Centered-Covariate Trap):
    Regressing on mean-centered `(dfM - meanDf)` leaves `(eM - eL) * meanDf` inside
    the intercept, so under `deInt = 0` and systematic mean shift `meanDf > 0` (`eL < eM`),
    the centered intercept remains strictly false-positive (`> 0`). -/
theorem centered_covariate_fails_to_remove_mean_shift (eM eL dfM meanDf : Rat)
    (henrich : eL < eM) (hmean : 0 < meanDf) :
    0 < centeredAdjusted (bulkDelta 0 eM eL dfM) (eM - eL) dfM meanDf := by
  unfold centeredAdjusted bulkDelta
  have hmul : 0 < (eM - eL) * meanDf := Rat.mul_pos (by grind) hmean
  grind

/-- Theorem 6 (Concrete Guard G25 Planted +15% Monocyte Instantiation):
    At exact Guard G25 parameters (`eM = 4`, `eL = 1`, `dfM = 3/20`, `deInt = 0`):
      - Raw bulk shift = `9/20 > 0`,
      - Centered adjustment STILL = `9/20 > 0`,
      - Uncentered deconvolution adjustment = `0` identically. -/
theorem g25_planted_shift_exact_cancellation :
    bulkDelta 0 4 1 (3 / 20) = 9 / 20 ∧
    centeredAdjusted (bulkDelta 0 4 1 (3 / 20)) (4 - 1) (3 / 20) (3 / 20) = 9 / 20 ∧
    uncenteredAdjusted (bulkDelta 0 4 1 (3 / 20)) (4 - 1) (3 / 20) = 0 := by
  unfold bulkDelta centeredAdjusted uncenteredAdjusted
  grind

end DeconvolutionConfoundGuard
