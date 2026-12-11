# Lean 4 Formal Verification (`proof/`)

> **50 kernel-checked theorems · 7 standalone modules · Lean `4.36.0-rc2` core `Init` only (0 Mathlib dependencies) · 0 `sorry` · 0 `sorryAx` · verified on every push in GitHub Actions CI.**

## Why Lean 4 here — and where the boundary stops

Machine-checked proofs belong on the **exact mathematical, topological, conservation-law, and bias-cancellation invariants** that our code and scientific claims rely on. Empirical biology, EEG recordings, human blood microarrays, and randomized trials are **empirical data**, not mathematical theorems — and we keep that boundary explicit so formal verification clarifies truth rather than creating false certainty.

## Verified Modules

| Module | Theorems | What Is Kernel-Proved | Guards / Papers |
|---|---|---|---|
| [CartanDecTopology.lean](CartanDecTopology.lean) | **10** | Discrete 1-form antisymmetry (`ω_ji = -ω_ij`), global $U(1)$ reference-gauge invariance of edge 1-forms and triangle curvature 2-forms, orientation-flip sign reversal, **Discrete Stokes' Theorem (`d² = 0`)** across adjacent triangles, planar small-step zero-vorticity law, **Lattice $U(1)$ Topological Charge Quantization** (`Ω_f ∈ {-2M, 0, +2M}`, i.e. vortex charge `q ∈ {-1, 0, +1}` for ANY discrete phase field), and exact **64-to-64 BioSemi ABC → 10-20 bijection** (unique keys, unique values, exact landmarks `A1=Fp1`, `B16=Cz`, `A31=Pz`). | G17, G21 · Paper 2 |
| [BiophysicsDeadspace.lean](BiophysicsDeadspace.lean) | **7** | Anatomical dead-space cutoff (`V_T ≤ V_D ⇒ V_A = 0`), strict positivity and monotonicity of alveolar ventilation above `V_D`, **exact strict anti-monotonicity of steady-state $PaCO_2 = K / V_A$** (formalizing the 0% monotonicity-violation law), **closed-form `iff` safety floor** (`PaCO₂ ≥ P_min ↔ V_T ≤ V_D + K / (60 f P_min)`), **cadence-shrinking safe tidal-volume law** (proving why Slow → Medium → Fast SKY requires shallower `V_T`), and concrete fast-Kriya safety separation at the exact `simulate_sky_dynamics.py` constants (`f = 0.95 Hz`, `V_D = 0.15 L`, `K = 863/4`): shallow SKY (`0.255 L`) strictly stays above `24 mmHg` while deeper fast breathing (`0.36 L` & `0.58 L`) strictly breaches below `24 mmHg`. | G14 · Paper 2 |
| [HighAltitudeGasExchange.lean](HighAltitudeGasExchange.lean) | **7** | Coupled Alveolar Gas Equation (`PAO₂ = FiO₂(P_B - P_H2O) - PaCO₂/RQ`): opposing strict monotonicity (`∂PAO₂/∂V_T > 0`), barometric altitude penalty, exact closed-form hypoxia floor `V_min(P_B)`, **exact two-sided safe acclimatization corridor** (`[V_min(P_B), V_max]`), altitude narrowing of corridor width, **Exact Unacclimatized Collapse Ceiling** (`PIO₂ < P_O2_min + P_CO2_min / RQ ⇒ ∅`, ~4,566 m), and concrete Leh Ladakh (`3,500 m`) vs Everest Base Camp (`5,364 m`) theorem proving sea-level `0.255 L` drops below `PAO₂ = 50 mmHg` at Leh while `+30 mL` (`0.285 L`) sits strictly inside both safety bounds. | G14, G23 · Paper 2 |
| [MetaAndConfoundGuards.lean](MetaAndConfoundGuards.lean) | **8** | **Guard G1**: equal non-globin counts under higher globin burden strictly produce false naive CPM downregulation, and pre-normalization globin subtraction restores exact null identity; **Guard G20**: same-protein decoy-box subtraction (`ΔΔG = ΔG_pocket - ΔG_decoy`) cancels additive per-heavy-atom stickiness identically, and Ligand Efficiency (`LE = -ΔG / N_heavy`) is identically size-invariant under linear heavy-atom inflation; **Zo-1 Eq. 11** (`arXiv:2612.04139`): exact identity transport (`μ_B = μ_A`) and exact groupoid transitivity (`A → B → C = A → C`); **Guard G16**: Simonsohn P-curve `pp(p) = p / α` strict monotonicity and exact half-curve boundary (`p < α/2 ↔ pp(p) < 1/2`). | G1, G16, G20 · Papers 1 & 3 |
| [DeconvolutionConfoundGuard.lean](DeconvolutionConfoundGuard.lean) | **6** | **Guard G25 (Frontier F1)**: exact algebraic decomposition of bulk blood expression delta (`Δy = Δe_int + (e_M - e_L) Δf_M`), false-positive demargination theorem under zero intracellular change, **Masking Suppression Theorem** (proving why GSE174083's `+2.30%` neutrophil rise masked true intracellular `TLR2` suppression `Z: -3.92 → -4.53`), exact uncentered OLS recovery of `Δe_int`, **Centered-Covariate Trap** (proving centered `Δf - mean(Δf)` leaves systematic shifts in the intercept), and concrete Guard `G25` `+15%` monocyte shift cancellation. | G25 · Frontier F1 |
| [NeuralFieldVortexCoupling.lean](NeuralFieldVortexCoupling.lean) | **6** | **Guard G27 (Frontier F4)**: strict positivity of the baroreflex Mayer-wave resonance denominator, **Peak Selectivity Theorem** (proving exact resonance `r = 1` strictly beats both DC `r = 0` and fast breathing `r ≥ 2` whenever `Q > 1`), exact `iff` strict monotonicity of effective cortical Kuramoto coupling `K_eff = K_0(1 + β A)` and synchronization-to-noise ratio `K_eff / D`, dominance over uncoupled null, and concrete Frontier F4 cadence ordering (`Fast 0.95 Hz < Rest 0.25 Hz < Nadi Shodhan 0.08 Hz < Resonant Slow 0.10 Hz`). | G27 · Frontier F4 |
| [MendelianRandomizationGuards.lean](MendelianRandomizationGuards.lean) | **6** | **Guard G28 (Frontier F5)**: exact unbiasedness of the Wald ratio (`β_MR = β_Y / β_X = θ`) under zero horizontal pleiotropy, exact closed-form pleiotropy bias (`β_MR - θ = γ / β_X`), exact `iff` characterization of the Stock–Yogo weak-instrument gate (`F = (β_X / σ_X)² ≥ 10 ↔ β_X² ≥ 10 σ_X²`), exact unbiasedness of inverse-variance-weighted (IVW) two-instrument MR, strict monotonicity of the Steiger variance-explained ratio `R² = z² / (z² + n)` in `z²` (justifying causal-direction filtering), and concrete Guard G28 separation between strong (`F = 100`) and weak (`F = 4`) cis-eQTL instruments. | G28 · Frontier F5 |

## Explicit Non-Goals (Honest Boundary Ledger)

The Lean 4 kernel proves the mathematical machinery above — it does **not** and **cannot** prove empirical statements about human physiology or clinical outcomes:

1. **Human blood genomics (`N = 709`, `XAF1/ISG15/IFITM3` FDR < 0.05, Zo-1 `r = +0.728`)**: empirical microarray/RNA-seq evidence tested by REML meta-analysis and permutation tests, awaiting prospective pre-registered blood RNA-seq replication (Trial 2).
2. **Dual-lab scalp EEG (`N = 122`, `0/49` FDR meditation hits, `r = +0.962` EMG confound)**: empirical human EEG observations on OpenNeuro `ds003969` & `ds001787`, not mathematical theorems.
3. **Transient 70-minute coupled ODE/SDE trajectories & stochastic barrier escape**: numerical simulations over published physiological parameters, awaiting capnography + HRV human validation (Trial 3).
4. **AutoDock Vina force-field accuracy, `CellGemma` predictions & clinical efficacy**: computational drug/cell hypotheses requiring wet-lab assay and prospective RCTs (Trials 1–3).

## Reproducing Locally

```bash
# Install Lean 4.36.0-rc2 via elan (takes ~15 seconds, zero Mathlib)
curl -sSf https://raw.githubusercontent.com/leanprover/elan/master/elan-init.sh | sh -s -- -y --default-toolchain leanprover/lean4:v4.36.0-rc2

# Kernel-check all 7 modules directly (0 output = 0 errors, 0 warnings)
lean proof/CartanDecTopology.lean
lean proof/BiophysicsDeadspace.lean
lean proof/HighAltitudeGasExchange.lean
lean proof/MetaAndConfoundGuards.lean
lean proof/DeconvolutionConfoundGuard.lean
lean proof/NeuralFieldVortexCoupling.lean
lean proof/MendelianRandomizationGuards.lean

# Run the full 4/4 scientific integrity + Lean 4 #print axioms gate
python engine/integrity_audit.py --offline-citations --require-lean
```
