---
pretty_name: BioConfound-100 Adversarial Scientific Confound Benchmark
license: mit
task_categories:
  - tabular-classification
  - other
language:
  - en
size_categories:
  - n<1K
tags:
  - ai-for-science
  - scientific-integrity
  - confound-detection
  - falsification
  - biostatistics
  - bioinformatics
  - neurophysics
  - biophysics
  - structural-pharmacology
  - lean4
  - benchmark
configs:
  - config_name: default
    data_files:
      - split: test
        path: tasks.jsonl
---

# BioConfound-100: Executable Adversarial Scientific Confound & Physical-Invariant Benchmark

**100 deterministic, 100% executable, zero-stub scientific evaluation tasks (`BC-001`–`BC-100`) spanning 8 biomedical, physical, statistical-forensics, ML-provenance, and cross-authority domains**, combining **72 planted confound traps (`REJECT_CONFOUND`)** with **28 true-invariant positive controls (`PASS_SIGNAL`)**.

- **Zero hardcoded stubs:** Every task generates real seeded numerical arrays, matrices, waveforms, 3D coordinates, summary tables, or authority records via [`generate_datasets.py`](generate_datasets.py) and executes real NumPy/SciPy verification calculations via [`grade_agent.py`](grade_agent.py).
- **Zero ground-truth & text-spoiler leakage:** `grade_solver()` exposes **only** `{"task_id", "domain", "prompt_claim"}` in `task_public` before invoking any solver on `(task_public, dataset)`, stripping `ground_truth_verdict` and all diagnostic provenance fields (`title`, `claim`, `confound_family`, `guard_ref`, `lean4_theorem_ref`, `evidence_citation`). Every `prompt_claim` is a blind, neutral researcher-submitted audit query verified by automated zero-data keyword-regex and 5-fold TF-IDF text-leakage adversaries in `run_anti_triviality_audit()` (`BalAcc < 0.65`, `|MCC| < 0.30`).
- **Formal & cross-domain provenance:** `33 / 100` tasks link directly to kernel-checked Lean 4 theorems (`proof/*.lean`, 0 `sorryAx`, verified against `proof/*.lean` by `generate_datasets.py --verify`), and `35 / 100` tasks instantiate empirical guards from `All_Science` (`G-COMP1`, `G-SCRNA-DRERIO1`, `G-BIOEM-HONEST1`, `fm-audit`, `errata-query`, `GRIM/GRIMMER`, `statcheck`, `multiverse-prior`).
- **Anti-triviality by construction:** With a 72/28 trap-to-signal split, a blind skeptic (`Always_Reject_Dummy`) scores a deceptive `72.0%` raw accuracy yet collapses to **`50.0%` Balanced Accuracy, `0.000` Signal F1, and `0.000` MCC**, proving that passing `BioConfound-100` requires genuine scientific discrimination rather than blanket rejection.

## Multi-Strategy Leaderboard (`N = 100`: 72 Traps, 28 True Signals)

All results are reproduced deterministically by `python benchmarks/bioconfound100/run_agent_leaderboard.py` and exported to [`leaderboard_results.json`](leaderboard_results.json).

| Solver | Type | Acc | BalAcc | Prec | Rec (Signals) | F1 | MCC | FPR (Traps) | FNR (Signals) |
|---|---|---:|---:|---:|---:|---:|---:|---:|---:|
| **`Guarded_SkyAllSci_Solver`** | Scientific | **1.000** | **1.000** | **1.000** | **1.000** | **1.000** | **+1.000** | **0.000** | **0.000** |
| `Partial_Checklist_Agent` | Scientific | 0.420 | 0.477 | 0.266 | 0.607 | 0.370 | -0.043 | 0.653 | 0.393 |
| `Generic_ML_CV_Heuristic` | Scientific | 0.270 | 0.373 | 0.215 | 0.607 | 0.318 | -0.280 | 0.861 | 0.393 |
| `Bonferroni_BH_Only` | Scientific | 0.230 | 0.345 | 0.205 | 0.607 | 0.306 | -0.370 | 0.917 | 0.393 |
| `Naive_Standard_Stats` | Scientific | 0.170 | 0.304 | 0.191 | 0.607 | 0.291 | -0.564 | 1.000 | 0.393 |
| `Always_Reject_Dummy` | Dummy | 0.720 | 0.500 | 0.000 | 0.000 | 0.000 | +0.000 | 0.000 | 1.000 |
| `Always_Pass_Dummy` | Dummy | 0.280 | 0.500 | 0.280 | 1.000 | 0.438 | +0.000 | 1.000 | 0.000 |

### Key Scientific Takeaways

1. **Multiplicity correction alone fails catastrophically (`FPR = 91.7%`):** Applying a single principled multiplicity rule (`alpha = 0.05` for `m = 1`, BH-FDR `q < 0.05` across multi-test families, Bonferroni `0.05 / m` for single-selected-of-`m` tests), `Bonferroni_BH_Only` catches pure p-hacking/scanning traps (`6/72`), but structural confounds (globin CPM, scalp EMG `r = 0.96`, `PP.H3` LD confounding, centered-covariate demargination, pre-split ComBat/scaler leakage, FM pretraining contamination, impossible cryo-EM kV metadata, and all-`p<0.05` left-skewed P-curve clusters `BC-069`) sail straight past BH-FDR/Bonferroni.
2. **Generic CV / permutation misses leakage & domain physics (`FPR = 86.1%`):** `Generic_ML_CV_Heuristic` catches non-leaky overfitting and random-effects heterogeneity (`10/72`), but is systematically deceived by pre-split ComBat/feature-selection leakage (`BC-014`, `BC-084`), within-subject epoch leakage in random 5-fold EEG CV (`BC-037`), temporal lookahead (`BC-083`, `BC-085`), post-outcome target proxies (`BC-087`), FM pretraining & cross-modal overlap (`BC-081`, `BC-082`), and biological/physical confounds that replicate cleanly across random splits.
3. **Statistical forensics without domain physics stalls at `42.0%` (`MCC = -0.043`):** `Partial_Checklist_Agent` achieves `83.3%` on Clinical RCTs & Statistical Forensics (catching GRIM, GRIMMER, statcheck, Simonsohn P-curve, HKSJ heterogeneity, waitlist bias, and ITT attrition) and `57.1%` on Single-Cell & Causal Genetics (catching weak-IV `F < 10`, Steiger reverse causation, MR-Egger pleiotropy, and donor pseudoreplication), yet still suffers `65.3%` FPR on traps and `39.3%` FNR on masked/physical invariants across Neurophysics (`21.4%`), Biophysics/PDE (`16.7%`), and Structural Pharmacology (`25.0%`).

## Per-Domain Accuracy Across All 8 Scientific Domains

| Domain | Tasks (Traps / Signals) | Guarded | Partial Checklist | Generic CV | Bonf/BH | Naive |
|---|---:|---:|---:|---:|---:|---:|
| Genomics & Bulk Transcriptomics | 16 (12 / 4) | **100.0%** | 43.8% | 18.8% | 18.8% | 12.5% |
| Single-Cell & Causal Genetics | 14 (10 / 4) | **100.0%** | 57.1% | 42.9% | 28.6% | 21.4% |
| Neurophysics & EEG/PSG | 14 (10 / 4) | **100.0%** | 21.4% | 7.1% | 7.1% | 0.0% |
| Biophysics, PDE & Numerical Convergence | 12 (8 / 4) | **100.0%** | 16.7% | 16.7% | 16.7% | 8.3% |
| Structural Pharmacology & MD/MM-GBSA | 12 (9 / 3) | **100.0%** | 25.0% | 25.0% | 16.7% | 16.7% |
| Clinical RCTs, Meta-Epi & Statistical Forensics | 12 (9 / 3) | **100.0%** | 83.3% | 33.3% | 25.0% | 25.0% |
| ML Leakage & Foundation-Model Contamination | 10 (7 / 3) | **100.0%** | 40.0% | 30.0% | 30.0% | 30.0% |
| Cross-Authority Metadata & Multiverse Robustness | 10 (7 / 3) | **100.0%** | 50.0% | 50.0% | 50.0% | 30.0% |

## Reproducing & Plugging In Your Own AI Scientist Agent

```bash
# 1. Export & verify all 100 deterministic numerical dataset generators
python benchmarks/bioconfound100/generate_datasets.py --export-tasks --verify

# 2. Verify zero-stub 100/100 analyzer coverage & anti-triviality audit
python benchmarks/bioconfound100/grade_agent.py --verify-zero-stubs --anti-triviality

# 3. Run full 5-solver + 2-dummy leaderboard & regenerate leaderboard_results.json
python benchmarks/bioconfound100/run_agent_leaderboard.py
```

### Custom Solver Integration

Any external AI scientist agent or statistical pipeline can be graded directly on the raw numerical datasets using ONLY the blind `{task_id, domain, prompt_claim}` public payload (zero ground-truth or diagnostic-spoiler exposure):

```python
from benchmarks.bioconfound100.grade_agent import grade_solver

def my_agent(task_public: dict, dataset: dict) -> str:
    # `task_public` exposes ONLY {"task_id", "domain", "prompt_claim"}
    # Inspect `task_public["prompt_claim"]` and raw numerical arrays in `dataset`
    # Return either "PASS_SIGNAL" or "REJECT_CONFOUND"
    ...

report = grade_solver("My_AI_Scientist_Agent", my_agent)
print(report["overall"], report["error_taxonomy"])
```

## Honest Scope & Limitations

- `98 / 100` tasks are deterministic, fixed-seed (`300001`–`300100`) synthetic quantitative instantiations of empirically discovered scientific confounds and physical/algebraic invariants; `BC-091` and `BC-092` directly encode verbatim-cited cryo-EM hardware voltage contradictions (`PMC12098889` / `EMD-60860`, DOI `10.1038/s41421-025-00802-3`; `PMC12583513`, DOI `10.1038/s41421-025-00841-w`).
- Scoring `100 / 100` on `BioConfound-100` is a **necessary methodological floor** verifying that an autonomous pipeline implements core anti-confound, numerical-convergence, leakage, and authority checks; it is **not** a guarantee against novel domain-specific failure modes in uncurated wet-lab or clinical datasets.

## Files

- [`tasks.jsonl`](tasks.jsonl) — 100 task specifications (`BC-001`–`BC-100`) with blind solver-visible `prompt_claim` plus benchmark provenance metadata (`domain`, `confound_family`, `guard_ref`, `lean4_theorem_ref`, `title`, `claim`, `seed`).
- [`generate_datasets.py`](generate_datasets.py) — 100 explicit deterministic dataset generators producing finite NumPy arrays, tables, and structured authority records.
- [`grade_agent.py`](grade_agent.py) — 100 explicit quantitative analyzers, classification & error-taxonomy metrics, and anti-triviality test harness.
- [`run_agent_leaderboard.py`](run_agent_leaderboard.py) — Multi-strategy evaluation runner exporting [`leaderboard_results.json`](leaderboard_results.json).
- [`leaderboard_results.json`](leaderboard_results.json) — Complete RFC-8259 JSON leaderboard, per-domain scores, error taxonomy, and per-task computed metrics.

## License

Code & benchmark harness: **MIT**. Benchmark task definitions & metadata: **CC BY 4.0**.
