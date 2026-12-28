# BioConfound-30 (`v2.0.0`, Zero-Stub): Adversarial AI-for-Science Confound & Falsification Benchmark

**30 deterministic, 100% executable zero-stub scientific confound traps and physical invariants (`G1`–`G30`) across 5 biomedical/physical domains**, backed by **193 kernel-checked Lean 4 theorems** (`proof/`, `0 sorryAx`). For the expanded 8-domain, 100-task suite (`72` traps / `28` positive-control signals, blind text-leakage audit, 7-solver leaderboard), see [`../bioconfound100/`](../bioconfound100/).

## Why BioConfound-30 Exists
Standard LLM scientist agents and automated statistical pipelines routinely pass textbook significance checks (`p < 0.05`, `r > 0.30`, `AUC > 0.75`, `RMSD < 3 Å`) while falling straight into real-world empirical confounds:
- **Genomics (`13` tasks):** globin CPM poisoning (`G1`), leukocyte demargination masking & centered-covariate intercept traps (`G25`), cross-cohort shared blood PC1 false correlations (`G9`), circular pathway double-dipping (`G22`), literature-mining disease inflation (`G26`), and weak-instrument / `PP.H3` LD-confounded Mendelian Randomization (`G28`).
- **Neurophysics & EEG (`8` tasks):** `r = +0.962` myogenic scalp EMG masquerading as meditation gamma (`G11`), unplugged sensor rail harmonics (`G10`), cross-lab age gaps & electrode pinout swaps (`G17`), out-of-sample subgroup collapse (`G18`), and cross-hardware topological invariants (`G21`, `G30`).
- **Cardiopulmonary Biophysics (`4` tasks):** anatomical dead-space alkalosis cliffs (`G14`), paced-breathing mechanical LF/HF baroreflex traps (`G15`), high-altitude two-sided hypoxia-alkalosis corridor collapse (`G23`), and CORAL one-shot sealed holdouts (`G27`).
- **Structural Pharmacology (`3` tasks):** single-cell perturbation overfitting (`G19`), heavy-atom docking stickiness (`G20`), and short-ns explicit-water kinetic trapping vs MM-GBSA free-energy efficiency (`G29`).
- **Meta-Epidemiology (`2` tasks):** Simonsohn continuous P-curve distinguishing small-sample underpowering from p-hacking (`G16`) and predatory publisher quarantine (`G24`).

## Baseline Scores

| Solver | Score | Accuracy |
|---|---:|---:|
| Naive Standard-Stats Pipeline (no domain guards) | `0 / 30` | `0.0%` |
| Guarded `sky-open-science` Reference Solver (`G1`–`G30`) | `30 / 30` | `100.0%` |

## Reproducing Locally

```bash
python benchmarks/bioconfound30/grade_agent.py --export-tasks --eval-baselines
```

## License
Code & benchmark harness: **MIT**. Benchmark tasks & metadata: **CC BY 4.0**.
