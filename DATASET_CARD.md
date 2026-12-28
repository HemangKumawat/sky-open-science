---
license: cc-by-4.0
task_categories:
  - tabular-regression
  - other
language:
  - en
tags:
  - biology
  - genomics
  - neuroscience
  - eeg
  - hrv
  - biophysics
  - pharmacology
  - molecular-docking
  - meta-analysis
  - open-science
  - croissant
pretty_name: "SKY Open Science: Confound-Audited Multi-Omics, Biophysics, EEG/HRV & Phytochemistry Benchmark"
size_categories:
  - 10K<n<100K
---

# SKY Open Science Dataset Card (`v3.0.0`)

This dataset packages the complete, confound-audited computational evidence base for Sudarshan Kriya Yoga (SKY), contemplative breathwork physiology, and adjunct Ayurvedic formulations (NAOQ19 and Kabasura Kudineer) — spanning **12/12 SHA-256 pre-registered Frontier studies (`F1–F12`)**, **72 Open-Access full-text JATS XML clinical trial forensic audits (`50` completed RCTs)**, **193 kernel-verified Lean 4 theorems (`10` core-`Init` modules, `0 sorryAx`)**, a **zero-unsafe `95 KB` 7-module Rust/WebAssembly browser analyzer (`51` exports)**, **`BioConfound-100` (`100` zero-stub executable tasks across `8` domains; `MCC = +1.000` vs Naive `-0.564`)** alongside zero-stub **`BioConfound-30` (`v2.0.0`, `30/30` vs `0/30`)**, a **26-mutant guard-mutation & multiverse red-team audit**, **5 compiled preprints (`Paper 1–5`)**, and **4 turnkey OSF Stage-1 trial templates**.

- **CERN Zenodo Permanent DOI:** https://doi.org/10.5281/zenodo.25654335 (concept record; `v3.0.0` versioned archival bundle)
- **Living Web Portal & 7-Module Browser-Local WASM Lab:** https://hemang.science/sky-open-science/
- **GitHub Repository & Reproducible Code:** https://github.com/HemangKumawat/sky-open-science
- **BioConfound Benchmarks on Hugging Face:** https://huggingface.co/datasets/Menace6699/bioconfound-100 · https://huggingface.co/datasets/Menace6699/bioconfound-30
- **MLCommons Croissant Metadata:** `croissant.json`
- **AI Agent Manifest:** `docs/llms.txt` and `docs/llms-full.txt`

## Dataset Subsets (`data/`, `benchmarks/`, `protocols/`)

| Folder | Records / Scope | Headline Verified Result |
|---|---|---|
| `data/blood_genomics/` | `N = 711` across 6 GEO cohorts + unseen `F12A` elderly-MCI blood RCT `GSE108215` (`N = 86`); `11,045` shared genes; F1 deconvolution; F2 Open Targets/GTEx/gnomAD; F5 bulk MR; F9 single-cell immune MR | Type-I IFN 5/5 UP (`Z = +3.88`, cell-adj `Z = +2.17`); `TLR2` sharpened (`Z: -3.92 → -4.53`); 3 FDR < 0.05 genes (`XAF1`, `ISG15`, `IFITM3`, `I² = 0%`); F9: **410** lineage coloc hits, **44** exact MR, **269** LD confounds rejected; F12A unseen `GSE108215` adjudicated **`HONEST_NULL`** under subject-level permutation (Guard `G35`) |
| `data/phytochem_docking/` | 14 ligands × 6 Tahoe cells (`CellGemma`), K562 CRISPRi, ChEMBL human atlas, 78+64 Vina dockings, F3/F6 explicit TIP3P MD, F8 multi-replica MM-GBSA | `Apigenin` locked in `Mpro 7VH8` (`0.934 Å`, 4.76 direct + 3.12 H2O HB) & #1 efficiency on `TLR2` (`LE_GBSA = 1.672`, `ΔG = -33.44`); covalent `Costunolide–KEAP1 Cys151` stable (`1.68 Å`); 5 ChEMBL clinical flags; `Piperine` NF-κB spike |
| `data/biophysics/` | 8 breathwork protocols (incl. Nadi Shodhan & Yoga Nidra) × `N = 200–300` MC trajectories; sea-level & Leh `3,500 m` altitude sweeps; `G-COMP1` ODE/PDE grid convergence | Alveolar dead-space cliff at `Vt = 0.310 L`; Leh `3,500 m` corridor narrows `55%` (`110 → 49 mL`), collapses above `4,566 m`; barrier-depth crossover (`a_base = 1.25–1.45`: SKY `35.7–65.3%` vs `0.1 Hz` `0–1%`); `G-COMP1` convergence PASS |
| `data/hrv_validation/` | PhysioNet Meditation HRV v1.0.0 (`N = 58`) + `F12B` PhysioNet `fantasia` (`N = 40`, `935` resp+ECG windows, ODC-By 1.0) | Active Mayer power `3.26×` (`p = 2.38e-5`), `LF/HF` `4.49×` (`p = 0.00025`), active `RMSSD` flat (`p = 0.32`); `fantasia` `PARTIALLY_SUPPORTED` |
| `data/eeg_topology/` & `data/replication/` | **6-Lab / 6-Country / 4-Hardware** scalp EEG (`N = 204`: India `ds003969`, France `ds001787`, USA EGI `ds006466`, Spain PSG `ds005555`, Germany BrainAmp `ds005385`, Norway BioSemi `ds003775`), F4 breath→cortex PDE, `15/15` `allsci fm-audit` clean | `0/3` scalar hits replicated (`r(EMG)=+0.962`); `Cartan-DEC` replicates across **6 labs / 4 hardware families** (Germany `0.1132×, p=6.48e-40`; Norway `0.1252×, p=5.36e-33`; USA EGI `0.0957×`, `72×` EMG-immune `p=0.668`); F10 N3 > Wake & REM (`p < 1e-4`); subject-disjoint `StratifiedGroupKFold` Pillai audit |
| `data/meta_epidemiology/` | `T1` full-text forensic audit (`231` clean union, **`72` OA JATS XMLs**, `212` tables, `50` completed RCTs, `25` quarantined), `DosePFN`, Wave D audits, 4 MC trial protocols | `GRIM/GRIMMER` `124/126` pass (`0` strict fail); `statcheck` `7/78 = 8.97%` inconsistent (`4` both-tail gross); CONSORT 2025 `56.32%`; **`78.0%` (`39/50`) omit AEs**; RoB-2 `43/50` High; Waitlist (`g=+0.758`) vs Pure SKY Active (`k=4, g=+0.134`, HKSJ CI `[-0.405, +0.673], p=0.486`) |
| `data/audit/` | `T4` Hostile Reviewer #2 multiverse specification curves (`allsci multiverse-prior`), `G-COMP1` convergence, `26`-mutant guard mutation testing | Exposed & hardened `M18` weak-`F` masking (`weak_F8_sig_wald`) in `run_f5_twosample_cis_mr.py`; verified specification stability & zero-sorry `10/10` Lean axiom audit |
| `benchmarks/bioconfound100/` & `benchmarks/bioconfound30/` | `BioConfound-100` (`100` zero-stub tasks, `8` domains, `72` traps / `28` signals) + `BioConfound-30` (`v2.0.0`, zero-stub) | `BioConfound-100`: Guarded `MCC = +1.000` (`100/100`) vs Partial Checklist `-0.043`, Generic CV `-0.280`, Bonf/BH `-0.370`, Naive `-0.564` (TF-IDF text adversary `BalAcc = 0.416, MCC = -0.165`); `BioConfound-30`: `30/30` vs `0/30` |

## Verification & Governance

Run locally after cloning:
```bash
python engine/test_discovery_guards.py                           # 23/23 adversarial confound & physics tests
pytest tests/                                                    # 11/11 Lean-parity Python & WASM regressions
python benchmarks/bioconfound30/grade_agent.py                   # Zero-stub BioConfound-30 (30/30 vs 0/30)
python benchmarks/bioconfound100/run_agent_leaderboard.py        # BioConfound-100 (MCC +1.000 vs Naive -0.564)
python engine/integrity_audit.py --require-lean                  # 4/4 scientific integrity (35/35) & 193 Lean 4 proofs
```

## Licensing & Upstream Attribution
- Curated results, figures, and 5 preprints: **CC-BY-4.0** (`DATA_LICENSE`)
- Analysis, Rust/WASM kernel, Lean 4 proofs, and verification code: **MIT** (`LICENSE`)
- All primary human biological archives are public and credited verbatim (`GSE174083`, `GSE44777`, `GSE10041`, `GSE66824`, `GSE252632`, `GSE348248`, `GSE108215`, `OpenNeuro ds003969`, `ds001787`, `ds006466`, `ds005555` BOAS CC0, `ds005385`, `ds003775`, `Open Targets Platform v4`, `GTEx`, `gnomAD v4`, `PhysioNet Meditation HRV v1.0.0`, `PhysioNet fantasia` ODC-By 1.0, `ChEMBL`, `AlphaFold DB`, `RCSB PDB`, `STRING v12`, `Reactome`, `Europe PMC`, `PubMed`, `OpenAlex`, `ClinicalTrials.gov`).
