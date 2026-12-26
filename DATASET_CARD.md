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

# SKY Open Science Dataset Card (`v2.2.0`)

This dataset packages the complete, confound-audited computational evidence base for Sudarshan Kriya Yoga (SKY), contemplative breathwork physiology, and adjunct Ayurvedic formulations (NAOQ19 and Kabasura Kudineer) — spanning **10/10 SHA-256 pre-registered Frontier studies (`F1–F10`)**, **105 kernel-verified Lean 4 theorems (`8` modules, `0 sorryAx`)**, a **zero-unsafe `51 KB` Rust/WebAssembly browser analyzer**, the **`BioConfound-30` adversarial AI-scientist benchmark (`Naive 0/30` vs `Guarded 30/30`)**, and **4 turnkey OSF Stage-1 trial templates**.

- **CERN Zenodo Permanent DOI:** https://doi.org/10.5281/zenodo.25654335
- **Living Web Portal & Browser-Local WASM Lab:** https://hemang.science/sky-open-science/
- **GitHub Repository & Reproducible Code:** https://github.com/HemangKumawat/sky-open-science
- **MLCommons Croissant Metadata:** `croissant.json`
- **AI Agent Manifest:** `docs/llms.txt` and `docs/llms-full.txt`

## Dataset Subsets (`data/`, `benchmarks/`, `protocols/`)

| Folder | Records / Scope | Headline Verified Result |
|---|---|---|
| `data/blood_genomics/` | `N = 711` samples across 6 GEO cohorts; `11,045` shared genes; F1 deconvolution; F2 Open Targets/GTEx/gnomAD; F5 bulk MR; F9 single-cell immune MR | Type-I IFN 5/5 UP (`Z = +3.88`, cell-adj `Z = +2.17`); `TLR2` sharpened (`Z: -3.92 → -4.53`); 3 FDR < 0.05 genes (`XAF1`, `ISG15`, `IFITM3`, `I² = 0%`); F9: **410** lineage coloc hits, **44** exact MR, **269** LD confounds rejected across Myeloid vs Adaptive T/B compartments |
| `data/phytochem_docking/` | 14 ligands × 6 Tahoe cells (`CellGemma`), K562 CRISPRi, ChEMBL human atlas, 78+64 Vina dockings, F3/F6 explicit TIP3P MD, F8 multi-replica MM-GBSA | `Apigenin` locked in `Mpro 7VH8` (`0.934 Å`, 4.76 direct + 3.12 H2O HB) & selective on `TLR2` (`ΔΔG = -3.04`); covalent `Costunolide–KEAP1 Cys151` stable (`1.68 Å`); multi-replica TIP3P MM-GBSA free-energy validation (F8); 5 ChEMBL clinical flags; `Piperine` NF-κB spike |
| `data/biophysics/` | 8 breathwork protocols (incl. Nadi Shodhan & Yoga Nidra) × `N = 200–300` MC trajectories; sea-level & Leh `3,500 m` altitude sweeps | Alveolar dead-space cliff at `Vt = 0.310 L`; Leh `3,500 m` corridor narrows `55%` (`110 → 49 mL`), collapses above `4,566 m`; barrier-depth crossover (`a_base = 1.25–1.45`: SKY `35.7–65.3%` vs `0.1 Hz` `0–1%`) |
| `data/hrv_validation/` | PhysioNet Meditation HRV v1.0.0 (`N = 58` real ECG recordings) | Active Mayer power `3.26×` (`p = 2.38e-5`), `LF/HF` `4.49×` (`p = 0.00025`), active `RMSSD` flat (`p = 0.32`) |
| `data/eeg_topology/` | 4-lab EEG & sleep PSG (`ds003969` India `N=98`, `ds001787` France `N=24`, `ds006466` USA EGI `N=16`, `ds005555` Spain clinical PSG), F4 breath→cortex PDE | `0/3` scalar hits replicated (`r(EMG)=+0.962`); `Cartan-DEC` replicates across 4 labs & 3 hardware systems (USA EGI `0.0957×`, `72×` shock-EMG immune `p=0.668`); F4 sealed Toulouse `MAE=0.0817`; F10 N3 Slow-Wave Sleep > Wake & REM (`p < 1e-4`, EMG-adj) |
| `data/meta_epidemiology/` | Unified 285+SSIAR 258 audit (`231` Tier-1 clean across 10 modalities, `25` quarantined), `DosePFN`, Wave D modality audits, 4 MC trial protocols | Expanded SKY Simonsohn P-curve `Z = +3.704` (`p = 0.000106`), `83.8%` independent RCTs, median RCT `N = 57` (`47.1%` power); NAOQ19 pooled DB-RCT `N = 274` (`-0.669 d, I²=0%`) |
| `benchmarks/bioconfound30/` | 30 executable adversarial AI-for-science confound tasks (`BC-01..BC-30`) | Naive standard-stats baseline: **0/30 (0.0%)** vs Guarded `sky-open-science`: **30/30 (100.0%)** (`13/30` Lean-4-backed) |

## Verification & Governance

Run locally after cloning:
```bash
python engine/test_discovery_guards.py              # 19/19 adversarial confound & physics tests
pytest tests/test_sky_regressions.py                # Lean-parity Python physics & REML regressions
python benchmarks/bioconfound30/grade_agent.py      # BioConfound-30 (30/30 vs 0/30)
python engine/integrity_audit.py --require-lean     # 4/4 scientific integrity & 105 Lean 4 proofs
```

## Licensing & Upstream Attribution
- Curated results, figures, and 4 preprints: **CC-BY-4.0** (`DATA_LICENSE`)
- Analysis, Rust/WASM kernel, Lean 4 proofs, and verification code: **MIT** (`LICENSE`)
- All primary human biological archives are public and credited verbatim (`GSE174083`, `GSE44777`, `GSE10041`, `GSE66824`, `GSE252632`, `GSE348248`, `OpenNeuro ds003969`, `ds001787`, `ds006466`, `ds005555` BOAS CC0, `Open Targets Platform v4`, `GTEx`, `gnomAD v4`, `PhysioNet Meditation HRV v1.0.0`, `ChEMBL`, `AlphaFold DB`, `RCSB PDB`, `STRING v12`, `Reactome`, `PubMed`, `OpenAlex`, `ClinicalTrials.gov`).
