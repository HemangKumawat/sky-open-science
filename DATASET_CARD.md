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

# SKY Open Science Dataset Card (`v1.0.0`)

This dataset packages the complete, confound-audited computational evidence base for Sudarshan Kriya Yoga (SKY), contemplative breathwork physiology, and adjunct Ayurvedic formulations (NAOQ19 and Kabasura Kudineer).

- **Living Web Portal & Interactive Simulator:** https://hemangkumawat.github.io/sky-open-science/
- **GitHub Repository & Reproducible Code:** https://github.com/HemangKumawat/sky-open-science
- **MLCommons Croissant Metadata:** `croissant.json`
- **AI Agent Manifest:** `docs/llms.txt` and `docs/llms-full.txt`

## Dataset Subsets (`data/`, 1.2 MB total)

| Folder | Records / Scope | Headline Verified Result |
|---|---|---|
| `data/blood_genomics/` | `N = 709` samples across 6 GEO cohorts; `11,045` shared genes | Type-I IFN 5/5 UP (`Z = +3.88, p = 1.02e-4`); sustained NF-κB 4/4 DOWN (`Z = -3.39`); 3 FDR < 0.05 genes (`XAF1`, `ISG15`, `IFITM3`, `I² = 0%`); `Cartan-DEC` `TLR2 p = 1.39e-10`, `SMYD5 p = 0.0095`; `Zo-1` `r = +0.728` |
| `data/phytochem_docking/` | 14 ligands × 6 Tahoe cells (`CellGemma`), K562 CRISPRi, ChEMBL human atlas, 78 Vina dockings | `Apigenin` (`-8.27, ΔΔG = -3.04, LE = 0.414`) & `Andrographolide` (`-7.95, LE = 0.318`) selective leads; 5 ChEMBL clinical flags; `Piperine` NF-κB spike (`+2.21, p = 0.006`) |
| `data/biophysics/` | 5 breathwork protocols × `N = 200–300` Monte Carlo trajectories across `Vt` and `a_base` | Alveolar dead-space cliff at `Vt = 0.310 L` (`-10.13 mmHg/+100 mL`); barrier-depth crossover (`a_base = 1.25–1.45`: SKY `35.7–65.3%` vs `0.1 Hz` `0–1%`) |
| `data/hrv_validation/` | PhysioNet Meditation HRV v1.0.0 (`N = 58` real ECG recordings) | Active Mayer power `3.26×` (`p = 2.38e-5`), `LF/HF` `4.49×` (`p = 0.00025`), active `RMSSD` flat (`p = 0.32`) |
| `data/eeg_topology/` | Dual-lab OpenNeuro `ds003969` (`N = 98`) + `ds001787` (`N = 24`), `416` blocks = `83.3 h` | `0/3` scalar hits replicated (`r(EMG) = +0.962`); `Cartan-DEC` alpha vortex suppression replicated across continents (`0.124×` vs `0.131×`, `p < 1e-31`); `0/49` FDR silent meditation diffs |
| `data/meta_epidemiology/` | 285-study SKY audit + `DosePFN` site-free audit + 4 Monte Carlo trial power curves | `104` clean PubMed SKY papers (`5` quarantined), `83.8%` independent RCTs, P-curve `Z = +2.994 (p = 0.00138)`, median RCT `N = 57` (`47.1%` power) |

## Verification & Governance

Run locally after cloning:
```bash
python engine/test_discovery_guards.py    # 8/8 adversarial confound & physics tests
python engine/integrity_audit.py          # 4/4 automated scientific integrity audit
```

## Licensing & Upstream Attribution
- Curated results, figures, and preprints: **CC-BY-4.0** (`DATA_LICENSE`)
- Analysis and verification code: **MIT** (`LICENSE`)
- All primary human biological archives are public and credited verbatim (`GSE174083`, `GSE44777`, `GSE10041`, `GSE66824`, `GSE252632`, `GSE348248`, `OpenNeuro ds003969`, `ds001787`, `PhysioNet Meditation HRV v1.0.0`, `ChEMBL`, `AlphaFold DB`, `STRING v12`, `Reactome`, `PubMed`, `OpenAlex`, `ClinicalTrials.gov`).
