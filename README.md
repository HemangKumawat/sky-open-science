# SKY Open Science (`v1.2.0`)

**Confound-Audited Multi-Omics, Cardiopulmonary Biophysics, Dual-Lab EEG/HRV Topology, Structural Pharmacology & Lean 4 Formal Proofs for Sudarshan Kriya Yoga and Ayurvedic Formulations**

[![Integrity Audit](https://img.shields.io/badge/Integrity%20Audit-4%2F4%20PASS-0F5257)](engine/integrity_audit_report.json)
[![Lean 4 Proofs](https://img.shields.io/badge/Lean%204-25%20Theorems%20%C2%B7%200%20sorryAx-0F5257)](proof/README.md)
[![Adversarial Guards](https://img.shields.io/badge/Guards%20G1--G21-8%2F8%20Tests%20PASS-1D4ED8)](engine/test_discovery_guards.py)
[![Citations](https://img.shields.io/badge/Citations-12%2F12%20Crossref%2BOpenAlex-0F5257)](papers/references.bib)
[![Croissant 1.0](https://img.shields.io/badge/MLCommons-Croissant%201.0-1D4ED8)](croissant.json)
[![License: MIT / CC-BY-4.0](https://img.shields.io/badge/License-MIT%20%2F%20CC--BY--4.0-475569)](LICENSE)

![Coupled SKY biophysics dead-space cliff, barrier-depth crossover, and PhysioNet HRV validation](papers/figures/fig2_biophysics_hrv.png)

- **Living Interactive Data Explorer & 11,045-Gene Search (OWID-Style):** https://hemang.science/sky-open-science/ (embeddable via `?embed=blood|biophysics|eeg|pharma|meta`, with per-chart CSV/SVG download)
- **AI Agent Manifests:** [`docs/llms.txt`](docs/llms.txt) · [`docs/llms-full.txt`](docs/llms-full.txt) · [`croissant.json`](croissant.json) · [`engine/claims.json`](engine/claims.json)
- **Challenge a Claim / Propose an Edit:** [Open a Correction or Peer-Review Issue](https://github.com/HemangKumawat/sky-open-science/issues/new?template=correction-or-review.yml)

### Verification & Open-Science Compatibility Matrix

| Surface / Standard | Status | Artifact |
|---|---|---|
| Automated 4-Pillar Integrity Audit | `4/4 PASS` (14/14 numeric, 0 silent catches) | [`engine/integrity_audit.py`](engine/integrity_audit.py) |
| Lean 4 Kernel-Checked Formal Proofs | `25 Theorems` (`0 sorryAx`, pure `Init`, CI-gated) | [`proof/README.md`](proof/README.md) · [`proof/`](proof/) |
| Adversarial Guard Unit Tests (`G1`–`G21`) | `8/8 PASS` (planted confounds + physics laws) | [`engine/test_discovery_guards.py`](engine/test_discovery_guards.py) |
| Crossref + OpenAlex Citation Audit (`claimguard`) | `12/12 OK` (0 mismatches, 0 missing) | [`papers/references.bib`](papers/references.bib) |
| MLCommons Croissant 1.0 & Schema.org JSON-LD | Validated | [`croissant.json`](croissant.json) |
| Zenodo Archive & GitHub Citation Metadata | Ready | [`.zenodo.json`](.zenodo.json) · [`CITATION.cff`](CITATION.cff) |
| Hugging Face Datasets Card | Ready | [`DATASET_CARD.md`](DATASET_CARD.md) |
| AI Agent Discovery (`llms.txt` / `llms-full.txt`) | Live on Pages | [`docs/llms.txt`](docs/llms.txt) · [`docs/llms-full.txt`](docs/llms-full.txt) |

---

## Three Compiled Preprints (`papers/`)

1. **[Paper 1 — Blood Genomics & Structural Pharmacology (PDF, 5 pp)](papers/Paper1_Blood_Genomics_Structural_Pharmacology.pdf)** ([LaTeX](papers/Paper1_Blood_Genomics_Structural_Pharmacology.tex))  
   Six-cohort human blood transcriptomics (`N = 709`, 6 labs), blind 11,045-gene REML (`XAF1`, `ISG15`, `IFITM3` at `FDR = 0.0066`, `I² = 0%`; `PARP10`, `SMYD5`, `TLR2`), STRING v12 smoothness (`I = +0.445, p = 0.002`), `Zo-1` Eq. 11 cross-cohort transport (`r = +0.728, p = 0.0399`), `Cartan-DEC` protein curvature 2-forms (`TLR2 p = 1.39e-10`, `SMYD5 SET p = 0.0095`), live `CellGemma-e4b` 6-cell replication + K562 CRISPRi knockdowns, and decoy-box-controlled AutoDock Vina 1.2.7 structural docking (`78` runs, Guard `G20`).
2. **[Paper 2 — SKY Biophysics, PhysioNet HRV & Dual-Lab EEG Audit (PDF, 4 pp)](papers/Paper2_SKY_Biophysics_DualLab_EEG_HRV.pdf)** ([LaTeX](papers/Paper2_SKY_Biophysics_DualLab_EEG_HRV.tex))  
   Coupled 4-subsystem ODE/SDE model identifying the fast-Kriya alveolar dead-space safety cliff (`Vt = 0.310 L`, `-10.13 mmHg/+100 mL`) and severity-stratified barrier-depth crossover (`a_base = 0.65–1.45`), validated against PhysioNet ECG (`N = 58`: Mayer `3.26×, p = 2.38e-5`; active `RMSSD` flat `p = 0.32`), plus a dual-lab `N = 122` (`416` blocks, `83.3 h`) EEG confound & `Cartan-DEC` topological wave audit (`0/3` scalar hits replicated, `r(EMG) = +0.962`, cross-continental alpha vortex suppression `0.124×` vs `0.131×, p < 1e-31`).
3. **[Paper 3 — 285-Study Meta-Epidemiology, Botanical Safety & Trial Protocols (PDF, 4 pp)](papers/Paper3_SKY_MetaEpidemiology_Safety_Trial_Protocols.pdf)** ([LaTeX](papers/Paper3_SKY_MetaEpidemiology_Safety_Trial_Protocols.tex))  
   Systematic audit of 285 SKY studies (`104` clean PubMed, `5` quarantined including retracted PMID `30482255` / Retraction `35049463`, `83.8%` independent RCTs, `90.4%` external citations, Simonsohn P-curve `Z = +2.994, p = 0.00138`, median RCT `N = 57` at `47.1%` power), 5 experimental ChEMBL human herb–drug flags in NAOQ19, and 4 turnkey Monte Carlo-powered clinical & wet-lab trial blueprints (`Trials 1–4`).

---

## Publication Figures (`papers/figures/`)

| Figure | Description |
|---|---|
| ![Figure 1](papers/figures/fig1_blood_genomics_pharma.png) | **Fig. 1:** 5-cohort 11,045-gene blood REML (`I² = 0%`), `CellGemma-e4b` 6-cell perturbations (exposing Piperine's NF-κB stress hazard), and Guard `G20` AutoDock Vina TLR2 selectivity. |
| ![Figure 2](papers/figures/fig2_biophysics_hrv.png) | **Fig. 2:** Fast-Kriya alveolar dead-space safety cliff (`Vt = 0.310 L`), barrier-depth phase crossover (`a_base = 0.65..1.45`), and PhysioNet ECG validation (`N = 58`). |
| ![Figure 3](papers/figures/fig3_duallab_eeg_metaepi.png) | **Fig. 3:** Dual-lab EEG replication collapse (`0/3`, `r(EMG) = +0.962`), cross-continental `Cartan-DEC` alpha vortex suppression (`0.124×` vs `0.131×`), and 285-study Simonsohn P-curve. |

---

## Reproducing Every Check Locally

```bash
git clone https://github.com/HemangKumawat/sky-open-science.git
cd sky-open-science
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt

# 1. Run all 8 planted-confound & physics-conservation unit tests
python engine/test_discovery_guards.py

# 2. Run the full 4/4 automated scientific integrity & Lean 4 axiom audit
python engine/integrity_audit.py --require-lean

# 3. Kernel-verify all 25 Lean 4 theorems directly (Lean 4.36.0-rc2, zero Mathlib)
lean proof/CartanDecTopology.lean proof/BiophysicsDeadspace.lean proof/MetaAndConfoundGuards.lean

# 4. Regenerate all 3 publication-grade 300-DPI PNG + vector PDF figures from ./data/
python code/generate_figures.py
```

## Repository Structure

```text
sky-open-science/
├── papers/                 # 3 compiled PDFs, LaTeX sources, verified BibTeX, 300-DPI figures
├── proof/                  # 25 kernel-checked Lean 4 theorems (0 sorryAx, pure Init) + Non-Goals ledger
├── data/                   # 1.2 MB curated JSON/CSV results across all 6 study domains
├── code/                   # Portable Python analysis, biophysical simulation & figure scripts
├── engine/                 # 21 anti-confound guards, claims.json, trust_ledger.json, 4/4 audit
├── docs/                   # Living GitHub Pages interactive portal, llms.txt & downloadable assets
├── croissant.json          # MLCommons Croissant 1.0 JSON-LD metadata
├── DATASET_CARD.md         # Hugging Face Datasets card
├── CITATION.cff            # Standardized repository citation
├── .zenodo.json            # Zenodo DOI minting metadata
└── .github/                # Continuous integrity + Lean 4 CI workflow & peer-review issue form
```

## Living Self-Correction Governance

Every scientific claim is versioned and falsifiable. If you identify an error, confound, typo, or new replication dataset, please follow [CONTRIBUTING.md](CONTRIBUTING.md) or open a [Correction / Peer-Review Issue](https://github.com/HemangKumawat/sky-open-science/issues/new?template=correction-or-review.yml). Every revision must pass `.github/workflows/ci-integrity.yml` (`25` Lean 4 theorems + `8/8` guard tests + `4/4` integrity audit) and is documented in [CHANGELOG.md](CHANGELOG.md).

## Licenses
- **Code & Formal Proofs (`code/`, `engine/`, `proof/`, `docs/`):** MIT License ([LICENSE](LICENSE))
- **Data, Figures & Manuscripts (`data/`, `papers/`):** CC-BY-4.0 ([DATA_LICENSE](DATA_LICENSE))
