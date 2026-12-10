# SKY Open Science (`v1.3.0`)

**Confound-Audited Multi-Omics, Sea-Level & High-Altitude Biophysics, Dual-Lab EEG/HRV Topology, Viral-vs-Host Structural Pharmacology & 32 Lean 4 Formal Proofs for Sudarshan Kriya Yoga and Ayurvedic Formulations**

[![Integrity Audit](https://img.shields.io/badge/Integrity%20Audit-4%2F4%20PASS-0F5257)](engine/integrity_audit_report.json)
[![Lean 4 Proofs](https://img.shields.io/badge/Lean%204-32%20Theorems%20%C2%B7%200%20sorryAx-0F5257)](proof/README.md)
[![Adversarial Guards](https://img.shields.io/badge/Guards%20G1--G24-10%2F10%20Tests%20PASS-1D4ED8)](engine/test_discovery_guards.py)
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
| Automated 4-Pillar Integrity Audit | `4/4 PASS` (20/20 numeric, 0 silent catches) | [`engine/integrity_audit.py`](engine/integrity_audit.py) |
| Lean 4 Kernel-Checked Formal Proofs | `32 Theorems` (`4` modules, `0 sorryAx`, pure `Init`, CI-gated) | [`proof/README.md`](proof/README.md) · [`proof/`](proof/) |
| Adversarial Guard Unit Tests (`G1`–`G24`) | `10/10 PASS` (planted confounds + physics & altitude laws) | [`engine/test_discovery_guards.py`](engine/test_discovery_guards.py) |
| Crossref + OpenAlex Citation Audit (`claimguard`) | `12/12 OK` (0 mismatches, 0 missing) | [`papers/references.bib`](papers/references.bib) |
| MLCommons Croissant 1.0 & Schema.org JSON-LD | Validated | [`croissant.json`](croissant.json) |
| Zenodo Archive & GitHub Citation Metadata | Ready | [`.zenodo.json`](.zenodo.json) · [`CITATION.cff`](CITATION.cff) |
| Hugging Face Datasets Card | Ready | [`DATASET_CARD.md`](DATASET_CARD.md) |
| AI Agent Discovery (`llms.txt` / `llms-full.txt`) | Live on Pages | [`docs/llms.txt`](docs/llms.txt) · [`docs/llms-full.txt`](docs/llms-full.txt) |

---

## Three Compiled Preprints (`papers/`) & Wave A–D Scientific Expansions (`v1.3.0`)

1. **[Paper 1 — Blood Genomics & Structural Pharmacology (PDF, 5 pp)](papers/Paper1_Blood_Genomics_Structural_Pharmacology.pdf)** ([LaTeX](papers/Paper1_Blood_Genomics_Structural_Pharmacology.tex))  
   Six-cohort human blood transcriptomics (`N = 709`, 6 labs), blind 11,045-gene REML (`XAF1`, `ISG15`, `IFITM3` at `FDR = 0.0066`, `I² = 0%`; `PARP10`, `SMYD5`, `TLR2`), STRING v12 smoothness (`I = +0.445, p = 0.002`), `Zo-1` Eq. 11 cross-cohort transport (`r = +0.728, p = 0.0399`), `Cartan-DEC` protein curvature 2-forms (`TLR2 p = 1.39e-10`, `SMYD5 SET p = 0.0095`), live `CellGemma-e4b` 6-cell replication + K562 CRISPRi knockdowns, and decoy-box-controlled AutoDock Vina 1.2.7 structural docking (Guard `G20`).  
   - **Wave A1 (`v1.3.0`, [`audit_ssiar_telomere_amp_modules.py`](code/blood_genomics/audit_ssiar_telomere_amp_modules.py)):** Blind 10,000-permutation `N = 709` audit of SSIAR molecular claims exposes **honest nulls** for Telomere/Shelterin (`Mony 2024`, `p = 0.706`) and Antioxidant/SOD/NRF2 blood mRNA (`Bhaskar 2023`, `p = 0.177`), catches **Guard `G22` circular module double-dipping** (`p = 0.0041` with `PARP10/SMYD5` vs `p = 0.420` strictly out-of-sample longitudinally, while chronic 15.8y `GSE348248` holds at `p = 0.0342`), and confirms sustained clinical GI (`GSE66824` IBS/IBD) suppression across NF-κB/TLR (`p = 0.0050`), Gut–Brain mucosal (`p = 0.0232`), and `Mony 2025` Day-30 cytoskeletal (`p = 0.0005`) modules.
   - **Wave C (`v1.3.0`, [`run_wave_c_ayurveda_viral_vs_host.py`](code/phytochem_docking/run_wave_c_ayurveda_viral_vs_host.py)):** Pooled inverse-variance meta-analysis of the 2 clean CTRI double-blind placebo-controlled NAOQ19 RCTs (`N = 274`, `PMID 37976809` + *Beni-Suef 2023*, excluding predatory *Fortune Journals* under Guard `G24`): **RT-PCR conversion `−0.669 days` (`95% CI [−1.071, −0.267]`, `I² = 0.0%`, `p = 0.00111`)**, paired with AIIMS Kabasura Kudineer DB-RCT (`PMID 37536025`, `N = 110`) and Guard `G20` dual-mechanism AutoDock Vina docking on SARS-CoV-2 `Mpro` (`7VH8`) & `PLpro` (`7CMD`) vs host `TLR2/SMYD5`.
2. **[Paper 2 — SKY Biophysics, PhysioNet HRV & Dual-Lab EEG Audit (PDF, 4 pp)](papers/Paper2_SKY_Biophysics_DualLab_EEG_HRV.pdf)** ([LaTeX](papers/Paper2_SKY_Biophysics_DualLab_EEG_HRV.tex))  
   Coupled 4-subsystem ODE/SDE model identifying the fast-Kriya alveolar dead-space safety cliff (`Vt = 0.310 L`, `-10.13 mmHg/+100 mL`) and severity-stratified barrier-depth crossover (`a_base = 0.65–1.45`), validated against PhysioNet ECG (`N = 58`: Mayer `3.26×, p = 2.38e-5`; active `RMSSD` flat `p = 0.32`), plus a dual-lab `N = 122` (`416` blocks, `83.3 h`) EEG confound & `Cartan-DEC` topological wave audit (`0/3` scalar hits replicated, `r(EMG) = +0.962`, cross-continental alpha vortex suppression `0.124×` vs `0.131×, p < 1e-31`).  
   - **Wave B (`v1.3.0`, [`simulate_high_altitude_and_modalities.py`](code/biophysics/simulate_high_altitude_and_modalities.py) + [`proof/HighAltitudeGasExchange.lean`](proof/HighAltitudeGasExchange.lean)):** Couples the Alveolar Gas Equation ($P_AO_2$) to dead-space physics across Leh Ladakh (`3,500 m`), proving in Lean 4 (7 new theorems, 0 `sorryAx`) that altitude narrows the safe fast-Kriya corridor by 55% (`110 mL` → `49 mL`), shifts sea-level `0.255 L` below `PAO2 = 50 mmHg` while `+30 mL` (`0.285 L`) stays safe, and collapses the unacclimatized corridor completely above `4,566 m`; adds `Nadi Shodhan` (`61.9×` RSA, `10.3×` CSF) & `Yoga Nidra` into a unified 8-protocol benchmark.
3. **[Paper 3 — 285-Study Meta-Epidemiology, Botanical Safety & Trial Protocols (PDF, 4 pp)](papers/Paper3_SKY_MetaEpidemiology_Safety_Trial_Protocols.pdf)** ([LaTeX](papers/Paper3_SKY_MetaEpidemiology_Safety_Trial_Protocols.tex))  
   Systematic audit of 285 SKY studies (`104` clean PubMed, `5` quarantined including retracted PMID `30482255` / Retraction `35049463`, `83.8%` independent RCTs, `90.4%` external citations, Simonsohn P-curve `Z = +2.994, p = 0.00138`, median RCT `N = 57` at `47.1%` power), 5 experimental ChEMBL human herb–drug flags in NAOQ19, and 4 turnkey Monte Carlo-powered clinical & wet-lab trial blueprints (`Trials 1–4`).  
   - **Waves A2 & D2 (`v1.3.0`, [`audit_ssiar_unified_ecosystem.py`](code/meta_epidemiology/audit_ssiar_unified_ecosystem.py) + [`wave_d_modality_audits.py`](code/meta_epidemiology/wave_d_modality_audits.py)):** Guard-`G24` stratified union of SSIAR's 258-study catalog + PubMed (**231 Tier-1 Clean across 10 modalities**, **14 Tier-2 preprints/protocols**, **25 Tier-3 quarantined** incl. 20 predatory/OMICS records, 1 mislabeled systematic review fixed, 2 Google-redirect URLs cleaned; expanded SKY Simonsohn P-curve `Z = +3.704, p = 0.000106`), plus fit-for-purpose audits for P300 ERPs, Prajñā pediatric audiology blinding (`ABR/OAE`), and IKS Yagna indoor `PM2.5` aerosol physics (`104–237×` WHO 24h limit in closed rooms).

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

# 1. Run all 10 planted-confound & physics-conservation unit tests
python engine/test_discovery_guards.py

# 2. Run the full 4/4 automated scientific integrity & Lean 4 axiom audit
python engine/integrity_audit.py --require-lean

# 3. Kernel-verify all 32 Lean 4 theorems directly (Lean 4.36.0-rc2, zero Mathlib)
lean proof/CartanDecTopology.lean proof/BiophysicsDeadspace.lean proof/HighAltitudeGasExchange.lean proof/MetaAndConfoundGuards.lean

# 4. Regenerate all 3 publication-grade 300-DPI PNG + vector PDF figures from ./data/
python code/generate_figures.py
```

## Repository Structure

```text
sky-open-science/
├── papers/                 # 3 compiled PDFs, LaTeX sources, verified BibTeX, 300-DPI figures
├── proof/                  # 32 kernel-checked Lean 4 theorems (4 modules, 0 sorryAx) + Non-Goals ledger
├── data/                   # Curated JSON/CSV results across all study domains + Wave A-D expansions
├── code/                   # Portable Python analysis, sea-level/high-altitude simulation & docking scripts
├── engine/                 # 24 anti-confound guards (G1-G24), claims.json, trust_ledger.json, 4/4 audit
├── docs/                   # Living GitHub Pages interactive portal, llms.txt & downloadable assets
├── croissant.json          # MLCommons Croissant 1.0 JSON-LD metadata
├── DATASET_CARD.md         # Hugging Face Datasets card
├── CITATION.cff            # Standardized repository citation
├── .zenodo.json            # Zenodo DOI minting metadata
└── .github/                # Continuous integrity + Lean 4 CI workflow & peer-review issue form
```

## Living Self-Correction Governance

Every scientific claim is versioned and falsifiable. If you identify an error, confound, typo, or new replication dataset, please follow [CONTRIBUTING.md](CONTRIBUTING.md) or open a [Correction / Peer-Review Issue](https://github.com/HemangKumawat/sky-open-science/issues/new?template=correction-or-review.yml). Every revision must pass `.github/workflows/ci-integrity.yml` (`32` Lean 4 theorems + `10/10` guard tests + `4/4` integrity audit) and is documented in [CHANGELOG.md](CHANGELOG.md).

## Licenses
- **Code & Formal Proofs (`code/`, `engine/`, `proof/`, `docs/`):** MIT License ([LICENSE](LICENSE))
- **Data, Figures & Manuscripts (`data/`, `papers/`):** CC-BY-4.0 ([DATA_LICENSE](DATA_LICENSE))
