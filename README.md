# SKY Open Science (`v2.1.0`)

**Confound-Audited Multi-Omics (`N=711` Deconvolution & Cis-eQTL Mendelian Randomization), 2.0 ns Explicit-Water TIP3P GPU MD, 3-Continent Cross-Hardware EEG & Breath-to-Cortex PDE + 50 Lean 4 Formal Proofs for Sudarshan Kriya Yoga and Ayurvedic Formulations**

[![Integrity Audit](https://img.shields.io/badge/Integrity%20Audit-4%2F4%20PASS-0F5257)](engine/integrity_audit_report.json)
[![Lean 4 Proofs](https://img.shields.io/badge/Lean%204-50%20Theorems%20%C2%B7%200%20sorryAx-0F5257)](proof/README.md)
[![Adversarial Guards](https://img.shields.io/badge/Guards%20G1--G30-16%2F16%20Tests%20PASS-1D4ED8)](engine/test_discovery_guards.py)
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
| Automated 4-Pillar Integrity Audit | `4/4 PASS` (27/27 numeric, 0 silent catches) | [`engine/integrity_audit.py`](engine/integrity_audit.py) |
| Lean 4 Kernel-Checked Formal Proofs | `50 Theorems` (`7` modules, `0 sorryAx`, pure `Init`, CI-gated) | [`proof/README.md`](proof/README.md) · [`proof/`](proof/) |
| Adversarial Guard Unit Tests (`G1`–`G30`) | `16/16 PASS` (planted confounds, MR, TIP3P Kabsch, EGI DEC & physics laws) | [`engine/test_discovery_guards.py`](engine/test_discovery_guards.py) |
| Immutable Falsification Ledger (`F1`–`F7`) | `7/7 SUPPORTED` (SHA-256 pre-registered, CORAL-sealed holdouts) | [`engine/frontier_v2_falsification_ledger.json`](engine/frontier_v2_falsification_ledger.json) |
| Crossref + OpenAlex Citation Audit (`claimguard`) | `12/12 OK` (0 mismatches, 0 missing) | [`papers/references.bib`](papers/references.bib) |
| MLCommons Croissant 1.0 & Schema.org JSON-LD | Validated | [`croissant.json`](croissant.json) |
| Zenodo Archive & GitHub Citation Metadata | Ready | [`.zenodo.json`](.zenodo.json) · [`CITATION.cff`](CITATION.cff) |
| Hugging Face Datasets Card | Ready | [`DATASET_CARD.md`](DATASET_CARD.md) |
| AI Agent Discovery (`llms.txt` / `llms-full.txt`) | Live on Pages | [`docs/llms.txt`](docs/llms.txt) · [`docs/llms-full.txt`](docs/llms-full.txt) |

---

## Frontier Causal, Structural & Mechanistic Science (`v2.0–v2.1`) & Three Preprints (`papers/`)

Executed under an immutable SHA-256 pre-registered falsification & CORAL-sealed grader architecture ([`engine/falsification_loop.py`](engine/falsification_loop.py), synthesizing patterns from `simjecture`, `CORAL`, `ShinkaEvolve`, and `K-Dense Scientific Skills`, **7/7 `SUPPORTED`**):

- **Frontier F5 (`v2.1.0`) — Two-Sample Cis-eQTL Mendelian Randomization & Bayesian Colocalization ([`run_f5_twosample_cis_mr.py`](code/blood_genomics/run_f5_twosample_cis_mr.py) + [`proof/MendelianRandomizationGuards.lean`](proof/MendelianRandomizationGuards.lean), Guard `G28`):** Queries Open Targets v4 SuSiE fine-mapped blood/immune cis-eQTLs & GWAS colocalisation across 10 SKY blood hubs: **Guard `G28` rejects `179` LD-confounded (`PP.H3`) pairs** (`93` on `ISG15`, `72` on `PARP10`) while proving **`9/10` hubs carry Steiger-passed colocalized traits (`PP.H4 ≥ 0.75`, `116` unique pairs, `24` exact lead-variant Wald MR hits)**: `OAS1` → COVID-19 severity (`β_MR = -0.0897`, `PP.H4 = 0.967, F = 935.2`), `PARP10` (`rs11544989`, `F = 253.1`) → Waist circumference adj BMI (`β_MR = -0.013, p = 1.33e-9, PP.H4 = 1.00`) & Medium HDL (`+0.024, PP.H4 = 1.00`), `APOBEC3A` (`rs12628403`, `F = 278.3`) → Breast cancer (`-0.093, p = 1.08e-11, PP.H4 = 1.00`), `MX1` → circulating Mx1 protein (`+1.207, p = 4.56e-38, PP.H4 = 1.00`), and `TNFAIP3` → Eosinophils & Type 1 Diabetes (`PP.H4 = 1.00/0.999`). Six new Lean 4 theorems formally prove Wald unbiasedness, pleiotropy bias, Stock–Yogo `F ≥ 10`, IVW consistency, and Steiger monotonicity.
- **Frontier F6 (`v2.1.0`) — 2.0 ns Explicit-Water TIP3P + 0.15 M NaCl PME NPT OpenMM GPU MD & Covalent Costunolide–KEAP1 ([`run_f6_explicit_tip3p_and_covalent_md.py`](code/phytochem_docking/run_f6_explicit_tip3p_and_covalent_md.py), Guard `G29`):** Across `8.0` cumulative ns (`82,745` explicit TIP3P waters, `300 K / 1.0 bar` on RTX 5070 Ti), **`Apigenin` locks into SARS-CoV-2 `Mpro` (`7VH8`) at sub-angstrom `eq_RMSD = 0.934 ± 0.162 Å`** (`100%` contact, `4.76` direct H-bonds + `3.12` explicit TIP3P water-bridged H-bonds, `Cys145 = 3.40 Å`), and the **covalent Michael adduct `Costunolide–Cys151` in human `KEAP1 BTB` (`4CXI`)** stabilizes cleanly in the hydrophobic groove (`eq_RMSD = 1.68 ± 0.64 Å`, `100%` contact, thioether `S_γ–C_β` locked at `1.83 Å`), while `Apigenin` is more mobile in open `IKKβ` (`3.48 ± 1.04 Å`) and non-selective negative control `Echitamine` remains kinetically trapped at `2.10 ± 0.36 Å` (`2.3×` looser & `2.0×` fewer direct H-bonds than `Apigenin`), codifying Guard `G29`.
- **Frontier F7 (`v2.1.0`) — 3-Continent Cross-Hardware EEG Replication (`USA OpenNeuro ds006466`, EGI 65-ch) & Simultaneous Resp-EEG Locking ([`run_f7_multilab_resp_eeg_locking.py`](code/eeg_topology/run_f7_multilab_resp_eeg_locking.py), Guard `G30`):** Streaming `64` unseen USA EGI 65-ch Geodesic EEG recordings (`N = 16` paired subjects, USC HeartBEAM, CC0) replicates `Cartan-DEC` alpha vortex suppression on a **3rd continent & completely different hardware (`0.0957 ± 0.0257×, p = 7.97e-25`, `PGD +0.2083, p = 1.27e-11`, bringing total to `N = 138`)**, proves an **experimental double dissociation** — completely invariant (`p = 0.668`) despite a **`72×` threat-of-shock `60–90 Hz` EMG surge (`p = 3.89e-11`)**, yet cleanly sensitive to Eyes Closed vs Eyes Open (`0.0967× vs 0.1056×, t = -2.51, p = 0.0242`) — and on India `ds003969` (`N = 74`, `292` simultaneous BioSemi Resp-Belt + EEG blocks) demonstrates **within-subject EMG-partialed breath-rate → cortical traveling-wave locking (`r = -0.1921, p = 0.000967`: slower breathing increases alpha PGD coherence, matching Frontier F4's Kuramoto PDE)**.

- **Frontier F1 — `N = 711` 6-Cohort Bulk Blood Single-Cell Deconvolution ([`audit_f1_blood_deconvolution_N709.py`](code/blood_genomics/audit_f1_blood_deconvolution_N709.py) + [`proof/DeconvolutionConfoundGuard.lean`](proof/DeconvolutionConfoundGuard.lean), Guard `G25`):** Unified 6-lineage NNLS immune deconvolution (`r = 0.812` vs authors' CIBERSORTx on `GSE174083`; Guard `G25` eliminates `98.7%` of planted `+15%` monocyte demargination false positives) proves intracellular reprogramming survives cell-proportion adjustment (`Type-I IFN Z = +2.17, p = 0.0001`; `ISG15 +4.12`; `PARP10 +2.49`; sealed chronic SKY `GSE348248` NF-κB brakes strengthen to `p = 0.0211`, `NFKBIA t = +3.16`), discovers that `GSE174083`'s `+2.30%` neutrophil rise (`p = 0.00024`) was *masking* true intracellular `TLR2` suppression (`Z: -3.92 → -4.53, p = 5.9e-6`) and full `NF-κB/TLR` suppression (`p = 0.0246`), and exposes clinical IBS/IBD `NF-κB` shift as cell-composition-driven (`-0.417 → +0.009`).
- **Frontier F2 — Human Genetic Causality & LoF Safety Constraint ([`audit_f2_human_genetics_causality.py`](code/blood_genomics/audit_f2_human_genetics_causality.py), Guard `G26`):** Live Open Targets + GTEx V2 + gnomAD v4 audit across 12 deconvolution-verified SKY hubs strips `159` literature-only text-mining hits yet verifies **12/12** hubs carry hard human genetics (`NFKBIA` GWAS hits Psoriasis `0.863` & Crohn's `0.839`; `OAS1` COVID-19 `0.856`; `TNFAIP3` Mendelian Behçet-like autoinflammation `LOEUF = 0.217, pLI = 1.00`), **8/12** carry Whole Blood cis-eQTL MR instruments (`PARP10`: `443` eQTLs), and **`TLR2`** (`LOEUF = 1.442`, `Phase 2/3 Clinical`, `152×` blood-vs-brain TPM) is the #1 genetically de-risked peripheral target.
- **Frontier F3 — Covalent Michael-Acceptor Geometry, H-Relaxed Strain & OpenMM 300 K GPU MD ([`run_f3_covalent_and_openmm_md.py`](code/phytochem_docking/run_f3_covalent_and_openmm_md.py)):** 3-receptor reactive-cysteine docking (`Mpro Cys145`, `IKKβ Cys179`, `KEAP1 Cys151`) + `200 ps` OpenMM `300 K` MD (`AMBER14` + `OpenFF Sage 2.2.0` + `NAGL` AM1-BCC + `GBSA-OBC2`) proves ONLY **`Apigenin`** (`eq_RMSD = 2.80 Å`, `0.6 kcal/mol` strain, `100%` contact, `Cys145 = 3.01 Å`) and FDA positive control **`Nirmatrelvir`** (`2.98 Å`, `d = 3.89 Å`) stay stably bound under thermal motion, falsifying rigid Vina's #1 scorer **`Withaferin A`** (`-8.08 kcal/mol` → `7.16 Å` RMSD dissociation!) and high-strain **`Curcumin`** (`32.1 kcal/mol` → `5.43 Å`), while **`Costunolide`** pre-organizes cleanly at **`KEAP1 Cys151`** (`4.56 Å`, `3.2 kcal/mol` strain).
- **Frontier F4 — Coupled Breath-to-Cortex 2D Spherical Kuramoto PDE ([`run_f4_coupled_breath_cortex_pde.py`](code/eeg_topology/run_f4_coupled_breath_cortex_pde.py) + [`proof/NeuralFieldVortexCoupling.lean`](proof/NeuralFieldVortexCoupling.lean), Guard `G27`):** ShinkaEvolve evolutionary discovery on India `ds003969` (`N = 98`, `102` candidates) predicts **CORAL-sealed Toulouse `ds001787` (`N = 24`, 1 eval)** with `MAE = 0.0817` vs uncoupled null `0.3530` (`4.3×` improvement, `PGD MAE = 0.0430`), and a zero-parameter 20-seed breath-frequency sweep shows monotonic cortical vortex annihilation peaking at **`0.10 Hz` resonant slow breathing (`0.200×`, `-55.6%` vs `0.25 Hz` rest, `-58.3%` vs uncoupled; PGD `2.76×`)**, matching our Lean 4 cadence-ordering proof.

### Three Compiled Preprints (`papers/`) & Wave A–D Expansions (`v1.0–v1.3`)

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

# 1. Run all 16 planted-confound, MR, TIP3P, EGI-DEC & physics-conservation unit tests
python engine/test_discovery_guards.py

# 2. Run the full 4/4 automated scientific integrity & Lean 4 axiom audit
python engine/integrity_audit.py --require-lean

# 3. Kernel-verify all 50 Lean 4 theorems across 7 modules (Lean 4.36.0-rc2, zero Mathlib)
lean proof/CartanDecTopology.lean proof/BiophysicsDeadspace.lean proof/HighAltitudeGasExchange.lean proof/MetaAndConfoundGuards.lean proof/DeconvolutionConfoundGuard.lean proof/NeuralFieldVortexCoupling.lean proof/MendelianRandomizationGuards.lean

# 4. Regenerate all 3 publication-grade 300-DPI PNG + vector PDF figures from ./data/
python code/generate_figures.py
```

## Repository Structure

```text
sky-open-science/
├── papers/                 # 3 compiled PDFs, LaTeX sources, verified BibTeX, 300-DPI figures
├── proof/                  # 50 kernel-checked Lean 4 theorems (7 modules, 0 sorryAx) + Non-Goals ledger
├── data/                   # Curated JSON/CSV results across Waves A-D & Frontiers F1-F7
├── code/                   # Portable Python analysis, OpenMM MD, breath->cortex PDE & docking scripts
├── engine/                 # 27 anti-confound guards (G1-G27), sealed falsification loop, claims, 4/4 audit
├── docs/                   # Living GitHub Pages interactive portal, llms.txt & downloadable assets
├── croissant.json          # MLCommons Croissant 1.0 JSON-LD metadata
├── DATASET_CARD.md         # Hugging Face Datasets card
├── CITATION.cff            # Standardized repository citation
├── .zenodo.json            # Zenodo DOI minting metadata
└── .github/                # Continuous integrity + Lean 4 CI workflow & peer-review issue form
```

## Living Self-Correction Governance

Every scientific claim is versioned and falsifiable. If you identify an error, confound, typo, or new replication dataset, please follow [CONTRIBUTING.md](CONTRIBUTING.md) or open a [Correction / Peer-Review Issue](https://github.com/HemangKumawat/sky-open-science/issues/new?template=correction-or-review.yml). Every revision must pass `.github/workflows/ci-integrity.yml` (`44` Lean 4 theorems + `13/13` guard tests + `docs/*.js` syntax check + `4/4` integrity audit) and is documented in [CHANGELOG.md](CHANGELOG.md).

## Licenses
- **Code & Formal Proofs (`code/`, `engine/`, `proof/`, `docs/`):** MIT License ([LICENSE](LICENSE))
- **Data, Figures & Manuscripts (`data/`, `papers/`):** CC-BY-4.0 ([DATA_LICENSE](DATA_LICENSE))
