# Changelog

All notable scientific updates, peer-review corrections, replication results, and new anti-confound guards are tracked here under semantic versioning (`vMAJOR.MINOR.PATCH`). Every release must pass the automated `4/4` integrity audit (`engine/integrity_audit.py`) and all `8/8` adversarial guard unit tests (`engine/test_discovery_guards.py`).

## [1.3.0] - 2026-12-10

### Added
- **Wave A1 — Blind `N = 709` Audit of Newly Cataloged SSIAR Molecular Claims (`code/blood_genomics/audit_ssiar_telomere_amp_modules.py`):** 10,000-draw matched-size permutation test across all `11,045` shared blood genes exposing honest nulls for Telomere/Shelterin (`Mony 2024`, `p = 0.706`) and Antioxidant/SOD/NRF2 blood mRNA (`Bhaskar 2023`, `p = 0.177`), codifying **Guard `G22`** (anti-circular module validation: removing prior hits `PARP10/SMYD5` shifts longitudinal NF-κB brakes from `p = 0.0041` to strict out-of-sample `p = 0.420`, while chronic 15.8y `GSE348248` still holds at `p = 0.0342`), and confirming strong sustained suppression in clinical GI disease (`GSE66824` IBS/IBD: NF-κB/TLR `p = 0.0050`, Gut–Brain mucosal `p = 0.0232`, `Mony 2025` Day-30 cytoskeletal `p = 0.0005`).
- **Wave A2 — Guard-`G24` Unified 10-Modality SSIAR 258 + PubMed Ecosystem Audit (`code/meta_epidemiology/audit_ssiar_unified_ecosystem.py`):** Clean 3-tier union (**231 Tier-1 Clean** across 10 AoL modalities incl. 16 newly recovered clean RCTs, **14 Tier-2 preprints/protocols**, **25 Tier-3 quarantined** incl. 20 predatory/OMICS publishers inside SSIAR, 1 mislabeled systematic review fixed, 2 Google-redirect URLs cleaned; expanded SKY Simonsohn P-curve `Z = +3.704, p = 0.000106`).
- **Wave B — High-Altitude Hypoxia (`3,500 m` Leh) Biophysics + Unified 8-Protocol ODE + 7 New Lean 4 Proofs (`proof/HighAltitudeGasExchange.lean`):** Brings formal proofs to **32 kernel-checked Lean 4 theorems across 4 modules (`0 sorryAx`)**, proving that altitude narrows the safe fast-Kriya corridor (`110 mL` at sea level → `49 mL` at Leh `3,500 m`, where sea-level `0.255 L` falls below `PAO2 = 50 mmHg` while `+30 mL` `0.285 L` stays safe → `0 mL` unacclimatized collapse above `4,566 m`); adds `Nadi Shodhan` (`61.9×` RSA, `10.3×` CSF) & `Yoga Nidra` to the 70-minute coupled ODE/SDE benchmark (**Guard `G23`**).
- **Wave C — NAOQ19 & Kabasura Kudineer DB-RCT Meta-Analysis + SARS-CoV-2 `Mpro`/`PLpro` vs Host Dual-Mechanism Vina Docking (`code/phytochem_docking/run_wave_c_ayurveda_viral_vs_host.py`):** Pooled inverse-variance meta-analysis across the 2 clean CTRI NAOQ19 placebo DB-RCTs (`N = 274`, `PMID 37976809` + *Beni-Suef 2023*, excluding predatory *Fortune Journals* under Guard `G24`): RT-PCR conversion `−0.669 days` (`95% CI [−1.071, −0.267]`, `I² = 0.0%`, `p = 0.00111`), paired with 64 Guard `G20` decoy-box AutoDock Vina 1.2.7 dockings into `Mpro` (`7VH8`) and `PLpro` (`7CMD`) vs host `TLR2/SMYD5`.
- **Wave D — `Pillai 2026` LOSO-CV EMG-Ablation EEG Benchmark (`N = 122`) + Fit-for-Purpose Modality Audits (`code/eeg_topology/benchmark_pillai2026_losocv_emg_ablation.py`, `code/meta_epidemiology/wave_d_modality_audits.py`):** Proves `30–90 Hz` EMG ablation drops `ds003969` (`N = 98`) MLP classification by `−11.2%` (`AUC 0.776 → 0.629`), while EMG-free `Cartan-DEC` topology beats `<30 Hz` spectral features on both continents (`AUC 0.738 vs 0.629` India; `0.618 vs 0.431` Toulouse, where `Age only` hits `0.708`), plus quantitative audits for P300 ERPs, Prajñā pediatric audiology blinding (`ABR/OAE`), IKS Yagna indoor `PM2.5` aerosol physics (`104–237×` WHO 24h), and 3 Wave E open-science data-exchange targets (`Mony 2025`, `Pillai 2026`, `Garg 2024`).
- **24 Active Guards (`G1–G24`) & 10/10 Adversarial CI Guard Tests + 5 Upgraded Interactive OWID Portal Views.**

## [1.2.0] - 2026-12-09

### Added
- **Lean 4 Kernel-Verified Formal Proofs (`proof/`, 25 Theorems, `0 sorryAx`, Lean `4.36.0-rc2` core `Init` only):**
  - `proof/CartanDecTopology.lean` (10 theorems): discrete 1-form antisymmetry, global $U(1)$ reference-gauge invariance, Discrete Stokes' Theorem (`d² = 0`), planar zero-vorticity law, **Lattice $U(1)$ Topological Charge Quantization** (`Ω_f ∈ {-2M, 0, +2M}` / vortex charge `q ∈ {-1, 0, +1}`), and exact **64-to-64 BioSemi ABC → 10-20 bijection** (`A1=Fp1`, `B16=Cz`, `A31=Pz`).
  - `proof/BiophysicsDeadspace.lean` (7 theorems): anatomical dead-space cutoff, strict monotonicity of alveolar ventilation, exact strict anti-monotonicity of steady-state $PaCO_2$, closed-form `iff` safety threshold `V_crit`, cadence-shrinking safe tidal-volume law, and concrete fast-Kriya safety separation at exact `simulate_sky_dynamics.py` constants (`f = 0.95 Hz`, `V_D = 0.15 L`, `K = 863/4`).
  - `proof/MetaAndConfoundGuards.lean` (8 theorems): Guard `G1` globin CPM poisoning & depletion restoration, Guard `G20` decoy-box heavy-atom bias cancellation & Ligand Efficiency size invariance, `Zo-1` Eq. 11 identity & transitive groupoid transport (`arXiv:2612.04139`), and Guard `G16` Simonsohn P-curve strict monotonicity & exact half-curve boundary.
  - `proof/README.md`: explicit **Honest Non-Goals Boundary Ledger** distinguishing kernel-proved mathematics from empirical biology/clinical trials.
- **Automated Lean 4 Kernel & `#print axioms` CI Gate:** Upgraded Pillar 2 of `engine/integrity_audit.py` (`--require-lean`) and `.github/workflows/ci-integrity.yml` to compile and axiom-audit every `proof/*.lean` module on every push.

## [1.1.0] - 2026-12-09

### Added
- **Our World in Data–Inspired Interactive Open-Science Portal (`https://hemang.science/sky-open-science/`):** Clean-room MIT interactive data explorer (`docs/styles.css`, `docs/explorer-core.js`, `docs/explorer-charts.js`) across all 5 research pillars with `Chart | Table | Sources & Guards | Download CSV / SVG / Copy <iframe> Embed` controls and standalone `?embed=<blood|biophysics|eeg|pharma|meta>` iframe mode.
- **Live Browser Search Across All 11,045 Shared Human Blood Genes:** Native browser `DecompressionStream('gzip')` loader on `docs/assets/data/gene_level_5cohort_REML_meta.csv.gz` enabling instant 6-laboratory per-cohort $t$-statistic inspection for any human gene symbol.
- **Interactive Clinical Trial Power Calculator, Dual-Lab EEG Switcher, and Multi-Pocket AutoDock Vina / CellGemma Explorer.**

### Fixed
- **Strict RFC-8259 JSON Compliance:** Sanitized non-standard `NaN` values in `meta_epidemiology_audit_285.json` to `null` and upgraded Pillar 4 of `engine/integrity_audit.py` to fail CI on any future `NaN`/`Infinity` JSON tokens.

## [1.0.0] - 2026-12-08

### Added
- **Three compiled LaTeX/PDF preprints** (`papers/Paper1..3.pdf`) with `300 DPI` PNG and vector PDF multi-panel figures (`papers/figures/fig1..3`).
- **Curated reproducible datasets (`data/`, 1.2 MB):**
  - Six-cohort blood transcriptomics (`N = 709`) and blind 11,045-gene 5-cohort REML meta-analysis (`XAF1`, `ISG15`, `IFITM3` at `FDR = 0.0066`, `I² = 0%`).
  - `Cartan-DEC` protein curvature 2-forms (`TLR2 p = 1.39e-10`, `SMYD5 SET p = 0.0095`), live `CellGemma-e4b` 6-cell replication + K562 CRISPRi knockdowns, ChEMBL human safety atlas (5 enzyme/transporter flags), and decoy-box-controlled AutoDock Vina 1.2.7 docking (`78` runs, Guard `G20`).
  - Coupled 4-subsystem SKY biophysical ODE/SDE phase diagrams (`Vt = 0.310 L` dead-space cliff; `a_base = 0.65..1.45` barrier-depth crossover) and PhysioNet ECG HRV validation (`N = 58`).
  - Dual-lab EEG confound audit (`N = 122`, `416` blocks = `83.3 h`) across scalar criticality (`0/3` replicated, `r(EMG) = +0.962`) and `Cartan-DEC` cortical traveling waves (`0.124x` Toulouse vs `0.131x` India vortex suppression, `p < 1e-31`).
  - 285-study SKY meta-epidemiology audit (Simonsohn P-curve `Z = +2.994, p = 0.00138`, `83.8%` independent RCTs, median `N = 57`), `DosePFN` site-free audit, and four 2,000-run Monte Carlo clinical/wet-lab trial power protocols.
- **Self-auditing verification engine (`engine/`):** `21` empirically learned anti-confound guards (`G1`–`G21`), `8/8` adversarial unit tests, `4/4` integrity audit harness, and `12/12` Crossref/OpenAlex `claimguard` verified bibliography (`papers/references.bib`).
- **AI-native & open-science publishing standards:** MLCommons `croissant.json`, `DATASET_CARD.md`, `CITATION.cff`, `.zenodo.json`, `docs/llms.txt`, `docs/llms-full.txt`, Schema.org JSON-LD, interactive GitHub Pages scientific portal (`docs/index.html`), and GitHub Actions CI + structured correction issue template.
