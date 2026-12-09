# Changelog

All notable scientific updates, peer-review corrections, replication results, and new anti-confound guards are tracked here under semantic versioning (`vMAJOR.MINOR.PATCH`). Every release must pass the automated `4/4` integrity audit (`engine/integrity_audit.py`) and all `8/8` adversarial guard unit tests (`engine/test_discovery_guards.py`).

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
