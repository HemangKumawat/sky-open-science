# SKY Open Science (`v3.0.0`)

**Full-Text Forensic Meta-Epidemiology (`231` Clean / `72` OA XMLs), Multiverse Red-Teaming & `G-COMP1` Convergence, 6-Lab FM-Clean EEG (`N=204`), Zero-Leakage `BioConfound-100`, 7-Module Rust/WASM Workbench (`95 KB`, `51` Exports) & `193` Lean 4 Formal Proofs**

[![Zenodo DOI](https://img.shields.io/badge/DOI-10.5281%2Fzenodo.25654335-0F5257)](https://doi.org/10.5281/zenodo.25654335)
[![Integrity Audit](https://img.shields.io/badge/Integrity%20Audit-4%2F4%20PASS-0F5257)](engine/integrity_audit_report.json)
[![Lean 4 Proofs](https://img.shields.io/badge/Lean%204-193%20Theorems%20%C2%B7%2010%20Modules-0F5257)](proof/README.md)
[![Adversarial Guards](https://img.shields.io/badge/Guards%20G1--G36-23%2F23%20Tests%20PASS-1D4ED8)](engine/test_discovery_guards.py)
[![BioConfound-100](https://img.shields.io/badge/BioConfound--100-MCC%20%2B1.00%20vs%20Naive%20--0.56-0F5257)](benchmarks/bioconfound100/README.md)
[![Rust/WASM](https://img.shields.io/badge/Rust%2FWASM-95%20KB%20%C2%B7%2051%20Exports-1D4ED8)](rust/sky-core)
[![Croissant 1.0](https://img.shields.io/badge/MLCommons-Croissant%201.0-1D4ED8)](croissant.json)
[![License: MIT / CC-BY-4.0](https://img.shields.io/badge/License-MIT%20%2F%20CC--BY--4.0-475569)](LICENSE)

![Release v3.0.0 synthesis: Full-text modality-stratified forest plot, BioConfound-100 leaderboard, and 6-lab N=204 EEG replication](papers/figures/fig5_v3_forensic_multiverse_6lab.png)

- **Living Interactive Data Explorer, 11,045-Gene Search & 7-Module Rust/WASM Workbench:** https://hemang.science/sky-open-science/ (jump straight to [`#wasm-lab`](https://hemang.science/sky-open-science/#wasm-lab) or embed via `?embed=blood|biophysics|eeg|pharma|meta|wasm-lab`)
- **Permanent CERN Zenodo DOI:** https://doi.org/10.5281/zenodo.25654335 (`https://zenodo.org/records/25654335`)
- **Hugging Face Datasets:** [`Menace6699/sky-open-science`](https://huggingface.co/datasets/Menace6699/sky-open-science) · [`Menace6699/bioconfound-30`](https://huggingface.co/datasets/Menace6699/bioconfound-30) · [`Menace6699/bioconfound-100`](https://huggingface.co/datasets/Menace6699/bioconfound-100)
- **AI Agent Manifests:** [`docs/llms.txt`](docs/llms.txt) · [`docs/llms-full.txt`](docs/llms-full.txt) · [`croissant.json`](croissant.json) · [`engine/claims.json`](engine/claims.json)
- **Challenge a Claim / Propose an Edit:** [Open a Correction or Peer-Review Issue](https://github.com/HemangKumawat/sky-open-science/issues/new?template=correction-or-review.yml)

### Verification & Open-Science Compatibility Matrix

| Surface / Standard | Status | Artifact |
|---|---|---|
| Automated 4-Pillar Integrity Audit | `4/4 PASS` (35/35 numeric, 0 silent catches) | [`engine/integrity_audit.py`](engine/integrity_audit.py) |
| Lean 4 Kernel-Checked Formal Proofs | `193 Theorems` (`10` modules, `0 sorryAx`, `10/10` `allsci lean-axiom-audit`) | [`proof/README.md`](proof/README.md) · [`proof/`](proof/) |
| Adversarial Guard Unit Tests (`G1`–`G36`) | `23/23 PASS` + `11/11` Lean/WASM parity pytests | [`engine/test_discovery_guards.py`](engine/test_discovery_guards.py) · [`tests/test_v3_lean_rust_parity.py`](tests/test_v3_lean_rust_parity.py) |
| `BioConfound-100` & `BioConfound-30` Benchmarks | `100/100` zero-stub (`MCC +1.000` vs Naive `-0.564`; TF-IDF text-leakage `-0.165`) | [`benchmarks/bioconfound100/`](benchmarks/bioconfound100/README.md) · [`benchmarks/bioconfound30/`](benchmarks/bioconfound30/README.md) |
| Zero-Unsafe 7-Module Rust/WASM Workbench | `95 KB`, `51` exports (`clippy -D warnings` clean, `<1e-10` SciPy parity) | [`rust/sky-core/`](rust/sky-core) · [`docs/assets/sky_core.wasm`](docs/assets/sky_core.wasm) |
| Immutable Falsification Ledger (`F1`–`F12`) | `12/12` SHA-256 pre-registered contracts adjudicated (incl. honest null `F12A`) | [`engine/frontier_v2_falsification_ledger.json`](engine/frontier_v2_falsification_ledger.json) |
| Full-Text Forensic Audit & Multiverse Red-Team | `72` OA XMLs (`GRIM 124/126`, `statcheck 8.97%`), `G-COMP1` PASS, `26` mutants | [`code/meta_epidemiology/run_t1_fulltext_forensic_audit.py`](code/meta_epidemiology/run_t1_fulltext_forensic_audit.py) · [`code/audit/run_t4_multiverse_redteam.py`](code/audit/run_t4_multiverse_redteam.py) |
| Turnkey OSF Stage-1 Registered Reports | Trials 1–4 JSON templates ready for partner registration | [`protocols/osf-trials/README.md`](protocols/osf-trials/README.md) |
| MLCommons Croissant 1.0 & Schema.org JSON-LD | Validated | [`croissant.json`](croissant.json) |
| Zenodo Archive & GitHub Citation Metadata | Live DOI `10.5281/zenodo.25654335` | [Zenodo Record](https://doi.org/10.5281/zenodo.25654335) · [`.zenodo.json`](.zenodo.json) · [`CITATION.cff`](CITATION.cff) |
| Hugging Face Datasets Cards | Live on HF Hub | [`DATASET_CARD.md`](DATASET_CARD.md) · [`Menace6699/bioconfound-100`](https://huggingface.co/datasets/Menace6699/bioconfound-100) |
| AI Agent Discovery (`llms.txt` / `llms-full.txt`) | Live on Pages | [`docs/llms.txt`](docs/llms.txt) · [`docs/llms-full.txt`](docs/llms-full.txt) |

---

## Release `v3.0.0` Holistic Scientific Upgrades (`T1–T5`, Paper 5)

- **[Paper 5 (`v3.0.0`, PDF, 4 pp)](papers/Paper5_v3_Forensic_Multiverse_BioConfound100_WASM_Lean4.pdf)** ([LaTeX](papers/Paper5_v3_Forensic_Multiverse_BioConfound100_WASM_Lean4.tex)) — Synthesizes Tracks `T1–T5` guided by `All_Science` provenance priors (COBIDAS-MEEG, CONSORT 2025, MINSEQE, `G-COMP1`, `fm-audit`, `lean-axiom-audit`, `audit-ml-code`) and fresh zero-history adversarial evaluators:
  - **T1 Full-Text Forensic Audit (`G33`):** Live Europe PMC/NCBI audit of `231` clean studies (`72` OA XMLs, `212` tables, `50` completed RCTs): `GRIM/GRIMMER 124/126` pass (`0` strict fail), `statcheck 7/78 (8.97%)` inconsistent (`4` both-tail gross decision errors; `5` declared one-tailed tests in `PMC13610385` classified consistent), CONSORT 2025 `56.3%`, `78.0%` (`39/50`) AE omission, and modality-stratified HKSJ meta-analysis separating waitlist/TAU (`k=9, g=+0.758`) from pure SKY/contemplative active controls (`k=4, g=+0.134, HKSJ 95% CI [-0.405, +0.673]`, `Q_b=11.46, p=0.00071`).
  - **T2 `BioConfound-100` (`G36`):** Eliminated all 20 stubs from `BioConfound-30` and shipped `100` zero-stub quantitative confound tasks across 8 domains (`72` traps / `28` positive invariants; `33` Lean-4-backed; Guarded `MCC +1.000` vs Naive `-0.564` & 5-fold TF-IDF zero-data text-leakage adversary `BalAcc 0.416, MCC -0.165`).
  - **T3 `193` Lean 4 Proofs & 7-Module Rust/WASM Workbench:** Added `88` standalone zero-sorry theorems (`ForensicStatsAndDeconv.lean`, `DiscreteHelmholtzAndMR.lean`; `10/10` `allsci lean-axiom-audit`) and expanded `#![forbid(unsafe_code)]` `sky-core` to 7 modules (`95 KB`, `51` WASM exports).
  - **T4 Hostile Multiverse Red-Team, `G-COMP1` & Mutation Testing (`G34`):** Live `allsci multiverse-prior` curves across `M1–M5`, explicit ODE/PDE timestep/mesh convergence closing `G-COMP1`, and 26 guard mutants exposing weak-`F` masking (`M18`, hardened with `weak_F8_sig_wald`).
  - **T5 FM-Clean 6-Lab EEG (`F11`) & Out-of-Sample `F12` (`G35`):** Screened `15/15` OpenNeuro datasets with `allsci fm-audit`, replicated frozen Cartan-DEC across **6 labs / 6 countries / 4 hardware families (`N=204`)** (`ds005385` Germany `0.113× p=6.5e-40`; `ds003775` Norway `0.125× p=5.4e-33`), reported **`HONEST_NULL`** on unseen elderly-MCI blood cohort `GSE108215` (`N=86`, subject-level permutation), and `PARTIALLY_SUPPORTED` on PhysioNet `fantasia` (`N=40`, `935` windows).

---

## Frontier Causal, Structural & Mechanistic Science (`v2.0–v2.2`) & Four Preprints (`papers/`)

Executed under an immutable SHA-256 pre-registered falsification & CORAL-sealed grader architecture ([`engine/falsification_loop.py`](engine/falsification_loop.py), synthesizing patterns from `simjecture`, `CORAL`, `ShinkaEvolve`, and `K-Dense Scientific Skills`, **10/10 `SUPPORTED`**):

- **Frontier F8 (`v2.2.0`) — Multi-Replica Explicit-Water TIP3P PME NPT MD & OpenMM MM-GBSA Free Energy ([`run_f8_mmgbsa_binding_free_energy.py`](code/phytochem_docking/run_f8_mmgbsa_binding_free_energy.py) + [`proof/SingleCellAndFreeEnergyGuards.lean`](proof/SingleCellAndFreeEnergyGuards.lean)):** Across `5.76` cumulative ns (`2 × 0.72 ns`, `60` MM-GBSA snapshots/complex, `21,828–23,328` explicit TIP3P waters), FDA positive control `Nirmatrelvir–Mpro` locks at `ΔG = -39.18 ± 3.68 kcal/mol` (`LE = 1.119, eq_RMSD = 1.43 Å`, `p = 1.17e-18` vs `Echitamine`), host **`Apigenin–TLR2 (2Z7X)`** ranks #1 on free-energy efficiency (`ΔG = -33.44 ± 2.83`, **`LE_GBSA = 1.672`**, beating `Echitamine` on both raw `ΔG` `p = 0.00555` and `LE_GBSA` `p = 1.41e-40`), and compact **`Apigenin–Mpro`** (`ΔG = -29.49`, tight replica `SEM = 0.60`, **`LE_GBSA = 1.474`**, `3.50` direct H-bonds) beats bulky `Echitamine` (`N_heavy = 28`, `LE_GBSA = 1.128`, `2.00` direct H-bonds) by `+30.7%` (`p = 5.69e-24`) even while bulky `Echitamine` shows hydrophobic raw MM-GBSA inflation (`-31.59`), directly confirming our Lean 4 `le_gbsa_compact_dominance` theorem.
- **Frontier F9 (`v2.2.0`) — Single-Cell (`OneK1K`) & Purified Immune-Lineage Cis-eQTL MR ([`run_f9_single_cell_immune_eqtl_mr.py`](code/blood_genomics/run_f9_single_cell_immune_eqtl_mr.py) + [`proof/SingleCellAndFreeEnergyGuards.lean`](proof/SingleCellAndFreeEnergyGuards.lean), Guard `G31`):** Decomposing all 10 SKY blood hubs across Open Targets v4 `sceqtl` and purified leukocyte lineages resolves **`9/10` hubs with `410` Steiger-passed colocalized hits (`PP.H4 ≥ 0.75`) and `44` exact-lead MR estimates** while rejecting **`269` LD-confounded (`PP.H3`) pairs**, cleanly separating **Myeloid Innate** hubs (`PARP10` 229 coloc/10 MR, `APOBEC3A` 16/16 exact myeloid MR, `MX1` 12 coloc, `SMYD5` 10 coloc, `TLR2` 82 myeloid CS / 2 coloc / 0 pleiotropic disease MR) from **Adaptive T-Cell** (`OAS1` 106 coloc/11 MR, `ISG15` 14 `sceqtl`/19 coloc, `TNFAIP3` 9 `sceqtl`/5 coloc) and **Adaptive B-Cell** (`NFKBIA` 11 coloc/4 MR) compartments.
- **Frontier F10 (`v2.2.0`) — 4th-Lab Overnight Clinical Polysomnography & Respiratory Regularity ([`run_f10_sleep_resp_cartan_dec.py`](code/eeg_topology/run_f10_sleep_resp_cartan_dec.py), Guard `G32`):** Streaming `N = 16` full nights (`14,437` clean 30s epochs = **`120.3 h`**) from **`OpenNeuro ds005555`** (Bitbrain BOAS, Zaragoza Spain, Micromed clinical PSG, CC0 — 4th independent lab & 3rd hardware system) replicates `Cartan-DEC` delta topology (`0.511×, p = 1.52e-11`), proves monotonic chin-EMG-adjusted cortical delta coherence rising from Wake (`+0.177`) through N1/N2 into **N3 Slow-Wave Sleep (`+0.247`, vortex `0.424×`; paired N3 > Wake `t = +8.77, p = 8.04e-7`; N3 > REM `t = +4.47, p = 0.00063`)**, and discovers within-night coupling to EMG-partialed thoracic/abdominal **respiratory spectral regularity (`r = +0.145, t = +4.15, p = 0.000855`; N3 > Wake `p = 0.0253`)** despite flat mean breath rate (`p = 0.859`).

- **Frontier F5 (`v2.1.0`) — Two-Sample Cis-eQTL Mendelian Randomization & Bayesian Colocalization ([`run_f5_twosample_cis_mr.py`](code/blood_genomics/run_f5_twosample_cis_mr.py) + [`proof/MendelianRandomizationGuards.lean`](proof/MendelianRandomizationGuards.lean), Guard `G28`):** Queries Open Targets v4 SuSiE fine-mapped blood/immune cis-eQTLs & GWAS colocalisation across 10 SKY blood hubs: **Guard `G28` rejects `179` LD-confounded (`PP.H3`) pairs** (`93` on `ISG15`, `72` on `PARP10`) while proving **`9/10` hubs carry Steiger-passed colocalized traits (`PP.H4 ≥ 0.75`, `116` unique pairs, `24` exact lead-variant Wald MR hits)**: `OAS1` → COVID-19 severity (`β_MR = -0.0897`, `PP.H4 = 0.967, F = 935.2`), `PARP10` (`rs11544989`, `F = 253.1`) → Waist circumference adj BMI (`β_MR = -0.013, p = 1.33e-9, PP.H4 = 1.00`) & Medium HDL (`+0.024, PP.H4 = 1.00`), `APOBEC3A` (`rs12628403`, `F = 278.3`) → Breast cancer (`-0.093, p = 1.08e-11, PP.H4 = 1.00`), `MX1` → circulating Mx1 protein (`+1.207, p = 4.56e-38, PP.H4 = 1.00`), and `TNFAIP3` → Eosinophils & Type 1 Diabetes (`PP.H4 = 1.00/0.999`). Six new Lean 4 theorems formally prove Wald unbiasedness, pleiotropy bias, Stock–Yogo `F ≥ 10`, IVW consistency, and Steiger monotonicity.
- **Frontier F6 (`v2.1.0`) — 2.0 ns Explicit-Water TIP3P + 0.15 M NaCl PME NPT OpenMM GPU MD & Covalent Costunolide–KEAP1 ([`run_f6_explicit_tip3p_and_covalent_md.py`](code/phytochem_docking/run_f6_explicit_tip3p_and_covalent_md.py), Guard `G29`):** Across `8.0` cumulative ns (`82,745` explicit TIP3P waters, `300 K / 1.0 bar` on RTX 5070 Ti), **`Apigenin` locks into SARS-CoV-2 `Mpro` (`7VH8`) at sub-angstrom `eq_RMSD = 0.934 ± 0.162 Å`** (`100%` contact, `4.76` direct H-bonds + `3.12` explicit TIP3P water-bridged H-bonds, `Cys145 = 3.40 Å`), and the **covalent Michael adduct `Costunolide–Cys151` in human `KEAP1 BTB` (`4CXI`)** stabilizes cleanly in the hydrophobic groove (`eq_RMSD = 1.68 ± 0.64 Å`, `100%` contact, thioether `S_γ–C_β` locked at `1.83 Å`), while `Apigenin` is more mobile in open `IKKβ` (`3.48 ± 1.04 Å`) and non-selective negative control `Echitamine` remains kinetically trapped at `2.10 ± 0.36 Å` (`2.3×` looser & `2.0×` fewer direct H-bonds than `Apigenin`), codifying Guard `G29`.
- **Frontier F7 (`v2.1.0`) — 3-Continent Cross-Hardware EEG Replication (`USA OpenNeuro ds006466`, EGI 65-ch) & Simultaneous Resp-EEG Locking ([`run_f7_multilab_resp_eeg_locking.py`](code/eeg_topology/run_f7_multilab_resp_eeg_locking.py), Guard `G30`):** Streaming `64` unseen USA EGI 65-ch Geodesic EEG recordings (`N = 16` paired subjects, USC HeartBEAM, CC0) replicates `Cartan-DEC` alpha vortex suppression on a **3rd continent & completely different hardware (`0.0957 ± 0.0257×, p = 7.97e-25`, `PGD +0.2083, p = 1.27e-11`, bringing total to `N = 138`)**, proves an **experimental double dissociation** — completely invariant (`p = 0.668`) despite a **`72×` threat-of-shock `60–90 Hz` EMG surge (`p = 3.89e-11`)**, yet cleanly sensitive to Eyes Closed vs Eyes Open (`0.0967× vs 0.1056×, t = -2.51, p = 0.0242`) — and on India `ds003969` (`N = 74`, `292` simultaneous BioSemi Resp-Belt + EEG blocks) demonstrates **within-subject EMG-partialed breath-rate → cortical traveling-wave locking (`r = -0.1921, p = 0.000967`: slower breathing increases alpha PGD coherence, matching Frontier F4's Kuramoto PDE)**.

- **Frontier F1 — `N = 711` 6-Cohort Bulk Blood Single-Cell Deconvolution ([`audit_f1_blood_deconvolution_N709.py`](code/blood_genomics/audit_f1_blood_deconvolution_N709.py) + [`proof/DeconvolutionConfoundGuard.lean`](proof/DeconvolutionConfoundGuard.lean), Guard `G25`):** Unified 6-lineage NNLS immune deconvolution (`r = 0.812` vs authors' CIBERSORTx on `GSE174083`; Guard `G25` eliminates `98.7%` of planted `+15%` monocyte demargination false positives) proves intracellular reprogramming survives cell-proportion adjustment (`Type-I IFN Z = +2.17, p = 0.0001`; `ISG15 +4.12`; `PARP10 +2.49`; sealed chronic SKY `GSE348248` NF-κB brakes strengthen to `p = 0.0211`, `NFKBIA t = +3.16`), discovers that `GSE174083`'s `+2.30%` neutrophil rise (`p = 0.00024`) was *masking* true intracellular `TLR2` suppression (`Z: -3.92 → -4.53, p = 5.9e-6`) and full `NF-κB/TLR` suppression (`p = 0.0246`), and exposes clinical IBS/IBD `NF-κB` shift as cell-composition-driven (`-0.417 → +0.009`).
- **Frontier F2 — Human Genetic Causality & LoF Safety Constraint ([`audit_f2_human_genetics_causality.py`](code/blood_genomics/audit_f2_human_genetics_causality.py), Guard `G26`):** Live Open Targets + GTEx V2 + gnomAD v4 audit across 12 deconvolution-verified SKY hubs strips `159` literature-only text-mining hits yet verifies **12/12** hubs carry hard human genetics (`NFKBIA` GWAS hits Psoriasis `0.863` & Crohn's `0.839`; `OAS1` COVID-19 `0.856`; `TNFAIP3` Mendelian Behçet-like autoinflammation `LOEUF = 0.217, pLI = 1.00`), **8/12** carry Whole Blood cis-eQTL MR instruments (`PARP10`: `443` eQTLs), and **`TLR2`** (`LOEUF = 1.442`, `Phase 2/3 Clinical`, `152×` blood-vs-brain TPM) is the #1 genetically de-risked peripheral target.
- **Frontier F3 — Covalent Michael-Acceptor Geometry, H-Relaxed Strain & OpenMM 300 K GPU MD ([`run_f3_covalent_and_openmm_md.py`](code/phytochem_docking/run_f3_covalent_and_openmm_md.py)):** 3-receptor reactive-cysteine docking (`Mpro Cys145`, `IKKβ Cys179`, `KEAP1 Cys151`) + `200 ps` OpenMM `300 K` MD (`AMBER14` + `OpenFF Sage 2.2.0` + `NAGL` AM1-BCC + `GBSA-OBC2`) proves ONLY **`Apigenin`** (`eq_RMSD = 2.80 Å`, `0.6 kcal/mol` strain, `100%` contact, `Cys145 = 3.01 Å`) and FDA positive control **`Nirmatrelvir`** (`2.98 Å`, `d = 3.89 Å`) stay stably bound under thermal motion, falsifying rigid Vina's #1 scorer **`Withaferin A`** (`-8.08 kcal/mol` → `7.16 Å` RMSD dissociation!) and high-strain **`Curcumin`** (`32.1 kcal/mol` → `5.43 Å`), while **`Costunolide`** pre-organizes cleanly at **`KEAP1 Cys151`** (`4.56 Å`, `3.2 kcal/mol` strain).
- **Frontier F4 — Coupled Breath-to-Cortex 2D Spherical Kuramoto PDE ([`run_f4_coupled_breath_cortex_pde.py`](code/eeg_topology/run_f4_coupled_breath_cortex_pde.py) + [`proof/NeuralFieldVortexCoupling.lean`](proof/NeuralFieldVortexCoupling.lean), Guard `G27`):** ShinkaEvolve evolutionary discovery on India `ds003969` (`N = 98`, `102` candidates) predicts **CORAL-sealed Toulouse `ds001787` (`N = 24`, 1 eval)** with `MAE = 0.0817` vs uncoupled null `0.3530` (`4.3×` improvement, `PGD MAE = 0.0430`), and a zero-parameter 20-seed breath-frequency sweep shows monotonic cortical vortex annihilation peaking at **`0.10 Hz` resonant slow breathing (`0.200×`, `-55.6%` vs `0.25 Hz` rest, `-58.3%` vs uncoupled; PGD `2.76×`)**, matching our Lean 4 cadence-ordering proof.

### Four Compiled Preprints (`papers/`) & Wave A–D Expansions (`v1.0–v2.2`)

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
4. **[Paper 4 (`v2.2.0`) — Frontier Causal Genomics, Explicit TIP3P MM-GBSA, 4-Lab EEG/PSG, Rust/WASM & 105 Lean 4 Proofs (PDF)](papers/Paper4_Frontier_Causal_Atomistic_3Continent_Lean4.pdf)** ([LaTeX](papers/Paper4_Frontier_Causal_Atomistic_3Continent_Lean4.tex))  
   Complete synthesis of Waves A–D and Frontiers `F1–F10`, 105 kernel-verified Lean 4 theorems (`8` modules, `0 sorryAx`), zero-unsafe `51 KB` Rust/WASM browser analyzer, `BioConfound-30` benchmark (`Naive 0/30` vs `Guarded 30/30`), and turnkey OSF Stage-1 clinical trial packages (`protocols/osf-trials/`).

---

## Publication Figures (`papers/figures/`)

| Figure | Description |
|---|---|
| ![Figure 1](papers/figures/fig1_blood_genomics_pharma.png) | **Fig. 1:** 5-cohort 11,045-gene blood REML (`I² = 0%`), `CellGemma-e4b` 6-cell perturbations (exposing Piperine's NF-κB stress hazard), and Guard `G20` AutoDock Vina TLR2 selectivity. |
| ![Figure 2](papers/figures/fig2_biophysics_hrv.png) | **Fig. 2:** Fast-Kriya alveolar dead-space safety cliff (`Vt = 0.310 L`), barrier-depth phase crossover (`a_base = 0.65..1.45`), and PhysioNet ECG validation (`N = 58`). |
| ![Figure 3](papers/figures/fig3_duallab_eeg_metaepi.png) | **Fig. 3:** Dual-lab EEG replication collapse (`0/3`, `r(EMG) = +0.962`), cross-continental `Cartan-DEC` alpha vortex suppression (`0.124×` vs `0.131×`), and 285-study Simonsohn P-curve. |
| ![Figure 4](papers/figures/fig4_frontier_f1_to_f10.png) | **Fig. 4 (`v2.2.0`):** Frontier `F9` single-cell immune MR compartments, `F8` multi-replica explicit-TIP3P MM-GBSA free energy, and `F10` 4th-lab overnight sleep PSG `Cartan-DEC` trajectory. |

---

## Reproducing Every Check Locally

```bash
git clone https://github.com/HemangKumawat/sky-open-science.git
cd sky-open-science
python3 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt

# 1. Run all 23 planted-confound, MR, TIP3P/MM-GBSA, EGI/PSG DEC, forensic & physics-conservation unit tests
python engine/test_discovery_guards.py

# 2. Run all 11 Lean-parity Python & live-WASM regressions + BioConfound-30 & BioConfound-100
pytest tests/
python benchmarks/bioconfound30/grade_agent.py
python benchmarks/bioconfound100/run_agent_leaderboard.py

# 3. Run the full 4/4 automated scientific integrity (35/35) & 193 Lean 4 axiom audit
python engine/integrity_audit.py --require-lean

# 4. Kernel-verify all 193 Lean 4 theorems across 10 modules (Lean 4.36.0-rc2, zero Mathlib)
for f in proof/*.lean; do lean "$f"; done

# 5. Regenerate Figures 1-4 (300-DPI PNG + vector PDF) from ./data/
python code/generate_figures.py
```

## Repository Structure

```text
sky-open-science/
├── papers/                 # 5 compiled PDFs (Paper 1-5), LaTeX sources, verified BibTeX, 5 300-DPI figures
├── proof/                  # 193 kernel-checked Lean 4 theorems (10 core-Init modules, 0 sorryAx) + Non-Goals ledger
├── rust/                   # #![forbid(unsafe_code)] 7-module sky-core + sky-wasm -> 95 KB browser WASM (51 exports)
├── benchmarks/             # BioConfound-100 (100 zero-stub tasks, 8 domains) & zero-stub BioConfound-30 (v2.0.0)
├── protocols/              # Turnkey OSF Registered Report Stage-1 JSON templates (Trials 1-4)
├── data/                   # Curated JSON/CSV results across Waves A-D, Frontiers F1-F12 & Tracks T1-T5
├── code/                   # Portable Python analysis, forensic XML, multiverse, OpenMM MD/MM-GBSA, PDE & docking scripts
├── tests/                  # 11 Lean-parity Python & live-WASM (<1e-10 vs SciPy) regression tests
├── engine/                 # 36 anti-confound guards (G1-G36), 12/12 sealed falsification contracts, claims, 4/4 audit
├── docs/                   # Living GitHub Pages portal, 7-module zero-upload WASM lab, llms.txt & downloadable assets
├── croissant.json          # MLCommons Croissant 1.0 JSON-LD metadata
├── DATASET_CARD.md         # Hugging Face Datasets card
├── CITATION.cff            # Standardized repository citation
├── .zenodo.json            # Zenodo DOI minting metadata
└── .github/                # Continuous integrity + 193 Lean 4 + BioConfound-30/100 CI workflow & issue form
```

## Living Self-Correction Governance

Every scientific claim is versioned and falsifiable. If you identify an error, confound, typo, or new replication dataset, please follow [CONTRIBUTING.md](CONTRIBUTING.md) or open a [Correction / Peer-Review Issue](https://github.com/HemangKumawat/sky-open-science/issues/new?template=correction-or-review.yml). Every revision must pass `.github/workflows/ci-integrity.yml` (`193` Lean 4 theorems + `23/23` guard tests + `11/11` pytest regressions + `BioConfound-30` `30/30` + `BioConfound-100` anti-triviality + `docs/*.js` syntax check + `4/4` integrity audit) and is documented in [CHANGELOG.md](CHANGELOG.md).

## Licenses
- **Code & Formal Proofs (`code/`, `engine/`, `proof/`, `docs/`):** MIT License ([LICENSE](LICENSE))
- **Data, Figures & Manuscripts (`data/`, `papers/`):** CC-BY-4.0 ([DATA_LICENSE](DATA_LICENSE))
