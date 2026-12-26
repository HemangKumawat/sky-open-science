# OSF Pre-Registration & Registered Report Stage-1 Packages (Trials 1–4)

Four turnkey, Monte Carlo–powered (`2,000` simulations, `15%` attrition) clinical and wet-lab trial packages derived from `SKY Open Science` (`v1.0`–`v2.2`), designed for direct registration on [OSF Registries](https://osf.io/registries) and immediate adoption by academic/hospital partners (University of Oslo, UKE Hamburg, AIIMS, NIMHANS, Stanford, Yale, SSIAR, SSU).

Every package binds a machine-readable JSON registration template directly to our executable confound guards (`G1`–`G32`) and verified Rust/WASM & Python analysis harnesses (`engine/falsification_loop.py`), eliminating 4–6 months of protocol and biostatistics design work.

| Trial | Domain | Target Sample Size (`15%` attrition) | Primary Falsifiable Prediction | Guard Suite | OSF JSON Template |
|---|---|---:|---|---|---|
| **Trial 1** | Stratified Clinical RCT (`2×2` SKY vs `0.1 Hz` Slow Breath) | `N = 283–353` (`80–89%` interaction power) | Severity crossover: `0.1 Hz` dominates mild stress (`a_base < 0.90`); full multi-rate SKY dominates deeply locked TRD/PTSD (`a_base ≥ 1.15`). | `G14, G15, G16, G27` | [`trial1_sky_vs_01hz_prereg.json`](trial1_sky_vs_01hz_prereg.json) |
| **Trial 2** | Longitudinal + Single-Cell Blood RNA-seq RCT | `N = 104` (IFN composite) to `N = 240–310` (3-gene Bonf.) | Intracellular `XAF1/ISG15/IFITM3` & `PARP10/SMYD5` upregulation + `TLR2` downregulation surviving uncentered leukocyte deconvolution (`G25`) & myeloid vs lymphoid scRNA-seq (`F9`). | `G1–G9, G22, G25, G28, G31` | [`trial2_blood_scrnaseq_prereg.json`](trial2_blood_scrnaseq_prereg.json) |
| **Trial 3** | Acute Capnography + ECG HRV + High-Density EEG Crossover | `N = 12` (`EtCO2` cliff `90%`) · `N = 53` (post-20m `RMSSD`) · `N = 112` (post-20m `Cartan-DEC`) | Fast-Kriya tidal volume `V_T = 0.255 L` stays normocapnic (`≥30 mmHg`) while `0.36 L` breaches `<24 mmHg`; `0.10 Hz` pacing maximizes `Cartan-DEC` alpha PGD & vortex annihilation (`F4/F7/F10`) without EMG confound (`G11/G30`). | `G10–G15, G17, G21, G23, G27, G30, G32` | [`trial3_capnography_hrv_eeg_prereg.json`](trial3_capnography_hrv_eeg_prereg.json) |
| **Trial 4** | Primary Human PBMC + Enzyme/Transporter Assay (`NAOQ19` / `Kabasura`) | `n = 6–12` human donors × `3` tech reps | `Apigenin` direct `Mpro` & `TLR2` `IC50`/`Kd` (`F6/F8`) + `Costunolide` covalent `KEAP1 Cys151` NRF2 activation (`F3/F6`), with mandatory `Piperine` (`MAOA`/`NF-κB`), `Glycyrrhizic acid` (`11β-HSD2`), and `CYP3A4/2C9/P-gp` safety profiling. | `G19, G20, G24, G29` | [`trial4_pbmc_enzyme_assay_prereg.json`](trial4_pbmc_enzyme_assay_prereg.json) |

## How a Partner Lab Uses These Packages
1. Upload the chosen `trial*.json` to [OSF Registries](https://osf.io/registries) or submit as a **Registered Report Stage-1** protocol.
2. Collect raw anonymized data under local IRB/Ethics approval.
3. Run the frozen open-source analysis harness locally (`python engine/integrity_audit.py` or browser-local `docs/assets/sky_core.wasm`) — zero raw participant data ever needs to leave the host institution.
