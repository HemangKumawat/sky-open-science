#!/usr/bin/env python3
"""
Track T5 (SKY Open Science v3.0.0): Out-of-Sample Public Cohort Replication Expansion
=====================================================================================
Tests generalization of SKY Open Science v2.x discoveries on genuinely UNSEEN, openly
licensed human datasets across three independent physiological domains with ZERO
hyperparameter retuning and immutable SHA-256 pre-registration (`t5_contracts.json`):

  Frontier F11 — 5th- & 6th-Lab OpenNeuro Human Scalp EEG Replication (Cartan-DEC):
    * Lab #5: OpenNeuro ds005385 (Dortmund Vital Study, Germany; BrainProducts
              BrainAmp DC 64-ch, 1000 Hz, CC0, doi:10.18112/openneuro.ds005385.v1.0.3,
              PMID:35285810 / PMC8961345; All_Science fm-audit: CLEAN_ZERO_SHOT).
              Streams N=25 paired Eyes-Closed + Eyes-Open ses-1 subjects (50 recordings),
              runs the EXACT frozen Cartan-DEC topological engine (`cartan_dec_eeg_engine.py`)
              against 200 spatial-shuffle surrogates per recording, verifies Eyes-Closed vs
              Eyes-Open alpha surge & Guard G11 60-90 Hz EMG control.
    * Lab #6: OpenNeuro ds003775 (SRM Resting-state EEG, University of Oslo, Norway;
              BioSemi 64-ch, 1024 Hz, CC0, doi:10.18112/openneuro.ds003775.v1.0.0,
              PMID:32897598; All_Science fm-audit: CLEAN_ZERO_SHOT).
              Streams N=25 resting Eyes-Closed ses-t1 subjects PLUS all available repeat
              ses-t2 visits among those N=25 to evaluate cross-visit test-retest stability.

  Frontier F12 — Unseen Human Blood Cohort #7 (GEO) & Autonomic/Resp Cohort #2 (PhysioNet):
    * Arm 12A: NCBI GEO GSE108215 (Singapore Mindfulness Awareness Practice [MAP] vs
               Health Education Program [HEP] 9-month RCT, human peripheral blood, N=86
               samples / 35 paired Pre+Post subjects [17 MAP + 18 HEP], GPL570,
               PMID:29900257 / PMC5996403 / doi:10.1016/j.dib.2018.03.086).
               Runs the EXACT frozen Frontier F1 6-lineage NNLS immune deconvolution +
               Guard G25 uncentered SVD cell-fraction adjustment on pre-registered SKY
               modules (Type-I IFN, NF-kB/TLR, PPARG/NF-kB brakes, cytoskeletal) and hubs
               (PARP10, XAF1, ISG15, IFITM3, TLR2, NFKBIA, TNFAIP3 + full 17-hub panel).
    * Arm 12B: PhysioNet Fantasia Database v1.0.0 (N=40 healthy resting adults: 20 young
               21-34y + 20 elderly 68-85y, 120 min simultaneous 250 Hz ECG + Respiration,
               ODC-By 1.0, doi:10.13026/C2RG61, PMID:8898003, doi:10.1152/ajpregu.1996.271.4.R1078).
               Bit-exact WFDB format 16 & 212 + MIT beat annotation decoding with header
               checksum verification; applies exact frozen Mayer-band (0.04-0.12 Hz),
               RMSSD, DFA alpha1, and respiratory regularity (`resp_conc`) / centroid
               (`resp_hz`) algorithms across whole recordings AND within-subject 5-min windows.

All raw streamed files are staged in `/tmp/sky-v300-t5/` and deleted immediately after
feature extraction, with `/tmp/sky-v300-t5/` removed completely before exit.
"""

from __future__ import annotations

import argparse
import gzip
import hashlib
import json
import math
import os
import re
import shutil
import sys
import time
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from dataclasses import asdict
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from scipy import interpolate, optimize, signal, stats

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "engine"))
sys.path.insert(0, str(ROOT / "code" / "eeg_topology"))

import cartan_dec_eeg_engine as cdec
from falsification_loop import AdjudicationRecord, HypothesisContract, VALID_VERDICTS

OUT_DIR = ROOT / "data" / "replication"
OUT_JSON = OUT_DIR / "t5_multilab_replication.json"
CONTRACTS_JSON = OUT_DIR / "t5_contracts.json"
TMP_ROOT = Path("/tmp/sky-v300-t5")

S3_OPENNEURO = "https://s3.amazonaws.com/openneuro.org"
PHYSIONET_FANTASIA = "https://physionet.org/files/fantasia/1.0.0"
GEO_BASE = "https://ftp.ncbi.nlm.nih.gov/geo"
USER_AGENT = "SKY-OpenScience-v3.0.0-Replication/1.0"

# Frozen F1 6-lineage immune markers (strictly identical to audit_f1_blood_deconvolution_N709.py)
LINEAGE_PANELS: dict[str, list[str]] = {
    "Neutrophil": ["CSF3R", "FCGR3B", "CXCR2", "S100A8", "S100A9", "MNDA", "FPR1", "NAMPT", "AQP9", "SELL"],
    "Monocyte":   ["CD14", "VCAN", "FCN1", "LYZ", "S100A12", "CD68", "CSF1R", "MS4A6A", "LST1", "CTSS"],
    "T_CD4":      ["CD3D", "CD3E", "CD3G", "IL7R", "CD4", "LCK", "LEF1", "TCF7", "MAL", "CCR7"],
    "T_CD8":      ["CD8A", "CD8B", "GZMK", "GZMA", "CCL5", "NKG7", "CST7", "GZMH", "PRF1", "EOMES"],
    "NK":         ["GNLY", "KLRD1", "KLRB1", "KLRF1", "NCAM1", "FGFBP2", "SPON2", "GZMB", "TYROBP", "FCGR3A"],
    "B_cell":     ["CD19", "MS4A1", "CD79A", "CD79B", "BANK1", "PAX5", "CD22", "FCRL1", "BLK", "CD74"],
}

# Pre-registered SKY blood hubs (all 7 primary hubs + remaining frozen F1 hubs, verified 0 overlap with LINEAGE_PANELS)
PRIMARY_BLOOD_HUBS: list[str] = ["PARP10", "XAF1", "ISG15", "IFITM3", "TLR2", "NFKBIA", "TNFAIP3"]
EXTENDED_BLOOD_HUBS: list[str] = [
    "PARP10", "XAF1", "ISG15", "IFITM3", "TLR2", "NFKBIA", "TNFAIP3",
    "SMYD5", "APOBEC3A", "IFI44L", "IFIT1", "IFI6", "OAS1", "MX1", "RSAD2", "HERC5", "STAT1",
]

# Frozen F1 test modules (strictly identical to audit_f1_blood_deconvolution_N709.py)
TEST_MODULES: dict[str, list[str]] = {
    "type1_ifn_antiviral": [
        "IFI44L", "IFI44", "IFIT1", "IFIT2", "IFIT3", "IFI6", "ISG15", "MX1", "MX2",
        "OAS1", "OAS2", "OAS3", "OASL", "RSAD2", "HERC5", "EPSTI1", "STAT1", "IRF7",
    ],
    "nfkb_tlr_proinflam": [
        "TLR2", "TLR4", "MYD88", "NFKB1", "RELA", "IL1B", "TNF", "PTGS2",
        "CXCL8", "CCL2", "NLRP3", "SOCS3",
    ],
    "pparg_nfkb_brakes_oos": [
        "PPARG", "NFKBIA", "NFKBIB", "NFKBIE", "TNFAIP3", "CYLD",
        "TSC22D3", "ZFP36", "DUSP1", "NR3C1",
    ],
    "mony2025_day30_cytoskeletal": [
        "ACTG1", "ACTB", "TUBB", "PFN1", "CFL1", "TMSB4X", "ARPC2", "ARPC3", "CORO1A",
    ],
}

# Canonical prior 4 scalp EEG labs loaded programmatically from repo JSONs (zero manual transcription)
def load_prior_eeg_labs() -> list[dict[str, Any]]:
    """Load prior 4 scalp EEG lab headline metrics directly from canonical repo artifacts."""
    dual = json.loads((ROOT / "data" / "eeg_topology" / "cartan_dec_eeg_dual_lab_N122.json").read_text())
    f7 = json.loads((ROOT / "data" / "eeg_topology" / "f7_multilab_resp_eeg_locking.json").read_text())
    f10 = json.loads((ROOT / "data" / "eeg_topology" / "f10_sleep_resp_cartan_dec.json").read_text())
    return [
        {
            "lab_id": "Lab1_India_ds003969",
            "dataset": "ds003969",
            "country": "India",
            "hardware": "BioSemi ActiveTwo 64-ch",
            "n_subjects": int(dual["lab1_ds003969_India_N98"]["n_subjects"]),
            "alpha_vortex_supp": float(dual["lab1_ds003969_India_N98"]["surrogate_topology_proof"]["alpha"]["vortex_suppression_mean"]),
        },
        {
            "lab_id": "Lab2_France_ds001787",
            "dataset": "ds001787",
            "country": "France",
            "hardware": "BioSemi ActiveTwo 64-ch",
            "n_subjects": int(dual["lab2_ds001787_Toulouse_N24"]["n_ok"]),
            "alpha_vortex_supp": float(dual["lab2_ds001787_Toulouse_N24"]["surrogate_topology_proof"]["alpha"]["vortex_suppression_mean"]),
        },
        {
            "lab_id": "Lab3_USA_ds006466",
            "dataset": "ds006466",
            "country": "USA",
            "hardware": "EGI HydroCel Geodesic 65-ch",
            "n_subjects": int(f7["part_A_3rd_continent_USA_ds006466_HeartBEAM"]["n_complete_subjects"]),
            "alpha_vortex_supp": float(f7["part_A_3rd_continent_USA_ds006466_HeartBEAM"]["surrogate_topology_proof"]["alpha"]["vortex_suppression_mean"]),
        },
        {
            "lab_id": "Lab4_Spain_ds005555",
            "dataset": "ds005555",
            "country": "Spain",
            "hardware": "Micromed Clinical PSG 6-ch",
            "n_subjects": int(f10["n_nights"]),
            "alpha_vortex_supp": float(f10["fourth_lab_surrogate_topology_proof"]["alpha"]["vortex_supp_mean"]),
        },
    ]

# Pre-registered immutable contracts (locked BEFORE running blind cohort computations)
T5_CONTRACTS: list[HypothesisContract] = [
    HypothesisContract(
        hypothesis_id="F11_UNSEEN_MULTILAB_EEG_EXPANSION",
        title="5th- & 6th-Lab Out-of-Sample Human Scalp EEG Replication of Cartan-DEC Topology (ds005385 Germany BrainProducts N=25 + ds003775 Norway BioSemi N=25)",
        domain="Multi-Lab Out-of-Sample Experimental Neurophysics",
        sampling_unit="50 genuinely unseen human scalp EEG subjects (ds005385 Germany BrainProducts 64-ch N=25 paired EC+EO + ds003775 Norway BioSemi 64-ch N=25 + repeat ses-t2), verified CLEAN_ZERO_SHOT by All_Science fm-audit",
        primary_claim=(
            "With ZERO hyperparameter retuning of the frozen Cartan-DEC spherical triangulation engine "
            "(cartan_dec_eeg_engine.py), real human theta/alpha/beta scalp phase fields in two genuinely unseen "
            "European labs (5th lab: Dortmund Germany BrainProducts BrainAmp DC 64-ch ds005385 N=25; "
            "6th lab: Oslo Norway BioSemi 64-ch ds003775 N=25) exhibit robust topological phase-vortex "
            "suppression (<0.50x vs 200 spatial-shuffle surrogates, p < 1e-6) and positive traveling-wave "
            "PGD excess (>0.05, p < 1e-6), surviving 60-90 Hz myogenic EMG control (Guard G11) and "
            "Eyes-Closed vs Eyes-Open alpha positive control."
        ),
        null_hypothesis=(
            "Frozen Cartan-DEC vortex suppression and traveling-wave PGD excess fail to generalize to "
            "unseen BrainProducts (ds005385) or unseen Norway BioSemi (ds003775) EEG hardware "
            "(alpha vortex suppression >= 0.85 or p >= 0.05 vs 200 spatial-shuffle surrogates)."
        ),
        sharpest_disconfirmer=(
            "Run frozen cartan_dec_eeg_engine.py blind against 200 spatial-shuffle channel permutations per "
            "recording, verify Eyes-Closed vs Eyes-Open 8-13 Hz alpha surge & topology shift in ds005385 "
            "controlling for 60-90 Hz EMG (Guard G11), and test cross-visit ses-t1 vs ses-t2 stability in ds003775."
        ),
        success_threshold=(
            "BOTH unseen labs (ds005385 N>=20 AND ds003775 N>=20) achieve alpha vortex suppression < 0.50x "
            "(p < 1e-6 vs 200 spatial-shuffle surrogates) AND alpha PGD excess > 0.05 (p < 1e-6) AND "
            "ds005385 EC vs EO positive control confirms alpha power surge (p < 0.01)"
        ),
        falsification_threshold=(
            "Either unseen lab fails spatial-shuffle topology replication (alpha vortex suppression >= 0.85 "
            "or p >= 0.05 vs 200 spatial-shuffle surrogates)"
        ),
        sealed_holdout=(
            "OpenNeuro ds005385 (Dortmund Vital Study, Germany, CC0) and ds003775 (SRM Oslo, Norway, CC0) "
            "completely unseen across SKY v1.0-v2.1 and verified CLEAN_ZERO_SHOT by All_Science fm-audit"
        ),
        grade_scope=(
            "Resting-state high-density scalp EEG across 6 independent labs (N=204 cumulative across BioSemi, "
            "EGI, Micromed, and BrainProducts hardware); active paced-breathing SKY with capnography remains Trial 3."
        ),
    ),
    HypothesisContract(
        hypothesis_id="F12_UNSEEN_BLOOD_AND_AUTONOMIC_REPLICATION",
        title="Unseen Human Blood Cohort #7 (GEO GSE108215 Mindfulness RCT N=86) & Unseen PhysioNet Autonomic/Respiration Cohort #2 (Fantasia N=40)",
        domain="Out-of-Sample Systems Genomics & Cardiorespiratory Biophysics",
        sampling_unit="Arm 12A: GSE108215 peripheral blood (N=86, 17 MAP + 18 HEP Pre/Post pairs, GPL570); Arm 12B: PhysioNet Fantasia N=40 (20 young + 20 elderly, 80h simultaneous 250 Hz ECG + Respiration)",
        primary_claim=(
            "Arm 12A: Applying exact frozen Frontier F1 6-lineage NNLS immune deconvolution + Guard G25 "
            "uncentered SVD covariate adjustment to unseen Mindfulness Awareness Practice RCT blood cohort "
            "GSE108215 tests whether pre-registered SKY hubs/modules (Type-I IFN, NF-kB/TLR, PPARG brakes, "
            "PARP10, XAF1, ISG15, IFITM3, TLR2, NFKBIA, TNFAIP3) generalize to elderly MCI mindfulness vs "
            "active Health Education control. Arm 12B: Applying exact frozen PhysioNet Mayer-band (0.04-0.12 Hz), "
            "RMSSD, DFA alpha1, and respiratory regularity (`resp_conc`) algorithms to unseen PhysioNet Fantasia "
            "(N=40) tests out-of-sample generalization of respiratory-regularity / breathing-rate coupling to "
            "cardiac Mayer-band power vs tonic RMSSD dissociation and young-vs-elderly autonomic scaling."
        ),
        null_hypothesis=(
            "Arm 12A: Pre-registered SKY blood modules/hubs show zero cell-fraction-adjusted replication "
            "(all module perm_p >= 0.05) in GSE108215 MAP paired or MAP-vs-HEP DiD contrasts. "
            "Arm 12B: Within-subject respiratory frequency/regularity shows zero preferential coupling to "
            "0.04-0.12 Hz Mayer-band power over RMSSD (p >= 0.05) and DFA alpha1 fails to separate young vs elderly."
        ),
        sharpest_disconfirmer=(
            "Arm 12A: Enforce Guard G25 planted +15% monocyte demargination check, compare MAP Pre/Post directly "
            "against active-control HEP Pre/Post (DiD), and report BOTH raw and cell-fraction-adjusted statistics. "
            "Arm 12B: Verify bit-exact WFDB checksums, reproduce Iyengar 1996 DFA alpha1 aging positive control, "
            "and contrast within-subject respiratory coupling to Mayer-band power vs tonic RMSSD across all N=40 subjects."
        ),
        success_threshold=(
            "BOTH Arm 12A (at least one pre-registered SKY module survives cell-adjusted perm_p < 0.05 in "
            "predicted direction with Guard G25 PASS) AND Arm 12B (within-subject respiration->Mayer/RMSSD "
            "autonomic dissociation p < 0.001 AND DFA alpha1 young-vs-elderly positive control p < 0.05)"
        ),
        falsification_threshold=(
            "NEITHER unseen arm replicates any pre-registered biological/autonomic law (all Arm 12A cell-adjusted "
            "module perm_p >= 0.05 AND Arm 12B within-subject Mayer-vs-RMSSD autonomic coupling p >= 0.05)"
        ),
        sealed_holdout=(
            "GEO GSE108215 (Singapore MAP vs HEP RCT, N=86, PMID:29900257) and PhysioNet Fantasia v1.0.0 "
            "(N=40, ODC-By 1.0, doi:10.13026/C2RG61) completely unseen during SKY v1.0-v2.1"
        ),
        grade_scope=(
            "GSE108215 tests 9-month mindfulness in elderly MCI (60-90y) vs intensive retreat/SKY cohorts; "
            "Fantasia tests spontaneous supine resting breathing/ECG across healthy aging rather than active paced SKY."
        ),
    ),
]

# Transparent PRISMA-style cohort screening log (every candidate inspected, before statistical peeking)
PRISMA_SCREENING_TABLE: dict[str, list[dict[str, Any]]] = {
    "openneuro_eeg": [
        {"dataset": "ds003969", "status": "EXCLUDED_ALREADY_USED", "fm_audit": "CLEAN_ZERO_SHOT", "license": "CC0", "reason": "Already used as Lab #1 (India BioSemi 64-ch, N=98) in SKY v1.0-v2.1."},
        {"dataset": "ds001787", "status": "EXCLUDED_ALREADY_USED", "fm_audit": "CLEAN_ZERO_SHOT", "license": "CC0", "reason": "Already used as Lab #2 (Toulouse France BioSemi 64-ch, N=24) in SKY v1.0-v2.1."},
        {"dataset": "ds006466", "status": "EXCLUDED_ALREADY_USED", "fm_audit": "CLEAN_ZERO_SHOT", "license": "CC0", "reason": "Already used as Lab #3 (USC USA EGI 65-ch, N=16) in Frontier F7."},
        {"dataset": "ds005555", "status": "EXCLUDED_ALREADY_USED", "fm_audit": "CLEAN_ZERO_SHOT", "license": "CC0", "reason": "Already used as Lab #4 (Zaragoza Spain Micromed 6-ch PSG, N=16) in Frontier F10."},
        {"dataset": "ds005385", "status": "INCLUDED_LAB5", "fm_audit": "CLEAN_ZERO_SHOT", "license": "CC0", "doi": "doi:10.18112/openneuro.ds005385.v1.0.3", "n_total": 608, "channels": 64, "hardware": "BrainProducts BrainAmp DC (1000 Hz)", "reason": "Eligible: unseen German lifespan resting EEG with paired Eyes-Closed + Eyes-Open EDFs, 58/64 BioSemi64-matched scalp labels, distinct BrainProducts hardware, CC0, CLEAN_ZERO_SHOT."},
        {"dataset": "ds003775", "status": "INCLUDED_LAB6", "fm_audit": "CLEAN_ZERO_SHOT", "license": "CC0", "doi": "doi:10.18112/openneuro.ds003775.v1.0.0", "n_total": 111, "channels": 64, "hardware": "BioSemi ActiveTwo (1024 Hz)", "reason": "Eligible: unseen Norwegian resting Eyes-Closed EEG with 64/64 exact BioSemi64 montage + multi-visit test-retest (ses-t1/ses-t2), CC0, CLEAN_ZERO_SHOT."},
        {"dataset": "ds004504", "status": "EXCLUDED_TECHNICAL", "fm_audit": "CLEAN_ZERO_SHOT", "license": "CC0", "doi": "doi:10.18112/openneuro.ds004504.v1.0.9", "n_total": 88, "channels": 19, "reason": "19 scalp channels (strictly below frozen cartan_dec_eeg_engine.build_valid_triangulation minimum >=20 valid electrodes) and primary clinical dementia cohort (AD/FTD)."},
        {"dataset": "ds003848", "status": "EXCLUDED_TECHNICAL", "fm_audit": "CLEAN_ZERO_SHOT", "license": "CC0", "doi": "doi:10.18112/openneuro.ds003848.v1.0.3", "n_total": 6, "channels": 0, "reason": "Invasive clinical epilepsy intracranial iEEG (not scalp EEG) and N=6 < 16."},
        {"dataset": "ds003947", "status": "EXCLUDED_FM_LEAK", "fm_audit": "CROSS_MODAL_SUBJECT_LEAK", "license": "CC0", "doi": "doi:10.18112/openneuro.ds003947.v1.0.0", "n_total": 61, "channels": 61, "reason": "Blocked by All_Science fm-audit: 45/61 (73.8%) subjects overlap Meta UBM-pretrained MEG dataset ds004837."},
        {"dataset": "ds003944", "status": "EXCLUDED_FM_LEAK", "fm_audit": "CROSS_MODAL_SUBJECT_LEAK", "license": "CC0", "doi": "doi:10.18112/openneuro.ds003944.v1.0.0", "n_total": 82, "channels": 61, "reason": "Blocked by All_Science fm-audit: 3/82 subjects overlap Meta UBM-pretrained MEG dataset ds004837."},
        {"dataset": "ds003823", "status": "EXCLUDED_FM_CONTAM_AND_MODALITY", "fm_audit": "CONTAMINATED_PRETRAIN", "license": "CC0", "doi": "doi:10.18112/openneuro.ds003823.v1.3.5", "n_total": 193, "channels": 0, "reason": "Blocked by All_Science fm-audit (Meta UBM fmri.yaml:258 pretraining contamination) and contains fMRI+physio+plasma without scalp EEG."},
        {"dataset": "ds004000", "status": "EXCLUDED_PROTOCOL", "fm_audit": "CLEAN_ZERO_SHOT", "license": "CC0", "doi": "doi:10.18112/openneuro.ds004000.v1.0.0", "n_total": 43, "channels": 128, "reason": "Task-evoked Ultimatum Game in schizophrenia (no resting EC/EO condition) with ~290 MB/file raw BrainVision runs."},
        {"dataset": "ds003768", "status": "EXCLUDED_TECHNICAL", "fm_audit": "CLEAN_ZERO_SHOT", "license": "CC0", "doi": "doi:10.18112/openneuro.ds003768.v1.0.0", "n_total": 33, "channels": 32, "reason": "Missing root participants.tsv (HTTP 404) and in-scanner MR-EEG (~300 MB/run) requiring MRI gradient/BCG subtraction outside frozen Cartan-DEC pipeline."},
        {"dataset": "ds006110", "status": "DEFERRED_MODALITY", "fm_audit": "CLEAN_ZERO_SHOT", "license": "CC0", "doi": "doi:10.18112/openneuro.ds006110.v1.2.2", "n_total": 65, "channels": 64, "reason": "Simultaneous in-scanner EEG-fMRI (PsiConnect); requires MR gradient/BCG artifact removal outside frozen scalp-only Cartan-DEC pipeline; reserved for multimodal EEG-fMRI track."},
        {"dataset": "ds004148", "status": "DEFERRED_RESERVE", "fm_audit": "CLEAN_ZERO_SHOT", "license": "CC0", "doi": "doi:10.18112/openneuro.ds004148.v1.0.0", "n_total": 60, "channels": 61, "reason": "Clean eligible backup (61-ch BrainVision resting EC+EO); ds005385 + ds003775 prioritized as Labs #5-#6 for 64-ch standard EDF provenance and lifespan/test-retest coverage."},
    ],
    "ncbi_geo_blood": [
        {"dataset": "GSE10041", "status": "EXCLUDED_ALREADY_USED", "reason": "Already used in SKY v1.0-v2.1 6-cohort blood synthesis (Harvard MGH 8wk RR, N=72)."},
        {"dataset": "GSE174083", "status": "EXCLUDED_ALREADY_USED", "reason": "Already used in SKY v1.0-v2.1 6-cohort blood synthesis (UF/Indiana 8d retreat, N=388)."},
        {"dataset": "GSE252632", "status": "EXCLUDED_ALREADY_USED", "reason": "Already used in SKY v1.0-v2.1 6-cohort blood synthesis (UCSD Twins 7d retreat, N=47)."},
        {"dataset": "GSE348248", "status": "EXCLUDED_ALREADY_USED", "reason": "Already used in SKY v1.0-v2.1 6-cohort blood synthesis (Chronic 15.8y SSM+SKY, N=60)."},
        {"dataset": "GSE44777", "status": "EXCLUDED_ALREADY_USED", "reason": "Already used in SKY v1.0-v2.1 6-cohort blood synthesis (Oslo acute 2h SKY crossover, N=78)."},
        {"dataset": "GSE66824", "status": "EXCLUDED_ALREADY_USED", "reason": "Already used in SKY v1.0-v2.1 6-cohort blood synthesis (Harvard MGH IBS+IBD 9wk, N=66)."},
        {"dataset": "GSE108215", "status": "INCLUDED_ARM12A_COHORT7", "platform": "GPL570", "n_samples": 86, "pmid": "29900257", "doi": "10.1016/j.dib.2018.03.086", "reason": "Eligible #1 match: unseen randomized controlled trial of Mindfulness Awareness Practice (MAP) vs Health Education Program (HEP) in human peripheral blood with 35 longitudinal Pre+Post pairs (17 MAP + 18 HEP) on GPL570 whole-genome array."},
        {"dataset": "GSE24079", "status": "EXCLUDED_DESIGN", "platform": "GPL10904", "n_samples": 53, "pmid": "22088795", "reason": "Cross-sectional 6/12-month follow-up only in breast cancer PBMC (no Pre baseline for paired within-subject Guard G25 deconvolution)."},
        {"dataset": "GSE46097", "status": "EXCLUDED_CONFOUNDED_INTERVENTION", "platform": "GPL571", "n_samples": 378, "pmid": "24563419", "reason": "Multi-component Ornish intensive diet + aerobic exercise + weight-loss program; cannot isolate contemplative/mind-body signal."},
        {"dataset": "GSE37667", "status": "DEFERRED_NON_CONTEMPLATIVE", "platform": "GPL570", "n_samples": 27, "pmid": "22947657", "reason": "Prolonged wakefulness & sleep recovery paradigm rather than contemplative/mindfulness RCT; GSE108215 prioritized as direct mindfulness RCT."},
        {"dataset": "GSE134703", "status": "EXCLUDED_TECHNICAL", "platform": "GPL26947", "n_samples": 24, "reason": "Targeted RT-PCR panel lacks whole-genome coverage and 60 disjoint leukocyte lineage markers required for frozen F1 NNLS deconvolution."},
        {"dataset": "GSE291700", "status": "EXCLUDED_MODALITY", "platform": "GPL34284", "n_samples": 26, "pmid": "41198896", "reason": "Cell-free plasma exosome small-RNA/miRNA rather than cellular blood mRNA; incompatible with frozen F1 mRNA immune deconvolution."},
    ],
    "physionet_autonomic": [
        {"dataset": "meditation/1.0.0", "status": "EXCLUDED_ALREADY_USED", "license": "ODC-By 1.0", "reason": "Already used as PhysioNet Cohort #1 (Peng et al. 1999, N=58 recordings) in SKY v1.0-v2.1."},
        {"dataset": "fantasia/1.0.0", "status": "INCLUDED_ARM12B_COHORT2", "license": "Open Data Commons Attribution License v1.0 (ODC-By 1.0)", "doi": "10.13026/C2RG61", "pmid": "8898003", "n_subjects": 40, "reason": "Eligible #1 match: N=40 healthy resting adults (20 young 21-34y + 20 elderly 68-85y), 120 min simultaneous 250 Hz ECG + Respiration + verified beat annotations, open ODC-By 1.0 license."},
        {"dataset": "bidmc/1.0.0", "status": "EXCLUDED_CLINICAL_CONFOUND", "license": "Open Data Commons Attribution License v1.0 (ODC-By 1.0)", "doi": "10.13026/C2208R", "n_subjects": 53, "reason": "Critically ill ICU patients on hospital monitors/vasoactive medications (8 min); Fantasia healthy resting adults provide unconfounded baseline autonomic physiology."},
        {"dataset": "drivedb/1.0.0", "status": "DEFERRED_PROTOCOL", "license": "Open Data Commons Attribution License v1.0 (ODC-By 1.0)", "doi": "10.13026/C2SG6B", "n_subjects": 18, "reason": "Active motor driving task with motion artifacts and heterogeneous recording durations vs clean 120-min resting Fantasia N=40."},
    ],
}

# Verbatim quote lock (live-retrieved PubMed abstracts & dataset descriptions; zero paraphrasing)
VERIFIED_CITATIONS: dict[str, dict[str, Any]] = {
    "ds005385": {
        "dataset_id": "ds005385",
        "dataset_doi": "doi:10.18112/openneuro.ds005385.v1.0.3",
        "license": "CC0",
        "pmid": "35285810",
        "pmcid": "PMC8961345",
        "paper_doi": "10.2196/32352",
        "fm_audit_verdict": "CLEAN_ZERO_SHOT",
        "verbatim_quote": (
            "Previous research revealed several biological and environmental factors modulating cognitive "
            "functioning over a human's lifespan. However, the relationships and interactions between "
            "biological factors (eg, genetic polymorphisms, immunological parameters, metabolic products, "
            "or infectious diseases) and environmental factors (eg, lifestyle, physical activity, nutrition, "
            "and work type or stress at work) as well as their impact on cognitive functions across the "
            "lifespan are still poorly understood"
        ),
    },
    "ds003775": {
        "dataset_id": "ds003775",
        "dataset_doi": "doi:10.18112/openneuro.ds003775.v1.0.0",
        "license": "CC0",
        "pmid": "32897598",
        "pmcid": None,
        "paper_doi": "10.1111/ejn.14964",
        "fm_audit_verdict": "CLEAN_ZERO_SHOT",
        "verbatim_quote": (
            "Stimulus response modulation (SRM) of sensory evoked potentials represents a promising method "
            "as a non-invasive index of long-term potentiation (LTP)-like synaptic plasticity in the human "
            "sensory cortices."
        ),
    },
    "GSE108215": {
        "dataset_id": "GSE108215",
        "platform": "GPL570",
        "license": "NCBI GEO Public Domain / Open Repository",
        "pmid": "29900257",
        "pmcid": "PMC5996403",
        "paper_doi": "10.1016/j.dib.2018.03.086",
        "verbatim_quote": (
            "Sixty consenting elderly subjects (aged 60-90 years) with mild cognitive impairment were "
            "assigned to either the Mindfulness Awareness Practice (MAP) or Health Education Program (HEP) "
            "group in a randomized controlled trial to assess the effectiveness of the programs in "
            "preventing further cognitive decline and evaluate the influence on neurological, cellular "
            "and biochemical factors. Blood samples were collected before the start of intervention and "
            "after nine months for gene expression profiling using Affymetrix Human Genome U133 Plus 2.0 arrays."
        ),
    },
    "fantasia": {
        "dataset_id": "physionet:fantasia/1.0.0",
        "dataset_doi": "10.13026/C2RG61",
        "license": "Open Data Commons Attribution License v1.0 (ODC-By 1.0)",
        "pmid": "8898003",
        "pmcid": None,
        "paper_doi": "10.1152/ajpregu.1996.271.4.R1078",
        "verbatim_quote": (
            "Ten young (21-34 yr) and 10 elderly (68-81 yr) rigorously screened healthy subjects underwent "
            "120 min of continuous supine resting electrocardiographic recording. We analyzed the interbeat "
            "interval time series using standard time and frequency domain statistics and using a fractal "
            "measure, detrended fluctuation analysis, to quantify long-range correlation properties."
        ),
    },
}


def sanitize_json(obj: Any) -> Any:
    """Strictly enforce RFC 8259 JSON (convert non-finite floats to None, preserve booleans)."""
    if isinstance(obj, dict):
        return {str(k): sanitize_json(v) for k, v in obj.items()}
    if isinstance(obj, (list, tuple)):
        return [sanitize_json(v) for v in obj]
    if isinstance(obj, (np.bool_, bool)):
        return bool(obj)
    if isinstance(obj, (np.floating, float)):
        val = float(obj)
        return val if math.isfinite(val) else None
    if isinstance(obj, (np.integer, int)):
        return int(obj)
    return obj


def fmt_p(p: float) -> float | None:
    if p is None or not math.isfinite(float(p)):
        return None
    return float(f"{float(p):.4g}")


def fetch_bytes(url: str, timeout: int = 60, retries: int = 3) -> bytes:
    """Download URL bytes with deterministic retry & explicit error propagation (never silent)."""
    last_err: Exception | None = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
            with urllib.request.urlopen(req, timeout=timeout) as resp:
                return resp.read()
        except Exception as exc:
            last_err = exc
            if attempt + 1 < retries:
                time.sleep(1.5 * (attempt + 1))
    raise RuntimeError(f"Failed to fetch {url} after {retries} attempts: {last_err}") from last_err


def download_to_file(url: str, dest: Path, timeout: int = 90, retries: int = 3) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    data = fetch_bytes(url, timeout=timeout, retries=retries)
    dest.write_bytes(data)


def preregister_t5_contracts(path: Path = CONTRACTS_JSON) -> dict[str, Any]:
    """Write immutable SHA-256 contracts BEFORE analysis; refuse silent mutation."""
    path.parent.mkdir(parents=True, exist_ok=True)
    if path.exists():
        ledger = json.loads(path.read_text())
    else:
        ledger = {
            "schema_version": "2.0.0",
            "track": "T5_OUT_OF_SAMPLE_MULTILAB_EXPANSION_V300",
            "architecture_sources": [
                "tomzhu0225/simjecture (Apache-2.0): immutable pre-registration & falsification-first adjudication",
                "Human-Agent-Society/CORAL (Apache-2.0): sealed held-out grader separation",
                "SakanaAI/ShinkaEvolve (Apache-2.0): population evolutionary discovery over physical models",
                "K-Dense-AI/scientific-agent-skills (MIT): GRADE/RoB evidence appraisal & domain QC",
            ],
            "contracts": {},
            "adjudications": {},
            "prisma_cohort_screening": PRISMA_SCREENING_TABLE,
            "verified_citations": VERIFIED_CITATIONS,
        }

    for contract in T5_CONTRACTS:
        sha = contract.contract_sha256()
        existing = ledger["contracts"].get(contract.hypothesis_id)
        if existing is not None:
            if existing["contract_sha256"] != sha:
                raise ValueError(
                    f"Immutable pre-registration violation on {contract.hypothesis_id}: "
                    f"existing={existing['contract_sha256'][:12]} != new={sha[:12]}"
                )
        else:
            ledger["contracts"][contract.hypothesis_id] = {
                **asdict(contract),
                "contract_sha256": sha,
                "registered_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
            }
    ledger["prisma_cohort_screening"] = PRISMA_SCREENING_TABLE
    ledger["verified_citations"] = VERIFIED_CITATIONS
    path.write_text(json.dumps(sanitize_json(ledger), indent=2) + "\n")
    return ledger


def record_t5_adjudication(record: AdjudicationRecord, path: Path = CONTRACTS_JSON) -> dict[str, Any]:
    """Verify SHA-256 contract match and record final adjudication in t5_contracts.json."""
    if record.verdict not in VALID_VERDICTS or record.verdict == "PREREGISTERED":
        raise ValueError(f"Invalid final verdict: {record.verdict}")
    ledger = json.loads(path.read_text())
    contract = ledger["contracts"].get(record.hypothesis_id)
    if contract is None:
        raise ValueError(f"Unregistered contract: {record.hypothesis_id}")
    if contract["contract_sha256"] != record.contract_sha256:
        raise ValueError(f"Contract hash mismatch for {record.hypothesis_id}")
    ledger["adjudications"][record.hypothesis_id] = asdict(record)
    path.write_text(json.dumps(sanitize_json(ledger), indent=2) + "\n")
    return ledger


# ==============================================================================
# FRONTIER F11: FROZEN CARTAN-DEC ON UNSEEN OPENNEURO LABS #5 & #6
# ==============================================================================

def verify_cartan_dec_physics_selftest() -> dict[str, Any]:
    """Run exact built-in Cartan-DEC physics invariants before touching human EEG."""
    labels = list(cdec.PTS2D.keys())
    good = np.ones(len(labels), dtype=bool)
    mesh = cdec.build_valid_triangulation(labels, good)
    if mesh is None:
        raise RuntimeError("BioSemi64 triangulation failed self-test")
    simplices, grad_ops = mesh
    xy = np.array([cdec.PTS2D[l] for l in labels], dtype=np.float64)
    t = np.linspace(0.0, 4.0, 256)
    phi_wave = cdec.wrap_angle(1.5 * xy[:, 1:2] - 2.0 * np.pi * 6.0 * t[None, :])
    mw = cdec.dec_metrics_for_phase(phi_wave, simplices, grad_ops)
    c0 = xy[simplices[0]].mean(axis=0)
    phi_vort = np.repeat(np.arctan2(xy[:, 1] - c0[1], xy[:, 0] - c0[0])[:, None], 64, axis=1)
    mv = cdec.dec_metrics_for_phase(phi_vort, simplices, grad_ops)
    passed = (
        mw["vortex_density"] == 0.0
        and mw["pgd"] > 0.99
        and mw["ap_flux"] > 0.99
        and abs(mv["vortex_density"] - 1.0 / len(simplices)) < 1e-6
        and abs(mv["vortex_chirality"] - 1.0 / len(simplices)) < 1e-6
    )
    if not passed:
        raise AssertionError(f"Cartan-DEC physics self-test failed: wave={mw}, vortex={mv}")
    return {
        "passed": True,
        "n_triangles_biosemi64": int(len(simplices)),
        "pure_wave_vortex_density": mw["vortex_density"],
        "pure_wave_pgd": round(mw["pgd"], 5),
        "planted_vortex_density": round(mv["vortex_density"], 6),
    }


def read_edf_eeg(edf_path: Path, valid_label_map: dict[str, str]) -> tuple[list[str], np.ndarray, float]:
    """Zero-dependency standard EDF binary reader returning (matched_labels, data_uV[C, T], fs)."""
    with open(edf_path, "rb") as f:
        hdr = f.read(256)
        n_records = int(hdr[236:244].decode("ascii").strip())
        rec_dur = float(hdr[244:252].decode("ascii").strip())
        ns = int(hdr[252:256].decode("ascii").strip())

        def read_fields(width: int) -> list[str]:
            return [f.read(width).decode("ascii", errors="ignore").strip() for _ in range(ns)]

        labels = read_fields(16)
        _ = read_fields(80)  # transducer
        units = read_fields(8)
        phys_min = [float(x) for x in read_fields(8)]
        phys_max = [float(x) for x in read_fields(8)]
        dig_min = [float(x) for x in read_fields(8)]
        dig_max = [float(x) for x in read_fields(8)]
        _ = read_fields(80)  # prefiltering
        n_samp = [int(x) for x in read_fields(8)]
        _ = read_fields(32)  # reserved
        raw = np.fromfile(f, dtype="<i2")

    rec_total = sum(n_samp)
    if rec_total <= 0:
        raise ValueError(f"Invalid EDF record sample count in {edf_path.name}")
    if n_records <= 0 or n_records * rec_total > len(raw):
        n_records = len(raw) // rec_total
    raw = raw[: n_records * rec_total].reshape(n_records, rec_total)
    offsets = np.cumsum([0] + n_samp)

    matched_labels: list[str] = []
    matched_arrays: list[np.ndarray] = []
    fs_eeg: float | None = None
    seen_canon: set[str] = set()

    for i, lbl in enumerate(labels):
        # Clean common BIDS/EDF prefixes like "EEG Fp1-REF" -> "Fp1"
        tok = lbl.replace("EEG ", "").split("-")[0].strip()
        canon = valid_label_map.get(tok.lower())
        if canon is None or canon in seen_canon:
            continue
        seg = raw[:, offsets[i] : offsets[i + 1]].reshape(-1).astype(np.float64)
        scale = (phys_max[i] - phys_min[i]) / max(dig_max[i] - dig_min[i], 1.0)
        sig = (seg - dig_min[i]) * scale + phys_min[i]
        u = units[i].strip().lower()
        if u == "v":
            sig = sig * 1e6
        elif u == "mv":
            sig = sig * 1e3
        cur_fs = float(n_samp[i]) / rec_dur
        if fs_eeg is None:
            fs_eeg = cur_fs
        elif abs(cur_fs - fs_eeg) > 1e-3:
            continue
        seen_canon.add(canon)
        matched_labels.append(canon)
        matched_arrays.append(sig)

    if fs_eeg is None or len(matched_arrays) < 20:
        raise RuntimeError(f"Insufficient matched standard EEG channels ({len(matched_arrays)}) in {edf_path.name}")
    return matched_labels, np.vstack(matched_arrays), fs_eeg


def analyze_eeg_array_frozen_cartan_dec(
    eeg_labels: list[str],
    data_raw: np.ndarray,
    fs_raw: float,
    line_freq: float = 50.0,
    n_surrogates: int = 200,
    seed: int = 20261226,
) -> dict[str, Any]:
    """
    Exact frozen Cartan-DEC algorithm from `cartan_dec_eeg_engine.py` (ZERO retuning)
    plus clean-epoch Guard G11 60-90 Hz EMG control (matching `bdf_physics_engine.py`,
    with AC rail-saturation audit) & 200 spatial-shuffle surrogates per recording.
    """
    # 1. Clean-epoch Guard G11 60-90 Hz EMG + 8-13 Hz Alpha PSD at ~256 Hz (exact bdf_physics_engine.py hygiene)
    dec_psd = max(1, int(round(fs_raw / 256.0)))
    fs_psd = fs_raw / dec_psd
    X_psd = signal.resample_poly(data_raw, 1, dec_psd, axis=1)
    trim_psd = int(15 * fs_psd)
    if X_psd.shape[1] > 3 * trim_psd:
        X_psd = X_psd[:, trim_psd:-trim_psd]
    sos_hp_psd = signal.butter(4, 0.5, btype="highpass", fs=fs_psd, output="sos")
    X_psd = signal.sosfiltfilt(sos_hp_psd, X_psd, axis=1)
    for f0 in (line_freq, 2.0 * line_freq):
        if f0 < 0.48 * fs_psd:
            b_np, a_np = signal.iirnotch(f0, Q=30.0, fs=fs_psd)
            X_psd = signal.filtfilt(b_np, a_np, X_psd, axis=1)

    # True post-trim, post-0.5Hz-HPF AC rail-saturation detector (immune to benign slow DC baseline drift!)
    hp_p999_max_uv = float(np.max(np.percentile(np.abs(X_psd), 99.9, axis=1)))
    hp_ch_std_max_uv = float(np.max(np.std(X_psd, axis=1)))
    raw_rail_saturated = bool((hp_p999_max_uv >= 1000.0) or (hp_ch_std_max_uv >= 500.0))

    ch_iqr_psd = np.percentile(X_psd, 75, axis=1) - np.percentile(X_psd, 25, axis=1)
    med_iqr_psd = float(np.median(ch_iqr_psd))
    ch_p99_psd = np.percentile(np.abs(X_psd), 99, axis=1)
    good_ch_psd = (ch_iqr_psd > 0.05 * med_iqr_psd) & (ch_iqr_psd < 5.0 * med_iqr_psd) & (ch_p99_psd < 1000.0)
    if int(good_ch_psd.sum()) < 10:
        good_ch_psd = (ch_iqr_psd > 0.05 * med_iqr_psd) & (ch_iqr_psd < 5.0 * med_iqr_psd)
    X_psd_car = X_psd - np.mean(X_psd[good_ch_psd], axis=0, keepdims=True)

    ep_len_psd = int(4 * fs_psd)
    n_ep_psd = X_psd_car.shape[1] // ep_len_psd
    if n_ep_psd < 6:
        raise RuntimeError(f"Recording too short for 4-s clean PSD epochs (n_ep_psd={n_ep_psd})")
    ep_mat_psd = X_psd_car[:, : n_ep_psd * ep_len_psd].reshape(len(eeg_labels), n_ep_psd, ep_len_psd)
    ep_ptp_psd = np.median(np.ptp(ep_mat_psd[good_ch_psd], axis=2), axis=0)
    ep_p99_psd = np.percentile(np.abs(ep_mat_psd[good_ch_psd]), 99, axis=(0, 2))
    med_ptp_psd = float(np.median(ep_ptp_psd))
    mad_ptp_psd = float(np.median(np.abs(ep_ptp_psd - med_ptp_psd))) + 1e-9
    good_ep_psd = (
        (ep_ptp_psd < max(250.0, med_ptp_psd + 5.0 * 1.4826 * mad_ptp_psd))
        & (ep_ptp_psd > 1.0)
        & (ep_p99_psd < 500.0)
    )
    if int(good_ep_psd.sum()) < 10:
        good_ep_psd = ep_ptp_psd <= np.percentile(ep_ptp_psd, 50)

    clean_eps_psd = ep_mat_psd[:, good_ep_psd, :]
    win_psd = signal.windows.hann(ep_len_psd)
    win_norm_psd = float(np.sum(win_psd ** 2) * fs_psd)
    fft_psd = np.fft.rfft(clean_eps_psd * win_psd[None, None, :], axis=2)
    psd_ep = (np.abs(fft_psd) ** 2) / win_norm_psd
    psd_ep[:, :, 1:-1] *= 2.0
    psd_med = np.median(psd_ep, axis=1)  # (C, F) exact bdf_physics_engine.py line 279
    f_psd = np.fft.rfftfreq(ep_len_psd, d=1.0 / fs_psd)

    m_emg = (f_psd >= 60.0) & (f_psd <= 90.0)
    m_alp = (f_psd >= 8.0) & (f_psd <= 13.0)
    good_idx_psd = np.where(good_ch_psd)[0]
    emg_log_pow = float(np.log10(max(float(np.median(psd_med[good_idx_psd][:, m_emg].mean(axis=1))), 1e-20))) if m_emg.any() else float("nan")
    alpha_log_pow = float(np.log10(max(float(np.median(psd_med[good_idx_psd][:, m_alp].mean(axis=1))), 1e-20))) if m_alp.any() else float("nan")

    # Regional Guard G11 breakdown (CPO muscle-clean vs Frontal-Temporal EMG-prone)
    cpo_set = {"Cz", "CPz", "Pz", "POz", "Oz", "C1", "C2", "C3", "C4", "CP1", "CP2", "CP3", "CP4", "P1", "P2", "P3", "P4", "PO3", "PO4", "O1", "O2"}
    ft_set = {"Fp1", "Fp2", "Fpz", "AF7", "AF8", "F7", "F8", "FT7", "FT8", "T7", "T8", "TP7", "TP8"}
    cpo_idx = [i for i in good_idx_psd if eeg_labels[i] in cpo_set]
    ft_idx = [i for i in good_idx_psd if eeg_labels[i] in ft_set]
    emg_log_cpo = float(np.log10(max(float(np.mean(psd_med[cpo_idx][:, m_emg])), 1e-20))) if (cpo_idx and m_emg.any()) else float("nan")
    emg_log_ft = float(np.log10(max(float(np.mean(psd_med[ft_idx][:, m_emg])), 1e-20))) if (ft_idx and m_emg.any()) else float("nan")

    # 2. Exact frozen preprocessing from cartan_dec_eeg_engine.py lines 166-209
    dec = max(1, int(round(fs_raw / 128.0)))
    fs = fs_raw / dec
    X = signal.resample_poly(data_raw, 1, dec, axis=1)
    trim = int(15 * fs)
    if X.shape[1] > 3 * trim:
        X = X[:, trim:-trim]

    sos_hp = signal.butter(4, 0.5, btype="highpass", fs=fs, output="sos")
    X = signal.sosfiltfilt(sos_hp, X, axis=1)
    if line_freq < 0.48 * fs:
        b_n, a_n = signal.iirnotch(line_freq, Q=30.0, fs=fs)
        X = signal.filtfilt(b_n, a_n, X, axis=1)

    ch_iqr = np.percentile(X, 75, axis=1) - np.percentile(X, 25, axis=1)
    med_iqr = float(np.median(ch_iqr))
    good_ch = (ch_iqr > 0.05 * med_iqr) & (ch_iqr < 5.0 * med_iqr)
    X_car = X - np.mean(X[good_ch], axis=0, keepdims=True)

    ep_len = int(4 * fs)
    n_ep = X_car.shape[1] // ep_len
    if n_ep < 6:
        raise RuntimeError(f"Recording too short for 4-s epochs (n_ep={n_ep})")
    ep_mat = X_car[:, : n_ep * ep_len].reshape(len(eeg_labels), n_ep, ep_len)
    ep_ptp = np.median(np.ptp(ep_mat[good_ch], axis=2), axis=0)
    med_ptp = float(np.median(ep_ptp))
    mad_ptp = float(np.median(np.abs(ep_ptp - med_ptp))) + 1e-9
    good_ep = (ep_ptp < max(250.0, med_ptp + 5.0 * 1.4826 * mad_ptp)) & (ep_ptp > 1.0)
    if int(good_ep.sum()) < 12:
        good_ep = ep_ptp <= np.percentile(ep_ptp, 70)

    good_idx = np.where(good_ep)[0]
    if len(good_idx) > 60:
        good_idx = good_idx[np.linspace(0, len(good_idx) - 1, 60, dtype=int)]

    mesh = cdec.build_valid_triangulation(eeg_labels, good_ch)
    if mesh is None:
        raise RuntimeError("Insufficient valid standard scalp channels for Delaunay triangulation")
    simplices, grad_ops = mesh

    ep_mask = np.zeros(n_ep * ep_len, dtype=bool)
    for ei in good_idx:
        ep_mask[ei * ep_len : (ei + 1) * ep_len] = True
    time_idx = np.where(ep_mask)[0][::2]  # ~64 Hz exact phase grid for real metrics

    # Pre-generate 200 deterministic spatial-shuffle channel permutations over good channels
    rng = np.random.default_rng(seed)
    valid_ch_list = np.where(good_ch)[0]
    perms: list[np.ndarray] = []
    for _ in range(n_surrogates):
        p = np.arange(len(eeg_labels))
        p[valid_ch_list] = rng.permutation(valid_ch_list)
        perms.append(p)

    # Uniform temporal stride for 200 spatial-shuffle surrogates (~2 Hz = ~300-480 independent
    # phase snapshots x ~100 triangles = >30,000 triangle-timepoints/surrogate x 200 = >6M evals/band)
    surr_stride = max(1, len(time_idx) // 400)

    out: dict[str, Any] = {
        "fs_raw_hz": round(fs_raw, 2),
        "n_matched_channels": len(eeg_labels),
        "n_good_channels": int(good_ch.sum()),
        "n_valid_triangles": int(len(simplices)),
        "n_clean_epochs_used": int(len(good_idx)),
        "n_clean_psd_epochs": int(good_ep_psd.sum()),
        "n_surrogates": n_surrogates,
        "hp_p999_max_uv": round(hp_p999_max_uv, 2),
        "hp_ch_std_max_uv": round(hp_ch_std_max_uv, 2),
        "raw_rail_saturated": raw_rail_saturated,
        "log_emg_60_90": round(emg_log_pow, 4) if math.isfinite(emg_log_pow) else None,
        "log_emg_60_90_cpo": round(emg_log_cpo, 4) if math.isfinite(emg_log_cpo) else None,
        "log_emg_60_90_ft": round(emg_log_ft, 4) if math.isfinite(emg_log_ft) else None,
        "log_alpha_8_13": round(alpha_log_pow, 4) if math.isfinite(alpha_log_pow) else None,
    }

    for bname, (f1, f2) in [("theta", (4.0, 8.0)), ("alpha", (8.0, 13.0)), ("beta", (13.0, 30.0))]:
        sos_b = signal.butter(4, [f1, f2], btype="bandpass", fs=fs, output="sos")
        Xb = signal.sosfiltfilt(sos_b, X_car, axis=1)
        phi = np.angle(signal.hilbert(Xb, axis=1))[:, time_idx]
        m_real = cdec.dec_metrics_for_phase(phi, simplices, grad_ops)

        phi_s = phi[:, ::surr_stride]
        v_shuf = np.empty(n_surrogates, dtype=np.float64)
        p_shuf = np.empty(n_surrogates, dtype=np.float64)
        for si, perm in enumerate(perms):
            ms = cdec.dec_metrics_for_phase(phi_s[perm], simplices, grad_ops)
            v_shuf[si] = ms["vortex_density"]
            p_shuf[si] = ms["pgd"]

        v_shuf_mean = float(np.mean(v_shuf))
        p_shuf_mean = float(np.mean(p_shuf))
        emp_p_vort = float((1 + np.sum(v_shuf <= m_real["vortex_density"])) / (n_surrogates + 1))
        emp_p_pgd = float((1 + np.sum(p_shuf >= m_real["pgd"])) / (n_surrogates + 1))

        out[f"vortex_density_{bname}"] = round(m_real["vortex_density"], 5)
        out[f"vortex_shuf_mean_{bname}"] = round(v_shuf_mean, 5)
        out[f"vortex_supp_{bname}"] = round(m_real["vortex_density"] / max(v_shuf_mean, 1e-6), 4)
        out[f"vortex_emp_p_{bname}"] = fmt_p(emp_p_vort)
        out[f"pgd_{bname}"] = round(m_real["pgd"], 5)
        out[f"pgd_shuf_mean_{bname}"] = round(p_shuf_mean, 5)
        out[f"pgd_excess_{bname}"] = round(m_real["pgd"] - p_shuf_mean, 5)
        out[f"pgd_emp_p_{bname}"] = fmt_p(emp_p_pgd)
        out[f"ap_flux_{bname}"] = round(m_real["ap_flux"], 5)
        out[f"dec_dirichlet_energy_{bname}"] = round(m_real["dec_dirichlet_energy"], 5)

    return out


def list_s3_keys(dataset: str, prefix: str, suffix: str, max_pages: int = 3) -> list[str]:
    token = ""
    keys: list[str] = []
    ns = {"s3": "http://s3.amazonaws.com/doc/2006-03-01/"}
    for _ in range(max_pages):
        url = (
            f"{S3_OPENNEURO}/?list-type=2&prefix={urllib.parse.quote(dataset + '/' + prefix)}&max-keys=1000"
            + (f"&continuation-token={urllib.parse.quote(token)}" if token else "")
        )
        root = ET.fromstring(fetch_bytes(url, timeout=30))
        for c in root.findall("s3:Contents", ns):
            k_el = c.find("s3:Key", ns)
            if k_el is not None and k_el.text and k_el.text.endswith(suffix):
                keys.append(k_el.text)
        nt = root.find("s3:NextContinuationToken", ns)
        if nt is None or not nt.text:
            break
        token = nt.text
    return keys


def fetch_participants_map(dataset: str) -> dict[str, dict[str, Any]]:
    raw = fetch_bytes(f"{S3_OPENNEURO}/{dataset}/participants.tsv", timeout=25).decode("utf-8", errors="replace")
    lines = [ln.strip().split("\t") for ln in raw.splitlines() if ln.strip()]
    if len(lines) < 2:
        return {}
    hdr = [h.strip().lower() for h in lines[0]]
    out: dict[str, dict[str, Any]] = {}
    for row in lines[1:]:
        if not row:
            continue
        pid = row[0].strip()
        rec: dict[str, Any] = {}
        for i, col in enumerate(hdr):
            if i < len(row):
                rec[col] = row[i].strip()
        out[pid] = rec
    return out


def partial_corr(x: np.ndarray, y: np.ndarray, cov: np.ndarray) -> tuple[float | None, float | None]:
    mask = np.isfinite(x) & np.isfinite(y) & np.isfinite(cov)
    if int(mask.sum()) < 6:
        return None, None
    xv, yv, cv = x[mask], y[mask], cov[mask]
    X = np.column_stack([np.ones(len(xv)), cv])
    rx = xv - X @ np.linalg.lstsq(X, xv, rcond=None)[0]
    ry = yv - X @ np.linalg.lstsq(X, yv, rcond=None)[0]
    if np.std(rx) < 1e-12 or np.std(ry) < 1e-12:
        return None, None
    r, p = stats.pearsonr(rx, ry)
    return round(float(r), 4), fmt_p(float(p))


def summarize_eeg_band_proof(records: list[dict[str, Any]], key_prefix: str = "") -> dict[str, Any]:
    summary: dict[str, Any] = {}
    for b in ("theta", "alpha", "beta"):
        vk = f"{key_prefix}vortex_supp_{b}" if key_prefix else f"vortex_supp_{b}"
        pk = f"{key_prefix}pgd_excess_{b}" if key_prefix else f"pgd_excess_{b}"
        ek = f"{key_prefix}vortex_emp_p_{b}" if key_prefix else f"vortex_emp_p_{b}"
        v = np.array([r[vk] for r in records if vk in r and r[vk] is not None], dtype=np.float64)
        p = np.array([r[pk] for r in records if pk in r and r[pk] is not None], dtype=np.float64)
        emp = np.array([r[ek] for r in records if ek in r and r[ek] is not None], dtype=np.float64)
        tv, pv = stats.ttest_1samp(v, 1.0)
        tp, pp = stats.ttest_1samp(p, 0.0)
        summary[b] = {
            "n_subjects": int(len(v)),
            "vortex_supp_mean": round(float(v.mean()), 4),
            "vortex_supp_sd": round(float(v.std(ddof=1)), 4),
            "t_vs_shuffled_1": round(float(tv), 2),
            "p_vs_shuffled_1": fmt_p(float(pv)),
            "pct_subjects_emp_p_lt_005": round(float(np.mean(emp < 0.05) * 100.0), 1),
            "pgd_excess_mean": round(float(p.mean()), 4),
            "pgd_excess_sd": round(float(p.std(ddof=1)), 4),
            "t_pgd_gt_0": round(float(tp), 2),
            "p_pgd_gt_0": fmt_p(float(pp)),
        }
    return summary


def run_f11_unseen_eeg_labs(n_per_lab: int = 25, n_surrogates: int = 200) -> dict[str, Any]:
    """Run Frontier F11 blind on Unseen Lab #5 (ds005385 Germany) and Lab #6 (ds003775 Norway)."""
    t0 = time.time()
    print(f"\n=== FRONTIER F11: UNSEEN LABS #5 (ds005385) & #6 (ds003775) CARTAN-DEC (N={n_per_lab}/lab, {n_surrogates} shuf) ===", flush=True)
    selftest = verify_cartan_dec_physics_selftest()
    print(f"  [Self-Test] Cartan-DEC physics invariants PASSED ({selftest})", flush=True)

    valid_label_map = {k.lower(): k for k in cdec.PTS2D.keys()}
    eeg_tmp = TMP_ROOT / "f11_eeg"
    eeg_tmp.mkdir(parents=True, exist_ok=True)
    failures: list[dict[str, str]] = []

    # ---- LAB #5: OpenNeuro ds005385 (Dortmund Vital Study, Germany, BrainProducts 64-ch, EC + EO) ----
    print("  [Lab #5 ds005385 Germany] Listing ses-1 paired EyesClosed + EyesOpen subjects...", flush=True)
    part5 = fetch_participants_map("ds005385")
    keys5 = list_s3_keys("ds005385", "sub-", "_eeg.edf", max_pages=3)
    by_sub5: dict[str, dict[str, str]] = {}
    for k in keys5:
        parts = k.split("/")
        if len(parts) >= 4 and parts[2] == "ses-1":
            sub = parts[1]
            if k.endswith("task-EyesClosed_acq-pre_eeg.edf"):
                by_sub5.setdefault(sub, {})["EC"] = k
            elif k.endswith("task-EyesOpen_acq-pre_eeg.edf"):
                by_sub5.setdefault(sub, {})["EO"] = k
    cands5 = sorted([s for s, d in by_sub5.items() if "EC" in d and "EO" in d])

    recs5: list[dict[str, Any]] = []
    for idx, sub in enumerate(cands5):
        if len(recs5) >= n_per_lab:
            break
        p_ec = eeg_tmp / f"ds005385_{sub}_EC.edf"
        p_eo = eeg_tmp / f"ds005385_{sub}_EO.edf"
        try:
            download_to_file(f"{S3_OPENNEURO}/{by_sub5[sub]['EC']}", p_ec)
            lbl_ec, dat_ec, fs_ec = read_edf_eeg(p_ec, valid_label_map)
            res_ec = analyze_eeg_array_frozen_cartan_dec(
                lbl_ec, dat_ec, fs_ec, line_freq=50.0, n_surrogates=n_surrogates, seed=20261226 + idx * 2
            )
            p_ec.unlink()

            download_to_file(f"{S3_OPENNEURO}/{by_sub5[sub]['EO']}", p_eo)
            lbl_eo, dat_eo, fs_eo = read_edf_eeg(p_eo, valid_label_map)
            res_eo = analyze_eeg_array_frozen_cartan_dec(
                lbl_eo, dat_eo, fs_eo, line_freq=50.0, n_surrogates=n_surrogates, seed=20261226 + idx * 2 + 1
            )
            p_eo.unlink()

            age_raw = part5.get(sub, {}).get("age", "")
            age_val = float(age_raw) if age_raw and age_raw.replace(".", "", 1).isdigit() else None
            sex_val = part5.get(sub, {}).get("sex")
            rec5 = {
                "subject": sub,
                "age": age_val,
                "sex": sex_val,
                "eyes_closed": res_ec,
                "eyes_open": res_eo,
            }
            recs5.append(rec5)
            print(
                f"    [ds005385 {len(recs5):2d}/{n_per_lab}] {sub} (age={age_val}, ch={res_ec['n_good_channels']}, tri={res_ec['n_valid_triangles']}) | "
                f"EC alpha VSupp={res_ec['vortex_supp_alpha']:.4f} PGDex={res_ec['pgd_excess_alpha']:+.4f} | "
                f"EO alpha VSupp={res_eo['vortex_supp_alpha']:.4f} | dAlphaPow={res_ec['log_alpha_8_13'] - res_eo['log_alpha_8_13']:+.3f}",
                flush=True,
            )
        except Exception as exc:
            failures.append({"dataset": "ds005385", "subject": sub, "error": str(exc)})
            for p in (p_ec, p_eo):
                if p.exists():
                    p.unlink()

    if len(recs5) < 20:
        raise RuntimeError(f"Too few ds005385 subjects succeeded: {len(recs5)}")

    ec_list5 = [r["eyes_closed"] for r in recs5]
    eo_list5 = [r["eyes_open"] for r in recs5]
    topo5_ec = summarize_eeg_band_proof(ec_list5)
    topo5_eo = summarize_eeg_band_proof(eo_list5)

    # Within-subject Eyes-Closed vs Eyes-Open paired contrasts + Guard G11 clean-epoch EMG check
    def paired_ec_eo(metric: str, subset: list[dict[str, Any]] = recs5) -> dict[str, Any]:
        ec_a = np.array([r["eyes_closed"][metric] for r in subset], dtype=np.float64)
        eo_a = np.array([r["eyes_open"][metric] for r in subset], dtype=np.float64)
        t_val, p_val = stats.ttest_rel(ec_a, eo_a)
        return {
            "n_pairs": int(len(ec_a)),
            "ec_mean": round(float(ec_a.mean()), 4),
            "eo_mean": round(float(eo_a.mean()), 4),
            "delta_ec_minus_eo": round(float((ec_a - eo_a).mean()), 4),
            "paired_t": round(float(t_val), 3),
            "paired_p": fmt_p(float(p_val)),
        }

    # EMG-adjusted EC vs EO difference (regress delta_metric on delta_emg; intercept = change at zero EMG delta!)
    def emg_adjusted_ec_eo(metric: str, subset: list[dict[str, Any]] = recs5) -> dict[str, Any]:
        d_m = np.array([r["eyes_closed"][metric] - r["eyes_open"][metric] for r in subset], dtype=np.float64)
        d_e = np.array([r["eyes_closed"]["log_emg_60_90"] - r["eyes_open"]["log_emg_60_90"] for r in subset], dtype=np.float64)
        X = np.column_stack([np.ones(len(d_m)), d_e])
        XtX_inv = np.linalg.pinv(X.T @ X)
        beta = XtX_inv @ (X.T @ d_m)
        resid = d_m - X @ beta
        s2 = float(np.sum(resid ** 2) / max(len(d_m) - 2, 1))
        se0 = math.sqrt(max(s2 * float(XtX_inv[0, 0]), 1e-16))
        t0 = float(beta[0] / se0)
        p0 = float(2.0 * stats.t.sf(abs(t0), df=max(len(d_m) - 2, 1)))
        return {
            "n_pairs": int(len(d_m)),
            "emg_adj_delta_ec_minus_eo": round(float(beta[0]), 4),
            "t_emg_adj": round(t0, 3),
            "p_emg_adj": fmt_p(p0),
        }

    def build_ec_eo_block(subset: list[dict[str, Any]]) -> dict[str, Any]:
        return {
            "positive_ctrl_log_alpha_8_13": paired_ec_eo("log_alpha_8_13", subset),
            "guard_G11_log_emg_60_90": paired_ec_eo("log_emg_60_90", subset),
            "guard_G11_log_emg_60_90_ft": paired_ec_eo("log_emg_60_90_ft", subset),
            "guard_G11_log_emg_60_90_cpo": paired_ec_eo("log_emg_60_90_cpo", subset),
            "alpha_vortex_supp_raw": paired_ec_eo("vortex_supp_alpha", subset),
            "alpha_vortex_supp_emg_adj": emg_adjusted_ec_eo("vortex_supp_alpha", subset),
            "alpha_pgd_excess_raw": paired_ec_eo("pgd_excess_alpha", subset),
            "alpha_pgd_excess_emg_adj": emg_adjusted_ec_eo("pgd_excess_alpha", subset),
            "theta_vortex_supp_raw": paired_ec_eo("vortex_supp_theta", subset),
            "beta_vortex_supp_raw": paired_ec_eo("vortex_supp_beta", subset),
        }

    sat_subs5 = [
        r["subject"] for r in recs5
        if r["eyes_closed"]["raw_rail_saturated"] or r["eyes_open"]["raw_rail_saturated"]
    ]
    clean_recs5 = [r for r in recs5 if r["subject"] not in set(sat_subs5)]

    ages5 = np.array([r["age"] if r["age"] is not None else np.nan for r in recs5], dtype=np.float64)
    ec_v5 = np.array([r["eyes_closed"]["vortex_supp_alpha"] for r in recs5], dtype=np.float64)
    ec_p5 = np.array([r["eyes_closed"]["pgd_excess_alpha"] for r in recs5], dtype=np.float64)
    ec_e5 = np.array([r["eyes_closed"]["log_emg_60_90"] for r in recs5], dtype=np.float64)
    r_age_v5, p_age_v5 = partial_corr(ages5, ec_v5, ec_e5)
    r_age_p5, p_age_p5 = partial_corr(ages5, ec_p5, ec_e5)

    lab5_out = {
        "lab_label": "Lab #5 (Unseen): Dortmund Vital Study, IfADo Germany",
        "dataset_id": "ds005385",
        "doi": "doi:10.18112/openneuro.ds005385.v1.0.3",
        "license": "CC0",
        "pmid": "35285810",
        "pmcid": "PMC8961345",
        "hardware": "BrainProducts BrainAmp DC 64-ch (1000 Hz, FCz ref)",
        "fm_audit_verdict": "CLEAN_ZERO_SHOT",
        "n_subjects": len(recs5),
        "n_recordings_processed": len(recs5) * 2,
        "mean_valid_triangles": round(float(np.mean([r["eyes_closed"]["n_valid_triangles"] for r in recs5])), 1),
        "rail_saturated_subjects_flagged": sat_subs5,
        "surrogate_topology_proof_eyes_closed": topo5_ec,
        "surrogate_topology_proof_eyes_open": topo5_eo,
        "eyes_closed_vs_eyes_open_contrasts": build_ec_eo_block(recs5),
        "sensitivity_excluding_rail_saturated": {
            "n_clean_subjects": len(clean_recs5),
            "excluded_saturated_subjects": sat_subs5,
            "eyes_closed_vs_eyes_open_contrasts": build_ec_eo_block(clean_recs5) if len(clean_recs5) >= 10 else {},
        },
        "lifespan_age_emg_partialed": {
            "age_range_yr": [round(float(np.nanmin(ages5)), 1), round(float(np.nanmax(ages5)), 1)],
            "age_vs_ec_alpha_vortex_supp": {"r": r_age_v5, "p": p_age_v5},
            "age_vs_ec_alpha_pgd_excess": {"r": r_age_p5, "p": p_age_p5},
        },
        "per_subject_summary": [
            {
                "subject": r["subject"],
                "age": r["age"],
                "sex": r["sex"],
                "n_tri": r["eyes_closed"]["n_valid_triangles"],
                "ec_vsupp_alpha": r["eyes_closed"]["vortex_supp_alpha"],
                "ec_pgdex_alpha": r["eyes_closed"]["pgd_excess_alpha"],
                "eo_vsupp_alpha": r["eyes_open"]["vortex_supp_alpha"],
                "eo_pgdex_alpha": r["eyes_open"]["pgd_excess_alpha"],
                "ec_log_alpha": r["eyes_closed"]["log_alpha_8_13"],
                "eo_log_alpha": r["eyes_open"]["log_alpha_8_13"],
                "ec_log_emg": r["eyes_closed"]["log_emg_60_90"],
                "eo_log_emg": r["eyes_open"]["log_emg_60_90"],
                "ec_rail_saturated": r["eyes_closed"]["raw_rail_saturated"],
                "eo_rail_saturated": r["eyes_open"]["raw_rail_saturated"],
                "ec_hp_p999_max_uv": r["eyes_closed"]["hp_p999_max_uv"],
                "eo_hp_p999_max_uv": r["eyes_open"]["hp_p999_max_uv"],
            }
            for r in recs5
        ],
    }

    # ---- LAB #6: OpenNeuro ds003775 (SRM Resting-state EEG, University of Oslo, Norway, BioSemi 64-ch) ----
    print("\n  [Lab #6 ds003775 Norway] Listing ses-t1 & repeat ses-t2 subjects...", flush=True)
    part6 = fetch_participants_map("ds003775")
    keys6 = list_s3_keys("ds003775", "sub-", "_eeg.edf", max_pages=2)
    by_sub6: dict[str, dict[str, str]] = {}
    for k in keys6:
        parts = k.split("/")
        if len(parts) >= 4:
            sub, ses = parts[1], parts[2]
            if k.endswith("task-resteyesc_eeg.edf"):
                by_sub6.setdefault(sub, {})[ses] = k
    cands6 = sorted([s for s, d in by_sub6.items() if "ses-t1" in d])

    recs6: list[dict[str, Any]] = []
    retest_pairs6: list[dict[str, Any]] = []
    for idx, sub in enumerate(cands6):
        if len(recs6) >= n_per_lab:
            break
        p_t1 = eeg_tmp / f"ds003775_{sub}_t1.edf"
        p_t2 = eeg_tmp / f"ds003775_{sub}_t2.edf"
        try:
            download_to_file(f"{S3_OPENNEURO}/{by_sub6[sub]['ses-t1']}", p_t1)
            lbl1, dat1, fs1 = read_edf_eeg(p_t1, valid_label_map)
            res1 = analyze_eeg_array_frozen_cartan_dec(
                lbl1, dat1, fs1, line_freq=50.0, n_surrogates=n_surrogates, seed=20262226 + idx * 2
            )
            p_t1.unlink()

            res2 = None
            if "ses-t2" in by_sub6[sub]:
                download_to_file(f"{S3_OPENNEURO}/{by_sub6[sub]['ses-t2']}", p_t2)
                lbl2, dat2, fs2 = read_edf_eeg(p_t2, valid_label_map)
                res2 = analyze_eeg_array_frozen_cartan_dec(
                    lbl2, dat2, fs2, line_freq=50.0, n_surrogates=n_surrogates, seed=20262226 + idx * 2 + 1
                )
                p_t2.unlink()
                retest_pairs6.append({"subject": sub, "ses_t1": res1, "ses_t2": res2})

            age_raw = part6.get(sub, {}).get("age", "")
            age_val = float(age_raw) if age_raw and age_raw.replace(".", "", 1).isdigit() else None
            sex_val = part6.get(sub, {}).get("sex")
            recs6.append({"subject": sub, "age": age_val, "sex": sex_val, "ses_t1": res1, "has_t2": res2 is not None})
            t2_str = f" | t2 VSupp={res2['vortex_supp_alpha']:.4f}" if res2 else ""
            print(
                f"    [ds003775 {len(recs6):2d}/{n_per_lab}] {sub} (age={age_val}, ch={res1['n_good_channels']}, tri={res1['n_valid_triangles']}) | "
                f"t1 alpha VSupp={res1['vortex_supp_alpha']:.4f} PGDex={res1['pgd_excess_alpha']:+.4f}{t2_str}",
                flush=True,
            )
        except Exception as exc:
            failures.append({"dataset": "ds003775", "subject": sub, "error": str(exc)})
            for p in (p_t1, p_t2):
                if p.exists():
                    p.unlink()

    if len(recs6) < 20:
        raise RuntimeError(f"Too few ds003775 subjects succeeded: {len(recs6)}")

    topo6 = summarize_eeg_band_proof([r["ses_t1"] for r in recs6])
    retest_stats: dict[str, Any] = {"n_retest_pairs": len(retest_pairs6)}
    if len(retest_pairs6) >= 5:
        for metric in ("vortex_supp_alpha", "pgd_excess_alpha", "vortex_supp_theta", "vortex_supp_beta"):
            x1 = np.array([p["ses_t1"][metric] for p in retest_pairs6], dtype=np.float64)
            x2 = np.array([p["ses_t2"][metric] for p in retest_pairs6], dtype=np.float64)
            r_tr, p_tr = stats.pearsonr(x1, x2)
            t_tr, pt_tr = stats.ttest_rel(x2, x1)
            retest_stats[metric] = {
                "t1_mean": round(float(x1.mean()), 4),
                "t2_mean": round(float(x2.mean()), 4),
                "pearson_r": round(float(r_tr), 4),
                "pearson_p": fmt_p(float(p_tr)),
                "paired_drift_t": round(float(t_tr), 3),
                "paired_drift_p": fmt_p(float(pt_tr)),
            }

    ages6 = np.array([r["age"] if r["age"] is not None else np.nan for r in recs6], dtype=np.float64)
    v6 = np.array([r["ses_t1"]["vortex_supp_alpha"] for r in recs6], dtype=np.float64)
    p6 = np.array([r["ses_t1"]["pgd_excess_alpha"] for r in recs6], dtype=np.float64)
    e6 = np.array([r["ses_t1"]["log_emg_60_90"] for r in recs6], dtype=np.float64)
    r_age_v6, p_age_v6 = partial_corr(ages6, v6, e6)
    r_age_p6, p_age_p6 = partial_corr(ages6, p6, e6)

    lab6_out = {
        "lab_label": "Lab #6 (Unseen): SRM Resting-state EEG, University of Oslo, Norway",
        "dataset_id": "ds003775",
        "doi": "doi:10.18112/openneuro.ds003775.v1.0.0",
        "license": "CC0",
        "pmid": "32897598",
        "hardware": "BioSemi ActiveTwo 64-ch (1024 Hz)",
        "fm_audit_verdict": "CLEAN_ZERO_SHOT",
        "n_subjects": len(recs6),
        "n_recordings_processed": len(recs6) + len(retest_pairs6),
        "mean_valid_triangles": round(float(np.mean([r["ses_t1"]["n_valid_triangles"] for r in recs6])), 1),
        "surrogate_topology_proof_ses_t1": topo6,
        "test_retest_ses_t1_vs_ses_t2": retest_stats,
        "age_emg_partialed": {
            "age_range_yr": [round(float(np.nanmin(ages6)), 1), round(float(np.nanmax(ages6)), 1)],
            "age_vs_alpha_vortex_supp": {"r": r_age_v6, "p": p_age_v6},
            "age_vs_alpha_pgd_excess": {"r": r_age_p6, "p": p_age_p6},
        },
        "per_subject_summary": [
            {
                "subject": r["subject"],
                "age": r["age"],
                "sex": r["sex"],
                "n_tri": r["ses_t1"]["n_valid_triangles"],
                "vsupp_alpha": r["ses_t1"]["vortex_supp_alpha"],
                "pgdex_alpha": r["ses_t1"]["pgd_excess_alpha"],
                "vsupp_theta": r["ses_t1"]["vortex_supp_theta"],
                "vsupp_beta": r["ses_t1"]["vortex_supp_beta"],
                "log_alpha": r["ses_t1"]["log_alpha_8_13"],
                "log_emg": r["ses_t1"]["log_emg_60_90"],
                "has_ses_t2": r["has_t2"],
            }
            for r in recs6
        ],
    }

    # Adjudicate strictly against pre-registered contract F11
    a5 = topo5_ec["alpha"]
    a6 = topo6["alpha"]
    ec_alpha_p = lab5_out["eyes_closed_vs_eyes_open_contrasts"]["positive_ctrl_log_alpha_8_13"]["paired_p"]
    lab5_ok = (a5["vortex_supp_mean"] < 0.50 and a5["p_vs_shuffled_1"] < 1e-6 and a5["pgd_excess_mean"] > 0.05 and a5["p_pgd_gt_0"] < 1e-6)
    lab6_ok = (a6["vortex_supp_mean"] < 0.50 and a6["p_vs_shuffled_1"] < 1e-6 and a6["pgd_excess_mean"] > 0.05 and a6["p_pgd_gt_0"] < 1e-6)
    ec_ctrl_ok = ec_alpha_p is not None and ec_alpha_p < 0.01

    if lab5_ok and lab6_ok and ec_ctrl_ok:
        verdict = "SUPPORTED"
    elif (a5["vortex_supp_mean"] >= 0.85 or a5["p_vs_shuffled_1"] >= 0.05) or (a6["vortex_supp_mean"] >= 0.85 or a6["p_vs_shuffled_1"] >= 0.05):
        verdict = "FALSIFIED"
    else:
        verdict = "PARTIALLY_SUPPORTED"

    cumulative_6lab = load_prior_eeg_labs() + [
        {"lab_id": "Lab5_Germany_ds005385", "dataset": "ds005385", "country": "Germany", "hardware": "BrainProducts BrainAmp DC 64-ch", "n_subjects": len(recs5), "alpha_vortex_supp": a5["vortex_supp_mean"]},
        {"lab_id": "Lab6_Norway_ds003775", "dataset": "ds003775", "country": "Norway", "hardware": "BioSemi ActiveTwo 64-ch", "n_subjects": len(recs6), "alpha_vortex_supp": a6["vortex_supp_mean"]},
    ]
    total_n_6lab = sum(x["n_subjects"] for x in cumulative_6lab)

    return {
        "frontier_id": "F11_UNSEEN_MULTILAB_EEG_EXPANSION",
        "verdict": verdict,
        "wall_seconds": round(time.time() - t0, 1),
        "physics_selftest": selftest,
        "n_unseen_subjects_added": len(recs5) + len(recs6),
        "n_unseen_recordings_processed": lab5_out["n_recordings_processed"] + lab6_out["n_recordings_processed"],
        "cumulative_6lab_summary": {
            "n_labs": 6,
            "n_countries": 6,
            "n_hardware_families": 4,
            "total_human_subjects": total_n_6lab,
            "labs": cumulative_6lab,
        },
        "lab5_ds005385_germany": lab5_out,
        "lab6_ds003775_norway": lab6_out,
        "failed_subjects": failures,
    }


# ==============================================================================
# FRONTIER F12 — ARM 12A: FROZEN F1 NNLS BLOOD DECONVOLUTION ON UNSEEN GSE108215
# ==============================================================================

def verify_disjoint_blood_markers() -> None:
    lin_all = {g for gs in LINEAGE_PANELS.values() for g in gs}
    hub_overlap = lin_all & set(EXTENDED_BLOOD_HUBS)
    mod_overlap = {m: sorted(lin_all & set(gs)) for m, gs in TEST_MODULES.items() if lin_all & set(gs)}
    if hub_overlap or mod_overlap:
        raise AssertionError(f"Circularity between lineage markers and targets: {hub_overlap}, {mod_overlap}")


def deconvolve_nnls_frozen(expr_log2: pd.DataFrame) -> tuple[pd.DataFrame, dict[str, int]]:
    """EXACT frozen NNLS 6-lineage deconvolution from audit_f1_blood_deconvolution_N709.py."""
    lineages = list(LINEAGE_PANELS.keys())
    present_genes: list[str] = []
    basis_rows: list[np.ndarray] = []
    per_lin_present: dict[str, int] = {}
    for li, lin in enumerate(lineages):
        cnt = 0
        for g in LINEAGE_PANELS[lin]:
            if g in expr_log2.index:
                present_genes.append(g)
                row = np.zeros(len(lineages), dtype=np.float64)
                row[li] = 1.0
                basis_rows.append(row)
                cnt += 1
        per_lin_present[lin] = cnt
    B = np.vstack(basis_rows)
    sub = np.power(2.0, expr_log2.loc[present_genes].values.astype(np.float64))
    scale = np.maximum(np.percentile(sub, 95, axis=1, keepdims=True), 1e-6)
    sub_norm = sub / scale

    fracs = np.zeros((expr_log2.shape[1], len(lineages)), dtype=np.float64)
    for j in range(expr_log2.shape[1]):
        w, _ = optimize.nnls(B, sub_norm[:, j])
        tot = float(w.sum())
        fracs[j] = w / tot if tot > 1e-12 else np.full(len(lineages), 1.0 / len(lineages))

    df_f = pd.DataFrame(fracs, index=expr_log2.columns, columns=lineages)
    lymph = df_f["T_CD4"] + df_f["T_CD8"] + df_f["NK"] + df_f["B_cell"]
    df_f["NLR"] = df_f["Neutrophil"] / np.maximum(lymph, 1e-3)
    return df_f, per_lin_present


def paired_raw_and_cell_adjusted_frozen(D_expr: np.ndarray, D_frac: np.ndarray, n_pcs: int) -> tuple[np.ndarray, np.ndarray, float]:
    """EXACT frozen Guard G25 uncentered SVD cell-fraction adjustment from audit_f1_blood_deconvolution_N709.py."""
    _, n = D_expr.shape
    mean_raw = D_expr.mean(axis=1)
    sd_raw = np.maximum(D_expr.std(axis=1, ddof=1), 1e-8)
    t_raw = mean_raw / (sd_raw / np.sqrt(n))

    u, s, _ = np.linalg.svd(D_frac, full_matrices=False)
    k = min(n_pcs, D_frac.shape[1], max(1, n - 4))
    var_captured = float(np.sum(s[:k] ** 2) / max(np.sum(s ** 2), 1e-12))
    Z = u[:, :k] * s[:k]  # UNCENTERED top-k shift basis!
    X = np.column_stack([np.ones(n, dtype=np.float64), Z])
    XtX_inv = np.linalg.pinv(X.T @ X)
    B_hat = (XtX_inv @ X.T) @ D_expr.T
    resid = D_expr.T - X @ B_hat
    df_res = max(1, n - X.shape[1])
    s2 = np.sum(resid ** 2, axis=0) / df_res
    se_int = np.sqrt(np.maximum(s2 * XtX_inv[0, 0], 1e-16))
    t_adj = B_hat[0] / se_int
    return t_raw, t_adj, var_captured


def did_raw_and_cell_adjusted(D_expr: np.ndarray, D_frac: np.ndarray, is_treat: np.ndarray, n_pcs: int) -> tuple[np.ndarray, np.ndarray, float]:
    """Two-arm Difference-in-Differences OLS on paired deltas: D_expr ~ 1 + is_MAP (+ top-k D_frac PCs)."""
    n = len(is_treat)
    Y = D_expr.T  # (n, n_genes)

    X_raw = np.column_stack([np.ones(n, dtype=np.float64), is_treat.astype(np.float64)])
    XtX_r = np.linalg.pinv(X_raw.T @ X_raw)
    B_r = XtX_r @ (X_raw.T @ Y)
    res_r = Y - X_raw @ B_r
    s2_r = np.sum(res_r ** 2, axis=0) / max(n - X_raw.shape[1], 1)
    t_raw = B_r[1] / np.sqrt(np.maximum(s2_r * XtX_r[1, 1], 1e-16))

    u, s, _ = np.linalg.svd(D_frac, full_matrices=False)
    k = min(n_pcs, D_frac.shape[1], max(1, n - 5))
    var_cap = float(np.sum(s[:k] ** 2) / max(np.sum(s ** 2), 1e-12))
    Z = u[:, :k] * s[:k]
    X_adj = np.column_stack([np.ones(n, dtype=np.float64), is_treat.astype(np.float64), Z])
    XtX_a = np.linalg.pinv(X_adj.T @ X_adj)
    B_a = XtX_a @ (X_adj.T @ Y)
    res_a = Y - X_adj @ B_a
    s2_a = np.sum(res_a ** 2, axis=0) / max(n - X_adj.shape[1], 1)
    t_adj = B_a[1] / np.sqrt(np.maximum(s2_a * XtX_a[1, 1], 1e-16))
    return t_raw, t_adj, var_cap


def guard_g25_planted_demargination_test() -> dict[str, Any]:
    """EXACT Guard G25 synthetic planted +15% monocyte demargination verification (seed=20261211)."""
    rng = np.random.default_rng(20261211)
    n, n_genes = 30, 200
    f_pre = rng.dirichlet([55, 12, 33], size=n)
    shift = np.column_stack([
        -0.10 + rng.normal(0, 0.02, n),
        +0.15 + rng.normal(0, 0.02, n),
        -0.05 + rng.normal(0, 0.02, n),
    ])
    f_post = np.clip(f_pre + shift, 0.01, 0.98)
    f_post /= f_post.sum(axis=1, keepdims=True)
    D_frac = f_post - f_pre
    E_cell = np.ones((n_genes, 3))
    E_cell[:40, 1] = 4.0
    Y_pre = E_cell @ f_pre.T + rng.normal(0, 0.08, (n_genes, n))
    Y_post = E_cell @ f_post.T + rng.normal(0, 0.08, (n_genes, n))
    t_raw, t_adj, _ = paired_raw_and_cell_adjusted_frozen(Y_post - Y_pre, D_frac, n_pcs=2)
    mono_raw = float(np.mean(t_raw[:40]))
    mono_adj = float(np.mean(t_adj[:40]))
    passed = abs(mono_raw) > 8.0 and abs(mono_adj) < 1.5
    if not passed:
        raise AssertionError(f"Guard G25 failed: raw={mono_raw}, adj={mono_adj}")
    return {
        "guard": "G25_LEUKOCYTE_DEMARGINATION_CONFOUND",
        "planted_monocyte_shift": "+15% (true intracellular delta = 0.0)",
        "naive_paired_mean_t_monocyte_genes": round(mono_raw, 3),
        "cell_adjusted_mean_t_monocyte_genes": round(mono_adj, 3),
        "attenuation_pct": round((1.0 - abs(mono_adj) / max(abs(mono_raw), 1e-6)) * 100.0, 2),
        "matches_frozen_f1_reference": abs(mono_raw - 19.309) < 0.01 and abs(mono_adj - (-0.259)) < 0.01,
        "passed": passed,
    }


def parse_geo_array_frozen(mat_gz: Path, annot_gz: Path) -> tuple[pd.DataFrame, list[str], list[str], list[list[str]], bool]:
    """EXACT frozen parse_geo_array from audit_f1_blood_deconvolution_N709.py."""
    probe_to_sym: dict[str, str] = {}
    in_tbl = False
    id_i, sym_i = 0, 0
    with gzip.open(annot_gz, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!platform_table_begin"):
                in_tbl = True
                h = f.readline().strip().split("\t")
                id_i = h.index("ID")
                sym_i = next(i for i, c in enumerate(h) if "gene symbol" in c.lower())
                continue
            if line.startswith("!platform_table_end"):
                break
            if in_tbl:
                p = line.rstrip("\n").split("\t")
                if len(p) > sym_i and p[sym_i].strip():
                    probe_to_sym[p[id_i].strip()] = p[sym_i].split("///")[0].strip()

    gsms, titles, chars, rows, cols, in_expr = [], [], [], [], [], False
    with gzip.open(mat_gz, "rt", errors="replace") as f:
        for line in f:
            if line.startswith("!Sample_geo_accession"):
                gsms = [x.strip('"') for x in line.strip().split("\t")[1:]]
            elif line.startswith("!Sample_title"):
                titles = [x.strip('"') for x in line.strip().split("\t")[1:]]
            elif line.startswith("!Sample_characteristics_ch1"):
                chars.append([x.strip('"') for x in line.strip().split("\t")[1:]])
            elif line.startswith("!series_matrix_table_begin"):
                in_expr = True
                cols = [x.strip('"') for x in f.readline().strip().split("\t")]
                continue
            elif line.startswith("!series_matrix_table_end"):
                break
            elif in_expr:
                p = line.strip().split("\t")
                if len(p) == len(cols):
                    sym = probe_to_sym.get(p[0].strip('"'), "")
                    if sym:
                        rows.append((sym, [float(x) if x not in ("", "null", "NA") else np.nan for x in p[1:]]))

    df_p = pd.DataFrame([r[1] for r in rows], columns=cols[1:])
    df_p["symbol"] = [r[0] for r in rows]
    expr = df_p.groupby("symbol").mean().dropna()
    log2_applied = False
    if float(np.nanmax(expr.values)) > 50.0:
        min_v = float(np.nanmin(expr.values))
        expr = np.log2(expr + (max(1.0, 1.0 - min_v) if min_v <= 0 else 1.0))
        log2_applied = True
    return expr, gsms, titles, chars, log2_applied


def perm_module_test_frozen(series: pd.Series, genes: list[str], n_perm: int = 10000, seed: int = 42) -> dict[str, Any]:
    """Frozen F1 competitive gene-label permutation (assumes gene independence; pair with VIF & subject_perm_p!)."""
    rng = np.random.default_rng(seed)
    present = [g for g in genes if g in series.index]
    vals = series.values.astype(np.float64)
    obs = float(series.loc[present].mean())
    idx = rng.integers(0, len(vals), size=(n_perm, len(present)))
    null = vals[idx].mean(axis=1)
    p = float((np.sum(np.abs(null) >= abs(obs)) + 1) / (n_perm + 1))
    return {"k": len(present), "mean_t": round(obs, 4), "gene_perm_p_frozen_f1_parity": round(p, 5)}


def subject_level_module_inference(
    t_series: pd.Series,
    expr_index: pd.Index,
    D_expr: np.ndarray,
    D_frac: np.ndarray,
    genes: list[str],
    contrast_kind: str,
    cell_adjusted: bool,
    n_pcs: int,
    is_treat: np.ndarray | None = None,
    n_perm: int = 10000,
    seed: int = 42,
) -> dict[str, Any]:
    """
    Rigorous module-level inference combining:
      1. Frozen F1 competitive gene-label permutation (parity readout),
      2. Pairwise inter-gene correlation (mean_r, median_r) & CAMERA Variance Inflation Factor (VIF),
      3. Individual gene counts (n_indiv_p < 0.05, n_positive, n_negative),
      4. Self-contained subject-level module-score OLS (mean log2 module delta per subject),
      5. 10,000-iteration subject-label permutation test preserving exact inter-gene covariance!
    """
    frozen = perm_module_test_frozen(t_series, genes, n_perm=n_perm, seed=seed)
    gene_to_pos = {g: i for i, g in enumerate(expr_index)}
    present = [g for g in genes if g in gene_to_pos]
    pos = [gene_to_pos[g] for g in present]
    k = len(present)
    E_mod = D_expr[pos, :]  # (k, n)
    n = E_mod.shape[1]
    Y_mod = E_mod.T  # (n, k)

    # Build exact design matrix matching the contrast
    u_f, s_f, _ = np.linalg.svd(D_frac, full_matrices=False)
    if contrast_kind == "paired":
        k_pc = min(n_pcs, D_frac.shape[1], max(1, n - 4))
        Z = u_f[:, :k_pc] * s_f[:k_pc]
        X = np.column_stack([np.ones(n, dtype=np.float64), Z]) if cell_adjusted else np.ones((n, 1), dtype=np.float64)
        coef_idx = 0
    elif contrast_kind == "did":
        assert is_treat is not None
        k_pc = min(n_pcs, D_frac.shape[1], max(1, n - 5))
        Z = u_f[:, :k_pc] * s_f[:k_pc]
        X = (
            np.column_stack([np.ones(n, dtype=np.float64), is_treat.astype(np.float64), Z])
            if cell_adjusted
            else np.column_stack([np.ones(n, dtype=np.float64), is_treat.astype(np.float64)])
        )
        coef_idx = 1
    else:
        raise ValueError(f"Unknown contrast_kind: {contrast_kind}")

    df_res = max(1, n - X.shape[1])
    XtX_inv = np.linalg.pinv(X.T @ X)
    B_hat = (XtX_inv @ X.T) @ Y_mod  # (p, k)
    resid = Y_mod - X @ B_hat  # (n, k)
    s2 = np.sum(resid ** 2, axis=0) / df_res
    t_genes = B_hat[coef_idx] / np.sqrt(np.maximum(s2 * XtX_inv[coef_idx, coef_idx], 1e-16))
    p_genes = 2.0 * stats.t.sf(np.abs(t_genes), df=df_res)
    obs_mean_t = float(np.mean(t_genes))

    # Inter-gene correlation & CAMERA VIF on residualized deltas
    if k >= 2:
        corr_m = np.corrcoef(resid.T)
        tri_i, tri_j = np.triu_indices(k, k=1)
        off_r = corr_m[tri_i, tri_j]
        off_r = off_r[np.isfinite(off_r)]
        mean_r = float(np.mean(off_r)) if len(off_r) else 0.0
        med_r = float(np.median(off_r)) if len(off_r) else 0.0
        vif = 1.0 + (k - 1) * max(0.0, mean_r)
    else:
        mean_r, med_r, vif = 0.0, 0.0, 1.0

    # Self-contained subject-level module-score OLS (mean log2 module delta per subject)
    m_score = Y_mod.mean(axis=1)  # (n,)
    b_sc = (XtX_inv @ X.T) @ m_score
    res_sc = m_score - X @ b_sc
    s2_sc = float(np.sum(res_sc ** 2) / df_res)
    t_sc = float(b_sc[coef_idx] / math.sqrt(max(s2_sc * float(XtX_inv[coef_idx, coef_idx]), 1e-16)))
    p_sc = float(2.0 * stats.t.sf(abs(t_sc), df=df_res))

    # 10,000-iteration subject-level permutation test preserving exact inter-gene covariance!
    rng = np.random.default_rng(seed + 10000)
    null_mean_t = np.empty(n_perm, dtype=np.float64)
    batch = 500
    if contrast_kind == "paired":
        if not cell_adjusted:
            for start in range(0, n_perm, batch):
                bsz = min(batch, n_perm - start)
                signs = rng.choice(np.array([-1.0, 1.0]), size=(bsz, n))
                Y_b = signs[:, :, None] * Y_mod[None, :, :]  # (bsz, n, k)
                mu_b = Y_b.mean(axis=1)
                sd_b = np.maximum(Y_b.std(axis=1, ddof=1), 1e-8)
                t_b = mu_b / (sd_b / math.sqrt(n))
                null_mean_t[start : start + bsz] = t_b.mean(axis=1)
        else:
            ZtZ = Z.T @ Z  # invariant under sign flips!
            ZtY = Z.T @ Y_mod  # invariant under joint sign flips!
            Y_sq = np.sum(Y_mod ** 2, axis=0)  # (k,) invariant under sign flips!
            for start in range(0, n_perm, batch):
                bsz = min(batch, n_perm - start)
                signs = rng.choice(np.array([-1.0, 1.0]), size=(bsz, n))
                # Build batched (bsz, 1+k_pc, 1+k_pc) Gram matrices and (bsz, 1+k_pc, k) RHS
                sZ = signs @ Z  # (bsz, k_pc)
                sY = signs @ Y_mod  # (bsz, k)
                G = np.zeros((bsz, 1 + k_pc, 1 + k_pc), dtype=np.float64)
                G[:, 0, 0] = float(n)
                G[:, 0, 1:] = sZ
                G[:, 1:, 0] = sZ
                G[:, 1:, 1:] = ZtZ[None, :, :]
                RHS = np.zeros((bsz, 1 + k_pc, k), dtype=np.float64)
                RHS[:, 0, :] = sY
                RHS[:, 1:, :] = ZtY[None, :, :]
                G_inv = np.linalg.pinv(G)
                B_b = G_inv @ RHS  # (bsz, 1+k_pc, k)
                # Residual sum of squares = Y^T Y - sum(B * RHS)
                rss_b = np.maximum(Y_sq[None, :] - np.sum(B_b * RHS, axis=1), 1e-16)
                s2_b = rss_b / df_res
                t_b = B_b[:, 0, :] / np.sqrt(np.maximum(s2_b * G_inv[:, 0, 0][:, None], 1e-16))
                null_mean_t[start : start + bsz] = t_b.mean(axis=1)
    else:
        assert is_treat is not None
        n1 = int(np.sum(is_treat > 0.5))
        ones_col = np.ones(n, dtype=np.float64)
        sum_Y = Y_mod.sum(axis=0)  # (k,)
        Y_sq = np.sum(Y_mod ** 2, axis=0)  # (k,)
        if not cell_adjusted:
            for start in range(0, n_perm, batch):
                bsz = min(batch, n_perm - start)
                idx_perm = np.argsort(rng.random((bsz, n)), axis=1)
                tr_b = np.zeros((bsz, n), dtype=np.float64)
                rows_i = np.arange(bsz)[:, None]
                tr_b[rows_i, idx_perm[:, :n1]] = 1.0
                # Fast exact 2-group OLS via Gram matrix (2x2)
                G = np.zeros((bsz, 2, 2), dtype=np.float64)
                G[:, 0, 0] = float(n)
                G[:, 0, 1] = float(n1)
                G[:, 1, 0] = float(n1)
                G[:, 1, 1] = float(n1)
                RHS = np.zeros((bsz, 2, k), dtype=np.float64)
                RHS[:, 0, :] = sum_Y[None, :]
                RHS[:, 1, :] = tr_b @ Y_mod
                G_inv = np.linalg.pinv(G)
                B_b = G_inv @ RHS
                rss_b = np.maximum(Y_sq[None, :] - np.sum(B_b * RHS, axis=1), 1e-16)
                s2_b = rss_b / df_res
                t_b = B_b[:, 1, :] / np.sqrt(np.maximum(s2_b * G_inv[:, 1, 1][:, None], 1e-16))
                null_mean_t[start : start + bsz] = t_b.mean(axis=1)
        else:
            sum_Z = Z.sum(axis=0)  # (k_pc,)
            ZtZ = Z.T @ Z  # (k_pc, k_pc)
            ZtY = Z.T @ Y_mod  # (k_pc, k)
            p_dim = 2 + k_pc
            for start in range(0, n_perm, batch):
                bsz = min(batch, n_perm - start)
                idx_perm = np.argsort(rng.random((bsz, n)), axis=1)
                tr_b = np.zeros((bsz, n), dtype=np.float64)
                rows_i = np.arange(bsz)[:, None]
                tr_b[rows_i, idx_perm[:, :n1]] = 1.0
                trZ = tr_b @ Z  # (bsz, k_pc)
                trY = tr_b @ Y_mod  # (bsz, k)
                G = np.zeros((bsz, p_dim, p_dim), dtype=np.float64)
                G[:, 0, 0] = float(n)
                G[:, 0, 1] = float(n1)
                G[:, 1, 0] = float(n1)
                G[:, 1, 1] = float(n1)
                G[:, 0, 2:] = sum_Z[None, :]
                G[:, 2:, 0] = sum_Z[None, :]
                G[:, 1, 2:] = trZ
                G[:, 2:, 1] = trZ
                G[:, 2:, 2:] = ZtZ[None, :, :]
                RHS = np.zeros((bsz, p_dim, k), dtype=np.float64)
                RHS[:, 0, :] = sum_Y[None, :]
                RHS[:, 1, :] = trY
                RHS[:, 2:, :] = ZtY[None, :, :]
                G_inv = np.linalg.pinv(G)
                B_b = G_inv @ RHS
                rss_b = np.maximum(Y_sq[None, :] - np.sum(B_b * RHS, axis=1), 1e-16)
                s2_b = rss_b / df_res
                t_b = B_b[:, 1, :] / np.sqrt(np.maximum(s2_b * G_inv[:, 1, 1][:, None], 1e-16))
                null_mean_t[start : start + bsz] = t_b.mean(axis=1)

    subj_perm_p = float((1 + np.sum(np.abs(null_mean_t) >= abs(obs_mean_t))) / (n_perm + 1))

    return {
        "k": k,
        "mean_t": round(obs_mean_t, 4),
        "gene_perm_p_frozen_f1_parity": frozen["gene_perm_p_frozen_f1_parity"],
        "inter_gene_mean_r": round(mean_r, 4),
        "inter_gene_median_r": round(med_r, 4),
        "camera_vif": round(vif, 3),
        "n_genes_indiv_p_lt_005": int(np.sum(p_genes < 0.05)),
        "min_indiv_gene_p": fmt_p(float(np.min(p_genes))) if len(p_genes) else None,
        "n_genes_positive": int(np.sum(t_genes > 0.0)),
        "n_genes_negative": int(np.sum(t_genes < 0.0)),
        "module_score_t": round(t_sc, 4),
        "module_score_p": fmt_p(p_sc),
        "subject_perm_p": round(subj_perm_p, 5),
    }


def summarize_blood_cell_shifts(D_frac: np.ndarray, cols: list[str], d_nlr: np.ndarray) -> dict[str, Any]:
    out: dict[str, Any] = {}
    for i, c in enumerate(cols):
        t, p = stats.ttest_1samp(D_frac[:, i], 0.0)
        out[c] = {"mean_delta_frac": round(float(D_frac[:, i].mean()), 5), "t": round(float(t), 3), "p": fmt_p(float(p))}
    t_n, p_n = stats.ttest_1samp(d_nlr, 0.0)
    out["NLR"] = {"mean_delta": round(float(d_nlr.mean()), 4), "t": round(float(t_n), 3), "p": fmt_p(float(p_n))}
    return out


def run_f12_arm12a_geo_gse108215() -> dict[str, Any]:
    """Arm 12A: Unseen Human Peripheral Blood Cohort #7 — GEO GSE108215 (MAP vs HEP 9-mo RCT, N=86)."""
    t0 = time.time()
    print("\n=== FRONTIER F12 ARM 12A: UNSEEN GEO BLOOD COHORT #7 (GSE108215 MAP vs HEP RCT, N=86) ===", flush=True)
    verify_disjoint_blood_markers()
    g25 = guard_g25_planted_demargination_test()
    print(f"  [Guard G25] PASSED: naive={g25['naive_paired_mean_t_monocyte_genes']} -> adj={g25['cell_adjusted_mean_t_monocyte_genes']} ({g25['attenuation_pct']}% attenuation, exact F1 match={g25['matches_frozen_f1_reference']})", flush=True)

    geo_tmp = TMP_ROOT / "f12a_geo"
    geo_tmp.mkdir(parents=True, exist_ok=True)
    p_mat = geo_tmp / "GSE108215_series_matrix.txt.gz"
    p_gpl = geo_tmp / "GPL570.annot.gz"
    try:
        print("  Downloading GSE108215_series_matrix.txt.gz & GPL570.annot.gz...", flush=True)
        download_to_file(f"{GEO_BASE}/series/GSE108nnn/GSE108215/matrix/GSE108215_series_matrix.txt.gz", p_mat)
        download_to_file(f"{GEO_BASE}/platforms/GPLnnn/GPL570/annot/GPL570.annot.gz", p_gpl)
        expr, gsms, titles, chars, log2_applied = parse_geo_array_frozen(p_mat, p_gpl)
    finally:
        for p in (p_mat, p_gpl):
            if p.exists():
                p.unlink()

    print(f"  Parsed GSE108215: {expr.shape[0]} unique gene symbols x {expr.shape[1]} samples (log2_applied={log2_applied})", flush=True)
    fracs, lin_cov = deconvolve_nnls_frozen(expr)
    lineages = list(LINEAGE_PANELS.keys())

    # Parse sample metadata cleanly (group, treatment, gender, race, RIN, subject M-code)
    meta_rows = []
    for i, (gsm, title) in enumerate(zip(gsms, titles)):
        cd: dict[str, str] = {}
        for row in chars:
            if i < len(row) and ":" in row[i]:
                k, v = row[i].split(":", 1)
                cd[k.strip().lower()] = v.strip()
        m = re.search(r"-(M\d+)-", title)
        if not m:
            raise ValueError(f"Unrecognized subject ID in GSE108215 sample title: {title}")
        rin_str = cd.get("rna integrity number (rin)", "")
        meta_rows.append({
            "gsm": gsm,
            "subject": m.group(1),
            "group": cd.get("group", ""),
            "phase": cd.get("treatment", ""),
            "gender": cd.get("gender", ""),
            "race": cd.get("race", ""),
            "rin": float(rin_str) if rin_str else np.nan,
        })
    meta = pd.DataFrame(meta_rows)

    def build_arm_pairs(arm: str) -> tuple[list[str], np.ndarray, np.ndarray, np.ndarray, int]:
        sub_m = meta[meta["group"] == arm]
        pre = sub_m[sub_m["phase"] == "Pre"].set_index("subject")
        post = sub_m[sub_m["phase"] == "Post"].set_index("subject")
        pairs = sorted(set(pre.index) & set(post.index))
        # Sample-swap sanity guard: verify gender & race match identically across every Pre/Post pair!
        mismatches = sum(
            1 for s in pairs
            if (pre.loc[s, "gender"] != post.loc[s, "gender"]) or (pre.loc[s, "race"] != post.loc[s, "race"])
        )
        c_pre = [str(pre.loc[s, "gsm"]) for s in pairs]
        c_post = [str(post.loc[s, "gsm"]) for s in pairs]
        D_e = expr[c_post].values - expr[c_pre].values
        D_f = fracs.loc[c_post, lineages].values - fracs.loc[c_pre, lineages].values
        d_n = fracs.loc[c_post, "NLR"].values - fracs.loc[c_pre, "NLR"].values
        return pairs, D_e, D_f, d_n, mismatches

    map_pairs, D_map_e, D_map_f, d_map_nlr, map_swaps = build_arm_pairs("MAP")
    hep_pairs, D_hep_e, D_hep_f, d_hep_nlr, hep_swaps = build_arm_pairs("HEP")
    if map_swaps != 0 or hep_swaps != 0:
        raise AssertionError(f"GSE108215 demographic mismatch across paired Pre/Post samples: MAP={map_swaps}, HEP={hep_swaps}")

    # 1. Within-MAP paired Post vs Pre (n_pairs=17, frozen n_pcs=3)
    t_map_raw, t_map_adj, var_map = paired_raw_and_cell_adjusted_frozen(D_map_e, D_map_f, n_pcs=3)
    s_map_raw = pd.Series(t_map_raw, index=expr.index)
    s_map_adj = pd.Series(t_map_adj, index=expr.index)

    # 2. Within-HEP active control paired Post vs Pre (n_pairs=18, frozen n_pcs=3)
    t_hep_raw, t_hep_adj, var_hep = paired_raw_and_cell_adjusted_frozen(D_hep_e, D_hep_f, n_pcs=3)
    s_hep_raw = pd.Series(t_hep_raw, index=expr.index)
    s_hep_adj = pd.Series(t_hep_adj, index=expr.index)

    # 3. RCT Difference-in-Differences: Delta_MAP (17) vs Delta_HEP (18)
    D_all_e = np.hstack([D_map_e, D_hep_e])
    D_all_f = np.vstack([D_map_f, D_hep_f])
    is_map = np.array([1.0] * len(map_pairs) + [0.0] * len(hep_pairs), dtype=np.float64)
    t_did_raw, t_did_adj, var_did = did_raw_and_cell_adjusted(D_all_e, D_all_f, is_map, n_pcs=3)
    s_did_raw = pd.Series(t_did_raw, index=expr.index)
    s_did_adj = pd.Series(t_did_adj, index=expr.index)

    # Module tests: frozen F1 gene-label parity + CAMERA VIF + self-contained module-score OLS + 10k subject-label permutation!
    mod_results: dict[str, Any] = {}
    for m_idx, (mname, mgenes) in enumerate(TEST_MODULES.items()):
        mod_results[mname] = {
            "MAP_paired_raw": subject_level_module_inference(
                s_map_raw, expr.index, D_map_e, D_map_f, mgenes, "paired", False, 3, seed=201 + m_idx * 10
            ),
            "MAP_paired_cell_adj": subject_level_module_inference(
                s_map_adj, expr.index, D_map_e, D_map_f, mgenes, "paired", True, 3, seed=202 + m_idx * 10
            ),
            "HEP_active_ctrl_raw": subject_level_module_inference(
                s_hep_raw, expr.index, D_hep_e, D_hep_f, mgenes, "paired", False, 3, seed=203 + m_idx * 10
            ),
            "HEP_active_ctrl_cell_adj": subject_level_module_inference(
                s_hep_adj, expr.index, D_hep_e, D_hep_f, mgenes, "paired", True, 3, seed=204 + m_idx * 10
            ),
            "RCT_DiD_MAP_minus_HEP_raw": subject_level_module_inference(
                s_did_raw, expr.index, D_all_e, D_all_f, mgenes, "did", False, 3, is_treat=is_map, seed=205 + m_idx * 10
            ),
            "RCT_DiD_MAP_minus_HEP_cell_adj": subject_level_module_inference(
                s_did_adj, expr.index, D_all_e, D_all_f, mgenes, "did", True, 3, is_treat=is_map, seed=206 + m_idx * 10
            ),
        }

    # Per-hub table for all pre-registered SKY blood hubs
    df_map_raw_df = len(map_pairs) - 1
    df_map_adj_df = len(map_pairs) - 4
    df_did_raw_df = len(is_map) - 2
    df_did_adj_df = len(is_map) - 5

    hub_table: list[dict[str, Any]] = []
    for g in EXTENDED_BLOOD_HUBS:
        if g not in expr.index:
            hub_table.append({"gene": g, "present": False})
            continue
        tmr, tma = float(s_map_raw[g]), float(s_map_adj[g])
        thr, tha = float(s_hep_raw[g]), float(s_hep_adj[g])
        tdr, tda = float(s_did_raw[g]), float(s_did_adj[g])
        hub_table.append({
            "gene": g,
            "primary_hub": g in PRIMARY_BLOOD_HUBS,
            "present": True,
            "MAP_t_raw": round(tmr, 3),
            "MAP_p_raw": fmt_p(float(2.0 * stats.t.sf(abs(tmr), df=df_map_raw_df))),
            "MAP_t_cell_adj": round(tma, 3),
            "MAP_p_cell_adj": fmt_p(float(2.0 * stats.t.sf(abs(tma), df=df_map_adj_df))),
            "HEP_t_raw": round(thr, 3),
            "HEP_t_cell_adj": round(tha, 3),
            "DiD_t_raw": round(tdr, 3),
            "DiD_p_raw": fmt_p(float(2.0 * stats.t.sf(abs(tdr), df=df_did_raw_df))),
            "DiD_t_cell_adj": round(tda, 3),
            "DiD_p_cell_adj": fmt_p(float(2.0 * stats.t.sf(abs(tda), df=df_did_adj_df))),
        })

    # Honest Arm 12A adjudication under VALID subject-level inference (immune to inter-gene correlation / CAMERA VIF!)
    # Predicted directions from SKY v2.1: type1_ifn (+), nfkb_tlr (-), pparg_brakes (+)
    ifn_map_adj = mod_results["type1_ifn_antiviral"]["MAP_paired_cell_adj"]
    ifn_did_adj = mod_results["type1_ifn_antiviral"]["RCT_DiD_MAP_minus_HEP_cell_adj"]
    nfkb_map_adj = mod_results["nfkb_tlr_proinflam"]["MAP_paired_cell_adj"]
    nfkb_did_adj = mod_results["nfkb_tlr_proinflam"]["RCT_DiD_MAP_minus_HEP_cell_adj"]
    brk_map_adj = mod_results["pparg_nfkb_brakes_oos"]["MAP_paired_cell_adj"]
    brk_did_adj = mod_results["pparg_nfkb_brakes_oos"]["RCT_DiD_MAP_minus_HEP_cell_adj"]

    def passes_subject_level(stat: dict[str, Any], sign: int) -> bool:
        dir_ok = (stat["mean_t"] > 0 and stat["module_score_t"] > 0) if sign > 0 else (stat["mean_t"] < 0 and stat["module_score_t"] < 0)
        return bool(dir_ok and stat["subject_perm_p"] < 0.05 and stat["module_score_p"] is not None and stat["module_score_p"] < 0.05)

    replicated_modules_subject_valid = []
    if passes_subject_level(ifn_map_adj, +1) or passes_subject_level(ifn_did_adj, +1):
        replicated_modules_subject_valid.append("type1_ifn_antiviral")
    if passes_subject_level(nfkb_map_adj, -1) or passes_subject_level(nfkb_did_adj, -1):
        replicated_modules_subject_valid.append("nfkb_tlr_proinflam")
    if passes_subject_level(brk_map_adj, +1) or passes_subject_level(brk_did_adj, +1):
        replicated_modules_subject_valid.append("pparg_nfkb_brakes_oos")

    # Explicitly flag any competitive gene-label-only enrichment inflated by inter-gene correlation (CAMERA VIF)
    vif_inflated_competitive_only = []
    for mname, sign, stats_pair in [
        ("type1_ifn_antiviral", +1, [("MAP_paired_cell_adj", ifn_map_adj), ("RCT_DiD_MAP_minus_HEP_cell_adj", ifn_did_adj)]),
        ("nfkb_tlr_proinflam", -1, [("MAP_paired_cell_adj", nfkb_map_adj), ("RCT_DiD_MAP_minus_HEP_cell_adj", nfkb_did_adj)]),
        ("pparg_nfkb_brakes_oos", +1, [("MAP_paired_cell_adj", brk_map_adj), ("RCT_DiD_MAP_minus_HEP_cell_adj", brk_did_adj)]),
    ]:
        for cname, st in stats_pair:
            dir_ok = (st["mean_t"] > 0) if sign > 0 else (st["mean_t"] < 0)
            if dir_ok and st["gene_perm_p_frozen_f1_parity"] < 0.05 and st["subject_perm_p"] >= 0.05:
                vif_inflated_competitive_only.append({
                    "module": mname,
                    "contrast": cname,
                    "mean_t": st["mean_t"],
                    "gene_perm_p_frozen_f1_parity": st["gene_perm_p_frozen_f1_parity"],
                    "camera_vif": st["camera_vif"],
                    "inter_gene_mean_r": st["inter_gene_mean_r"],
                    "subject_perm_p": st["subject_perm_p"],
                    "module_score_p": st["module_score_p"],
                    "n_genes_indiv_p_lt_005": st["n_genes_indiv_p_lt_005"],
                    "n_genes_concordant": st["n_genes_positive"] if sign > 0 else st["n_genes_negative"],
                    "k": st["k"],
                })

    arm_verdict = "SUPPORTED" if len(replicated_modules_subject_valid) >= 1 else "HONEST_NULL"

    print(
        f"  [GSE108215] MAP pairs={len(map_pairs)}, HEP pairs={len(hep_pairs)} | "
        f"IFN DiD_adj: mean_t={ifn_did_adj['mean_t']:+.3f} ({ifn_did_adj['n_genes_positive']}/{ifn_did_adj['k']} pos, 0/18 indiv p<0.05={ifn_did_adj['n_genes_indiv_p_lt_005']==0}) | "
        f"VIF={ifn_did_adj['camera_vif']:.2f} (r={ifn_did_adj['inter_gene_mean_r']:.3f}) | "
        f"gene_perm_p={ifn_did_adj['gene_perm_p_frozen_f1_parity']} vs subject_perm_p={ifn_did_adj['subject_perm_p']} (score_p={ifn_did_adj['module_score_p']}) -> {arm_verdict}",
        flush=True,
    )

    return {
        "arm_id": "ARM_12A_UNSEEN_GEO_BLOOD_COHORT7",
        "verdict": arm_verdict,
        "wall_seconds": round(time.time() - t0, 1),
        "dataset": {
            "accession": "GSE108215",
            "platform": "GPL570 (Affymetrix Human Genome U133 Plus 2.0)",
            "pmid": "29900257",
            "pmcid": "PMC5996403",
            "doi": "10.1016/j.dib.2018.03.086",
            "population": "Elderly subjects (aged 60-90 years) with mild cognitive impairment (Singapore)",
            "design": "9-month randomized controlled trial: Mindfulness Awareness Practice (MAP) vs Health Education Program (HEP)",
            "n_total_samples": int(len(gsms)),
            "n_unique_genes": int(expr.shape[0]),
            "n_paired_MAP": len(map_pairs),
            "n_paired_HEP": len(hep_pairs),
            "demographic_pair_swap_errors": map_swaps + hep_swaps,
            "log2_transform_applied": log2_applied,
            "lineage_marker_coverage": lin_cov,
        },
        "guard_G25_planted_demargination_test": g25,
        "global_raw_vs_cell_adj_r": {
            "MAP_paired": round(float(np.corrcoef(t_map_raw, t_map_adj)[0, 1]), 4),
            "HEP_paired": round(float(np.corrcoef(t_hep_raw, t_hep_adj)[0, 1]), 4),
            "RCT_DiD": round(float(np.corrcoef(t_did_raw, t_did_adj)[0, 1]), 4),
        },
        "cell_var_captured_top3_svd": {
            "MAP_paired": round(var_map, 4),
            "HEP_paired": round(var_hep, 4),
            "RCT_DiD": round(var_did, 4),
        },
        "mean_baseline_immune_fractions": {k: round(float(fracs[k].mean()), 4) for k in lineages},
        "leukocyte_shifts": {
            "MAP_paired_post_minus_pre": summarize_blood_cell_shifts(D_map_f, lineages, d_map_nlr),
            "HEP_paired_post_minus_pre": summarize_blood_cell_shifts(D_hep_f, lineages, d_hep_nlr),
        },
        "modules_raw_vs_cell_adjusted": mod_results,
        "replicated_modules_subject_valid_p05": replicated_modules_subject_valid,
        "vif_inflated_competitive_only_flags": vif_inflated_competitive_only,
        "preregistered_sky_hubs": hub_table,
    }


# ==============================================================================
# FRONTIER F12 — ARM 12B: FROZEN MAYER / RMSSD / RESP ON PHYSIONET FANTASIA N=40
# ==============================================================================

def dfa_alpha1_frozen(rr_ms: np.ndarray) -> float:
    """EXACT frozen DFA alpha1 (4..16 beats) from analyze_physionet_meditation_hrv.py."""
    x = np.cumsum(rr_ms - np.mean(rr_ms))
    scales = np.arange(4, 17)
    flucts = []
    for s in scales:
        n_seg = len(x) // s
        if n_seg < 4:
            continue
        segs = x[: n_seg * s].reshape(n_seg, s)
        t = np.arange(s, dtype=np.float64)
        t_c = t - t.mean()
        denom = float(np.sum(t_c ** 2))
        slopes = (segs @ t_c) / denom
        intercepts = segs.mean(axis=1) - slopes * t.mean()
        trend = intercepts[:, None] + slopes[:, None] * t[None, :]
        rms = float(np.sqrt(np.mean((segs - trend) ** 2)))
        if rms > 0.0:
            flucts.append((math.log10(s), math.log10(rms)))
    if len(flucts) < 5:
        return float("nan")
    arr = np.asarray(flucts, dtype=np.float64)
    slope, _ = np.polyfit(arr[:, 0], arr[:, 1], 1)
    return float(slope)


def decode_wfdb_mit_beats(ann_bytes: bytes, fs: float) -> np.ndarray:
    """Decode PhysioNet MIT beat annotation file (.ecg) to beat timestamps in seconds."""
    words = np.frombuffer(ann_bytes, dtype="<u2")
    beat_codes = {1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 34, 35, 38}
    t_cur = 0
    beats: list[int] = []
    i = 0
    n_w = len(words)
    while i < n_w:
        w = int(words[i])
        code = w >> 10
        val = w & 0x3FF
        if code == 0 and val == 0:
            break
        if code == 59:  # SKIP: 4-byte mixed-endian signed int
            if i + 2 < n_w:
                skip = (int(words[i + 1]) << 16) | int(words[i + 2])
                if skip >= (1 << 31):
                    skip -= (1 << 32)
                t_cur += skip
            i += 3
            continue
        if code in (60, 61, 62):
            i += 1
            continue
        if code == 63:
            i += 1 + ((val + 1) // 2)
            continue
        t_cur += val
        if code in beat_codes:
            beats.append(t_cur)
        i += 1
    return np.asarray(beats, dtype=np.float64) / fs


def parse_wfdb_header(hea_text: str) -> dict[str, Any]:
    lines = [ln.strip() for ln in hea_text.splitlines() if ln.strip()]
    p0 = lines[0].split()
    rec_name = p0[0]
    n_sig = int(p0[1])
    fs = float(p0[2].split("/")[0])
    n_samp = int(p0[3])
    sigs = []
    for ln in lines[1 : 1 + n_sig]:
        sp = ln.split()
        sigs.append({
            "file": sp[0],
            "fmt": int(sp[1].split("+")[0]),
            "gain": float(sp[2].split("(")[0].split("/")[0]),
            "init_val": int(sp[5]),
            "checksum": int(sp[6]),
            "desc": sp[8] if len(sp) > 8 else "",
        })
    age_val, sex_val = None, None
    for ln in lines[1 + n_sig :]:
        if ln.startswith("#"):
            m_age = re.search(r"Age:\s*(\d+)", ln, re.I)
            m_sex = re.search(r"Sex:\s*([MF])", ln, re.I)
            if m_age:
                age_val = int(m_age.group(1))
            if m_sex:
                sex_val = m_sex.group(1).upper()
    return {
        "record": rec_name,
        "n_sig": n_sig,
        "fs": fs,
        "n_samp": n_samp,
        "signals": sigs,
        "age": age_val,
        "sex": sex_val,
    }


def decode_wfdb_resp_signal(dat_bytes: bytes, hea: dict[str, Any]) -> tuple[np.ndarray, bool]:
    """Decode RESP channel from WFDB format 16 or format 212 with bit-exact 16-bit checksum audit."""
    n_sig = hea["n_sig"]
    n_samp = hea["n_samp"]
    fmt = hea["signals"][0]["fmt"]
    resp_idx = next((i for i, s in enumerate(hea["signals"]) if "RESP" in s["desc"].upper()), 0)

    if fmt == 16:
        arr = np.frombuffer(dat_bytes, dtype="<i2")
        n_rows = min(n_samp, len(arr) // n_sig)
        mat = arr[: n_rows * n_sig].reshape(n_rows, n_sig).astype(np.int32)
    elif fmt == 212:
        b = np.frombuffer(dat_bytes, dtype=np.uint8)
        n_triplets = len(b) // 3
        b3 = b[: n_triplets * 3].reshape(-1, 3).astype(np.int32)
        s0 = b3[:, 0] | ((b3[:, 1] & 0x0F) << 8)
        s1 = b3[:, 2] | ((b3[:, 1] & 0xF0) << 4)
        s0 = np.where(s0 >= 2048, s0 - 4096, s0)
        s1 = np.where(s1 >= 2048, s1 - 4096, s1)
        vals = np.empty(n_triplets * 2, dtype=np.int32)
        vals[0::2] = s0
        vals[1::2] = s1
        n_rows = min(n_samp, len(vals) // n_sig)
        mat = vals[: n_rows * n_sig].reshape(n_rows, n_sig)
    else:
        raise ValueError(f"Unsupported WFDB format {fmt} in {hea['record']}")

    # Verify 16-bit modulo-65536 WFDB checksum on RESP channel when complete (handles signed/unsigned .hea encoding)
    chk_u16 = int(np.sum(mat[:, resp_idx], dtype=np.int64) & 0xFFFF)
    exp_u16 = int(hea["signals"][resp_idx]["checksum"]) & 0xFFFF
    chk_ok = (n_rows == n_samp) and (chk_u16 == exp_u16) and (int(mat[0, resp_idx]) == hea["signals"][resp_idx]["init_val"])
    return mat[:, resp_idx].astype(np.float64), chk_ok


def compute_hrv_metrics_frozen(t_rr: np.ndarray, rr_ms: np.ndarray) -> dict[str, float] | None:
    """EXACT frozen HRV spectral/time-domain/DFA metrics from analyze_physionet_meditation_hrv.py."""
    if len(rr_ms) < 120:
        return None
    mean_rr = float(np.mean(rr_ms))
    mean_hr = 60000.0 / mean_rr
    sdnn = float(np.std(rr_ms, ddof=1))
    diff_rr = np.diff(rr_ms)
    rmssd = float(np.sqrt(np.mean(diff_rr ** 2)))
    pnn50 = float(np.mean(np.abs(diff_rr) > 50.0) * 100.0)
    a1 = dfa_alpha1_frozen(rr_ms)

    fs = 4.0
    t_uni = np.arange(t_rr[0], t_rr[-1], 1.0 / fs)
    if len(t_uni) < 256:
        return None
    cs = interpolate.CubicSpline(t_rr, rr_ms)
    rr_uni = signal.detrend(cs(t_uni), type="linear")
    nperseg = min(len(rr_uni), int(256 * fs))
    freqs, psd = signal.welch(rr_uni, fs=fs, nperseg=nperseg, noverlap=nperseg // 2)
    trapezoid = getattr(np, "trapezoid", None) or np.trapz

    def band_pow(f_lo: float, f_hi: float) -> float:
        m = (freqs >= f_lo) & (freqs < f_hi)
        return float(trapezoid(psd[m], freqs[m])) if int(m.sum()) >= 2 else 0.0

    lf = band_pow(0.04, 0.15)
    hf = band_pow(0.15, 0.40)
    mayer = band_pow(0.04, 0.12)
    lf_hf = lf / max(hf, 1e-6)
    tot_lf_hf = lf + hf

    m_auto = (freqs >= 0.03) & (freqs <= 0.40)
    f_auto, p_auto = freqs[m_auto], psd[m_auto]
    f_peak = float(f_auto[int(np.argmax(p_auto))])
    peak_band_pow = band_pow(max(0.03, f_peak - 0.025), min(0.40, f_peak + 0.025))
    peak_conc = peak_band_pow / max(tot_lf_hf, 1e-6)

    return {
        "mean_hr_bpm": mean_hr,
        "sdnn_ms": sdnn,
        "rmssd_ms": rmssd,
        "pnn50_pct": pnn50,
        "lf_ms2": lf,
        "hf_ms2": hf,
        "mayer_004_012_ms2": mayer,
        "lf_hf_ratio": lf_hf,
        "f_peak_hz": f_peak,
        "peak_concentration": peak_conc,
        "dfa_alpha1": a1,
    }


def compute_resp_metrics_frozen(resp_8hz: np.ndarray, fs_r: float) -> tuple[float, float, float]:
    """EXACT frozen respiratory centroid & spectral regularity (`resp_conc`) from run_f10_sleep_resp_cartan_dec.py."""
    rseg = resp_8hz - float(np.mean(resp_8hz))
    if float(np.std(rseg)) <= 1e-5 or len(rseg) < int(30 * fs_r):
        return float("nan"), float("nan"), float("nan")
    nperseg = min(len(rseg), int(60 * fs_r))
    fr, pr = signal.welch(rseg, fs=fs_r, nperseg=nperseg)
    m = (fr >= 0.08) & (fr <= 0.50)
    if not m.any() or float(pr[m].sum()) <= 0.0:
        return float("nan"), float("nan"), float("nan")
    pm = pr[m]
    fm = fr[m]
    resp_hz = float(np.sum(fm * pm) / np.sum(pm))
    resp_peak_hz = float(fm[int(np.argmax(pm))])
    resp_conc = float(np.max(pm) / np.sum(pm))
    return resp_hz, resp_peak_hz, resp_conc


def run_f12_arm12b_physionet_fantasia() -> dict[str, Any]:
    """Arm 12B: Unseen PhysioNet Cohort #2 — Fantasia Database v1.0.0 (N=40 healthy adults, ECG + RESP)."""
    t0 = time.time()
    print("\n=== FRONTIER F12 ARM 12B: UNSEEN PHYSIONET COHORT #2 (FANTASIA N=40, ECG + RESPIRATION) ===", flush=True)
    recs_txt = fetch_bytes(f"{PHYSIONET_FANTASIA}/RECORDS", timeout=20).decode("ascii")
    rec_ids = [ln.strip() for ln in recs_txt.splitlines() if ln.strip()]

    pn_tmp = TMP_ROOT / "f12b_fantasia"
    pn_tmp.mkdir(parents=True, exist_ok=True)

    subject_rows: list[dict[str, Any]] = []
    failures: list[dict[str, str]] = []
    n_chk_ok = 0

    for idx, rid in enumerate(rec_ids, 1):
        group = "young" if "y" in rid else "elderly"
        p_dat = pn_tmp / f"{rid}.dat"
        try:
            hea = parse_wfdb_header(fetch_bytes(f"{PHYSIONET_FANTASIA}/{rid}.hea", timeout=20).decode("ascii"))
            ann_bytes = fetch_bytes(f"{PHYSIONET_FANTASIA}/{rid}.ecg", timeout=30)
            beat_t = decode_wfdb_mit_beats(ann_bytes, hea["fs"])
            download_to_file(f"{PHYSIONET_FANTASIA}/{rid}.dat", p_dat)
            resp_raw, chk_ok = decode_wfdb_resp_signal(p_dat.read_bytes(), hea)
            p_dat.unlink()
            if chk_ok:
                n_chk_ok += 1

            # Exact frozen RR ectopic/artifact filter from analyze_physionet_meditation_hrv.py
            rr_all = np.diff(beat_t) * 1000.0
            t_all = beat_t[1:]
            valid = (rr_all >= 350.0) & (rr_all <= 1800.0)
            t_c, rr_c = t_all[valid], rr_all[valid]
            if len(rr_c) < 300:
                raise RuntimeError(f"Too few valid beats ({len(rr_c)})")
            med_rr = signal.medfilt(rr_c, kernel_size=11)
            keep = np.abs(rr_c - med_rr) / np.maximum(med_rr, 1.0) < 0.25
            t_c, rr_c = t_c[keep], rr_c[keep]
            mono = np.concatenate([[True], np.diff(t_c) > 0.05])
            t_c, rr_c = t_c[mono], rr_c[mono]

            # Decimate RESP to ~8 Hz cleanly (exact 250 / 31 -> ~8.06 Hz via resample_poly or decimate by 5 then 6 = 8.33 Hz)
            resp_8 = signal.decimate(signal.decimate(resp_raw, 5, zero_phase=True), 6, zero_phase=True)
            fs_r = hea["fs"] / 30.0  # 8.3333 Hz

            # 1. Middle 45-min whole-recording frozen HRV + RESP summary (exact parity with analyze_physionet_meditation_hrv.py!)
            mid = 0.5 * (t_c[0] + t_c[-1])
            m45 = (t_c >= mid - 1350.0) & (t_c <= mid + 1350.0)
            hrv45 = compute_hrv_metrics_frozen(t_c[m45], rr_c[m45]) if int(m45.sum()) >= 300 else compute_hrv_metrics_frozen(t_c, rr_c)
            if hrv45 is None:
                raise RuntimeError("Whole-recording HRV extraction returned None")
            s_r45 = max(0, int((mid - 1350.0) * fs_r))
            e_r45 = min(len(resp_8), int((mid + 1350.0) * fs_r))
            rhz45, rpk45, rcon45 = compute_resp_metrics_frozen(resp_8[s_r45:e_r45], fs_r)

            # 2. Within-subject non-overlapping 5-minute windows across full 120-min recording!
            win_sec = 300.0
            t_start = float(t_c[0])
            t_end = min(float(t_c[-1]), len(resp_8) / fs_r)
            n_wins = int((t_end - t_start) // win_sec)
            w_mayer, w_rmssd, w_pconc, w_rhz, w_rcon, w_lfhf = [], [], [], [], [], []
            for wi in range(n_wins):
                ws = t_start + wi * win_sec
                we = ws + win_sec
                mw = (t_c >= ws) & (t_c < we)
                if int(mw.sum()) < 150:
                    continue
                hw = compute_hrv_metrics_frozen(t_c[mw], rr_c[mw])
                if hw is None:
                    continue
                rs = int(ws * fs_r)
                re_i = int(we * fs_r)
                if re_i > len(resp_8):
                    continue
                rhz, _, rcon = compute_resp_metrics_frozen(resp_8[rs:re_i], fs_r)
                if not (math.isfinite(rhz) and math.isfinite(rcon)):
                    continue
                w_mayer.append(math.log10(max(hw["mayer_004_012_ms2"], 1e-3)))
                w_rmssd.append(math.log10(max(hw["rmssd_ms"], 1e-3)))
                w_pconc.append(hw["peak_concentration"])
                w_rhz.append(rhz)
                w_rcon.append(rcon)
                w_lfhf.append(math.log10(max(hw["lf_hf_ratio"], 1e-3)))

            def safe_r(a: list[float], b: list[float]) -> float | None:
                if len(a) < 8:
                    return None
                aa, bb = np.asarray(a, dtype=np.float64), np.asarray(b, dtype=np.float64)
                if np.std(aa) < 1e-12 or np.std(bb) < 1e-12:
                    return None
                return round(float(stats.pearsonr(aa, bb)[0]), 4)

            r_rhz_mayer = safe_r(w_rhz, w_mayer)
            r_rhz_rmssd = safe_r(w_rhz, w_rmssd)
            r_rhz_lfhf = safe_r(w_rhz, w_lfhf)
            r_rcon_mayer = safe_r(w_rcon, w_mayer)
            r_rcon_rmssd = safe_r(w_rcon, w_rmssd)
            r_rcon_pconc = safe_r(w_rcon, w_pconc)

            row = {
                "record": rid,
                "group": group,
                "age": hea["age"],
                "sex": hea["sex"],
                "wfdb_format": hea["signals"][0]["fmt"],
                "wfdb_checksum_verified": chk_ok,
                "n_valid_beats": int(len(rr_c)),
                "n_5min_windows": len(w_mayer),
                "mean_hr_bpm": round(hrv45["mean_hr_bpm"], 2),
                "sdnn_ms": round(hrv45["sdnn_ms"], 2),
                "rmssd_ms": round(hrv45["rmssd_ms"], 2),
                "mayer_004_012_ms2": round(hrv45["mayer_004_012_ms2"], 1),
                "hf_ms2": round(hrv45["hf_ms2"], 1),
                "lf_hf_ratio": round(hrv45["lf_hf_ratio"], 3),
                "f_peak_hz": round(hrv45["f_peak_hz"], 4),
                "peak_concentration": round(hrv45["peak_concentration"], 3),
                "dfa_alpha1": round(hrv45["dfa_alpha1"], 3),
                "resp_centroid_hz": round(rhz45, 4) if math.isfinite(rhz45) else None,
                "resp_peak_hz": round(rpk45, 4) if math.isfinite(rpk45) else None,
                "resp_conc": round(rcon45, 4) if math.isfinite(rcon45) else None,
                "ws_r_resp_hz_vs_log_mayer": r_rhz_mayer,
                "ws_r_resp_hz_vs_log_rmssd": r_rhz_rmssd,
                "ws_r_resp_hz_vs_log_lfhf": r_rhz_lfhf,
                "ws_r_resp_conc_vs_log_mayer": r_rcon_mayer,
                "ws_r_resp_conc_vs_log_rmssd": r_rcon_rmssd,
                "ws_r_resp_conc_vs_hrv_pconc": r_rcon_pconc,
            }
            subject_rows.append(row)
            if idx <= 5 or idx % 10 == 0 or idx == len(rec_ids):
                print(
                    f"    [Fantasia {idx:2d}/{len(rec_ids)}] {rid} ({group:7s}, age={hea['age']}, fmt={hea['signals'][0]['fmt']}, chk={chk_ok}) | "
                    f"Mayer={row['mayer_004_012_ms2']:6.1f} RMSSD={row['rmssd_ms']:5.1f} DFAa1={row['dfa_alpha1']:.2f} | "
                    f"resp_hz={row['resp_centroid_hz']} ws_r(rhz,Mayer)={r_rhz_mayer} ws_r(rhz,RMSSD)={r_rhz_rmssd}",
                    flush=True,
                )
        except Exception as exc:
            failures.append({"record": rid, "error": str(exc)})
            if p_dat.exists():
                p_dat.unlink()

    if len(subject_rows) < 30:
        raise RuntimeError(f"Too few Fantasia subjects succeeded: {len(subject_rows)}")

    young = [r for r in subject_rows if r["group"] == "young"]
    elderly = [r for r in subject_rows if r["group"] == "elderly"]

    def summarize_fantasia_subset(rows: list[dict[str, Any]]) -> dict[str, Any]:
        y_sub = [r for r in rows if r["group"] == "young"]
        o_sub = [r for r in rows if r["group"] == "elderly"]
        ac: dict[str, Any] = {}
        for feat, use_log in [
            ("mayer_004_012_ms2", True),
            ("hf_ms2", True),
            ("rmssd_ms", True),
            ("sdnn_ms", True),
            ("lf_hf_ratio", True),
            ("peak_concentration", False),
            ("dfa_alpha1", False),
            ("resp_centroid_hz", False),
            ("resp_conc", False),
        ]:
            vy = np.array([r[feat] for r in y_sub if r[feat] is not None], dtype=np.float64)
            vo = np.array([r[feat] for r in o_sub if r[feat] is not None], dtype=np.float64)
            if use_log:
                t_v, p_v = stats.ttest_ind(np.log10(vy + 1e-3), np.log10(vo + 1e-3), equal_var=False)
            else:
                t_v, p_v = stats.ttest_ind(vy, vo, equal_var=False)
            _, p_mw = stats.mannwhitneyu(vy, vo, alternative="two-sided")
            ac[feat] = {
                "young_median": round(float(np.median(vy)), 4),
                "elderly_median": round(float(np.median(vo)), 4),
                "young_mean": round(float(np.mean(vy)), 4),
                "elderly_mean": round(float(np.mean(vo)), 4),
                "welch_t_young_minus_elderly": round(float(t_v), 3),
                "welch_p": fmt_p(float(p_v)),
                "mannwhitney_p": fmt_p(float(p_mw)),
            }

        ws: dict[str, Any] = {}
        for key in (
            "ws_r_resp_hz_vs_log_mayer",
            "ws_r_resp_hz_vs_log_rmssd",
            "ws_r_resp_hz_vs_log_lfhf",
            "ws_r_resp_conc_vs_log_mayer",
            "ws_r_resp_conc_vs_log_rmssd",
            "ws_r_resp_conc_vs_hrv_pconc",
        ):
            vals = np.array([r[key] for r in rows if r[key] is not None], dtype=np.float64)
            t_v, p_v = stats.ttest_1samp(vals, 0.0)
            ws[key] = {
                "n_subjects": int(len(vals)),
                "mean_r": round(float(vals.mean()), 4),
                "sd_r": round(float(vals.std(ddof=1)), 4),
                "t_vs_0": round(float(t_v), 3),
                "p_vs_0": fmt_p(float(p_v)),
            }

        p_rhz = [
            (r["ws_r_resp_hz_vs_log_mayer"], r["ws_r_resp_hz_vs_log_rmssd"])
            for r in rows
            if r["ws_r_resp_hz_vs_log_mayer"] is not None and r["ws_r_resp_hz_vs_log_rmssd"] is not None
        ]
        rm_m = np.array([x[0] for x in p_rhz], dtype=np.float64)
        rm_r = np.array([x[1] for x in p_rhz], dtype=np.float64)
        t_drhz, p_drhz = stats.ttest_rel(rm_m, rm_r)

        p_rcon = [
            (r["ws_r_resp_conc_vs_log_mayer"], r["ws_r_resp_conc_vs_log_rmssd"])
            for r in rows
            if r["ws_r_resp_conc_vs_log_mayer"] is not None and r["ws_r_resp_conc_vs_log_rmssd"] is not None
        ]
        rc_m = np.array([x[0] for x in p_rcon], dtype=np.float64)
        rc_r = np.array([x[1] for x in p_rcon], dtype=np.float64)
        t_drcon, p_drcon = stats.ttest_rel(rc_m, rc_r)

        dissoc = {
            "resp_hz_coupling_Mayer_minus_RMSSD_paired": {
                "n_subjects": len(p_rhz),
                "mean_r_mayer": round(float(rm_m.mean()), 4),
                "mean_r_rmssd": round(float(rm_r.mean()), 4),
                "delta_r_mayer_minus_rmssd": round(float((rm_m - rm_r).mean()), 4),
                "paired_t": round(float(t_drhz), 3),
                "paired_p": fmt_p(float(p_drhz)),
            },
            "resp_conc_coupling_Mayer_minus_RMSSD_paired": {
                "n_subjects": len(p_rcon),
                "mean_r_mayer": round(float(rc_m.mean()), 4),
                "mean_r_rmssd": round(float(rc_r.mean()), 4),
                "delta_r_mayer_minus_rmssd": round(float((rc_m - rc_r).mean()), 4),
                "paired_t": round(float(t_drcon), 3),
                "paired_p": fmt_p(float(p_drcon)),
            },
        }
        return {"young_vs_elderly": ac, "within_subject_5min": ws, "dissociation": dissoc}

    full_stats = summarize_fantasia_subset(subject_rows)
    age_contrasts = full_stats["young_vs_elderly"]
    ws_summary = full_stats["within_subject_5min"]
    dissociation_tests = full_stats["dissociation"]

    verified_rows = [r for r in subject_rows if r["wfdb_checksum_verified"]]
    unverified_ids = [r["record"] for r in subject_rows if not r["wfdb_checksum_verified"]]
    sens_verified = summarize_fantasia_subset(verified_rows) if len(verified_rows) >= 20 else {}

    # Between-subject age-adjusted partial correlations across N=40
    is_eld = np.array([1.0 if r["group"] == "elderly" else 0.0 for r in subject_rows], dtype=np.float64)
    log_m_all = np.array([math.log10(max(r["mayer_004_012_ms2"], 1e-3)) for r in subject_rows], dtype=np.float64)
    log_r_all = np.array([math.log10(max(r["rmssd_ms"], 1e-3)) for r in subject_rows], dtype=np.float64)
    rhz_all = np.array([r["resp_centroid_hz"] if r["resp_centroid_hz"] is not None else np.nan for r in subject_rows], dtype=np.float64)
    rcon_all = np.array([r["resp_conc"] if r["resp_conc"] is not None else np.nan for r in subject_rows], dtype=np.float64)
    pconc_all = np.array([r["peak_concentration"] for r in subject_rows], dtype=np.float64)

    between_age_adj = {
        "resp_hz_vs_log_mayer": dict(zip(["r", "p"], partial_corr(rhz_all, log_m_all, is_eld))),
        "resp_hz_vs_log_rmssd": dict(zip(["r", "p"], partial_corr(rhz_all, log_r_all, is_eld))),
        "resp_conc_vs_hrv_peak_conc": dict(zip(["r", "p"], partial_corr(rcon_all, pconc_all, is_eld))),
        "resp_conc_vs_log_mayer": dict(zip(["r", "p"], partial_corr(rcon_all, log_m_all, is_eld))),
    }

    # Evaluate Arm 12B STRICTLY against pre-registered F12 contract:
    # paired Mayer-vs-RMSSD autonomic dissociation p < 0.001 AND DFA alpha1 young-vs-elderly p < 0.05!
    dfa_p = age_contrasts["dfa_alpha1"]["welch_p"]
    dissoc_p = dissociation_tests["resp_hz_coupling_Mayer_minus_RMSSD_paired"]["paired_p"]
    arm_ok = (dissoc_p is not None and dissoc_p < 1e-3) and (dfa_p is not None and dfa_p < 0.05)
    arm_verdict = "SUPPORTED" if arm_ok else ("PARTIALLY_SUPPORTED" if (dissoc_p is not None and dissoc_p < 0.05) else "HONEST_NULL")

    rm_m_mean = dissociation_tests["resp_hz_coupling_Mayer_minus_RMSSD_paired"]["mean_r_mayer"]
    rm_r_mean = dissociation_tests["resp_hz_coupling_Mayer_minus_RMSSD_paired"]["mean_r_rmssd"]
    sens_dissoc_p = sens_verified.get("dissociation", {}).get("resp_hz_coupling_Mayer_minus_RMSSD_paired", {}).get("paired_p")
    print(
        f"  [Fantasia N={len(subject_rows)}] WFDB checksums={n_chk_ok}/{len(subject_rows)} (excl={unverified_ids}) | "
        f"DFAa1 Young={age_contrasts['dfa_alpha1']['young_mean']} vs Eld={age_contrasts['dfa_alpha1']['elderly_mean']} (p={dfa_p}) | "
        f"Paired Mayer-vs-RMSSD dissoc: r_Mayer={rm_m_mean:+.3f} vs r_RMSSD={rm_r_mean:+.3f} (p={dissoc_p}; {len(verified_rows)}/{len(subject_rows)} chk-verified p={sens_dissoc_p}) | "
        f"ws_r(resp_conc, HRV_pconc)={ws_summary['ws_r_resp_conc_vs_hrv_pconc']['mean_r']:+.3f} (p={ws_summary['ws_r_resp_conc_vs_hrv_pconc']['p_vs_0']}) -> {arm_verdict}",
        flush=True,
    )

    return {
        "arm_id": "ARM_12B_UNSEEN_PHYSIONET_FANTASIA_N40",
        "verdict": arm_verdict,
        "wall_seconds": round(time.time() - t0, 1),
        "dataset": {
            "name": "PhysioNet Fantasia Database v1.0.0",
            "doi": "10.13026/C2RG61",
            "license": "Open Data Commons Attribution License v1.0 (ODC-By 1.0)",
            "pmid": "8898003",
            "paper_doi": "10.1152/ajpregu.1996.271.4.R1078",
            "n_subjects": len(subject_rows),
            "n_young": len(young),
            "n_elderly": len(elderly),
            "total_5min_windows": int(sum(r["n_5min_windows"] for r in subject_rows)),
            "wfdb_checksums_verified": f"{n_chk_ok}/{len(subject_rows)}",
            "wfdb_checksum_failed_records": unverified_ids,
        },
        "young_vs_elderly_autonomic_aging": age_contrasts,
        "within_subject_5min_window_coupling": ws_summary,
        "mayer_vs_rmssd_dissociation_tests": dissociation_tests,
        "sensitivity_verified_checksums_only": {
            "n_verified_subjects": len(verified_rows),
            "excluded_records": unverified_ids,
            **sens_verified,
        },
        "between_subject_age_adjusted": between_age_adj,
        "per_subject_records": subject_rows,
        "failed_records": failures,
    }


def main() -> None:
    ap = argparse.ArgumentParser(description="Track T5 Out-of-Sample Multi-Lab Public Cohort Replication Expansion")
    ap.add_argument("--preregister-only", action="store_true", help="Write SHA-256 pre-registered contracts only and exit")
    ap.add_argument("--resume-f11", action="store_true", help="Reuse completed Frontier F11 results from existing output JSON")
    ap.add_argument("--n-eeg-per-lab", type=int, default=25, help="Subjects to stream per unseen OpenNeuro EEG lab")
    ap.add_argument("--n-surrogates", type=int, default=200, help="Spatial-shuffle surrogates per EEG recording")
    args = ap.parse_args()

    OUT_DIR.mkdir(parents=True, exist_ok=True)
    ledger = preregister_t5_contracts(CONTRACTS_JSON)
    print(f"Pre-registered T5 contracts ({len(ledger['contracts'])}) -> {CONTRACTS_JSON.relative_to(ROOT)}", flush=True)
    for hid, c in ledger["contracts"].items():
        print(f"  [{hid}] sha256={c['contract_sha256'][:16]}", flush=True)
    if args.preregister_only:
        return

    t_start = time.time()
    TMP_ROOT.mkdir(parents=True, exist_ok=True)
    try:
        if args.resume_f11 and OUT_JSON.exists():
            prev = json.loads(OUT_JSON.read_text())
            f11 = prev["frontier_F11_unseen_eeg_labs"]
            # Restore native bools if previously serialized
            f11["physics_selftest"]["passed"] = bool(f11["physics_selftest"]["passed"])
            for row in f11["lab6_ds003775_norway"]["per_subject_summary"]:
                row["has_ses_t2"] = bool(row["has_ses_t2"])
            print(f"\n[Resume] Loaded completed Frontier F11 (N={f11['n_unseen_subjects_added']} unseen subjects, verdict={f11['verdict']})", flush=True)
        else:
            f11 = run_f11_unseen_eeg_labs(n_per_lab=args.n_eeg_per_lab, n_surrogates=args.n_surrogates)
        arm12a = run_f12_arm12a_geo_gse108215()
        arm12b = run_f12_arm12b_physionet_fantasia()
    finally:
        if TMP_ROOT.exists():
            shutil.rmtree(TMP_ROOT)

    # Adjudicate F12 strictly against pre-registered contract F12_UNSEEN_BLOOD_AND_AUTONOMIC_REPLICATION
    a12_ok = arm12a["verdict"] == "SUPPORTED"
    b12_ok = arm12b["verdict"] == "SUPPORTED"
    if a12_ok and b12_ok:
        f12_verdict = "SUPPORTED"
    elif a12_ok or b12_ok or arm12b["verdict"] == "PARTIALLY_SUPPORTED":
        f12_verdict = "PARTIALLY_SUPPORTED"
    else:
        f12_verdict = "NULL"

    now_utc = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    full_result = {
        "track": "T5_OUT_OF_SAMPLE_MULTILAB_EXPANSION_V300",
        "generated_utc": now_utc,
        "total_wall_seconds": round(time.time() - t_start, 1),
        "zero_hyperparameter_retuning": True,
        "temp_staging_cleaned": not TMP_ROOT.exists(),
        "prisma_cohort_screening": PRISMA_SCREENING_TABLE,
        "verified_citations": VERIFIED_CITATIONS,
        "frontier_F11_unseen_eeg_labs": f11,
        "frontier_F12_unseen_blood_and_autonomic": {
            "frontier_id": "F12_UNSEEN_BLOOD_AND_AUTONOMIC_REPLICATION",
            "verdict": f12_verdict,
            "arm_12A_geo_gse108215_blood": arm12a,
            "arm_12B_physionet_fantasia_autonomic": arm12b,
        },
    }
    OUT_JSON.write_text(json.dumps(sanitize_json(full_result), indent=2) + "\n")

    # Record immutable SHA-256-verified AdjudicationRecords for F11 and F12
    f11_sha = ledger["contracts"]["F11_UNSEEN_MULTILAB_EEG_EXPANSION"]["contract_sha256"]
    f12_sha = ledger["contracts"]["F12_UNSEEN_BLOOD_AND_AUTONOMIC_REPLICATION"]["contract_sha256"]

    l5 = f11["lab5_ds005385_germany"]
    l6 = f11["lab6_ds003775_norway"]
    record_t5_adjudication(AdjudicationRecord(
        hypothesis_id="F11_UNSEEN_MULTILAB_EEG_EXPANSION",
        contract_sha256=f11_sha,
        verdict=f11["verdict"],
        adjudicated_utc=now_utc,
        primary_metric={
            "cumulative_n_labs": 6,
            "cumulative_n_subjects": f11["cumulative_6lab_summary"]["total_human_subjects"],
            "lab5_ds005385_N": l5["n_subjects"],
            "lab5_ds005385_EC_alpha_vortex_supp": l5["surrogate_topology_proof_eyes_closed"]["alpha"]["vortex_supp_mean"],
            "lab5_ds005385_EC_alpha_p_vs_shuf": l5["surrogate_topology_proof_eyes_closed"]["alpha"]["p_vs_shuffled_1"],
            "lab5_ds005385_EC_alpha_pgd_excess": l5["surrogate_topology_proof_eyes_closed"]["alpha"]["pgd_excess_mean"],
            "lab6_ds003775_N": l6["n_subjects"],
            "lab6_ds003775_alpha_vortex_supp": l6["surrogate_topology_proof_ses_t1"]["alpha"]["vortex_supp_mean"],
            "lab6_ds003775_alpha_p_vs_shuf": l6["surrogate_topology_proof_ses_t1"]["alpha"]["p_vs_shuffled_1"],
            "lab6_ds003775_alpha_pgd_excess": l6["surrogate_topology_proof_ses_t1"]["alpha"]["pgd_excess_mean"],
        },
        disconfirmer_result={
            "lab5_EC_vs_EO_alpha_power_p": l5["eyes_closed_vs_eyes_open_contrasts"]["positive_ctrl_log_alpha_8_13"]["paired_p"],
            "lab5_EC_vs_EO_alpha_vortex_emg_adj_p": l5["eyes_closed_vs_eyes_open_contrasts"]["alpha_vortex_supp_emg_adj"]["p_emg_adj"],
            "lab5_guard_G11_EC_vs_EO_emg_p": l5["eyes_closed_vs_eyes_open_contrasts"]["guard_G11_log_emg_60_90"]["paired_p"],
            "lab5_rail_saturated_flagged": l5["rail_saturated_subjects_flagged"],
            "lab5_clean_subset_EC_vs_EO_alpha_vortex_emg_adj_p": l5["sensitivity_excluding_rail_saturated"]["eyes_closed_vs_eyes_open_contrasts"].get("alpha_vortex_supp_emg_adj", {}).get("p_emg_adj"),
            "lab6_test_retest_alpha_vortex_r": l6["test_retest_ses_t1_vs_ses_t2"].get("vortex_supp_alpha", {}).get("pearson_r"),
            "lab6_test_retest_n_pairs": l6["test_retest_ses_t1_vs_ses_t2"]["n_retest_pairs"],
        },
        sealed_holdout_result={
            "lab5_ds005385_BrainProducts_Germany_N25": l5["surrogate_topology_proof_eyes_closed"]["alpha"]["vortex_supp_mean"],
            "lab6_ds003775_BioSemi_Norway_N25": l6["surrogate_topology_proof_ses_t1"]["alpha"]["vortex_supp_mean"],
        },
        artifact_path="data/replication/t5_multilab_replication.json",
        honest_scope_limit=(
            f"6-lab resting/contemplative/sleep scalp EEG validation (N={f11['cumulative_6lab_summary']['total_human_subjects']} cumulative across "
            "BioSemi, EGI, Micromed, and BrainProducts); active paced-breathing SKY with capnography remains prospective Trial 3."
        ),
        guards_triggered=["G11", "G17", "G21", "G-FM-CLEAN"],
    ), CONTRACTS_JSON)

    record_t5_adjudication(AdjudicationRecord(
        hypothesis_id="F12_UNSEEN_BLOOD_AND_AUTONOMIC_REPLICATION",
        contract_sha256=f12_sha,
        verdict=f12_verdict,
        adjudicated_utc=now_utc,
        primary_metric={
            "arm12A_GSE108215_verdict": arm12a["verdict"],
            "arm12A_GSE108215_N_samples": arm12a["dataset"]["n_total_samples"],
            "arm12A_GSE108215_MAP_pairs": arm12a["dataset"]["n_paired_MAP"],
            "arm12A_GSE108215_HEP_pairs": arm12a["dataset"]["n_paired_HEP"],
            "arm12A_type1_ifn_MAP_adj": arm12a["modules_raw_vs_cell_adjusted"]["type1_ifn_antiviral"]["MAP_paired_cell_adj"],
            "arm12A_type1_ifn_DiD_adj": arm12a["modules_raw_vs_cell_adjusted"]["type1_ifn_antiviral"]["RCT_DiD_MAP_minus_HEP_cell_adj"],
            "arm12A_nfkb_MAP_adj": arm12a["modules_raw_vs_cell_adjusted"]["nfkb_tlr_proinflam"]["MAP_paired_cell_adj"],
            "arm12A_nfkb_DiD_adj": arm12a["modules_raw_vs_cell_adjusted"]["nfkb_tlr_proinflam"]["RCT_DiD_MAP_minus_HEP_cell_adj"],
            "arm12B_Fantasia_verdict": arm12b["verdict"],
            "arm12B_Fantasia_N": arm12b["dataset"]["n_subjects"],
            "arm12B_Fantasia_total_5min_windows": arm12b["dataset"]["total_5min_windows"],
            "arm12B_resp_hz_Mayer_vs_RMSSD_dissoc": arm12b["mayer_vs_rmssd_dissociation_tests"]["resp_hz_coupling_Mayer_minus_RMSSD_paired"],
            "arm12B_resp_conc_vs_HRV_pconc": arm12b["within_subject_5min_window_coupling"]["ws_r_resp_conc_vs_hrv_pconc"],
        },
        disconfirmer_result={
            "arm12A_guard_G25_passed": arm12a["guard_G25_planted_demargination_test"]["passed"],
            "arm12A_replicated_modules_subject_valid": arm12a["replicated_modules_subject_valid_p05"],
            "arm12A_vif_inflated_competitive_only_flags": arm12a["vif_inflated_competitive_only_flags"],
            "arm12B_wfdb_checksums_verified": arm12b["dataset"]["wfdb_checksums_verified"],
            "arm12B_39of40_verified_dissoc_p": arm12b["sensitivity_verified_checksums_only"].get("dissociation", {}).get("resp_hz_coupling_Mayer_minus_RMSSD_paired", {}).get("paired_p"),
            "arm12B_Iyengar1996_DFA_alpha1_aging_p": arm12b["young_vs_elderly_autonomic_aging"]["dfa_alpha1"]["welch_p"],
            "arm12B_Mayer_aging_p": arm12b["young_vs_elderly_autonomic_aging"]["mayer_004_012_ms2"]["welch_p"],
            "arm12B_RMSSD_aging_p": arm12b["young_vs_elderly_autonomic_aging"]["rmssd_ms"]["welch_p"],
        },
        sealed_holdout_result={
            "GSE108215_Cohort7_unseen_verdict": arm12a["verdict"],
            "Fantasia_Cohort2_unseen_verdict": arm12b["verdict"],
        },
        artifact_path="data/replication/t5_multilab_replication.json",
        honest_scope_limit=(
            "GSE108215 evaluates 9-month mindfulness (MAP vs HEP) in elderly MCI patients (aged 60-90y), "
            "distinct from intensive 7-8d retreat or chronic SKY blood cohorts; Fantasia N=40 evaluates "
            "spontaneous resting cardiorespiratory coupling across healthy aging (21-34y vs 68-85y)."
        ),
        guards_triggered=["G12", "G13", "G22", "G25"],
    ), CONTRACTS_JSON)

    print("\n================ TRACK T5 FINAL SUMMARY ================", flush=True)
    print(f"F11 VERDICT: {f11['verdict']} | Cumulative 6 labs, N={f11['cumulative_6lab_summary']['total_human_subjects']} subjects | "
          f"Lab5(ds005385)={l5['surrogate_topology_proof_eyes_closed']['alpha']['vortex_supp_mean']:.4f} | "
          f"Lab6(ds003775)={l6['surrogate_topology_proof_ses_t1']['alpha']['vortex_supp_mean']:.4f}", flush=True)
    print(f"F12 VERDICT: {f12_verdict} | Arm12A(GSE108215)={arm12a['verdict']} | Arm12B(Fantasia N={arm12b['dataset']['n_subjects']})={arm12b['verdict']}", flush=True)
    print(f"Saved: {OUT_JSON.relative_to(ROOT)} & {CONTRACTS_JSON.relative_to(ROOT)} | Temp cleaned={not TMP_ROOT.exists()}", flush=True)


if __name__ == "__main__":
    main()
