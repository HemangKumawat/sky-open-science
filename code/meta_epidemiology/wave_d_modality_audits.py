#!/usr/bin/env python3
"""
Wave D2: Fit-for-Purpose Methodological & Environmental-Physics Audits for Non-SKY AoL Modalities
===================================================================================================
Produces structured, quantitative, non-forced scientific audits for newly cataloged SSIAR
modalities where molecular docking or cardiopulmonary ODEs do NOT belong:
  1. Auditory P300 ERP Neurophysiology Track (EMG-orthogonal cognitive biomarker)
  2. Prajna Yoga / Intuition Process Audiology & Blinding Confound Audit (S2949834125000297, PMID 34301513)
  3. IKS Yagna / Homa Indoor Aerosol Physics Risk-Benefit Audit (VOC bactericidal vs PM2.5/UFP exposure)
  4. Youth Hair Cortisol / Oxytocin & Hypothyroidism RCT Power / Design Audit
  5. Open-Science Data-Exchange Target Manifest (Mony 2025 RNA-seq, Pillai 2026 EEG, Garg 2024 fMRI)
"""
from __future__ import annotations

import json
import math
from datetime import datetime, timezone
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
OUT_JSON = ROOT / "data" / "meta_epidemiology" / "wave_d_modality_audits.json"


def indoor_pm25_box_model(emission_mg_per_min: float, room_vol_m3: float, ach_per_hr: float, duration_min: float) -> dict:
    """Standard well-mixed single-compartment indoor air quality ODE:
       dC/dt = E/V - k*C  =>  C(t) = (E / (V * k)) * (1 - exp(-k * t))
       where E is in ug/h, V in m3, k = ACH (1/h), t in hours -> C in ug/m3.
    """
    E_ug_hr = emission_mg_per_min * 1000.0 * 60.0
    t_hr = duration_min / 60.0
    c_steady = E_ug_hr / (room_vol_m3 * ach_per_hr)
    c_end = c_steady * (1.0 - math.exp(-ach_per_hr * t_hr))
    # Time-averaged exposure during ceremony (ug/m3)
    c_mean = c_steady * (1.0 - (1.0 - math.exp(-ach_per_hr * t_hr)) / (ach_per_hr * t_hr))
    who_24h = 15.0  # WHO 2021 Air Quality Guideline 24h PM2.5 mean (ug/m3)
    return {
        "emission_mg_per_min": emission_mg_per_min,
        "room_volume_m3": room_vol_m3,
        "air_changes_per_hr_ACH": ach_per_hr,
        "ceremony_duration_min": duration_min,
        "peak_PM25_ug_m3": round(c_end, 1),
        "mean_ceremony_PM25_ug_m3": round(c_mean, 1),
        "ratio_to_WHO_24h_guideline_15ug_m3": round(c_mean / who_24h, 1),
    }


def main() -> None:
    # Compute 3 realistic ventilation regimes for a 45-min herbal fire ceremony (Yagna/Homa)
    # Typical low-to-moderate smoldering biomass/incense PM2.5 emission rate: 5-20 mg/min (Jetter et al. / WHO indoor biomass benchmarks)
    aerosol_scenarios = {
        "closed_room_low_ventilation_ACH0.5_lowE5": indoor_pm25_box_model(5.0, 50.0, 0.5, 45.0),
        "standard_room_ACH1.0_modE10": indoor_pm25_box_model(10.0, 50.0, 1.0, 45.0),
        "open_windows_ACH6.0_modE10": indoor_pm25_box_model(10.0, 50.0, 6.0, 45.0),
        "outdoor_semi_open_pavilion_ACH25_modE10": indoor_pm25_box_model(10.0, 100.0, 25.0, 45.0),
    }

    out = {
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "audits": {
            "1_auditory_p300_erp_track": {
                "studies": [
                    {"year": 1997, "pmid": "9325569", "journal": "Biological Psychiatry", "design": "Single-arm pre-post in dysthymia (P300 amplitude normalization)"},
                    {"year": 2021, "pmid": "33944527", "journal": "Int. Tinnitus J.", "design": "Cross-sectional N=60 (age 40-65; >36m vs <36m SKY vs controls)"},
                    {"year": 2023, "journal": "Journal of Psychophysiology", "design": "Sustained modulation of event-related potentials during cognitive emotion regulation"},
                ],
                "why_scientifically_valuable": "Time-locked oddball P300 ERP (300-450 ms, 1-15 Hz) is mathematically orthogonal to tonic facial/jaw EMG (60-90 Hz) that confounded resting-state gamma (r=+0.962 in ds003969).",
                "unresolved_confounds": [
                    "Cross-sectional self-selection & education/lifestyle confounding in PMID 33944527 (N=60).",
                    "Regression-to-the-mean & practice habituation in unblinded single-arm pre-post dysthymia (PMID 9325569).",
                ],
                "recommended_falsifier": "Add a 6-minute auditory oddball P300 ERP block to Trial 1 (SKY vs 0.1 Hz active breathwork RCT, N=180) with blinded ERP peak scoring.",
            },
            "2_prajna_yoga_intuition_blinding_audit": {
                "tier1_studies": [
                    {"year": 2025, "journal": "Brain, Behavior, and Immunity - Integrative", "id": "S2949834125000297", "n": 304, "design": "Quasi-experimental waitlist (178 tx vs 126 waitlist) in congenital sensorineural hearing impairment; PTA/immittance at Days 0, 3, 15, 30"},
                    {"year": 2022, "pmid": "34301513", "journal": "Explore", "design": "Single-arm pre-post cognition in visually impaired adolescents"},
                ],
                "tier3_quarantined_guard_G15": [
                    "Annals of Yoga and Physical Therapy 2021 (austinpublishinggroup.com)",
                    "Int. J. Current Advanced Research 2019 (journalijcar.org)",
                ],
                "critical_confounds": [
                    "No randomization and no active sham attention control in S2949834125000297 (quasi-experimental waitlist design).",
                    "Behavioral Pure Tone Audiometry (PTA) repeated 4 times in 30 days in children is vulnerable to +-5-10 dB test-retest learning, attention/motivation shifts, and unblinded audiologist cueing.",
                    "Biological plausibility bar: congenital sensorineural hearing loss reflects cochlear hair-cell or auditory-nerve pathology; behavioral PTA shifts cannot distinguish central attentional gain from peripheral cochlear change.",
                ],
                "mandatory_gold_standard_falsifier": "Triple-blinded objective Auditory Brainstem Response (ABR) + Otoacoustic Emissions (OAE) alongside sham-attention behavioral control — measures that cannot be biased by child motivation or unblinded assessors.",
            },
            "3_iks_yagna_homa_aerosol_physics_audit": {
                "studies": [
                    {"year": 2026, "doi": "10.1007/978-3-032-19974-4_22", "journal": "Springer Studies in Rhythm Engineering (MBCC 2025)", "finding": "71.8% airborne bacterial CFU reduction on passive air plates + GC-MS VOCs + ash antibacterial test"},
                    {"year": 2023, "journal": "AIP Conference Proceedings 2901, 040027", "finding": "SEM/XRD/FTIR showing <100 nm ultrafine nanoparticle ash from Athi Rudra Homa"},
                ],
                "environmental_physics_tradeoff": "Biomass/herbal combustion simultaneously generates antimicrobial volatile organic compounds (eugenol/terpenes) AND high concentrations of fine particulate matter (PM2.5) and <100 nm ultrafine particles (directly confirmed by AIP 2023 SEM!).",
                "who_2021_24h_pm25_guideline_ug_m3": 15.0,
                "well_mixed_box_model_scenarios": aerosol_scenarios,
                "methodological_requirements": [
                    "Passive settle-plate CFU counts require matched temperature/convection-plume sham controls (thermal updrafts displace airborne spores without killing them).",
                    "Any claimed indoor antimicrobial benefit MUST co-measure real-time PM2.5, CO, NO2, and polycyclic aromatic hydrocarbons (PAHs) against WHO 2021 limits; outdoor/high-ACH ventilation (>=25 ACH) is essential for respiratory safety.",
                ],
            },
            "4_endocrine_and_youth_hair_biomarker_audit": {
                "studies": [
                    {"year": 2025, "pmid": "40125529", "journal": "Comprehensive Psychoneuroendocrinology", "design": "Feasibility N=21 (18 at T3) 7th-grade SKY Schools hair cortisol (HCC) + hair oxytocin (HOC)"},
                    {"year": 2026, "doi": "10.1111/jora.70228", "journal": "Journal of Research on Adolescence", "design": "RCT in female adolescents with extensive ACEs (SEL + autonomic regulation)"},
                    {"year": 2025, "journal": "Psychoneuroendocrinology", "id": "S0306453025003695", "design": "RCT of yogic management of hypothyroidism in females"},
                ],
                "statistical_note": "Hair cortisol (HCC) integrates 3-month HPA output (eliminating diurnal single-draw cortisol noise — a major methodological upgrade over saliva!), but N=18-21 single-arm feasibility has <30% power for d=0.40 and requires an N>=140 cluster-randomized school trial with active PE control.",
            },
        },
        "wave_e_open_science_data_exchange_targets": [
            {
                "priority": 1,
                "study": "Mony et al. 2025 (Brain, Behavior, and Immunity - Integrative, 10.1016/j.bbii.2025.100109)",
                "institution": "SSIAR, Bengaluru (Vinod Mony, Saumya Subramanian, Divya Kanchibhotla)",
                "data_requested": "De-identified novice SKY longitudinal RNA-seq count matrix (Day 0, post-SKY, Day 30; 175 + 44 DEGs — no GEO accession deposited yet)",
                "blind_test_ready": "Immediate out-of-sample test of our 5-cohort N=709 blood REML signature (XAF1, ISG15, IFITM3, PARP10, SMYD5, TLR2) under Guards G1-G8.",
            },
            {
                "priority": 2,
                "study": "Pillai et al. 2026 (bioRxiv 10.64898/2026.03.09.710276)",
                "institution": "Dublin Business School (Abhishek Krishna Pillai, Oleksandr Bezrukavyi, Shaija Nalinakshan)",
                "data_requested": "De-identified acute pre/post single-session SKY vs control EEG recordings",
                "blind_test_ready": "First direct test of Cartan-DEC traveling-wave topology & Guard G18 EMG-band ablation on true SKY EEG.",
            },
            {
                "priority": 3,
                "study": "Garg et al. 2024 (Scientific Reports, 10.1038/s41598-024-63765-7)",
                "institution": "IIT Delhi (Rahul Garg)",
                "data_requested": "De-identified N=61 Yoga Nidra fMRI DMN connectivity matrices + framewise displacement (FD) motion logs",
                "blind_test_ready": "Head-motion & respiratory-aliasing confound audit paired with our Yoga Nidra tonic-parasympathetic ODE arm.",
            },
        ],
    }
    OUT_JSON.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")
    print("=== WAVE D2: MODALITY-APPROPRIATE AUDITS & AEROSOL BOX MODEL ===")
    for k, v in aerosol_scenarios.items():
        print(f"  Yagna PM2.5 [{k:42s}]: peak={v['peak_PM25_ug_m3']:7.1f} ug/m3 | mean={v['mean_ceremony_PM25_ug_m3']:7.1f} ug/m3 ({v['ratio_to_WHO_24h_guideline_15ug_m3']}x WHO 24h)")
    print(f"Saved: {OUT_JSON}")


if __name__ == "__main__":
    main()
