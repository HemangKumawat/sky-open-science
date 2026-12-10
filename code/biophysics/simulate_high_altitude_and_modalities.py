#!/usr/bin/env python3
"""
Wave B: High-Altitude (3,500 m Leh) Alveolar Gas-Exchange Phase Diagram + Unified AoL Breathwork ODE
====================================================================================================
1. Couples the published Alveolar Gas Equation:
       PAO2(z, Vt) = FiO2 * (PB(z) - PH2O) - PaCO2(Vt) / RQ
   to our anatomical dead-space gas-exchange law (PaCO2 = 863 * VCO2 / (60 * f * (Vt - VD))),
   Severinghaus hemoglobin O2 saturation (SpO2), and hypocapnic cerebrovascular reactivity
   (CBF_rel(PaCO2)) to compute Net Cerebral Oxygen Delivery CDO2 = CBF_rel * SpO2 across
   altitude z in [0, 5500] m (spotlighting Sea Level 0 m, Leh 3,500 m from SSIAR's 3 Leh
   high-altitude SKY/AMP studies, and Everest Base Camp 5,364 m).

2. Extends the 70-minute coupled biophysical ODE/SDE benchmark (`simulate_sky_dynamics.py`)
   with 2 newly cataloged SSIAR modalities:
     - Nadi Shodhan Pranayama (0.08 Hz slow alternate-nostril breathing, Annals of Neurosciences 2025)
     - Yoga Nidra (supine effortless tonic parasympathetic rest, PMID 38484438 & Cureus 2025)
   placing all 8 protocols on one unified physiological comparison table.
"""
from __future__ import annotations

import json
import math
import sys
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "code" / "biophysics"))
import simulate_sky_dynamics as base_sim  # noqa: E402

OUT_JSON = ROOT / "data" / "biophysics" / "high_altitude_and_8protocol_biophysics.json"

# Standard physiological & ICAO atmosphere constants
FIO2 = 0.2093
PH2O = 47.0       # mmHg at 37 C
RQ = 0.80         # resting respiratory exchange ratio
VD = 0.15         # L anatomical dead space
VCO2 = 0.25       # L/min resting CO2 production
K_CO2 = 863.0 * VCO2  # 215.75 mmHg * L/min


def barometric_mmhg(alt_m: float) -> float:
    return 760.0 * ((1.0 - 2.25577e-5 * alt_m) ** 5.25588)


def severinghaus_spo2(pao2_mmhg: float) -> float:
    """Severinghaus (1979) arterial O2 saturation approximation (PaO2 ~ PAO2 - 6 mmHg A-a gradient)."""
    po2 = max(1.0, pao2_mmhg - 6.0)
    num = 1.0
    den = (23400.0 / (po2 ** 3 + 150.0 * po2)) + 1.0
    return float(num / den)


def cbf_relative(paco2_mmhg: float) -> float:
    """Published sigmoidal cerebrovascular CO2 reactivity (normalized to 1.0 at PaCO2 = 40 mmHg)."""
    # ~3% CBF change per mmHg near normocapnia, bounded [0.48, 1.85]
    return float(np.clip(1.0 + 0.032 * (paco2_mmhg - 40.0), 0.48, 1.85))


def feasible_corridor(alt_m: float, freq_hz: float, p_o2_min: float = 50.0, p_co2_min: float = 24.0) -> dict:
    pb = barometric_mmhg(alt_m)
    pio2 = FIO2 * (pb - PH2O)
    vt_max = VD + K_CO2 / (60.0 * freq_hz * p_co2_min)
    margin_o2 = pio2 - p_o2_min
    if margin_o2 <= 0:
        vt_min = None
        width = 0.0
        collapsed = True
    else:
        pco2_max_for_o2 = RQ * margin_o2
        vt_min = VD + K_CO2 / (60.0 * freq_hz * pco2_max_for_o2)
        width = max(0.0, vt_max - vt_min)
        collapsed = vt_min > vt_max
    return {
        "altitude_m": alt_m,
        "barometric_PB_mmHg": round(pb, 2),
        "inspired_PIO2_mmHg": round(pio2, 2),
        "freq_Hz": freq_hz,
        "vt_min_hypoxia_floor_L": round(vt_min, 4) if vt_min is not None else None,
        "vt_max_alkalosis_ceiling_L": round(vt_max, 4),
        "feasible_corridor_width_L": round(width, 4),
        "corridor_collapsed": bool(collapsed),
    }


def sweep_altitude_vt(alt_m: float, freq_hz: float) -> dict:
    pb = barometric_mmhg(alt_m)
    pio2 = FIO2 * (pb - PH2O)
    vts = np.linspace(0.20, 0.58, 39)
    curve = []
    best = None
    for vt in vts:
        va = 60.0 * freq_hz * (vt - VD)
        paco2 = K_CO2 / va
        pao2 = pio2 - paco2 / RQ
        spo2 = severinghaus_spo2(pao2)
        cbf = cbf_relative(paco2)
        cdo2 = cbf * spo2
        row = {
            "vt_L": round(float(vt), 3),
            "va_L_min": round(float(va), 3),
            "PaCO2_mmHg": round(float(paco2), 2),
            "PAO2_mmHg": round(float(pao2), 2),
            "SpO2_pct": round(float(100.0 * spo2), 2),
            "CBF_rel": round(float(cbf), 3),
            "CDO2_index": round(float(cdo2), 4),
            "in_safe_corridor": bool(paco2 >= 24.0 and pao2 >= 50.0),
        }
        curve.append(row)
        if best is None or row["CDO2_index"] > best["CDO2_index"]:
            best = row
    # Exact evaluations at trained shallow SKY (0.255 L), Leh optimal (~0.285 L), and naive deep (0.58 L)
    key_pts = {}
    for label, vt in [("shallow_SKY_0255L", 0.255), ("moderate_0285L", 0.285), ("deep_0360L", 0.360), ("naive_deep_0580L", 0.580)]:
        va = 60.0 * freq_hz * (vt - VD)
        paco2 = K_CO2 / va
        pao2 = pio2 - paco2 / RQ
        spo2 = severinghaus_spo2(pao2)
        cbf = cbf_relative(paco2)
        key_pts[label] = {
            "vt_L": vt,
            "PaCO2_mmHg": round(paco2, 2),
            "PAO2_mmHg": round(pao2, 2),
            "SpO2_pct": round(100.0 * spo2, 2),
            "CBF_rel": round(cbf, 3),
            "CDO2_index": round(cbf * spo2, 4),
            "in_safe_corridor": bool(paco2 >= 24.0 and pao2 >= 50.0),
        }
    return {
        "corridor": feasible_corridor(alt_m, freq_hz),
        "peak_CDO2_optimum": best,
        "key_tidal_volumes": key_pts,
        "curve": curve,
    }


def simulate_extended_protocol(name: str, n_mc: int = 200, dt: float = 0.25, seed: int = 20261210) -> dict:
    """Runs the exact 4-subsystem coupled ODE/SDE from simulate_sky_dynamics.py for Nadi Shodhan & Yoga Nidra."""
    orig_sched = base_sim.protocol_schedule

    def patched_sched(t_s, pname, bhastrika_breaths=20, fast_kriya_vt=0.255):
        if t_s < 300.0:
            return 0.25, 0.50, 0.25, "baseline"
        if t_s >= 3000.0:
            return 0.22, 0.52, 0.22, "post_rest"
        if pname == "nadi_shodhan_008hz":
            # 45 min slow alternate-nostril pranayama (~4.8 bpm = 0.08 Hz, deep gentle tidal volume 1.15 L)
            return 0.08, 1.15, 0.78, "nadi_shodhan"
        if pname == "yoga_nidra_tonic":
            # 45 min supine guided Yoga Nidra (spontaneous gentle 0.16 Hz, Vt=0.62 L, low arousal effort)
            return 0.16, 0.62, 0.32, "yoga_nidra"
        return orig_sched(t_s, pname, bhastrika_breaths, fast_kriya_vt)

    base_sim.protocol_schedule = patched_sched
    try:
        res = base_sim.simulate_protocol(name, n_mc=n_mc, dt=dt, seed=seed)
    finally:
        base_sim.protocol_schedule = orig_sched
    return res


def main() -> None:
    landmarks = [
        ("sea_level_0m", 0.0),
        ("bengaluru_920m", 920.0),
        ("denver_1609m", 1609.0),
        ("leh_ladakh_3500m", 3500.0),
        ("everest_base_5364m", 5364.0),
    ]
    altitude_sweeps = {}
    for label, alt in landmarks:
        altitude_sweeps[label] = sweep_altitude_vt(alt, freq_hz=0.95)

    # Fine altitude curve for corridor width at Fast Kriya (0.95 Hz) and Spontaneous Rest (0.25 Hz)
    corridor_vs_alt = [
        {
            "altitude_m": int(z),
            "fast_kriya_095hz": feasible_corridor(float(z), 0.95),
            "rest_025hz": feasible_corridor(float(z), 0.25),
        }
        for z in range(0, 5600, 500)
    ]

    # Exact altitude ceiling where corridor collapses (PIO2 = 50 + 24 / 0.8 = 80 mmHg -> PB = 47 + 80/0.2093 = 429.23 mmHg)
    pb_collapse = PH2O + (50.0 + 24.0 / RQ) / FIO2
    # Invert ICAO barometric formula
    alt_collapse_m = (1.0 - (pb_collapse / 760.0) ** (1.0 / 5.25588)) / 2.25577e-5

    # Run the 2 newly added SSIAR modalities through the exact 70-min 4-subsystem coupled ODE/SDE
    nadi = simulate_extended_protocol("nadi_shodhan_008hz")
    ynidra = simulate_extended_protocol("yoga_nidra_tonic")

    # Load existing 6-protocol summary to assemble unified 8-protocol comparison table
    base_data = json.loads((ROOT / "data" / "biophysics" / "sky_biophysical_simulation.json").read_text())
    rest_row = next(r for r in base_data["protocol_comparison_n200_mc"] if r["protocol"] == "normal_rest")
    rest_csf = float(rest_row["csf_windkessel_impulse_raw"])
    rest_rsa = float(rest_row["rsa_mechanical_during_practice"])

    def fmt_row(r: dict) -> dict:
        return {
            "paco2_min_mmHg": round(float(r["paco2_min_mmHg"]), 2),
            "cbf_min_rel": round(float(r["cbf_min_rel"]), 3),
            "safe_above_24mmHg_tetany_floor": bool(r["safe_above_24mmHg_tetany_floor"]),
            "rsa_during_ratio_vs_rest": round(float(r["rsa_mechanical_during_practice"]) / rest_rsa, 2),
            "csf_glymphatic_ratio_vs_rest": round(float(r["csf_windkessel_impulse_raw"]) / rest_csf, 2),
            "vagal_tonic_gain_post": round(float(r["vagal_tonic_gain_post"]), 4),
            "post20m_attractor_escape_pct": round(100.0 * float(r["post20m_attractor_escape_frac"]), 1),
        }

    unified_8 = {r["protocol"]: fmt_row(r) for r in base_data["protocol_comparison_n200_mc"]}
    unified_8["nadi_shodhan_008hz"] = fmt_row(nadi)
    unified_8["yoga_nidra_tonic"] = fmt_row(ynidra)

    out = {
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "constants": {"FiO2": FIO2, "PH2O_mmHg": PH2O, "RQ": RQ, "VD_L": VD, "K_CO2_mmHg_L_min": K_CO2},
        "exact_corridor_collapse_ceiling": {
            "PB_collapse_mmHg": round(pb_collapse, 2),
            "altitude_collapse_m": round(alt_collapse_m, 1),
            "note": "Above this unacclimatized altitude (PIO2 < 80 mmHg), NO tidal volume can simultaneously satisfy PAO2 >= 50 mmHg and PaCO2 >= 24 mmHg.",
        },
        "landmark_altitude_sweeps_fast_kriya_095Hz": altitude_sweeps,
        "corridor_vs_altitude_grid": corridor_vs_alt,
        "unified_8protocol_ode_benchmark": unified_8,
    }
    OUT_JSON.write_text(json.dumps(out, indent=2, allow_nan=False) + "\n")

    print("=== WAVE B: HIGH-ALTITUDE HYPOXIA (LEH 3,500 m) & 8-PROTOCOL BIOPHYSICS ===")
    print(f"  Exact unacclimatized corridor collapse ceiling: PB = {pb_collapse:.2f} mmHg (~{alt_collapse_m:.0f} m)")
    for label, alt in landmarks:
        s = altitude_sweeps[label]
        c = s["corridor"]
        p = s["peak_CDO2_optimum"]
        sh = s["key_tidal_volumes"]["shallow_SKY_0255L"]
        md = s["key_tidal_volumes"]["moderate_0285L"]
        nd = s["key_tidal_volumes"]["naive_deep_0580L"]
        print(
            f"  {label:18s} (PB={c['barometric_PB_mmHg']:6.1f}, PIO2={c['inspired_PIO2_mmHg']:5.1f}): "
            f"corridor=[{c['vt_min_hypoxia_floor_L']}, {c['vt_max_alkalosis_ceiling_L']}] L (w={c['feasible_corridor_width_L']:.3f} L) | "
            f"peak CDO2={p['CDO2_index']:.3f} @ Vt={p['vt_L']}L | "
            f"SKY 0.255L: PAO2={sh['PAO2_mmHg']}, PaCO2={sh['PaCO2_mmHg']}, CDO2={sh['CDO2_index']:.3f} (safe={sh['in_safe_corridor']}) | "
            f"Mod 0.285L: PAO2={md['PAO2_mmHg']}, PaCO2={md['PaCO2_mmHg']}, CDO2={md['CDO2_index']:.3f} (safe={md['in_safe_corridor']}) | "
            f"Deep 0.58L: PAO2={nd['PAO2_mmHg']}, PaCO2={nd['PaCO2_mmHg']}, CDO2={nd['CDO2_index']:.3f}"
        )
    print("\n  Unified 8-Protocol 70-Min Coupled ODE/SDE Comparison:")
    for k, v in unified_8.items():
        print(
            f"    {k:22s} | minPaCO2={v['paco2_min_mmHg']:5.1f} | RSA={v['rsa_during_ratio_vs_rest']:5.2f}x "
            f"| CSF={v['csf_glymphatic_ratio_vs_rest']:5.2f}x | vagal={v['vagal_tonic_gain_post']:+.4f} "
            f"| escape={v['post20m_attractor_escape_pct']:5.1f}% | safe24={v['safe_above_24mmHg_tetany_floor']}"
        )
    print(f"Saved: {OUT_JSON}")


if __name__ == "__main__":
    main()
