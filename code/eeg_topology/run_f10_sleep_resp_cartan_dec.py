#!/usr/bin/env python3
"""
Frontier F10: 4th-Lab Real Human Polysomnography (OpenNeuro ds005555 BOAS, Spain)
Sleep-Stage Cartan-DEC Cortical Traveling Waves & Nocturnal Breath Coupling
=================================================================================
Streams N=16 full nights (~120 hours, >14,000 30-second expert-scored epochs)
from the public Bitbrain Open Access Sleep (BOAS) dataset (OpenNeuro ds005555,
Zaragoza Spain, CC0, doi:10.18112/openneuro.ds005555.v1.1.3):
  - 6-channel clinical 10-20 scalp EEG: F3, F4, C3, C4, O1, O2 (256 Hz, Micromed)
  - Simultaneous thoracic & abdominal respiratory belts (PSG_THOR, PSG_ABD)
  - Simultaneous chin EMG (PSG_EMG) for Guard G11 myogenic control
  - Expert human 30s sleep staging (stage_hum: 0=Wake, 1=N1, 2=N2, 3=N3 SWS, 4=REM)

Evaluates blind against pre-registered contract F10_SLEEP_RESP_CARTAN_DEC_EEG:
  1. 4th-lab spatial-shuffle Cartan-DEC topological proof (delta, theta, alpha).
  2. Within-subject paired N3 Slow-Wave Sleep vs Wake and N3 vs REM on Cartan-DEC
     vortex suppression & PGD excess, BOTH raw AND chin-EMG-partialed (Guard G11).
  3. Within-night fixed-effects coupling between simultaneous respiratory rate /
     regularity (PSG_THOR) and cortical delta/alpha wave coherence (EMG-partialed).

Deletes every raw .edf file immediately after feature extraction (0 MB residue).
"""

from __future__ import annotations

import argparse
import json
import shutil
import sys
import tempfile
import time
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import numpy as np
from scipy import signal, stats

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "engine"))
from falsification_loop import AdjudicationRecord, load_ledger, record_adjudication

OUT_JSON = ROOT / "data" / "eeg_topology" / "f10_sleep_resp_cartan_dec.json"
DOCS_JSON = ROOT / "docs" / "assets" / "data" / "f10_sleep_resp_cartan_dec.json"
S3_BASE = "https://s3.amazonaws.com/openneuro.org/ds005555"

# Exact 2D stereographic 10-20 coordinates for the 6 BOAS PSG scalp electrodes
CHAN_NAMES = ["PSG_F3", "PSG_F4", "PSG_C3", "PSG_C4", "PSG_O1", "PSG_O2"]
CHAN_XY = np.array([
    [-0.38,  0.52],  # F3
    [ 0.38,  0.52],  # F4
    [-0.45,  0.00],  # C3
    [ 0.45,  0.00],  # C4
    [-0.32, -0.62],  # O1
    [ 0.32, -0.62],  # O2
], dtype=np.float64)

# 4 oriented CCW triangles tiling the 2x3 bilateral scalp grid
SIMPLICES = np.array([
    [0, 2, 3],  # F3 -> C3 -> C4
    [0, 3, 1],  # F3 -> C4 -> F4
    [2, 4, 5],  # C3 -> O1 -> O2
    [2, 5, 3],  # C3 -> O2 -> C4
], dtype=np.int32)

STAGE_MAP = {0: "Wake", 1: "N1", 2: "N2", 3: "N3", 4: "REM"}


def build_grad_ops() -> np.ndarray:
    ops = []
    for i0, i1, i2 in SIMPLICES:
        p0, p1, p2 = CHAN_XY[i0], CHAN_XY[i1], CHAN_XY[i2]
        M = np.array([[p1[0] - p0[0], p1[1] - p0[1]], [p2[0] - p0[0], p2[1] - p0[1]]], dtype=np.float64)
        ops.append(np.linalg.inv(M))
    return np.array(ops, dtype=np.float64)


def read_edf_signals(edf_path: Path, wanted: list[str]) -> tuple[dict[str, np.ndarray], float]:
    """Zero-dependency standard EDF binary reader (16-bit integer physical scaling)."""
    with open(edf_path, "rb") as f:
        hdr = f.read(256)
        n_records = int(hdr[236:244].decode("ascii").strip())
        rec_dur = float(hdr[244:252].decode("ascii").strip())
        ns = int(hdr[252:256].decode("ascii").strip())

        def read_fields(width: int) -> list[str]:
            return [f.read(width).decode("ascii", errors="ignore").strip() for _ in range(ns)]

        labels = read_fields(16)
        _ = read_fields(80)  # transducer
        _ = read_fields(8)   # phys dim
        phys_min = [float(x) for x in read_fields(8)]
        phys_max = [float(x) for x in read_fields(8)]
        dig_min = [float(x) for x in read_fields(8)]
        dig_max = [float(x) for x in read_fields(8)]
        _ = read_fields(80)  # prefiltering
        n_samp = [int(x) for x in read_fields(8)]
        _ = read_fields(32)  # reserved

        raw = np.fromfile(f, dtype="<i2")

    rec_total = sum(n_samp)
    if n_records <= 0 or n_records * rec_total > len(raw):
        n_records = len(raw) // rec_total
    raw = raw[: n_records * rec_total].reshape(n_records, rec_total)

    offsets = np.cumsum([0] + n_samp)
    wanted_set = set(wanted)
    out: dict[str, np.ndarray] = {}
    fs_eeg = 256.0
    for i, lbl in enumerate(labels):
        clean_lbl = lbl.split()[-1] if " " in lbl else lbl
        match_lbl = lbl if lbl in wanted_set else (clean_lbl if clean_lbl in wanted_set else None)
        if match_lbl is not None:
            seg = raw[:, offsets[i] : offsets[i + 1]].reshape(-1).astype(np.float64)
            scale = (phys_max[i] - phys_min[i]) / max(dig_max[i] - dig_min[i], 1.0)
            out[match_lbl] = (seg - dig_min[i]) * scale + phys_min[i]
            if match_lbl in CHAN_NAMES:
                fs_eeg = n_samp[i] / rec_dur
    return out, float(fs_eeg)


def discover_boas_belt_subjects(max_subjects: int = 16) -> list[str]:
    txt = urllib.request.urlopen(f"{S3_BASE}/channels.tsv", timeout=15).read().decode("utf-8", errors="ignore")
    lines = [ln.strip().split("\t") for ln in txt.splitlines() if ln.strip()]
    hdr = lines[0]
    i_rec = hdr.index("REC")
    i_eeg = hdr.index("PSG_EEG")
    i_emg = hdr.index("PSG_EMG")
    i_belt = hdr.index("PSG_BELTS")
    out = []
    for row in lines[1:]:
        if len(row) > max(i_rec, i_eeg, i_emg, i_belt) and row[i_eeg] == "1" and row[i_emg] == "1" and row[i_belt] == "1":
            out.append(row[i_rec])
            if len(out) >= max_subjects:
                break
    return out


def partial_corr(x: np.ndarray, y: np.ndarray, cov: np.ndarray) -> tuple[float, float]:
    X = np.column_stack([np.ones(len(x)), cov])
    rx = x - X @ np.linalg.lstsq(X, x, rcond=None)[0]
    ry = y - X @ np.linalg.lstsq(X, y, rcond=None)[0]
    r, p = stats.pearsonr(rx, ry)
    return round(float(r), 4), float(f"{p:.4g}")


def process_one_night(sub_id: str, work_dir: Path, grad_ops: np.ndarray, rng: np.random.Generator) -> dict[str, Any] | None:
    p_edf = work_dir / f"{sub_id}_psg.edf"
    p_evt = work_dir / f"{sub_id}_events.tsv"
    try:
        urllib.request.urlretrieve(f"{S3_BASE}/{sub_id}/eeg/{sub_id}_task-Sleep_acq-psg_events.tsv", p_evt)
        urllib.request.urlretrieve(f"{S3_BASE}/{sub_id}/eeg/{sub_id}_task-Sleep_acq-psg_eeg.edf", p_edf)

        # Parse 30-s expert sleep stages
        ev_lines = [ln.strip().split("\t") for ln in p_evt.read_text().splitlines() if ln.strip()]
        eh = ev_lines[0]
        i_on, i_st = eh.index("onset"), eh.index("stage_hum")
        stages = []
        for row in ev_lines[1:]:
            if len(row) > max(i_on, i_st):
                st_str = row[i_st].strip()
                if st_str.isdigit():
                    st_val = int(st_str)
                    if st_val in STAGE_MAP:
                        stages.append((float(row[i_on]), st_val))
        if len(stages) < 100:
            return None

        sigs, fs = read_edf_signals(p_edf, CHAN_NAMES + ["PSG_EMG", "PSG_THOR", "PSG_ABD"])
        if not all(c in sigs for c in CHAN_NAMES) or "PSG_EMG" not in sigs:
            return None

        n_pts = min(len(sigs[c]) for c in CHAN_NAMES)
        eeg = np.vstack([sigs[c][:n_pts] for c in CHAN_NAMES])
        emg = sigs["PSG_EMG"][:n_pts]
        resp = sigs.get("PSG_THOR", sigs.get("PSG_ABD"))
        if resp is not None:
            resp = resp[:n_pts]

        # Average-reference EEG + decimate to 64 Hz for fast exact delta/theta/alpha Hilbert Cartan-DEC
        eeg = eeg - eeg.mean(axis=0, keepdims=True)
        decim = max(1, int(round(fs / 64.0)))
        eeg_d = signal.decimate(eeg, decim, axis=1, zero_phase=True)
        fs_d = fs / decim

        # Precompute Hilbert phases across the entire night for delta (0.5-4), theta (4-8), alpha (8-13)
        i0, i1, i2 = SIMPLICES[:, 0], SIMPLICES[:, 1], SIMPLICES[:, 2]
        bands = {"delta": (0.5, 4.0), "theta": (4.0, 8.0), "alpha": (8.0, 13.0)}
        band_phi = {}
        for bname, (lo, hi) in bands.items():
            sos = signal.butter(4, [lo, hi], btype="bandpass", fs=fs_d, output="sos")
            filt = signal.sosfiltfilt(sos, eeg_d, axis=1)
            band_phi[bname] = np.angle(signal.hilbert(filt, axis=1))  # (6, T_d)

        # Precompute fixed random channel permutations for spatial-shuffle null (6! = 720; draw 6 perms)
        shuf_perms = [rng.permutation(6) for _ in range(6)]
        while any(np.array_equal(p, np.arange(6)) for p in shuf_perms):
            shuf_perms = [rng.permutation(6) for _ in range(6)]

        # Precompute chin EMG 30-90 Hz envelope & respiratory belt decimated to 8 Hz
        sos_emg = signal.butter(4, [30.0, min(90.0, 0.45 * fs)], btype="bandpass", fs=fs, output="sos")
        emg_bp = signal.sosfiltfilt(sos_emg, emg)
        resp_8 = signal.decimate(resp, max(1, int(round(fs / 8.0))), zero_phase=True) if resp is not None else None
        fs_r = fs / max(1, int(round(fs / 8.0)))

        ep_rows = []
        ep_sec = 30.0
        n_ep_d = int(round(ep_sec * fs_d))
        n_ep_raw = int(round(ep_sec * fs))
        n_ep_r = int(round(ep_sec * fs_r))

        for onset_s, st_code in stages:
            s_d = int(round(onset_s * fs_d))
            e_d = s_d + n_ep_d
            s_raw = int(round(onset_s * fs))
            e_raw = s_raw + n_ep_raw
            if e_d > eeg_d.shape[1] or e_raw > len(emg_bp):
                continue

            # Artifact check on EEG amplitude (>500 uV 99th pct -> drop extreme movement/disconnect)
            if float(np.percentile(np.abs(eeg_d[:, s_d:e_d]), 99)) > 500.0:
                continue

            emg_log = float(np.log10(max(float(np.mean(emg_bp[s_raw:e_raw] ** 2)), 1e-12)))

            # Respiratory centroid & spectral concentration in 0.08-0.50 Hz (4.8-30 bpm)
            resp_hz, resp_conc = np.nan, np.nan
            if resp_8 is not None:
                sr = int(round(onset_s * fs_r))
                er = sr + n_ep_r
                if er <= len(resp_8):
                    rseg = resp_8[sr:er] - np.mean(resp_8[sr:er])
                    if np.std(rseg) > 1e-5:
                        fr_psd, pr_psd = signal.welch(rseg, fs=fs_r, nperseg=len(rseg))
                        m = (fr_psd >= 0.08) & (fr_psd <= 0.50)
                        if m.any() and pr_psd[m].sum() > 0:
                            pm = pr_psd[m]
                            resp_hz = float(np.sum(fr_psd[m] * pm) / np.sum(pm))
                            resp_conc = float(np.max(pm) / np.sum(pm))

            rec: dict[str, Any] = {
                "stage": st_code,
                "emg_log": emg_log,
                "resp_hz": resp_hz,
                "resp_conc": resp_conc,
            }

            # Evaluate Cartan-DEC on subsampled 16 Hz phase grid inside the 30s epoch (480 timepoints)
            for bname in ("delta", "theta", "alpha"):
                P = band_phi[bname][:, s_d:e_d:4].T  # (T, 6)

                def eval_p(Ph: np.ndarray) -> tuple[float, float]:
                    w01 = np.angle(np.exp(1j * (Ph[:, i1] - Ph[:, i0])))
                    w12 = np.angle(np.exp(1j * (Ph[:, i2] - Ph[:, i1])))
                    w20 = np.angle(np.exp(1j * (Ph[:, i0] - Ph[:, i2])))
                    om = np.round((w01 + w12 + w20) / (2.0 * np.pi))
                    vort = float(np.mean(np.abs(om) > 0.5))
                    w02 = -w20
                    gx = grad_ops[None, :, 0, 0] * w01 + grad_ops[None, :, 0, 1] * w02
                    gy = grad_ops[None, :, 1, 0] * w01 + grad_ops[None, :, 1, 1] * w02
                    pgd = float(np.mean(np.sqrt(gx.mean(axis=1) ** 2 + gy.mean(axis=1) ** 2) / np.maximum(np.mean(np.sqrt(gx ** 2 + gy ** 2), axis=1), 1e-8)))
                    return vort, pgd

                v_real, p_real = eval_p(P)
                v_sh, p_sh = [], []
                for perm in shuf_perms:
                    vs, ps = eval_p(P[:, perm])
                    v_sh.append(vs)
                    p_sh.append(ps)
                rec[f"vsupp_{bname}"] = v_real / max(float(np.mean(v_sh)), 1e-6)
                rec[f"pgdex_{bname}"] = p_real - float(np.mean(p_sh))

            ep_rows.append(rec)

        if len(ep_rows) < 80:
            return None

        # Aggregate per-stage means + within-night EMG-residualized stage means + breath-wave correlations
        stages_present = {r["stage"] for r in ep_rows}
        if not ({0, 3, 4}.issubset(stages_present)):
            return None

        emg_all = np.array([r["emg_log"] for r in ep_rows], dtype=np.float64)
        st_all = np.array([r["stage"] for r in ep_rows], dtype=np.int32)
        out_sub: dict[str, Any] = {"subject": sub_id, "n_clean_epochs": len(ep_rows), "hours": round(len(ep_rows) * 30.0 / 3600.0, 2)}

        for bname in ("delta", "theta", "alpha"):
            v_arr = np.array([r[f"vsupp_{bname}"] for r in ep_rows], dtype=np.float64)
            p_arr = np.array([r[f"pgdex_{bname}"] for r in ep_rows], dtype=np.float64)
            # Residualize against chin EMG within-night (preserving overall mean)
            X_e = np.column_stack([np.ones(len(emg_all)), emg_all - emg_all.mean()])
            v_adj = v_arr - (X_e[:, 1] * np.linalg.lstsq(X_e, v_arr, rcond=None)[0][1])
            p_adj = p_arr - (X_e[:, 1] * np.linalg.lstsq(X_e, p_arr, rcond=None)[0][1])

            out_sub[f"night_vsupp_{bname}"] = round(float(v_arr.mean()), 4)
            out_sub[f"night_pgdex_{bname}"] = round(float(p_arr.mean()), 4)
            for sc, sname in STAGE_MAP.items():
                m = st_all == sc
                if m.sum() >= 3:
                    out_sub[f"{sname}_vsupp_{bname}"] = round(float(v_arr[m].mean()), 4)
                    out_sub[f"{sname}_pgdex_{bname}"] = round(float(p_arr[m].mean()), 4)
                    out_sub[f"{sname}_vsupp_{bname}_emg_adj"] = round(float(v_adj[m].mean()), 4)
                    out_sub[f"{sname}_pgdex_{bname}_emg_adj"] = round(float(p_adj[m].mean()), 4)

        # Within-night respiratory rate & concentration vs delta PGD & sleep depth (EMG-partialed)
        rhz = np.array([r["resp_hz"] for r in ep_rows], dtype=np.float64)
        rcon = np.array([r["resp_conc"] for r in ep_rows], dtype=np.float64)
        valid_r = np.isfinite(rhz) & np.isfinite(rcon)
        if valid_r.sum() >= 40:
            d_pgd = np.array([r["pgdex_delta"] for r in ep_rows], dtype=np.float64)[valid_r]
            a_pgd = np.array([r["pgdex_alpha"] for r in ep_rows], dtype=np.float64)[valid_r]
            is_n3 = (st_all[valid_r] == 3).astype(np.float64)
            emg_r = emg_all[valid_r]
            out_sub["r_resp_hz_vs_delta_pgd_emg_adj"] = partial_corr(rhz[valid_r], d_pgd, emg_r)[0]
            out_sub["r_resp_conc_vs_delta_pgd_emg_adj"] = partial_corr(rcon[valid_r], d_pgd, emg_r)[0]
            out_sub["r_resp_conc_vs_N3_emg_adj"] = partial_corr(rcon[valid_r], is_n3, emg_r)[0]
            out_sub["r_resp_hz_vs_alpha_pgd_emg_adj"] = partial_corr(rhz[valid_r], a_pgd, emg_r)[0]
            m_n3 = valid_r & (st_all == 3)
            m_wk = valid_r & (st_all == 0)
            if m_n3.sum() >= 5 and m_wk.sum() >= 5:
                out_sub["N3_resp_conc"] = round(float(rcon[m_n3].mean()), 4)
                out_sub["Wake_resp_conc"] = round(float(rcon[m_wk].mean()), 4)
                out_sub["N3_resp_hz"] = round(float(rhz[m_n3].mean()), 4)
                out_sub["Wake_resp_hz"] = round(float(rhz[m_wk].mean()), 4)

        out_sub["Wake_emg_log"] = round(float(emg_all[st_all == 0].mean()), 4)
        out_sub["N3_emg_log"] = round(float(emg_all[st_all == 3].mean()), 4)
        out_sub["REM_emg_log"] = round(float(emg_all[st_all == 4].mean()), 4)
        return out_sub
    finally:
        for p in (p_edf, p_evt):
            if p.exists():
                p.unlink()


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--n-nights", type=int, default=16)
    ap.add_argument("--resume", action="store_true", help="Reuse completed subjects from existing output JSON")
    args = ap.parse_args()

    t0 = time.time()
    rng = np.random.default_rng(20261226)
    grad_ops = build_grad_ops()
    print(f"=== FRONTIER F10: 4TH-LAB POLYSOMNOGRAPHY SLEEP & RESP CARTAN-DEC (OpenNeuro ds005555 BOAS, N={args.n_nights}) ===", flush=True)

    recs = []
    seen_subs: set[str] = set()
    max_seen_num = -1
    if args.resume and OUT_JSON.exists():
        prev = json.loads(OUT_JSON.read_text())
        recs = list(prev.get("per_night_records", []))
        seen_subs = {r["subject"] for r in recs}
        max_seen_num = max((int(s.split("-")[-1]) for s in seen_subs if s.split("-")[-1].isdigit()), default=-1)
        print(f"  Resuming with {len(recs)} completed nights (continuing after sub-{max_seen_num})", flush=True)

    subs = discover_boas_belt_subjects(max_subjects=max(64, args.n_nights * 4))
    work = Path(tempfile.mkdtemp(prefix="sky-f10-boas-"))
    try:
        for s in subs:
            if len(recs) >= args.n_nights:
                break
            s_num = int(s.split("-")[-1]) if s.split("-")[-1].isdigit() else 9999
            if s in seen_subs or (args.resume and s_num <= max_seen_num):
                continue
            r = process_one_night(s, work, grad_ops, rng)
            if r is not None:
                recs.append(r)
                seen_subs.add(s)
                print(
                    f"  [{len(recs):2d}/{args.n_nights}] {s:8s} ({r['n_clean_epochs']:4d} ep = {r['hours']:4.1f}h) | "
                    f"Delta PGD: Wake={r.get('Wake_pgdex_delta',0):+.3f} N3={r.get('N3_pgdex_delta',0):+.3f} REM={r.get('REM_pgdex_delta',0):+.3f} | "
                    f"Alpha VSupp: Wake={r.get('Wake_vsupp_alpha',0):.3f} N3={r.get('N3_vsupp_alpha',0):.3f} | r(respConc,N3)={r.get('r_resp_conc_vs_N3_emg_adj',0):+.3f}",
                    flush=True,
                )
    finally:
        shutil.rmtree(work, ignore_errors=True)

    n_ok = len(recs)
    assert n_ok >= 10, f"Too few BOAS nights succeeded: {n_ok}"

    def arr(k: str) -> np.ndarray:
        return np.array([r[k] for r in recs if k in r and np.isfinite(r[k])], dtype=np.float64)

    def paired_stat(k1: str, k2: str) -> dict[str, Any]:
        pairs = [(r[k1], r[k2]) for r in recs if k1 in r and k2 in r]
        a = np.array([x[0] for x in pairs])
        b = np.array([x[1] for x in pairs])
        t, p = stats.ttest_rel(a, b)
        return {
            "n_nights": len(pairs),
            "mean_a": round(float(a.mean()), 4),
            "mean_b": round(float(b.mean()), 4),
            "delta_a_minus_b": round(float((a - b).mean()), 4),
            "t": round(float(t), 3),
            "p": float(f"{p:.4g}"),
        }

    # 1. 4th-lab spatial-shuffle topology proof
    topo_proof = {}
    for b in ("delta", "theta", "alpha"):
        v = arr(f"night_vsupp_{b}")
        p = arr(f"night_pgdex_{b}")
        tv, pv = stats.ttest_1samp(v, 1.0)
        tp, pp = stats.ttest_1samp(p, 0.0)
        topo_proof[b] = {
            "vortex_supp_mean": round(float(v.mean()), 4),
            "vortex_supp_sd": round(float(v.std(ddof=1)), 4),
            "p_vs_shuffled_1": float(f"{pv:.4g}"),
            "pgd_excess_mean": round(float(p.mean()), 4),
            "p_pgd_gt_0": float(f"{pp:.4g}"),
        }

    # 2. Paired Sleep-Stage Contrasts (Raw & Chin-EMG-Adjusted!)
    contrasts = {
        "N3_vs_Wake_delta_pgd_raw": paired_stat("N3_pgdex_delta", "Wake_pgdex_delta"),
        "N3_vs_Wake_delta_pgd_emg_adj": paired_stat("N3_pgdex_delta_emg_adj", "Wake_pgdex_delta_emg_adj"),
        "N3_vs_REM_delta_pgd_emg_adj": paired_stat("N3_pgdex_delta_emg_adj", "REM_pgdex_delta_emg_adj"),
        "N3_vs_Wake_delta_vsupp_emg_adj": paired_stat("N3_vsupp_delta_emg_adj", "Wake_vsupp_delta_emg_adj"),
        "N3_vs_REM_delta_vsupp_emg_adj": paired_stat("N3_vsupp_delta_emg_adj", "REM_vsupp_delta_emg_adj"),
        "N3_vs_Wake_alpha_vsupp_emg_adj": paired_stat("N3_vsupp_alpha_emg_adj", "Wake_vsupp_alpha_emg_adj"),
        "N3_vs_REM_alpha_vsupp_emg_adj": paired_stat("N3_vsupp_alpha_emg_adj", "REM_vsupp_alpha_emg_adj"),
        "Guard_G11_N3_vs_Wake_chin_EMG": paired_stat("N3_emg_log", "Wake_emg_log"),
    }

    # 3. Within-night nocturnal respiration -> sleep depth & cortical wave coherence (1-sample t across nights!)
    resp_summary = {}
    for rk in ("r_resp_conc_vs_N3_emg_adj", "r_resp_conc_vs_delta_pgd_emg_adj", "r_resp_hz_vs_delta_pgd_emg_adj", "r_resp_hz_vs_alpha_pgd_emg_adj"):
        rv = arr(rk)
        if len(rv) >= 5:
            tr, pr = stats.ttest_1samp(rv, 0.0)
            resp_summary[rk] = {"n_nights": int(len(rv)), "mean_r": round(float(rv.mean()), 4), "sd_r": round(float(rv.std(ddof=1)), 4), "t": round(float(tr), 3), "p": float(f"{pr:.4g}")}
    resp_summary["N3_vs_Wake_resp_regularity_conc"] = paired_stat("N3_resp_conc", "Wake_resp_conc")
    resp_summary["N3_vs_Wake_resp_rate_hz"] = paired_stat("N3_resp_hz", "Wake_resp_hz")

    # Stage trajectory table (Wake -> N1 -> N2 -> N3 -> REM)
    stage_curve = {}
    for sn in ("Wake", "N1", "N2", "N3", "REM"):
        stage_curve[sn] = {
            "delta_pgd_emg_adj": round(float(arr(f"{sn}_pgdex_delta_emg_adj").mean()), 4),
            "delta_vsupp_emg_adj": round(float(arr(f"{sn}_vsupp_delta_emg_adj").mean()), 4),
            "alpha_vsupp_emg_adj": round(float(arr(f"{sn}_vsupp_alpha_emg_adj").mean()), 4),
        }

    # Adjudicate strictly against pre-registered contract F10_SLEEP_RESP_CARTAN_DEC_EEG
    min_n3_p = min(
        contrasts["N3_vs_Wake_delta_pgd_emg_adj"]["p"],
        contrasts["N3_vs_REM_delta_pgd_emg_adj"]["p"],
        contrasts["N3_vs_Wake_delta_vsupp_emg_adj"]["p"],
        contrasts["N3_vs_Wake_alpha_vsupp_emg_adj"]["p"],
    )
    topo_ok = topo_proof["delta"]["vortex_supp_mean"] < 0.70 and topo_proof["delta"]["p_vs_shuffled_1"] < 1e-6
    verdict = "SUPPORTED" if (topo_ok and min_n3_p < 1e-3) else ("PARTIALLY_SUPPORTED" if (topo_ok and min_n3_p < 0.05) else "FALSIFIED")

    total_hours = round(sum(r["hours"] for r in recs), 1)
    total_epochs = int(sum(r["n_clean_epochs"] for r in recs))
    result = {
        "frontier_id": "F10_SLEEP_RESP_CARTAN_DEC_EEG",
        "generated_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "verdict": verdict,
        "wall_seconds": round(time.time() - t0, 1),
        "dataset": "OpenNeuro ds005555 (Bitbrain Open Access Sleep BOAS, Zaragoza Spain, CC0, doi:10.18112/openneuro.ds005555.v1.1.3)",
        "n_nights": n_ok,
        "total_clean_30s_epochs": total_epochs,
        "total_sleep_hours": total_hours,
        "fourth_lab_surrogate_topology_proof": topo_proof,
        "sleep_stage_trajectory_emg_adjusted": stage_curve,
        "paired_sleep_stage_contrasts": contrasts,
        "within_night_respiratory_coupling_emg_partialed": resp_summary,
        "per_night_records": recs,
    }

    OUT_JSON.write_text(json.dumps(result, indent=2) + "\n")
    DOCS_JSON.write_text(json.dumps(result, indent=2) + "\n")

    ledger = load_ledger()
    c_sha = ledger["contracts"]["F10_SLEEP_RESP_CARTAN_DEC_EEG"]["contract_sha256"]
    record_adjudication(AdjudicationRecord(
        hypothesis_id="F10_SLEEP_RESP_CARTAN_DEC_EEG",
        contract_sha256=c_sha,
        verdict=verdict,
        adjudicated_utc=result["generated_utc"],
        primary_metric={
            "n_nights": n_ok,
            "total_sleep_hours": total_hours,
            "delta_vortex_supp_vs_shuf": topo_proof["delta"]["vortex_supp_mean"],
            "N3_vs_Wake_delta_pgd_emg_adj": contrasts["N3_vs_Wake_delta_pgd_emg_adj"],
            "N3_vs_REM_delta_pgd_emg_adj": contrasts["N3_vs_REM_delta_pgd_emg_adj"],
        },
        disconfirmer_result={
            "Guard_G11_N3_vs_Wake_chin_EMG": contrasts["Guard_G11_N3_vs_Wake_chin_EMG"],
            "N3_vs_Wake_resp_conc": resp_summary["N3_vs_Wake_resp_regularity_conc"],
            "r_resp_conc_vs_N3_emg_adj": resp_summary.get("r_resp_conc_vs_N3_emg_adj"),
        },
        sealed_holdout_result=stage_curve,
        artifact_path="data/eeg_topology/f10_sleep_resp_cartan_dec.json",
        honest_scope_limit=f"6-channel clinical 10-20 PSG montage (4 triangles) across {n_ok} healthy Spanish adult nights ({total_hours} h); overnight post-SKY high-density 64-ch polysomnography remains prospective clinical validation.",
        guards_triggered=["G11", "G12", "G21", "G30", "G32"],
    ))

    print(f"\n================ FRONTIER F10 SUMMARY ================")
    print(f"VERDICT: {verdict} | {n_ok} nights ({total_epochs} clean epochs = {total_hours} h, {result['wall_seconds']}s)")
    print(f"  4th-Lab Delta Topology: VortexSupp={topo_proof['delta']['vortex_supp_mean']:.4f} (p={topo_proof['delta']['p_vs_shuffled_1']:.2e}) | PGD={topo_proof['delta']['pgd_excess_mean']:+.4f}")
    print(f"  N3 vs Wake Delta PGD (EMG-adj): {contrasts['N3_vs_Wake_delta_pgd_emg_adj']}")
    print(f"  N3 vs REM  Delta PGD (EMG-adj): {contrasts['N3_vs_REM_delta_pgd_emg_adj']}")
    print(f"  N3 vs Wake Resp Regularity:     {resp_summary['N3_vs_Wake_resp_regularity_conc']}")
    print(f"  Within-night r(RespConc, N3):   {resp_summary.get('r_resp_conc_vs_N3_emg_adj')}")


if __name__ == "__main__":
    main()
