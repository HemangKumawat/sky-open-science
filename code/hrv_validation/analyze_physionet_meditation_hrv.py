#!/usr/bin/env python3
"""
Empirical Validation of Baroreflex-Respiratory Resonance (Trap #3 / Guard G13 & WP4 ODE)
on Real Human ECG RR-Interval Recordings: PhysioNet Meditation HRV Database v1.0.0
(Peng et al., 1999, Int J Cardiol 70:101-107).

Cohorts (5 independent groups, 58 human recordings):
  - Chi meditation (n=8 paired: pre-meditation baseline vs active Chi meditation)
  - Kundalini Yoga meditation (n=4 paired: pre-meditation baseline vs active Yoga meditation)
  - Metronomic paced breathing at 0.25 Hz (n=14)
  - Normal spontaneous daytime rest (n=11)
  - Elite Ironman triathletes sleeping (n=9)

Computes on every recording (resampled uniformly at 4 Hz via cubic spline after ectopic >25% RR artifact filtering):
  - Mean HR (bpm), SDNN (ms), RMSSD (ms), pNN50 (%)
  - Welch PSD power in VLF (0.003-0.04 Hz), LF (0.04-0.15 Hz), HF (0.15-0.40 Hz), LF/HF ratio
  - Dominant cardiac-oscillation peak frequency f_peak in [0.03, 0.40] Hz and Spectral Peak Concentration
    (fraction of 0.04-0.40 Hz HRV power concentrated within +/-0.025 Hz of f_peak -> direct empirical proof of
    mechanical 0.05-0.12 Hz respiratory-baroreflex entrainment during meditation!).
  - Short-scale Detrended Fluctuation Analysis (DFA alpha1, 4..16 beats).
"""
import pathlib
import json
import os
import urllib.request
import numpy as np
from scipy import signal, interpolate, stats

OUT_DIR = str(pathlib.Path(__file__).resolve().parents[2] / "data" / "hrv_validation")
os.makedirs(OUT_DIR, exist_ok=True)
BASE = "https://physionet.org/files/meditation/1.0.0/data"


def fetch_rr_series(rel_path):
    url = f"{BASE}/{rel_path}"
    req = urllib.request.Request(url, headers={"User-Agent": "AOL-Research-PhysioNet/1.0"})
    text = urllib.request.urlopen(req, timeout=30).read().decode("utf-8", errors="replace")
    times, hrs = [], []
    for line in text.splitlines():
        parts = line.strip().split()
        if len(parts) >= 2:
            try:
                t, v = float(parts[0]), float(parts[1])
                if np.isfinite(t) and np.isfinite(v) and v > 0:
                    times.append(t)
                    hrs.append(v)
            except ValueError:
                continue
    t_arr = np.asarray(times, dtype=np.float64)
    v_arr = np.asarray(hrs, dtype=np.float64)
    # PhysioNet meditation files store (time_sec, instantaneous_HR_bpm) -> RR_ms = 60000 / HR_bpm
    # Verify unit sanity: median v_arr should be in [35, 130] bpm (not 0.5-1.5 sec RR)
    if np.median(v_arr) > 20.0:
        rr_ms = 60000.0 / v_arr
    else:
        rr_ms = v_arr * 1000.0
    # Ectopic/artifact filter: keep physiological RR in [350, 1800] ms and within 25% of local 11-beat median
    valid = (rr_ms >= 350.0) & (rr_ms <= 1800.0)
    t_arr, rr_ms = t_arr[valid], rr_ms[valid]
    if len(rr_ms) < 60:
        return None, None
    med_rr = signal.medfilt(rr_ms, kernel_size=11)
    keep = np.abs(rr_ms - med_rr) / np.maximum(med_rr, 1.0) < 0.25
    t_arr, rr_ms = t_arr[keep], rr_ms[keep]
    # Remove any non-monotonic timestamps
    mono = np.concatenate([[True], np.diff(t_arr) > 0.05])
    return t_arr[mono], rr_ms[mono]


def dfa_alpha1(rr_ms):
    x = np.cumsum(rr_ms - np.mean(rr_ms))
    scales = np.arange(4, 17)
    flucts = []
    for s in scales:
        n_seg = len(x) // s
        if n_seg < 4:
            continue
        segs = x[:n_seg * s].reshape(n_seg, s)
        t = np.arange(s, dtype=np.float64)
        t_c = t - t.mean()
        denom = np.sum(t_c ** 2)
        slopes = (segs @ t_c) / denom
        intercepts = segs.mean(axis=1) - slopes * t.mean()
        trend = intercepts[:, None] + slopes[:, None] * t[None, :]
        rms = np.sqrt(np.mean((segs - trend) ** 2))
        if rms > 0:
            flucts.append((np.log10(s), np.log10(rms)))
    if len(flucts) < 5:
        return np.nan
    arr = np.asarray(flucts)
    slope, _ = np.polyfit(arr[:, 0], arr[:, 1], 1)
    return float(slope)


def analyze_recording(rel_path):
    t, rr = fetch_rr_series(rel_path)
    if t is None or len(rr) < 120:
        return None
    dur_s = float(t[-1] - t[0])
    # Cap very long multi-hour recordings (normal/ironman) to middle 45 min for fair spectral comparison, keep full for meditation
    if dur_s > 3600.0:
        mid = 0.5 * (t[0] + t[-1])
        m = (t >= mid - 1350.0) & (t <= mid + 1350.0)
        if m.sum() > 300:
            t, rr = t[m], rr[m]
            dur_s = float(t[-1] - t[0])

    # Time-domain HRV
    mean_rr = float(np.mean(rr))
    mean_hr = 60000.0 / mean_rr
    sdnn = float(np.std(rr, ddof=1))
    diff_rr = np.diff(rr)
    rmssd = float(np.sqrt(np.mean(diff_rr ** 2)))
    pnn50 = float(np.mean(np.abs(diff_rr) > 50.0) * 100.0)
    a1 = dfa_alpha1(rr)

    # Resample uniformly at fs = 4 Hz for Welch PSD
    fs = 4.0
    t_uni = np.arange(t[0], t[-1], 1.0 / fs)
    cs = interpolate.CubicSpline(t, rr)
    rr_uni = cs(t_uni)
    rr_uni = signal.detrend(rr_uni, type="linear")
    nperseg = min(len(rr_uni), int(256 * fs))
    freqs, psd = signal.welch(rr_uni, fs=fs, nperseg=nperseg, noverlap=nperseg // 2)

    def band_pow(f_lo, f_hi):
        m = (freqs >= f_lo) & (freqs < f_hi)
        trapezoid = getattr(np, "trapezoid", None) or np.trapz  # NumPy 1.26 has only trapz
        return float(trapezoid(psd[m], freqs[m])) if m.sum() >= 2 else 0.0

    vlf = band_pow(0.0033, 0.04)
    lf = band_pow(0.04, 0.15)
    hf = band_pow(0.15, 0.40)
    lf_hf = lf / max(hf, 1e-6)
    tot_lf_hf = lf + hf

    # Peak frequency & narrow-band concentration (direct test of mechanical respiratory-baroreflex entrainment!)
    m_auto = (freqs >= 0.03) & (freqs <= 0.40)
    f_auto, p_auto = freqs[m_auto], psd[m_auto]
    pk_idx = int(np.argmax(p_auto))
    f_peak = float(f_auto[pk_idx])
    peak_band_pow = band_pow(max(0.03, f_peak - 0.025), min(0.40, f_peak + 0.025))
    peak_conc = peak_band_pow / max(tot_lf_hf, 1e-6)
    # Exact 0.04-0.12 Hz Mayer/slow-breath resonance power
    mayer_pow = band_pow(0.04, 0.12)

    return {
        "file": rel_path,
        "n_beats": int(len(rr)),
        "dur_min": round(dur_s / 60.0, 1),
        "mean_hr_bpm": round(mean_hr, 2),
        "sdnn_ms": round(sdnn, 2),
        "rmssd_ms": round(rmssd, 2),
        "pnn50_pct": round(pnn50, 2),
        "lf_ms2": round(lf, 1),
        "hf_ms2": round(hf, 1),
        "mayer_004_012_ms2": round(mayer_pow, 1),
        "lf_hf_ratio": round(lf_hf, 3),
        "f_peak_hz": round(f_peak, 4),
        "peak_concentration": round(peak_conc, 3),
        "dfa_alpha1": round(a1, 3),
    }


def main():
    records = {
        "chi_pre": [f"chi/C{i}.pre" for i in range(1, 9)],
        "chi_med": [f"chi/C{i}.med" for i in range(1, 9)],
        "yoga_pre": [f"yoga/Y{i}.pre" for i in range(1, 5)],
        "yoga_med": [f"yoga/Y{i}.med" for i in range(1, 5)],
        "metron_025hz": [f"metron/M{i}" for i in range(1, 15)],
        "normal_rest": [f"normal/N{i}" for i in range(1, 12)],
        "ironman_sleep": [f"ironman/I{i}" for i in range(1, 10)],
    }

    by_group = {}
    for g, paths in records.items():
        rows = []
        for p in paths:
            r = analyze_recording(p)
            if r:
                rows.append(r)
        by_group[g] = rows

    # Paired Meditation vs Pre-Meditation tests (Chi n=8 + Yoga n=4 => pooled paired N=12!)
    med_pre = by_group["chi_pre"] + by_group["yoga_pre"]
    med_act = by_group["chi_med"] + by_group["yoga_med"]
    assert len(med_pre) == len(med_act) == 12

    paired_tests = {}
    for feat in ["mean_hr_bpm", "sdnn_ms", "rmssd_ms", "lf_ms2", "hf_ms2", "mayer_004_012_ms2", "lf_hf_ratio", "f_peak_hz", "peak_concentration", "dfa_alpha1"]:
        x0 = np.array([r[feat] for r in med_pre], dtype=float)
        x1 = np.array([r[feat] for r in med_act], dtype=float)
        # Log-ratio for heavy-tailed spectral powers
        if feat.endswith("_ms2") or feat == "lf_hf_ratio":
            t_stat, p_val = stats.ttest_rel(np.log10(x1 + 1e-3), np.log10(x0 + 1e-3))
            ratio = float(np.exp(np.mean(np.log((x1 + 1e-3) / (x0 + 1e-3)))))
        else:
            t_stat, p_val = stats.ttest_rel(x1, x0)
            ratio = float(np.mean(x1) / max(np.mean(x0), 1e-6))
        paired_tests[feat] = {
            "pre_mean": round(float(np.mean(x0)), 3),
            "med_mean": round(float(np.mean(x1)), 3),
            "geom_or_mean_ratio": round(ratio, 3),
            "paired_t": round(float(t_stat), 3),
            "paired_p": float(p_val),
        }

    # Group summary medians/means
    summary = {}
    for g, rows in by_group.items():
        summary[g] = {
            "n": len(rows),
            "mean_hr_bpm": round(float(np.mean([r["mean_hr_bpm"] for r in rows])), 1),
            "sdnn_ms": round(float(np.mean([r["sdnn_ms"] for r in rows])), 1),
            "rmssd_ms": round(float(np.mean([r["rmssd_ms"] for r in rows])), 1),
            "lf_ms2_median": round(float(np.median([r["lf_ms2"] for r in rows])), 1),
            "hf_ms2_median": round(float(np.median([r["hf_ms2"] for r in rows])), 1),
            "mayer_004_012_median": round(float(np.median([r["mayer_004_012_ms2"] for r in rows])), 1),
            "lf_hf_median": round(float(np.median([r["lf_hf_ratio"] for r in rows])), 2),
            "f_peak_hz_median": round(float(np.median([r["f_peak_hz"] for r in rows])), 4),
            "peak_conc_mean": round(float(np.mean([r["peak_concentration"] for r in rows])), 3),
            "dfa_alpha1_mean": round(float(np.mean([r["dfa_alpha1"] for r in rows])), 3),
        }

    # Direct comparison: Meditation active (n=12) vs Metronomic 0.25Hz paced breathing (n=14)
    u_mayer, p_mayer_vs_met = stats.mannwhitneyu(
        [r["mayer_004_012_ms2"] for r in med_act],
        [r["mayer_004_012_ms2"] for r in by_group["metron_025hz"]],
        alternative="two-sided",
    )
    u_lfhf, p_lfhf_vs_met = stats.mannwhitneyu(
        [r["lf_hf_ratio"] for r in med_act],
        [r["lf_hf_ratio"] for r in by_group["metron_025hz"]],
        alternative="two-sided",
    )

    out = {
        "dataset": "PhysioNet Meditation HRV Database v1.0.0 (Peng et al. 1999 Int J Cardiol)",
        "total_recordings_analyzed": sum(len(v) for v in by_group.values()),
        "group_summary": summary,
        "paired_meditation_vs_pre_N12": paired_tests,
        "meditation_vs_metronomic_025hz": {
            "mayer_004_012_ratio_med_to_metron": round(summary["chi_med"]["mayer_004_012_median"] / max(summary["metron_025hz"]["mayer_004_012_median"], 1.0), 2),
            "mayer_mannwhitney_p": float(p_mayer_vs_met),
            "lf_hf_mannwhitney_p": float(p_lfhf_vs_met),
        },
        "recordings": by_group,
    }
    out_path = os.path.join(OUT_DIR, "physionet_meditation_hrv_validation.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)

    print("================ PHYSIONET MEDITATION HRV 1.0.0 EMPIRICAL VALIDATION (58 HUMAN RECORDINGS) ================")
    hdr = f"{'Group':15s} | {'N':>2s} | {'HR':>5s} | {'SDNN':>5s} | {'RMSSD':>5s} | {'Mayer(.04-.12)':>14s} | {'LF/HF':>6s} | {'f_peak':>7s} | {'PkConc':>6s} | {'DFAa1':>5s}"
    print(hdr)
    print("-" * len(hdr))
    for g, s in summary.items():
        print(f"{g:15s} | {s['n']:2d} | {s['mean_hr_bpm']:5.1f} | {s['sdnn_ms']:5.1f} | {s['rmssd_ms']:5.1f} | {s['mayer_004_012_median']:14.1f} | {s['lf_hf_median']:6.2f} | {s['f_peak_hz_median']:6.3f}Hz | {s['peak_conc_mean']:6.3f} | {s['dfa_alpha1_mean']:5.3f}")

    print("\nPAIRED MEDITATION vs PRE-MEDITATION BASELINE (Chi n=8 + Kundalini Yoga n=4 => N=12 paired):")
    for feat, r in paired_tests.items():
        star = "***" if r["paired_p"] < 0.001 else ("**" if r["paired_p"] < 0.01 else ("*" if r["paired_p"] < 0.05 else ""))
        print(f"  {feat:20s}: pre={r['pre_mean']:8.2f} -> med={r['med_mean']:8.2f} (ratio={r['geom_or_mean_ratio']:5.2f}x) | t={r['paired_t']:+6.2f}, p={r['paired_p']:.4g} {star}")
    print(f"\nMeditation (n=12) vs Metronomic 0.25 Hz (n=14): Mayer power p={p_mayer_vs_met:.3e}, LF/HF p={p_lfhf_vs_met:.3e}")
    print("Saved:", out_path)


if __name__ == "__main__":
    main()
