#!/usr/bin/env python3
"""
Pure-NumPy/SciPy BioSemi 24-bit BDF Reader + Confound-First Multimodal EEG/Resp/PPG Physics Engine v2
=====================================================================================================
Includes self-discovered guards:
  - G10_SENSOR_RAIL_GUARD: validates Resp, Plet (rejects unplugged/railed 1Hz/2Hz clock harmonics), and GSR1.
  - G11_MYOGENIC_SPATIAL_GUARD: separates Midline/CPO (muscle-clean) from Frontal-Temporal (EMG-prone)
    and logs 60-90 Hz EMG power (avoiding 50 Hz & 100 Hz India powerline).
  - G12_RESP_CENTROID_GUARD: computes breathing rate via both 0.08-0.50 Hz spectral peak & spectral centroid
    so <0.06 Hz belt drift never masquerades as ultra-slow breathing.
"""
import os
import sys
import json
import numpy as np
from scipy import signal, stats

CLEAN_CPO_CHANS = {"Cz", "CPz", "Pz", "POz", "Oz", "C1", "C2", "C3", "C4", "CP1", "CP2", "CP3", "CP4", "P1", "P2", "P3", "P4", "PO3", "PO4", "O1", "O2"}
MIDLINE_CHANS = {"Cz", "CPz", "Pz", "POz", "Oz"}
FRONTAL_TEMP_CHANS = {"Fp1", "Fp2", "Fpz", "AF7", "AF8", "F7", "F8", "FT7", "FT8", "T7", "T8", "TP7", "TP8"}
INTERHEMI_PAIRS = [("C3", "C4"), ("P3", "P4"), ("O1", "O2"), ("F3", "F4")]


def read_bdf(path):
    with open(path, "rb") as f:
        hdr = f.read(256)
        n_records = int(hdr[236:244].decode("ascii").strip())
        rec_dur = float(hdr[244:252].decode("ascii").strip())
        n_ch = int(hdr[252:256].decode("ascii").strip())

        def read_fields(width):
            raw = f.read(width * n_ch)
            return [raw[i * width:(i + 1) * width].decode("ascii", errors="ignore").strip() for i in range(n_ch)]

        labels = read_fields(16)
        _ = read_fields(80)
        units = read_fields(8)
        phys_min = np.array([float(x) for x in read_fields(8)], dtype=np.float64)
        phys_max = np.array([float(x) for x in read_fields(8)], dtype=np.float64)
        dig_min = np.array([float(x) for x in read_fields(8)], dtype=np.float64)
        dig_max = np.array([float(x) for x in read_fields(8)], dtype=np.float64)
        _ = read_fields(80)
        n_samp_rec = np.array([int(x) for x in read_fields(8)], dtype=np.int64)
        _ = read_fields(32)
        payload = np.frombuffer(f.read(), dtype=np.uint8)

    rec_samples = int(n_samp_rec.sum())
    rec_bytes = rec_samples * 3
    available = len(payload) // rec_bytes
    actual_records = available if n_records < 0 else min(n_records, available)  # -1 = unknown
    payload = payload[:actual_records * rec_bytes].reshape(actual_records, rec_bytes)

    b = payload.reshape(actual_records, rec_samples, 3).astype(np.int32)
    vals = b[:, :, 0] | (b[:, :, 1] << 8) | (b[:, :, 2] << 16)
    vals = np.where(vals >= (1 << 23), vals - (1 << 24), vals)

    scales = (phys_max - phys_min) / np.where(dig_max != dig_min, dig_max - dig_min, 1.0)
    offsets = phys_min - scales * dig_min

    ch_data = {}
    cursor = 0
    for i, lab in enumerate(labels):
        ns = int(n_samp_rec[i])
        arr = vals[:, cursor:cursor + ns].reshape(-1).astype(np.float64)
        if lab != "Status":
            arr = arr * scales[i] + offsets[i]
        ch_data[lab] = arr
        cursor += ns

    fs = float(n_samp_rec[0]) / rec_dur
    return {"fs": fs, "duration_s": actual_records * rec_dur, "labels": labels, "units": dict(zip(labels, units)), "data": ch_data}


def lempel_ziv_complexity(bin_seq):
    s = "".join("1" if x else "0" for x in bin_seq)
    n = len(s)
    if n < 16:
        return np.nan
    i, k, l = 0, 1, 1
    c = 1
    k_max = 1
    while True:
        if i + k >= n or l + k >= n:
            c += 1
            break
        if s[i + k - 1] == s[l + k - 1]:
            k += 1
            if l + k > n:
                c += 1
                break
        else:
            if k > k_max:
                k_max = k
            i += 1
            if i == l:
                c += 1
                l += k_max
                if l + 1 > n:
                    break
                i = 0
                k = 1
                k_max = 1
            else:
                k = 1
    return float(c * np.log2(n) / n)


def dfa_alpha(x, fs=32.0, min_s=1.0, max_s=16.0, n_scales=12):
    x = np.asarray(x, dtype=np.float64)
    y = np.cumsum(x - np.mean(x))
    n = len(y)
    s_min = max(16, int(min_s * fs))
    s_max = min(n // 4, int(max_s * fs))
    if s_max <= s_min * 2:
        return np.nan
    scales = np.unique(np.geomspace(s_min, s_max, n_scales).astype(int))
    flucts, valid = [], []
    for s in scales:
        n_seg = n // s
        if n_seg < 4:
            continue
        seg = y[:n_seg * s].reshape(n_seg, s)
        t = np.arange(s, dtype=np.float64)
        t_c = t - t.mean()
        seg_c = seg - seg.mean(axis=1, keepdims=True)
        slope = (seg_c @ t_c) / np.sum(t_c ** 2)
        rms = np.sqrt(np.mean((seg_c - slope[:, None] * t_c[None, :]) ** 2, axis=1))
        fv = np.sqrt(np.mean(rms ** 2))
        if fv > 0:
            flucts.append(fv)
            valid.append(s)
    if len(valid) < 4:
        return np.nan
    slope, _ = np.polyfit(np.log10(valid), np.log10(flucts), 1)
    return float(slope)


def fit_aperiodic_slope(freqs, psd, f_lo=2.0, f_hi=40.0, excl=(7.0, 14.0)):
    mask = (freqs >= f_lo) & (freqs <= f_hi)
    if excl is not None:
        mask &= ~((freqs >= excl[0]) & (freqs <= excl[1]))
    fx = np.log10(freqs[mask])
    py = np.log10(np.maximum(psd[mask], 1e-20))
    res = stats.theilslopes(py, fx)
    return float(-res.slope), float(res.intercept)


def analyze_physiology(bdf):
    fs = bdf["fs"]
    data = bdf["data"]
    out = {}

    # 1. Respiration belt ('Resp') with G10 rail guard & G12 spectral centroid
    if "Resp" in data:
        raw_r = data["Resp"]
        resp_std = float(np.std(raw_r))
        resp_valid = bool(resp_std > 400.0 and resp_std < 5e6)
        out["resp_valid"] = resp_valid
        if resp_valid:
            dec = max(1, int(round(fs / 16.0)))
            fs_r = fs / dec
            resp = signal.decimate(raw_r, dec, zero_phase=True)
            trim = int(15 * fs_r)
            if len(resp) > 3 * trim:
                resp = resp[trim:-trim]
            sos = signal.butter(3, [0.06, 0.65], btype="bandpass", fs=fs_r, output="sos")
            rf = signal.sosfiltfilt(sos, resp)
            f_r, p_r = signal.welch(rf, fs=fs_r, nperseg=min(len(rf), int(60 * fs_r)))
            m_r = (f_r >= 0.08) & (f_r <= 0.50)  # 4.8 - 30 breaths/min (excludes <0.06 Hz belt drift)
            dom_f = float(f_r[m_r][np.argmax(p_r[m_r])])
            p_norm = p_r[m_r] / np.maximum(np.sum(p_r[m_r]), 1e-12)
            centroid_f = float(np.sum(f_r[m_r] * p_norm))
            resp_ent = float(-np.sum(p_norm * np.log2(np.maximum(p_norm, 1e-12))) / np.log2(len(p_norm)))
            peaks, _ = signal.find_peaks(rf, distance=int(1.8 * fs_r), prominence=0.35 * np.std(rf))
            ibi = np.diff(peaks) / fs_r
            ibi = ibi[(ibi >= 1.8) & (ibi <= 18.0)]
            out["resp_dom_bpm"] = round(dom_f * 60.0, 2)
            out["resp_centroid_bpm"] = round(centroid_f * 60.0, 2)
            out["resp_peak_bpm"] = round(60.0 / float(np.median(ibi)), 2) if len(ibi) >= 5 else None
            out["resp_ibi_cv"] = round(float(np.std(ibi) / np.mean(ibi)), 4) if len(ibi) >= 5 else None
            out["resp_spectral_entropy"] = round(resp_ent, 4)
            out["_resp_sig"] = rf
            out["_resp_fs"] = fs_r
        else:
            out["resp_dom_bpm"] = None
            out["resp_centroid_bpm"] = None

    # 2. Plethysmograph ('Plet') with G10 sensor-rail guard
    if "Plet" in data:
        raw_p = data["Plet"]
        p_std = float(np.std(raw_p))
        dec = max(1, int(round(fs / 64.0)))
        fs_p = fs / dec
        plet = signal.decimate(raw_p, dec, zero_phase=True)
        trim = int(15 * fs_p)
        if len(plet) > 3 * trim:
            plet = plet[trim:-trim]
        sos = signal.butter(3, [0.65, 3.0], btype="bandpass", fs=fs_p, output="sos")
        pf = signal.sosfiltfilt(sos, plet)
        f_p, p_p = signal.welch(pf, fs=fs_p, nperseg=min(len(pf), int(30 * fs_p)))
        m_p = (f_p >= 0.70) & (f_p <= 2.10)
        hr_hz = float(f_p[m_p][np.argmax(p_p[m_p])])
        # Reject exact integer-Hz BioSemi clock rail artifacts (1.00 Hz / 2.00 Hz with tiny std)
        is_clock_rail = (p_std < 200.0) or (abs(hr_hz - round(hr_hz)) < 0.005 and p_std < 800.0)
        out["plet_valid"] = bool(not is_clock_rail)
        if not is_clock_rail:
            out["plet_hr_dom_bpm"] = round(hr_hz * 60.0, 2)
            pks, _ = signal.find_peaks(pf, distance=int(0.45 * fs_p), prominence=0.3 * np.std(pf))
            rr = np.diff(pks) / fs_p * 1000.0
            rr = rr[(rr >= 450.0) & (rr <= 1500.0)]
            if len(rr) >= 20:
                med = np.median(rr)
                rr_c = rr[np.abs(rr - med) < 0.25 * med]
                out["plet_rmssd_ms"] = round(float(np.sqrt(np.mean(np.diff(rr_c) ** 2))), 2) if len(rr_c) >= 15 else None
                out["plet_hr_med_bpm"] = round(float(60000.0 / np.median(rr_c)), 2) if len(rr_c) >= 15 else None
        else:
            out["plet_hr_dom_bpm"] = None
            out["plet_rmssd_ms"] = None

    # 3. Skin Conductance ('GSR1')
    if "GSR1" in data:
        dec = max(1, int(round(fs / 16.0)))
        gsr = signal.decimate(data["GSR1"], dec, zero_phase=True)
        trim = int(15 * (fs / dec))
        if len(gsr) > 3 * trim:
            gsr = gsr[trim:-trim]
        med = float(np.median(gsr))
        iqr = float(np.percentile(gsr, 75) - np.percentile(gsr, 25))
        gsr_valid = bool(med > 100.0 and iqr > 5.0)
        out["gsr_valid"] = gsr_valid
        out["gsr_median"] = round(med, 2) if gsr_valid else None
        out["gsr_iqr"] = round(iqr, 2) if gsr_valid else None
    return out


def analyze_eeg_file(path):
    bdf = read_bdf(path)
    fs_raw = bdf["fs"]
    eeg_labels = [l for l in bdf["labels"][:64] if l in bdf["data"]]
    lab_to_idx = {l: i for i, l in enumerate(eeg_labels)}
    phys = analyze_physiology(bdf)

    dec = max(1, int(round(fs_raw / 256.0)))
    fs = fs_raw / dec
    X = np.vstack([signal.resample_poly(bdf["data"][l], 1, dec) for l in eeg_labels])
    trim = int(15 * fs)
    if X.shape[1] > 3 * trim:
        X = X[:, trim:-trim]

    sos_hp = signal.butter(4, 0.5, btype="highpass", fs=fs, output="sos")
    X = signal.sosfiltfilt(sos_hp, X, axis=1)
    for f0 in (50.0, 100.0):
        b_n, a_n = signal.iirnotch(f0, Q=30.0, fs=fs)
        X = signal.filtfilt(b_n, a_n, X, axis=1)

    ch_iqr = np.percentile(X, 75, axis=1) - np.percentile(X, 25, axis=1)
    med_iqr = np.median(ch_iqr)
    good_ch = (ch_iqr > 0.05 * med_iqr) & (ch_iqr < 5.0 * med_iqr)
    n_bad_ch = int((~good_ch).sum())

    X_car = X - np.mean(X[good_ch], axis=0, keepdims=True)

    ep_len = int(4 * fs)
    n_ep = X_car.shape[1] // ep_len
    ep_mat = X_car[:, :n_ep * ep_len].reshape(len(eeg_labels), n_ep, ep_len)
    ep_ptp = np.median(np.ptp(ep_mat[good_ch], axis=2), axis=0)
    med_ptp = np.median(ep_ptp)
    mad_ptp = np.median(np.abs(ep_ptp - med_ptp)) + 1e-9
    good_ep = (ep_ptp < max(250.0, med_ptp + 5.0 * 1.4826 * mad_ptp)) & (ep_ptp > 1.0)
    if good_ep.sum() < 15:
        good_ep = ep_ptp <= np.percentile(ep_ptp, 70)

    clean_eps = ep_mat[:, good_ep, :]
    win = signal.windows.hann(ep_len)
    win_norm = np.sum(win ** 2) * fs
    fft_vals = np.fft.rfft(clean_eps * win[None, None, :], axis=2)
    psd_ep = (np.abs(fft_vals) ** 2) / win_norm
    psd_ep[:, :, 1:-1] *= 2.0
    psd = np.median(psd_ep, axis=1)
    freqs = np.fft.rfftfreq(ep_len, d=1.0 / fs)

    cpo_idx = [i for i, l in enumerate(eeg_labels) if l in CLEAN_CPO_CHANS and good_ch[i]]
    mid_idx = [i for i, l in enumerate(eeg_labels) if l in MIDLINE_CHANS and good_ch[i]]
    ft_idx = [i for i, l in enumerate(eeg_labels) if l in FRONTAL_TEMP_CHANS and good_ch[i]]
    if not mid_idx:
        mid_idx = cpo_idx
    if not ft_idx:
        ft_idx = cpo_idx

    def band_log(idxs, f1, f2):
        m = (freqs >= f1) & (freqs <= f2)
        return float(np.log10(np.maximum(np.mean(psd[idxs][:, m]), 1e-20)))

    psd_cpo = np.median(psd[cpo_idx], axis=0)
    psd_mid = np.median(psd[mid_idx], axis=0)
    psd_ft = np.median(psd[ft_idx], axis=0)

    beta_cpo, off_cpo = fit_aperiodic_slope(freqs, psd_cpo, 2.0, 40.0, excl=(7.0, 14.0))
    beta_ei_cpo, _ = fit_aperiodic_slope(freqs, psd_cpo, 15.0, 40.0, excl=None)
    beta_mid, _ = fit_aperiodic_slope(freqs, psd_mid, 2.0, 40.0, excl=(7.0, 14.0))
    beta_ft, _ = fit_aperiodic_slope(freqs, psd_ft, 2.0, 40.0, excl=(7.0, 14.0))

    m_se = (freqs >= 1.0) & (freqs <= 45.0)
    p_n = psd_cpo[m_se] / np.sum(psd_cpo[m_se])
    spec_ent_cpo = float(-np.sum(p_n * np.log2(np.maximum(p_n, 1e-20))) / np.log2(len(p_n)))

    m_al = (freqs >= 7.0) & (freqs <= 14.0)
    osc_al = np.log10(np.maximum(psd_cpo[m_al], 1e-20)) - (off_cpo - beta_cpo * np.log10(freqs[m_al]))
    iaf_hz = float(freqs[m_al][np.argmax(osc_al)])
    osc_alpha_peak = float(np.max(osc_al))

    # Alpha-envelope DFA & Theta-envelope DFA on core CPO channels
    sos_alpha = signal.butter(4, [8.0, 13.0], btype="bandpass", fs=fs, output="sos")
    sos_theta = signal.butter(4, [4.0, 8.0], btype="bandpass", fs=fs, output="sos")
    core_cpo = [i for i, l in enumerate(eeg_labels) if l in {"Cz", "CPz", "Pz", "POz", "Oz", "C3", "C4", "P3", "P4"} and good_ch[i]]
    if not core_cpo:
        core_cpo = cpo_idx[:6]
    dfa_a_vals, dfa_t_vals = [], []
    alpha_envs_16 = []
    for ci in core_cpo:
        ea = np.abs(signal.hilbert(signal.sosfiltfilt(sos_alpha, X_car[ci])))
        et = np.abs(signal.hilbert(signal.sosfiltfilt(sos_theta, X_car[ci])))
        dfa_a_vals.append(dfa_alpha(signal.resample_poly(ea, 1, int(round(fs / 32.0))), fs=32.0))
        dfa_t_vals.append(dfa_alpha(signal.resample_poly(et, 1, int(round(fs / 32.0))), fs=32.0))
        alpha_envs_16.append(signal.resample_poly(ea, 1, int(round(fs / 16.0))))

    # LZC broadband 1-45 Hz (and 1-30 Hz muscle-free LZC!) on clean CPO epochs
    sos_bb = signal.butter(4, [1.0, 45.0], btype="bandpass", fs=fs, output="sos")
    sos_clean30 = signal.butter(4, [1.0, 30.0], btype="bandpass", fs=fs, output="sos")
    X_bb = signal.sosfiltfilt(sos_bb, X_car[core_cpo], axis=1)
    X_30 = signal.sosfiltfilt(sos_clean30, X_car[core_cpo], axis=1)
    ep_bb = X_bb[:, :n_ep * ep_len].reshape(len(core_cpo), n_ep, ep_len)[:, good_ep, :]
    ep_30 = X_30[:, :n_ep * ep_len].reshape(len(core_cpo), n_ep, ep_len)[:, good_ep, :]
    ep_picks = np.linspace(0, ep_bb.shape[1] - 1, min(20, ep_bb.shape[1]), dtype=int)
    lzc45, lzc30 = [], []
    for ch_i in range(len(core_cpo)):
        for ep_i in ep_picks:
            s45 = ep_bb[ch_i, ep_i, ::2]
            s30 = ep_30[ch_i, ep_i, ::2]
            lzc45.append(lempel_ziv_complexity(s45 > np.median(s45)))
            lzc30.append(lempel_ziv_complexity(s30 > np.median(s30)))

    # Inter-hemispheric coherence (Alpha 8-13 Hz & Theta 4-8 Hz) across C3-C4, P3-P4, O1-O2, F3-F4
    ih_alpha, ih_theta = [], []
    for c1, c2 in INTERHEMI_PAIRS:
        if c1 in lab_to_idx and c2 in lab_to_idx:
            i1, i2 = lab_to_idx[c1], lab_to_idx[c2]
            if good_ch[i1] and good_ch[i2]:
                fc, Cxy = signal.coherence(X_car[i1], X_car[i2], fs=fs, nperseg=ep_len)
                ih_alpha.append(float(np.mean(Cxy[(fc >= 8.0) & (fc <= 13.0)])))
                ih_theta.append(float(np.mean(Cxy[(fc >= 4.0) & (fc <= 8.0)])))

    # Resp-to-EEG Alpha-Envelope Coherence
    resp_alpha_coh = None
    if "_resp_sig" in phys:
        rf = phys.pop("_resp_sig")
        fs_r = phys.pop("_resp_fs")
        cpo_a_16 = np.mean(alpha_envs_16, axis=0)
        L = min(len(rf), len(cpo_a_16))
        r_al = rf[(len(rf) - L) // 2:(len(rf) - L) // 2 + L]
        a_al = cpo_a_16[(len(cpo_a_16) - L) // 2:(len(cpo_a_16) - L) // 2 + L]
        fc, Cxy = signal.coherence(r_al, a_al, fs=fs_r, nperseg=min(L, int(60 * fs_r)))
        f_dom = phys["resp_dom_bpm"] / 60.0
        m_c = (fc >= max(0.06, f_dom - 0.05)) & (fc <= f_dom + 0.05)
        if np.any(m_c):
            resp_alpha_coh = round(float(np.max(Cxy[m_c])), 4)

    res = {
        "duration_s": round(bdf["duration_s"], 1),
        "n_bad_channels": n_bad_ch,
        "n_clean_epochs": int(good_ep.sum()),
        "n_total_epochs": int(n_ep),
        "aperiodic_beta_cpo": round(beta_cpo, 4),
        "aperiodic_beta_ei_15_40_cpo": round(beta_ei_cpo, 4),
        "aperiodic_beta_midline": round(beta_mid, 4),
        "aperiodic_beta_ft": round(beta_ft, 4),
        "dfa_alpha_cpo": round(float(np.nanmedian(dfa_a_vals)), 4),
        "dfa_theta_cpo": round(float(np.nanmedian(dfa_t_vals)), 4),
        "lzc_1_45_cpo": round(float(np.nanmedian(lzc45)), 4),
        "lzc_1_30_cpo": round(float(np.nanmedian(lzc30)), 4),
        "spectral_entropy_cpo": round(spec_ent_cpo, 4),
        "iaf_hz_cpo": round(iaf_hz, 2),
        "osc_alpha_peak_cpo": round(osc_alpha_peak, 4),
        "interhemi_coh_alpha": round(float(np.mean(ih_alpha)), 4) if ih_alpha else None,
        "interhemi_coh_theta": round(float(np.mean(ih_theta)), 4) if ih_theta else None,
        "log_delta_cpo": round(band_log(cpo_idx, 1.0, 4.0), 4),
        "log_theta_cpo": round(band_log(cpo_idx, 4.0, 8.0), 4),
        "log_alpha_cpo": round(band_log(cpo_idx, 8.0, 13.0), 4),
        "log_beta_cpo": round(band_log(cpo_idx, 13.0, 30.0), 4),
        "log_gamma_cpo": round(band_log(cpo_idx, 30.0, 45.0), 4),
        "log_gamma_midline": round(band_log(mid_idx, 30.0, 45.0), 4),
        "log_gamma_ft": round(band_log(ft_idx, 30.0, 45.0), 4),
        "log_emg_60_90_cpo": round(band_log(cpo_idx, 60.0, 90.0), 4),
        "log_emg_60_90_midline": round(band_log(mid_idx, 60.0, 90.0), 4),
        "log_emg_60_90_ft": round(band_log(ft_idx, 60.0, 90.0), 4),
        "resp_alpha_coherence": resp_alpha_coh,
    }
    res.update(phys)
    return res
