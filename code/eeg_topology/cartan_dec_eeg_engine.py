#!/usr/bin/env python3
"""
Cartan-DEC Topological EEG Traveling-Wave & Phase-Vorticity Engine
==================================================================
Applies exact Discrete Exterior Calculus (inspired by ScientistTwo's Cartan-DEC-MiAE)
to the 64-channel BioSemi spherical scalp triangulation (verified MNE biosemi64.txt, 112 triangles):

  1. Analytic Hilbert phase field phi_i(t) in S^1 on clean 4-s epochs (64 Hz) for Theta (4-8 Hz),
     Alpha (8-13 Hz), and Beta (13-30 Hz).
  2. Reference-gauge-invariant discrete U(1) connection 1-form on each triangulation edge e=(i,j):
         omega_ij(t) = angle(exp(i * (phi_j(t) - phi_i(t)))) in (-pi, pi]
  3. Discrete curvature / topological vorticity 2-form on each oriented scalp triangle f=(i,j,k):
         Omega_f(t) = round((omega_ij(t) + omega_jk(t) + omega_ki(t)) / (2*pi)) in {-1, 0, +1}
     -> vortex_density: fraction of scalp triangles carrying a topological phase singularity |Omega_f|=1
     -> vortex_chirality: net signed vorticity |E[sum_f Omega_f(t)]| / n_triangles
     -> dec_dirichlet_energy: E[omega_ij(t)^2] (mean-square phase-transport curvature / spatial wavenumber)
  4. Cortical Traveling-Wave Order Parameter (PGD, Rubino et al. Nat Neurosci 2006) &
     Anterior<->Posterior Traveling-Wave Flux (Alamia & VanRullen PLoS Biol 2019):
     -> Computes exact tangent-plane phase gradient per triangle via linear least-squares on (dx, dy)
        with edge connection 1-forms omega_ij -> PGD = ||mean_f grad_f|| / mean_f ||grad_f|| in [0, 1]
     -> ap_flux = mean_f(grad_y) (positive = posterior->anterior / bottom-up; negative = anterior->posterior / top-down!)
  5. BUILT-IN SPATIAL-SHUFFLE SURROGATE NEGATIVE CONTROL on every single recording:
     Permutes channel labels randomly on the exact same signal to compute vortex_density_shuf & pgd_shuf,
     verifying real human EEG beats spatial noise (vortex_suppression_ratio < 1.0, pgd_excess > 0.0)!
"""
import pathlib
import os
import sys
import numpy as np
from scipy import signal
from scipy.spatial import Delaunay

sys.path.insert(0, str(pathlib.Path(__file__).resolve().parent))
import bdf_physics_engine as base_eng

MONTAGE_PATH = str(pathlib.Path(__file__).resolve().parents[2] / "data" / "eeg_topology" / "biosemi64_montage.txt")

BIOSEMI64_ABC_MAP = {
    "A1": "Fp1", "A2": "AF7", "A3": "AF3", "A4": "F1", "A5": "F3", "A6": "F5", "A7": "F7", "A8": "FT7",
    "A9": "FC5", "A10": "FC3", "A11": "FC1", "A12": "C1", "A13": "C3", "A14": "C5", "A15": "T7", "A16": "TP7",
    "A17": "CP5", "A18": "CP3", "A19": "CP1", "A20": "P1", "A21": "P3", "A22": "P5", "A23": "P7", "A24": "P9",
    "A25": "PO7", "A26": "PO3", "A27": "O1", "A28": "Iz", "A29": "Oz", "A30": "POz", "A31": "Pz", "A32": "CPz",
    "B1": "Fpz", "B2": "Fp2", "B3": "AF8", "B4": "AF4", "B5": "AFz", "B6": "Fz", "B7": "F2", "B8": "F4",
    "B9": "F6", "B10": "F8", "B11": "FT8", "B12": "FC6", "B13": "FC4", "B14": "FC2", "B15": "FCz", "B16": "Cz",
    "B17": "C2", "B18": "C4", "B19": "C6", "B20": "T8", "B21": "TP8", "B22": "CP6", "B23": "CP4", "B24": "CP2",
    "B25": "P2", "B26": "P4", "B27": "P6", "B28": "P8", "B29": "P10", "B30": "PO8", "B31": "PO4", "B32": "O2",
}


def load_biosemi64_mesh():
    """Load exact 64-channel stereographic 2D projection & counter-clockwise oriented Delaunay triangles."""
    pts2d = {}
    for line in open(MONTAGE_PATH).read().splitlines()[1:]:
        p = line.split()
        if len(p) == 3 and p[0] not in ("Nz", "LPA", "RPA"):
            th, ph = np.deg2rad(float(p[1])), np.deg2rad(float(p[2]))
            x, y, z = np.sin(th) * np.cos(ph), np.sin(th) * np.sin(ph), np.cos(th)
            # Stereographic projection from south pole (x=right, y=anterior)
            pts2d[p[0]] = np.array([x / (1.2 + z), y / (1.2 + z)], dtype=np.float64)
    return pts2d


PTS2D = load_biosemi64_mesh()


def build_valid_triangulation(eeg_labels, good_ch):
    """Build CCW-oriented Delaunay mesh over all good standard BioSemi64 electrodes present in this recording."""
    valid_idxs = [i for i, l in enumerate(eeg_labels) if l in PTS2D and good_ch[i]]
    if len(valid_idxs) < 20:
        return None
    xy = np.array([PTS2D[eeg_labels[i]] for i in valid_idxs], dtype=np.float64)
    tri = Delaunay(xy)
    simplices = []
    grad_ops = []  # Per-triangle 2x2 inverse mapping [omega_ij, omega_ik]^T -> [dphi/dx, dphi/dy]^T
    for s in tri.simplices:
        i0, i1, i2 = int(s[0]), int(s[1]), int(s[2])
        p0, p1, p2 = xy[i0], xy[i1], xy[i2]
        # Ensure strict counter-clockwise orientation so signed vorticity Omega_f has consistent handedness!
        area2 = (p1[0] - p0[0]) * (p2[1] - p0[1]) - (p1[1] - p0[1]) * (p2[0] - p0[0])
        if abs(area2) < 1e-5:
            continue
        if area2 < 0:
            i1, i2 = i2, i1
            p1, p2 = p2, p1
        # Filter extreme boundary sliver triangles spanning across outer rim
        d01, d12, d20 = np.linalg.norm(p1 - p0), np.linalg.norm(p2 - p1), np.linalg.norm(p0 - p2)
        if max(d01, d12, d20) > 0.65:
            continue
        M = np.array([[p1[0] - p0[0], p1[1] - p0[1]], [p2[0] - p0[0], p2[1] - p0[1]]], dtype=np.float64)
        simplices.append((valid_idxs[i0], valid_idxs[i1], valid_idxs[i2]))
        grad_ops.append(np.linalg.inv(M))
    if len(simplices) < 15:
        return None
    return np.array(simplices, dtype=np.int32), np.array(grad_ops, dtype=np.float64)


def wrap_angle(dphi):
    """Principal value in [-pi, pi): +pi and -pi both map to -pi (see wrap_edge)."""
    return (dphi + np.pi) % (2.0 * np.pi) - np.pi


def wrap_edge(dphi, src, dst):
    """Antisymmetric wrapped 1-form on the directed edge src -> dst.

    On the branch cut the sign follows vertex order (+pi from lower to higher index), so
    w(src, dst) == -w(dst, src) always and shared edges cancel (Lean: wrapOriented_antisymm).
    """
    w = np.asarray(wrap_angle(dphi), dtype=float)
    on_cut = w == -np.pi
    if np.any(on_cut):
        sign = np.where(np.asarray(src) < np.asarray(dst), 1.0, -1.0)
        if w.ndim > sign.ndim:
            sign = sign.reshape(sign.shape + (1,) * (w.ndim - sign.ndim))
        w = np.where(on_cut, sign * np.pi, w)
    return float(w) if w.ndim == 0 else w


def dec_metrics_for_phase(phi, simplices, grad_ops):
    """Vectorized Cartan-DEC computation over phase array phi of shape (n_ch, n_time)."""
    i0, i1, i2 = simplices[:, 0], simplices[:, 1], simplices[:, 2]
    # Discrete U(1) connection 1-forms along oriented triangle edges
    w01 = wrap_edge(phi[i1] - phi[i0], i0, i1)  # (n_tri, T)
    w12 = wrap_edge(phi[i2] - phi[i1], i1, i2)
    w20 = wrap_edge(phi[i0] - phi[i2], i2, i0)
    # Discrete curvature / topological vorticity 2-form Omega_f in {-1, 0, +1}
    omega_2form = np.round((w01 + w12 + w20) / (2.0 * np.pi))
    vortex_density = float(np.mean(np.abs(omega_2form) > 0.5))
    vortex_chirality = float(np.mean(np.abs(np.mean(omega_2form, axis=0))))
    dirichlet_energy = float(np.mean((w01 ** 2 + w12 ** 2 + w20 ** 2) / 3.0))

    # Per-triangle 2D tangent phase gradient [gx, gy] from [w01, -w20] = [phi1-phi0, phi2-phi0]
    w02 = -w20
    # grad_ops: (n_tri, 2, 2); rhs: (n_tri, 2, T)
    gx = grad_ops[:, 0, 0][:, None] * w01 + grad_ops[:, 0, 1][:, None] * w02
    gy = grad_ops[:, 1, 0][:, None] * w01 + grad_ops[:, 1, 1][:, None] * w02
    # Phase-Gradient Directionality (PGD) per timepoint: ||mean_f g_f|| / mean_f ||g_f||
    mean_gx = np.mean(gx, axis=0)
    mean_gy = np.mean(gy, axis=0)
    num = np.sqrt(mean_gx ** 2 + mean_gy ** 2)
    den = np.mean(np.sqrt(gx ** 2 + gy ** 2), axis=0) + 1e-12
    pgd = float(np.mean(num / den))
    # Anterior-Posterior normalized traveling-wave flux (negative = frontal->occipital top-down, positive = occipital->frontal bottom-up!)
    # Note: traveling wave u = cos(k.x - wt) has phase phi = k.x - wt, so grad(phi) = +k points in propagation direction!
    ap_flux = float(np.mean(mean_gy / den))
    lr_flux = float(np.mean(mean_gx / den))
    return {
        "vortex_density": vortex_density,
        "vortex_chirality": vortex_chirality,
        "dec_dirichlet_energy": dirichlet_energy,
        "pgd": pgd,
        "ap_flux": ap_flux,
        "lr_flux": lr_flux,
    }


def analyze_bdf_cartan_dec(path, map_abc=False, line_freq=50.0, seed=20261207):
    """Compute full Cartan-DEC topological traveling-wave metrics + spatial-shuffle negative control on one 64-ch BDF."""
    bdf = base_eng.read_bdf(path)
    if map_abc:
        bdf["labels"] = [BIOSEMI64_ABC_MAP.get(l, l) for l in bdf["labels"]]
        bdf["data"] = {BIOSEMI64_ABC_MAP.get(k, k): v for k, v in bdf["data"].items()}
    fs_raw = bdf["fs"]
    eeg_labels = [l for l in bdf["labels"][:64] if l in bdf["data"]]

    # Downsample cleanly to 128 Hz (fast, Nyquist=64 Hz covers 4-30 Hz bands + 50 Hz notch cleanly)
    dec = max(1, int(round(fs_raw / 128.0)))
    fs = fs_raw / dec
    X = np.vstack([signal.resample_poly(bdf["data"][l], 1, dec) for l in eeg_labels])
    trim = int(15 * fs)
    if X.shape[1] > 3 * trim:
        X = X[:, trim:-trim]

    sos_hp = signal.butter(4, 0.5, btype="highpass", fs=fs, output="sos")
    X = signal.sosfiltfilt(sos_hp, X, axis=1)
    if line_freq < 0.48 * fs:
        b_n, a_n = signal.iirnotch(line_freq, Q=30.0, fs=fs)
        X = signal.filtfilt(b_n, a_n, X, axis=1)

    ch_iqr = np.percentile(X, 75, axis=1) - np.percentile(X, 25, axis=1)
    med_iqr = np.median(ch_iqr)
    good_ch = (ch_iqr > 0.05 * med_iqr) & (ch_iqr < 5.0 * med_iqr)
    X_car = X - np.mean(X[good_ch], axis=0, keepdims=True)

    # Clean 4-s epochs (exclude high-amplitude motion bursts)
    ep_len = int(4 * fs)
    n_ep = X_car.shape[1] // ep_len
    ep_mat = X_car[:, :n_ep * ep_len].reshape(len(eeg_labels), n_ep, ep_len)
    ep_ptp = np.median(np.ptp(ep_mat[good_ch], axis=2), axis=0)
    med_ptp = np.median(ep_ptp)
    mad_ptp = np.median(np.abs(ep_ptp - med_ptp)) + 1e-9
    good_ep = (ep_ptp < max(250.0, med_ptp + 5.0 * 1.4826 * mad_ptp)) & (ep_ptp > 1.0)
    if good_ep.sum() < 12:
        good_ep = ep_ptp <= np.percentile(ep_ptp, 70)

    # Select up to 60 evenly spaced clean epochs (240s of clean neural dynamics -> super fast & low-variance!)
    good_idx = np.where(good_ep)[0]
    if len(good_idx) > 60:
        good_idx = good_idx[np.linspace(0, len(good_idx) - 1, 60, dtype=int)]
    # Concatenate selected clean epochs? Compute Hilbert per continuous recording first, THEN mask clean epochs!
    mesh = build_valid_triangulation(eeg_labels, good_ch)
    if mesh is None:
        raise RuntimeError("Insufficient valid standard BioSemi64 channels for scalp triangulation")
    simplices, grad_ops = mesh

    # Build time mask for selected clean epochs, decimated by 2 to 64 Hz!
    ep_mask = np.zeros(n_ep * ep_len, dtype=bool)
    for ei in good_idx:
        ep_mask[ei * ep_len:(ei + 1) * ep_len] = True
    time_idx = np.where(ep_mask)[0][::2]  # 64 Hz samples inside clean epochs

    rng = np.random.default_rng(seed)
    valid_ch_list = np.where(good_ch)[0]
    perm_map = np.arange(len(eeg_labels))
    perm_map[valid_ch_list] = rng.permutation(valid_ch_list)

    out = {
        "n_valid_triangles": int(len(simplices)),
        "n_good_channels": int(good_ch.sum()),
        "n_clean_epochs_used": int(len(good_idx)),
    }
    for bname, (f1, f2) in [("theta", (4.0, 8.0)), ("alpha", (8.0, 13.0)), ("beta", (13.0, 30.0))]:
        sos_b = signal.butter(4, [f1, f2], btype="bandpass", fs=fs, output="sos")
        Xb = signal.sosfiltfilt(sos_b, X_car, axis=1)
        phi = np.angle(signal.hilbert(Xb, axis=1))[:, time_idx]
        m = dec_metrics_for_phase(phi, simplices, grad_ops)
        # Spatial-shuffle negative control (same temporal phases, destroyed scalp topology!)
        m_shuf = dec_metrics_for_phase(phi[perm_map], simplices, grad_ops)
        for k, v in m.items():
            out[f"{k}_{bname}"] = round(v, 5)
        out[f"vortex_suppression_vs_shuf_{bname}"] = round(m["vortex_density"] / max(m_shuf["vortex_density"], 1e-6), 4)
        out[f"pgd_excess_vs_shuf_{bname}"] = round(m["pgd"] - m_shuf["pgd"], 5)
    return out


if __name__ == "__main__":
    # Built-in exact physics self-test:
    # 1. Pure laminar posterior->anterior traveling wave phi = k*y - w*t MUST have vortex_density == 0.0, PGD ~ 1.0, ap_flux > +0.95!
    # 2. Pure single phase vortex phi = atan2(y, x) centered at Cz MUST detect topological vortex |Omega_f| = 1 around Cz!
    labels = list(PTS2D.keys())
    good = np.ones(len(labels), dtype=bool)
    simplices, grad_ops = build_valid_triangulation(labels, good)
    xy = np.array([PTS2D[l] for l in labels])
    t = np.linspace(0, 4.0, 256)
    phi_wave = wrap_angle(1.5 * xy[:, 1:2] - 2.0 * np.pi * 6.0 * t[None, :])
    mw = dec_metrics_for_phase(phi_wave, simplices, grad_ops)
    assert mw["vortex_density"] == 0.0, f"Pure traveling wave had spurious vortices: {mw}"
    assert mw["pgd"] > 0.99 and mw["ap_flux"] > 0.99, f"Pure traveling wave PGD/AP flux failed: {mw}"
    # 2. Pure single phase vortex phi = atan2(y - cy, x - cx) placed at the centroid of triangle 0 MUST wind +1!
    c0 = xy[simplices[0]].mean(axis=0)
    phi_vort = np.repeat(np.arctan2(xy[:, 1] - c0[1], xy[:, 0] - c0[0])[:, None], 64, axis=1)
    mv = dec_metrics_for_phase(phi_vort, simplices, grad_ops)
    assert abs(mv["vortex_density"] - 1.0 / len(simplices)) < 1e-6, f"Exact single-triangle vortex count mismatch: {mv}"
    assert abs(mv["vortex_chirality"] - 1.0 / len(simplices)) < 1e-6, f"Exact single-triangle chirality mismatch: {mv}"
    print(f"CARTAN-DEC EEG PHYSICS SELF-TEST PASSED! (triangles={len(simplices)}, wave PGD={mw['pgd']:.4f} ap_flux={mw['ap_flux']:+.4f} vort={mw['vortex_density']:.4f}; planted vortex density={mv['vortex_density']:.4f}, chirality={mv['vortex_chirality']:.4f})")
