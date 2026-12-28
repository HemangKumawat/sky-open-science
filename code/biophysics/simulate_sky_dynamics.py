#!/usr/bin/env python3
"""
First-Principles Coupled Biophysical ODE/SDE Simulation of Sudarshan Kriya Yoga (SKY)
=====================================================================================
Compares 6 respiratory-autonomic protocols over a 70-minute session (5m baseline + 45m practice + 20m supine rest):
  1. Spontaneous Rest (0.25 Hz, 15 bpm, Vt=0.50 L)
  2. Uniform 0.1 Hz Slow Resonant Breathing (6 bpm, Vt=1.05 L)
  3. Pure Hyperventilation + Breath Holds (Wim Hof style: 3 rounds x 30 deep fast breaths @0.55 Hz + 60s retention)
  4. Full Sudarshan Kriya Yoga (SKY):
       - 3-Stage Ujjayi (12 min, 0.055 Hz slow deep + gentle holds)
       - Bhastrika (3 rounds x 20 bellows @1.3 Hz, 45s rest between)
       - Om Chanting (3x long 20s exhales @0.045 Hz)
       - Cyclical Kriya (15 min multi-rate sweeps: Slow 0.12 Hz -> Med 0.45 Hz -> Fast 1.0 Hz x 4 cycles)
       - 20 min Spontaneous Supine Rest (post-practice carryover window!)
  5. Ablation A: SKY WITHOUT Bhastrika (tests causal role of controlled hypocapnic pulse)
  6. Ablation B: SKY WITHOUT Multi-Rate Cyclical Kriya (uniform 0.12 Hz instead — tests frequency-sweep bifurcation)

Four Coupled Published Physiological Subsystems:
  S1. Pulmonary CO2 Gas Exchange & Cerebrovascular Flow (Khoo 2000 / Ursino & Magosso 2000; Vd=0.15L, Vco2=0.25 L/min, tau=35s)
  S2. Arterial Baroreflex-Vagal Autonomic Loop (0.1 Hz Mayer-wave resonance + tonic vagal rebound)
  S3. Cranial Windkessel CSF Glymphatic Pumping Impulse (Dreha-Kulaczewski et al. 2017 J Neurosci; fc=0.25 Hz cranial low-pass)
  S4. Coupled PreBotzinger -> Locus Coeruleus (Yackle et al. 2017 Science) -> Bistable Cortical Criticality Network
      (120 Monte Carlo stochastic trials per protocol testing escape from a locked ruminative attractor into near-critical
      resting dynamics during the 20-minute post-practice window, plus exact Bhastrika safety/efficacy phase diagram!).
"""
import argparse
import pathlib
import json
import os
import numpy as np
from scipy import signal, stats

OUT_DIR = str(pathlib.Path(__file__).resolve().parents[2] / "data" / "biophysics")
os.makedirs(OUT_DIR, exist_ok=True)

V_D = 0.15       # anatomical dead space (L)
V_CO2 = 0.25     # resting metabolic CO2 production (L/min)


def alveolar_equilibrium(f_r, vt, v_d=V_D, v_co2=V_CO2):
    """Equilibrium PaCO2 (mmHg), or None with no breathing or at/below dead space (Lean: eqPaCO2)."""
    if f_r <= 0.0 or vt <= v_d:
        return None
    return 863.0 * v_co2 / (f_r * 60.0 * (vt - v_d))


def protocol_schedule(t_s, name, bhastrika_breaths=20, fast_kriya_vt=0.255):
    """Returns instantaneous (resp_freq_Hz, tidal_vol_L, effort_amp, phase_label) at time t_s in [0, 4200]."""
    # 0..300s (5m): baseline; 300..3000s (45m): protocol; 3000..4200s (20m): spontaneous supine rest
    if t_s < 300.0:
        return 0.25, 0.50, 0.25, "baseline"
    if t_s >= 3000.0:
        return 0.22, 0.52, 0.22, "post_rest"

    tp = t_s - 300.0  # 0..2700s (45 min)
    if name == "normal_rest":
        return 0.25, 0.50, 0.25, "rest"
    if name == "slow_01hz":
        return 0.10, 1.05, 0.70, "slow_01hz"
    if name == "hypervent_hold":
        # 3 rounds of (55s fast deep hyperventilation @0.55Hz Vt=1.35L + 75s breath hold + recovery)
        cyc = tp % 300.0
        if cyc < 55.0:
            return 0.55, 1.35, 1.10, "hypervent"
        elif cyc < 130.0:
            return 0.008, 0.16, 0.05, "hold"
        else:
            return 0.20, 0.65, 0.35, "recovery"

    # SKY & Ablations:
    # 0..720s (12m): 3-Stage Ujjayi (slow deep resistive breathing ~0.06 Hz, Vt=1.15 L)
    # 720..960s (4m): Bhastrika (3 rounds x N breaths @1.30 Hz, Vt=0.72 L, separated by ~65s calm rest)
    # 960..1080s (2m): Om chanting (3x slow prolonged exhales ~0.045 Hz, Vt=1.20 L)
    # 1080..2700s (27m): Cyclical Kriya (4 cycles of Slow 0.12Hz -> Med 0.45Hz -> Fast 0.95Hz + silence pause)
    # Dead-space physics (V_D = 0.15 L): alveolar ventilation Va = 60 * f * (Vt - V_D).
    # Trained SKY fast cycle is SHALLOW (Vt ~ 0.255 L -> Va = 57 * 0.105 = 6.0 L/min, normocapnic!),
    # whereas an untrained deep fast breath (Vt = 0.58 L -> Va = 24.5 L/min) causes severe alkalosis!
    if tp < 720.0:
        return 0.06, 1.15, 0.85, "ujjayi"
    elif tp < 960.0:
        if name == "sky_no_bhastrika":
            return 0.10, 0.95, 0.55, "calm_sub"
        b_dur = bhastrika_breaths / 1.30
        r_t = (tp - 720.0) % 80.0
        if r_t < min(b_dur, 60.0):
            return 1.30, 0.72, 1.15, "bhastrika"
        else:
            return 0.18, 0.55, 0.25, "bhastrika_rest"
    elif tp < 1080.0:
        return 0.045, 1.20, 0.80, "om_chant"
    else:
        if name == "sky_no_multirate":
            return 0.12, 0.95, 0.60, "uniform_kriya"
        # 4 cycles across 1620s (~405s/cycle): 160s slow -> 100s medium -> 65s fast -> 80s settle
        c_t = (tp - 1080.0) % 405.0
        vt_fast = 0.58 if name == "sky_naive_deep_fast" else fast_kriya_vt
        vt_med = 0.72 if name == "sky_naive_deep_fast" else 0.36
        if c_t < 160.0:
            return 0.12, 0.95, 0.65, "kriya_slow"
        elif c_t < 260.0:
            return 0.45, vt_med, 0.70, "kriya_med"
        elif c_t < 325.0:
            return 0.95, vt_fast, 0.85, "kriya_fast"
        else:
            return 0.14, 0.65, 0.30, "kriya_settle"


def _simulate_physiology(name, bhastrika_breaths=20, fast_kriya_vt=0.255, dt=0.25):
    """Integrate the deterministic 70-min (4200s) coupled cardiopulmonary/autonomic ODEs."""
    T = 4200.0
    n_steps = int(T / dt)
    t_arr = np.arange(n_steps) * dt

    # Physiological constants (published human adult values)
    V_D = 0.15       # anatomical dead space (L)
    V_CO2 = 0.25     # resting metabolic CO2 production (L/min)
    tau_co2 = 35.0   # arterial-tissue CO2 equilibration time constant (s)
    fc_csf = 0.25    # cranial viscoelastic Windkessel low-pass cutoff (Hz; Dreha-Kulaczewski 2017)

    paco2 = np.empty(n_steps)
    cbf_rel = np.empty(n_steps)
    pth = np.empty(n_steps)
    csf_flow = np.empty(n_steps)
    rsa_hrv = np.empty(n_steps)
    vagal_tonic = np.empty(n_steps)
    lc_gain = np.empty(n_steps)
    resp_f_arr = np.empty(n_steps)

    # Initial steady-state physiological values (normocapnic PaCO2=40 mmHg, stressed baseline vagal=0.35)
    c_co2 = 40.0
    c_csf = 0.0
    c_vagal = 0.35
    c_lc = 0.72      # elevated stress/rumination baseline LC gain
    phase_r = 0.0
    baro_y = 0.0
    baro_v = 0.0
    w_mayer = 2.0 * np.pi * 0.10  # natural 0.1 Hz human baroreflex resonance
    zeta_mayer = 0.28             # underdamped human baroreflex damping ratio

    # Cranial CSF 1st-order Windkessel filter alpha
    alpha_csf = dt / (1.0 / (2.0 * np.pi * fc_csf) + dt)
    assert dt <= tau_co2, f"explicit Euler stability requires dt ({dt}) <= tau_co2 ({tau_co2})"

    prev_f = 0.25
    for i in range(n_steps):
        f_r, vt, eff, ph = protocol_schedule(t_arr[i], name, bhastrika_breaths, fast_kriya_vt)
        resp_f_arr[i] = f_r
        phase_r += 2.0 * np.pi * f_r * dt

        # S1: Alveolar ventilation (L/min) & fixed-tau arterial PaCO2 relaxation ODE
        va = max(0.30, (f_r * 60.0) * max(0.01, vt - V_D))  # L/min
        p_eq = np.clip(863.0 * V_CO2 / va, 14.0, 56.0)
        # During breath hold (va ~ 0.3), CO2 rises at metabolic rate ~3.5 mmHg/min
        if ph == "hold":
            c_co2 = min(55.0, c_co2 + (3.5 / 60.0) * dt)
        else:
            c_co2 += ((p_eq - c_co2) / tau_co2) * dt
        paco2[i] = c_co2

        # Cerebrovascular flow reactivity (sigmoidal around 40 mmHg)
        cbf_rel[i] = 0.50 + 1.0 / (1.0 + np.exp(-0.11 * (c_co2 - 40.0)))

        # S3: Intrathoracic pressure swing (cmH2O) & Windkessel-filtered CSF glymphatic flow
        p_th_inst = -eff * (vt / 0.50) * np.sin(phase_r) * 4.5
        pth[i] = p_th_inst
        c_csf += alpha_csf * (p_th_inst - c_csf)
        csf_flow[i] = c_csf

        # S2: Baroreflex 0.1 Hz Mayer resonance oscillator driven by intrathoracic pressure!
        baro_a = -2.0 * zeta_mayer * w_mayer * baro_v - (w_mayer ** 2) * baro_y + 0.35 * (w_mayer ** 2) * p_th_inst
        baro_v += baro_a * dt
        baro_y += baro_v * dt
        rsa_hrv[i] = abs(baro_y)

        # Tonic vagal adaptation: slow deep low-frequency baroreceptor loading + hormetic parasympathetic rebound
        baro_load = np.clip(abs(baro_y) * (1.0 if f_r <= 0.15 else 0.15), 0.0, 1.5)
        symp_drive = max(0.0, (f_r - 0.55) * 0.45) + max(0.0, (29.0 - c_co2) * 0.08)
        vagal_target = np.clip(0.35 + 0.44 * np.tanh(baro_load) - 0.28 * np.tanh(symp_drive), 0.15, 0.90)
        if ph in ("bhastrika_rest", "om_chant", "kriya_settle", "post_rest") and c_co2 >= 26.0:
            vagal_target = min(0.92, vagal_target + 0.16 * max(0.0, 0.72 - c_lc))
        c_vagal += ((vagal_target - c_vagal) / 420.0) * dt
        vagal_tonic[i] = c_vagal

        # S4: PreBotzinger -> Locus Coeruleus (LC) noradrenergic gain (Yackle et al. 2017 Science)
        freq_jump = abs(f_r - prev_f) / dt
        prev_f = f_r
        lc_phasic = 0.28 * np.tanh(max(0.0, (f_r - 0.35) * 1.6)) + 0.18 * np.tanh(freq_jump * 0.25)
        lc_chemo = 0.20 * np.tanh(max(0.0, (c_co2 - 43.0) * 0.25))  # hypercapnic CO2 alarm
        lc_target = np.clip(0.75 - 0.55 * (c_vagal - 0.35) + lc_phasic + lc_chemo, 0.20, 1.15)
        c_lc += ((lc_target - c_lc) / 45.0) * dt
        lc_gain[i] = c_lc

    return {
        "t_arr": t_arr,
        "paco2": paco2,
        "cbf_rel": cbf_rel,
        "pth": pth,
        "csf_flow": csf_flow,
        "rsa_hrv": rsa_hrv,
        "vagal_tonic": vagal_tonic,
        "lc_gain": lc_gain,
        "resp_f_arr": resp_f_arr,
    }


def _run_cortical_sde(
    lc_s,
    vag_s,
    co2_s,
    f_s,
    *,
    a_base=0.75,
    n_mc=200,
    seed=20261207,
    anneal_sweep=0.30,
    anneal_lc=0.15,
    noise_sweep=0.16,
    noise_lc=0.12,
    x_clip=2.2,
    x0=None,
):
    """Integrate the 1 Hz double-well cortical rumination Langevin SDE across n_mc trajectories."""
    rng = np.random.default_rng(seed)
    dt_s = 1.0
    n_s = len(f_s)
    df_s = np.abs(np.diff(f_s, prepend=f_s[0]))
    sweep_drive = np.zeros(n_s)
    for k in range(1, n_s):
        sweep_drive[k] = sweep_drive[k - 1] * np.exp(-dt_s / 45.0) + min(0.8, df_s[k])

    init_x = -0.85 if x0 is None else float(x0)
    x = np.full(n_mc, init_x, dtype=np.float64)
    x_post_hist = np.empty((n_mc, int(1200 / dt_s)), dtype=np.float64)
    post_start = int(3000 / dt_s)
    tau_x = 18.0

    for k in range(n_s):
        hypocap_stress = max(0.0, (25.0 - co2_s[k]) * 0.08)
        h = 0.70 * (vag_s[k] - 0.42) - 0.12 * max(0.0, lc_s[k] - 0.78) - hypocap_stress
        a_eff = max(
            0.28,
            a_base
            - anneal_sweep * np.tanh(sweep_drive[k] * 1.4)
            - anneal_lc * np.tanh(max(0.0, lc_s[k] - 0.62) * 2.0),
        )
        sigma = (
            0.21
            + noise_sweep * np.tanh(sweep_drive[k] * 1.8)
            + noise_lc * np.tanh(max(0.0, lc_s[k] - 0.60) * 2.0)
        )
        drift = (a_eff * x - x ** 3 + h) * (dt_s / tau_x)
        noise = sigma * np.sqrt(dt_s / tau_x) * rng.normal(0.0, 1.0, size=n_mc)
        x = np.clip(x + drift + noise, -x_clip, x_clip)
        if k >= post_start and (k - post_start) < x_post_hist.shape[1]:
            x_post_hist[:, k - post_start] = x
    return x_post_hist


def simulate_protocol(
    name,
    bhastrika_breaths=20,
    fast_kriya_vt=0.255,
    n_mc=200,
    dt=0.25,
    seed=20261207,
    a_base=0.75,
    anneal_sweep=0.30,
    anneal_lc=0.15,
    noise_sweep=0.16,
    noise_lc=0.12,
    x_clip=2.2,
    x0=None,
):
    """Simulate full 70-min (4200s) coupled physiology + N stochastic cortical criticality trajectories."""
    phys = _simulate_physiology(name, bhastrika_breaths=bhastrika_breaths, fast_kriya_vt=fast_kriya_vt, dt=dt)
    t_arr = phys["t_arr"]
    paco2 = phys["paco2"]
    cbf_rel = phys["cbf_rel"]
    csf_flow = phys["csf_flow"]
    rsa_hrv = phys["rsa_hrv"]
    vagal_tonic = phys["vagal_tonic"]
    lc_gain = phys["lc_gain"]
    resp_f_arr = phys["resp_f_arr"]

    sub_idx = np.arange(0, len(t_arr), int(1.0 / dt))
    x_post_hist = _run_cortical_sde(
        lc_gain[sub_idx],
        vagal_tonic[sub_idx],
        paco2[sub_idx],
        resp_f_arr[sub_idx],
        a_base=a_base,
        n_mc=n_mc,
        seed=seed,
        anneal_sweep=anneal_sweep,
        anneal_lc=anneal_lc,
        noise_sweep=noise_sweep,
        noise_lc=noise_lc,
        x_clip=x_clip,
        x0=x0,
    )

    m_base = t_arr < 300.0
    m_prac = (t_arr >= 300.0) & (t_arr < 3000.0)
    m_post = t_arr >= 3000.0

    post_final = x_post_hist[:, 300:]
    escape_frac = float(np.mean(post_final.mean(axis=1) > 0.0))
    mean_post_state = float(np.mean(post_final))
    ac1 = float(np.mean([np.corrcoef(row[:-10], row[10:])[0, 1] for row in post_final if np.std(row) > 1e-6]))

    csf_impulse_prac = float(np.mean(np.abs(csf_flow[m_prac])))
    rsa_during_prac = float(np.mean(rsa_hrv[m_prac]))

    return {
        "protocol": name,
        "a_base": a_base,
        "bhastrika_breaths": bhastrika_breaths,
        "fast_kriya_vt_L": fast_kriya_vt,
        "paco2_min_mmHg": round(float(np.min(paco2[m_prac])), 2),
        "paco2_max_mmHg": round(float(np.max(paco2[m_prac])), 2),
        "paco2_post_mean_mmHg": round(float(np.mean(paco2[m_post])), 2),
        "cbf_min_rel": round(float(np.min(cbf_rel[m_prac])), 3),
        "safe_above_24mmHg_tetany_floor": bool(np.min(paco2[m_prac]) >= 24.0),
        "rsa_mechanical_during_practice": round(rsa_during_prac, 3),
        "vagal_tonic_baseline": round(float(np.mean(vagal_tonic[m_base])), 3),
        "vagal_tonic_post20m_mean": round(float(np.mean(vagal_tonic[m_post])), 3),
        "vagal_tonic_gain_post": round(float(np.mean(vagal_tonic[m_post]) - np.mean(vagal_tonic[m_base])), 4),
        "csf_windkessel_impulse_raw": round(csf_impulse_prac, 4),
        "post20m_attractor_escape_frac": round(escape_frac, 4),
        "post20m_mean_flexible_state": round(mean_post_state, 4),
        "post20m_stickiness_ac10s": round(ac1, 4),
    }


def sweep_barrier_depth(
    a_values=(0.65, 0.85, 1.05, 1.25, 1.45),
    protocols=("normal_rest", "slow_01hz", "sky_full", "sky_no_multirate", "hypervent_hold"),
    n_mc=300,
    seed_base=20261207,
    out_path=None,
):
    """Deterministic barrier-depth phase-crossover sweep reproducing Paper 2 Table 1 & Fig. 2b."""
    phys_cache = {}
    for p in protocols:
        phys = _simulate_physiology(p, bhastrika_breaths=20, fast_kriya_vt=0.255, dt=0.25)
        sub = np.arange(0, len(phys["t_arr"]), 4)
        phys_cache[p] = (phys["lc_gain"][sub], phys["vagal_tonic"][sub], phys["paco2"][sub], phys["resp_f_arr"][sub])

    out = {}
    print(f"Barrier depth a_base -> Post-20m Escape % (N={n_mc} MC/cell):")
    for ab in a_values:
        row = {}
        for p in protocols:
            lc_s, vag_s, co2_s, f_s = phys_cache[p]
            x_post = _run_cortical_sde(
                lc_s,
                vag_s,
                co2_s,
                f_s,
                a_base=ab,
                n_mc=n_mc,
                seed=seed_base + int(ab * 100),
                anneal_sweep=0.42,
                anneal_lc=0.18,
                noise_sweep=0.20,
                noise_lc=0.14,
                x_clip=2.5,
                x0=-np.sqrt(ab),
            )
            row[p] = round(float(np.mean(x_post[:, 300:].mean(axis=1) > 0.0)) * 100.0, 1)
        out[f"{ab:.2f}"] = row
        print(
            f"  a_base={ab:.2f} | rest={row['normal_rest']:5.1f}% | 0.1Hz={row['slow_01hz']:5.1f}% "
            f"| SKY_full={row['sky_full']:5.1f}% | SKY_noMulti={row['sky_no_multirate']:5.1f}% "
            f"| WimHof={row['hypervent_hold']:5.1f}%"
        )
    target = out_path or os.path.join(OUT_DIR, "barrier_depth_regime_split.json")
    with open(target, "w") as f:
        json.dump(out, f, indent=2)
    print("Saved:", target)
    return out


def run_physics_invariants_check(results):
    """Verify non-negotiable physical conservation & boundary laws before publishing any simulation claim."""
    by_name = {r["protocol"]: r for r in results}
    # 1. Baroreflex 0.1 Hz mechanical resonance MUST dramatically exceed 0.25 Hz normal rest
    assert by_name["slow_01hz"]["rsa_during_ratio_vs_rest"] > 10.0, "0.1Hz Mayer resonance law violated"
    # 2. Cranial Windkessel CSF flow MUST be higher for slow deep Ujjayi/0.1Hz than spontaneous rest
    assert by_name["slow_01hz"]["csf_glymphatic_ratio_vs_rest"] > 3.0, "Windkessel CSF low-pass law violated"
    # 3. Naive deep fast breathing MUST drop PaCO2 below 20 mmHg (dead-space alveolar ventilation law)
    assert by_name["sky_naive_deep_fast"]["paco2_min_mmHg"] < 20.0, "Dead-space hyperventilation law violated"
    # 4. Trained shallow fast SKY MUST stay safely above the 24 mmHg tetany/vasospasm floor
    assert by_name["sky_full"]["paco2_min_mmHg"] >= 24.0, "Trained shallow SKY failed normocapnia safety check"
    # 5. Normal rest must stay near resting PaCO2 (~40 mmHg)
    assert 38.0 <= by_name["normal_rest"]["paco2_min_mmHg"] <= 43.0, "Resting PaCO2 equilibrium violated"
    return True


def main(argv=None):
    ap = argparse.ArgumentParser(description="Coupled 4-subsystem biophysical SKY ODE/SDE simulator.")
    ap.add_argument("--sweep-barrier", action="store_true", help="Run deterministic N=300 barrier-depth sweep (a_base in [0.65, 1.45]) reproducing Paper 2 Table 1.")
    ap.add_argument("--n-mc", type=int, default=None, help="Override Monte Carlo trajectory count per cell (default: 300 for --sweep-barrier, 200 otherwise).")
    ap.add_argument("--out-json", type=str, default=None, help="Optional output JSON path.")
    args = ap.parse_args(argv)

    if args.sweep_barrier:
        sweep_barrier_depth(n_mc=args.n_mc or 300, out_path=args.out_json)
        return

    n_mc = args.n_mc or 200
    protocols = [
        "normal_rest",
        "slow_01hz",
        "hypervent_hold",
        "sky_full",
        "sky_no_bhastrika",
        "sky_no_multirate",
        "sky_naive_deep_fast",
    ]
    results = []
    for p in protocols:
        r = simulate_protocol(p, bhastrika_breaths=20, fast_kriya_vt=0.255, n_mc=n_mc)
        results.append(r)

    base_csf = results[0]["csf_windkessel_impulse_raw"]
    base_rsa = results[0]["rsa_mechanical_during_practice"]
    for r in results:
        r["csf_glymphatic_ratio_vs_rest"] = round(r["csf_windkessel_impulse_raw"] / base_csf, 2)
        r["rsa_during_ratio_vs_rest"] = round(r["rsa_mechanical_during_practice"] / base_rsa, 2)

    assert run_physics_invariants_check(results)

    # 1D Sweep A: Bhastrika breath count (0..45 breaths/round) at trained shallow fast Kriya (Vt=0.255 L)
    sweep_bhastrika = []
    for nb in [0, 5, 10, 15, 20, 25, 30, 35, 40, 45]:
        sr = simulate_protocol("sky_full", bhastrika_breaths=nb, fast_kriya_vt=0.255, n_mc=200, seed=20261207 + nb)
        sr["csf_glymphatic_ratio_vs_rest"] = round(sr["csf_windkessel_impulse_raw"] / base_csf, 2)
        sweep_bhastrika.append(sr)

    # 1D Sweep B: Fast-Kriya tidal volume Vt (0.18..0.58 L) -> Dead-Space Safety/Efficacy Boundary!
    sweep_vt = []
    for vt in [0.18, 0.21, 0.255, 0.30, 0.36, 0.45, 0.58]:
        sr = simulate_protocol("sky_full", bhastrika_breaths=20, fast_kriya_vt=vt, n_mc=200, seed=20261300 + int(vt * 1000))
        sr["csf_glymphatic_ratio_vs_rest"] = round(sr["csf_windkessel_impulse_raw"] / base_csf, 2)
        sweep_vt.append(sr)

    out = {
        "model": "Coupled 4-Subsystem Biophysical SKY Simulation (Khoo/Ursino CO2-CBF + 0.1Hz Baroreflex + Windkessel CSF + PreBotzinger-LC-Cortical SDE)",
        "physics_invariants_passed": True,
        "protocol_comparison_n200_mc": results,
        "bhastrika_dose_safety_phase_diagram": sweep_bhastrika,
        "fast_kriya_deadspace_vt_phase_diagram": sweep_vt,
    }
    out_path = os.path.join(OUT_DIR, "sky_biophysical_simulation.json")
    with open(out_path, "w") as f:
        json.dump(out, f, indent=2)

    print("================ FIRST-PRINCIPLES COUPLED BIOPHYSICAL SKY SIMULATION (70 MIN, N=200 MC) ================")
    print("Physics conservation & boundary invariants: 5/5 PASSED")
    hdr = f"{'Protocol':20s} | {'PaCO2 min':>9s} | {'Safe>=24':>8s} | {'RSA_in':>6s} | {'Vagal+20m':>9s} | {'CSF/Rest':>8s} | {'Escape%':>7s} | {'FlexState':>9s}"
    print(hdr)
    print("-" * len(hdr))
    for r in results:
        print(f"{r['protocol']:20s} | {r['paco2_min_mmHg']:6.1f} mm | {str(r['safe_above_24mmHg_tetany_floor']):>8s} | {r['rsa_during_ratio_vs_rest']:5.2f}x | {r['vagal_tonic_gain_post']:+9.4f} | {r['csf_glymphatic_ratio_vs_rest']:7.2f}x | {r['post20m_attractor_escape_frac']*100:6.1f}% | {r['post20m_mean_flexible_state']:+9.3f}")

    print("\n================ BHASTRIKA DOSE-SAFETY PHASE DIAGRAM (Trained Shallow Fast Kriya Vt=0.255 L) ================")
    for s in sweep_bhastrika:
        mark = " <-- TRADITIONAL SKY" if s["bhastrika_breaths"] == 20 else (" <-- HYPOCAPNIC RISK" if not s["safe_above_24mmHg_tetany_floor"] else "")
        print(f"  Bhastrika {s['bhastrika_breaths']:2d} br | PaCO2_min={s['paco2_min_mmHg']:5.1f} mmHg (safe={str(s['safe_above_24mmHg_tetany_floor']):5s}) | Vagal+={s['vagal_tonic_gain_post']:+.4f} | Escape={s['post20m_attractor_escape_frac']*100:5.1f}%{mark}")

    print("\n================ DEAD-SPACE PHYSICS: FAST-KRIYA TIDAL VOLUME (Vt vs Vd=0.15 L) ================")
    for s in sweep_vt:
        va_fast = 0.95 * 60.0 * max(0.01, s["fast_kriya_vt_L"] - 0.15)
        mark = " <-- OPTIMAL SHALLOW SKY" if abs(s["fast_kriya_vt_L"] - 0.255) < 0.01 else (" <-- SEVERE ALKALOSIS" if not s["safe_above_24mmHg_tetany_floor"] else "")
        print(f"  Fast Vt={s['fast_kriya_vt_L']:.3f} L (Va={va_fast:4.1f} L/m) | PaCO2_min={s['paco2_min_mmHg']:5.1f} mmHg (safe={str(s['safe_above_24mmHg_tetany_floor']):5s}) | Vagal+={s['vagal_tonic_gain_post']:+.4f} | Escape={s['post20m_attractor_escape_frac']*100:5.1f}%{mark}")
    print("\nSaved:", out_path)


if __name__ == "__main__":
    main()
