"""
SKY Open Science v3.0.0 — Lean 4 / Rust (`sky-core`) / WebAssembly (`sky_core.wasm`) Parity Suite.

Verifies:
  1. Lean 4 proof inventory (>= 180 theorems across 10 modules, 0 non-comment `sorry`/`axiom`).
  2. Compiled `docs/assets/sky_core.wasm` binary header, compact size (< 180 KB), and complete
     export table parsed directly from the WASM Export Section (all 13 v2 + 38 v3 = 51 exported
     functions).
  3. Live numerical parity between the compiled `sky_core.wasm` module (executed via Node's
     native `WebAssembly.instantiate`) and independent Python/NumPy/SciPy reference formulas
     across all 7 scientific modules:
       - Biophysics dead-space equilibrium & high-altitude PAO2
       - Random-effects meta-analysis (DL, REML, Paule-Mandel, HKSJ)
       - Cartan-DEC winding & Discrete Stokes residual (< 1e-12)
       - Lawson-Hanson NNLS simplex deconvolution & Guard G25 uncentered OLS
       - Two-sample MR (Wald, IVW, Steiger) & Wakefield ABF Bayesian colocalization
       - Forensic stats (GRIM, GRIMMER, Statcheck t/F/chi2/r, Simonsohn P-curve)
       - Structural pharmacology decoy selectivity, LE_GBSA, multi-replica MM-GBSA & Welch t-test
"""
from __future__ import annotations

import json
import math
import re
import shutil
import subprocess
from fractions import Fraction
from pathlib import Path

import numpy as np
import pytest
from scipy import optimize, stats

ROOT = Path(__file__).resolve().parents[1]
PROOF_DIR = ROOT / "proof"
WASM_PATH = ROOT / "docs" / "assets" / "sky_core.wasm"
RUST_CORE_SRC = ROOT / "rust" / "sky-core" / "src"


def _read_leb128_u32(buf: bytes, pos: int) -> tuple[int, int]:
    result = 0
    shift = 0
    while True:
        byte = buf[pos]
        pos += 1
        result |= (byte & 0x7F) << shift
        if (byte & 0x80) == 0:
            return result, pos
        shift += 7


def parse_wasm_exports(wasm_bytes: bytes) -> dict[str, int]:
    """Decode exported symbol names and kind codes directly from the WASM binary Export Section."""
    assert wasm_bytes[:8] == b"\x00asm\x01\x00\x00\x00", "Invalid WebAssembly binary magic/version"
    pos = 8
    exports: dict[str, int] = {}
    while pos < len(wasm_bytes):
        sec_id = wasm_bytes[pos]
        pos += 1
        sec_len, pos = _read_leb128_u32(wasm_bytes, pos)
        sec_end = pos + sec_len
        if sec_id == 7:  # Export section
            count, pos = _read_leb128_u32(wasm_bytes, pos)
            for _ in range(count):
                name_len, pos = _read_leb128_u32(wasm_bytes, pos)
                name = wasm_bytes[pos : pos + name_len].decode("utf-8")
                pos += name_len
                kind = wasm_bytes[pos]
                pos += 1
                _index, pos = _read_leb128_u32(wasm_bytes, pos)
                exports[name] = kind
            break
        pos = sec_end
    return exports


def _strip_lean_comments(src: str) -> str:
    out: list[str] = []
    i = 0
    n = len(src)
    depth = 0
    while i < n:
        if depth == 0 and src[i : i + 2] == "--":
            while i < n and src[i] != "\n":
                i += 1
            continue
        if src[i : i + 2] == "/-":
            depth += 1
            i += 2
            continue
        if depth > 0 and src[i : i + 2] == "-/":
            depth -= 1
            i += 2
            continue
        if depth == 0:
            out.append(src[i])
        elif src[i] == "\n":
            out.append("\n")
        i += 1
    return "".join(out)


def run_wasm_batch(js_body: str) -> dict:
    """Execute a deterministic verification script against `docs/assets/sky_core.wasm` via Node."""
    node = shutil.which("node")
    if node is None:
        pytest.skip("node runtime not found on PATH for live WASM execution")
    script = (
        "const fs = require('fs');\n"
        f"const bytes = fs.readFileSync({json.dumps(str(WASM_PATH))});\n"
        "WebAssembly.instantiate(bytes, {}).then(({instance}) => {\n"
        "  const w = instance.exports;\n"
        "  const out = {};\n"
        f"{js_body}\n"
        "  process.stdout.write(JSON.stringify(out));\n"
        "}).catch(err => { console.error(err); process.exit(1); });\n"
    )
    proc = subprocess.run([node, "-e", script], capture_output=True, text=True, check=True, timeout=30)
    return json.loads(proc.stdout)


def test_lean4_v3_theorem_inventory_and_zero_sorry():
    lean_files = sorted(PROOF_DIR.glob("*.lean"))
    assert len(lean_files) >= 10
    counts: dict[str, int] = {}
    for lf in lean_files:
        src = lf.read_text(encoding="utf-8")
        stripped = _strip_lean_comments(src)
        assert not re.search(r"\bsorry\b", stripped), f"Found sorry in {lf.name}"
        assert not re.search(r"^\s*axiom\b", stripped, re.M), f"Found custom axiom in {lf.name}"
        assert "native_decide" not in stripped, f"Found native_decide in {lf.name}"
        counts[lf.name] = len(re.findall(r"^theorem\s+[A-Za-z0-9_']+", src, re.M))

    assert counts["ForensicStatsAndDeconv.lean"] >= 40
    assert counts["DiscreteHelmholtzAndMR.lean"] >= 40
    assert sum(counts.values()) >= 180


def test_sky_core_seven_modules_and_forbid_unsafe():
    expected_modules = [
        "lib.rs",
        "biophysics.rs",
        "cartan_dec.rs",
        "meta_reml.rs",
        "deconvolution.rs",
        "mr_coloc.rs",
        "forensic_stats.rs",
        "docking_le.rs",
    ]
    for name in expected_modules:
        path = RUST_CORE_SRC / name
        assert path.exists(), f"Missing sky-core module {name}"
        src = path.read_text(encoding="utf-8")
        assert "unsafe {" not in src, f"Unsafe block found in {name}"
    lib_src = (RUST_CORE_SRC / "lib.rs").read_text(encoding="utf-8")
    assert "#![forbid(unsafe_code)]" in lib_src


def test_wasm_binary_header_size_and_complete_exports():
    assert WASM_PATH.exists(), "Compiled docs/assets/sky_core.wasm is missing"
    wasm_bytes = WASM_PATH.read_bytes()
    assert 20_000 < len(wasm_bytes) < 180_000, f"Unexpected WASM size: {len(wasm_bytes)} bytes"

    exports = parse_wasm_exports(wasm_bytes)
    v2_required = [
        "wasm_out_get",
        "wasm_eq_paco2",
        "wasm_alveolar_ventilation",
        "wasm_crit_vt",
        "wasm_altitude_pao2",
        "wasm_simonsohn_pp",
        "wasm_reml_clear",
        "wasm_reml_push",
        "wasm_reml_run",
        "wasm_dec_clear",
        "wasm_dec_push_face",
        "wasm_dec_push_phase",
        "wasm_dec_run",
    ]
    v3_required = [
        "wasm_vec_len",
        "wasm_vec_get",
        "wasm_nnls_clear",
        "wasm_nnls_push_a",
        "wasm_nnls_push_b",
        "wasm_nnls_simplex_run",
        "wasm_g25_clear",
        "wasm_g25_push_y",
        "wasm_g25_push_x",
        "wasm_g25_ols_run",
        "wasm_mr_wald",
        "wasm_mr_steiger",
        "wasm_mr_ivw_clear",
        "wasm_mr_ivw_push",
        "wasm_mr_ivw_run",
        "wasm_coloc_clear",
        "wasm_coloc_push",
        "wasm_coloc_run",
        "wasm_grim_test",
        "wasm_grimmer_test",
        "wasm_statcheck_t",
        "wasm_statcheck_f",
        "wasm_statcheck_chi2",
        "wasm_statcheck_r",
        "wasm_pcurve_clear",
        "wasm_pcurve_push",
        "wasm_pcurve_run",
        "wasm_decoy_selectivity",
        "wasm_le_bind",
        "wasm_le_gbsa_dominance",
        "wasm_mmgbsa_clear",
        "wasm_mmgbsa_new_replica",
        "wasm_mmgbsa_push_snapshot",
        "wasm_mmgbsa_run",
        "wasm_welch_clear",
        "wasm_welch_push_a",
        "wasm_welch_push_b",
        "wasm_welch_run",
    ]
    assert len(v2_required) == 13
    assert len(v3_required) == 38
    for fn_name in v2_required + v3_required:
        assert fn_name in exports, f"Missing required WASM export: {fn_name}"
        assert exports[fn_name] == 0, f"Export {fn_name} is not a function (kind={exports[fn_name]})"


def test_wasm_vs_python_meta_paule_mandel_hksj_and_biophysics_parity():
    y = np.array([0.12, 0.85, 0.31, 1.24, 0.55], dtype=np.float64)
    se = np.array([0.15, 0.22, 0.18, 0.20, 0.16], dtype=np.float64)
    v = se ** 2
    df = len(y) - 1

    # Independent Python Paule-Mandel solver via scipy.optimize.brentq
    def pm_q(tau2: float) -> float:
        w = 1.0 / (v + tau2)
        mu = float(np.sum(w * y) / np.sum(w))
        return float(np.sum(w * (y - mu) ** 2))

    tau2_pm_ref = optimize.brentq(lambda t: pm_q(t) - df, 0.0, 10.0, xtol=1e-13)
    w_pm = 1.0 / (v + tau2_pm_ref)
    mu_pm_ref = float(np.sum(w_pm * y) / np.sum(w_pm))
    se_pm_ref = float(math.sqrt(1.0 / np.sum(w_pm)))
    q_hksj_pm_ref = float(np.sum(w_pm * (y - mu_pm_ref) ** 2) / df)
    hksj_se_pm_ref = se_pm_ref * math.sqrt(max(1.0, q_hksj_pm_ref))

    # Independent Python REML log-likelihood maximizer
    def neg_reml_ll(tau2: float) -> float:
        w = 1.0 / (v + tau2)
        mu = float(np.sum(w * y) / np.sum(w))
        return 0.5 * float(np.sum(np.log(v + tau2)) + math.log(np.sum(w)) + np.sum(w * (y - mu) ** 2))

    opt = optimize.minimize_scalar(neg_reml_ll, bounds=(0.0, 5.0), method="bounded", options={"xatol": 1e-13})
    tau2_reml_ref = float(opt.x)
    w_reml = 1.0 / (v + tau2_reml_ref)
    mu_reml_ref = float(np.sum(w_reml * y) / np.sum(w_reml))
    se_reml_ref = float(math.sqrt(1.0 / np.sum(w_reml)))
    q_hksj_reml_ref = float(np.sum(w_reml * (y - mu_reml_ref) ** 2) / df)
    hksj_se_reml_ref = se_reml_ref * math.sqrt(max(1.0, q_hksj_reml_ref))

    pairs_js = "\n".join(f"w.wasm_reml_push({float(yi)!r}, {float(si)!r});" for yi, si in zip(y, se))
    res = run_wasm_batch(
        f"""
        w.wasm_reml_clear();
        {pairs_js}
        out.reml_ok = w.wasm_reml_run(1);
        out.reml = Array.from({{length: 11}}, (_, i) => w.wasm_out_get(i));
        out.pm_ok = w.wasm_reml_run(2);
        out.pm = Array.from({{length: 11}}, (_, i) => w.wasm_out_get(i));
        out.crit_vt = w.wasm_crit_vt(0.95, 0.15, 24.0);
        out.pao2_255 = w.wasm_altitude_pao2(3500.0, 0.95, 0.255, 0.15);
        out.pao2_285 = w.wasm_altitude_pao2(3500.0, 0.95, 0.285, 0.15);
        """
    )
    assert res["reml_ok"] == 1 and res["pm_ok"] == 1
    assert res["pm"][0] == pytest.approx(mu_pm_ref, rel=1e-9, abs=1e-9)
    assert res["pm"][1] == pytest.approx(se_pm_ref, rel=1e-9, abs=1e-9)
    assert res["pm"][3] == pytest.approx(tau2_pm_ref, rel=1e-8, abs=1e-8)
    assert res["pm"][7] == pytest.approx(1.0, abs=1e-8)
    assert res["pm"][8] == pytest.approx(hksj_se_pm_ref, rel=1e-8, abs=1e-8)
    assert res["pm"][10] == pytest.approx(float(df), abs=1e-12)

    assert res["reml"][0] == pytest.approx(mu_reml_ref, rel=1e-7, abs=1e-7)
    assert res["reml"][3] == pytest.approx(tau2_reml_ref, rel=1e-6, abs=1e-6)
    assert res["reml"][7] == pytest.approx(q_hksj_reml_ref, rel=1e-6, abs=1e-6)
    assert res["reml"][8] == pytest.approx(hksj_se_reml_ref, rel=1e-6, abs=1e-6)
    assert res["reml"][8] >= res["reml"][1] - 1e-12

    # Lean exact critical tidal volume 8419/27360 L
    assert res["crit_vt"] == pytest.approx(float(Fraction(8419, 27360)), abs=1e-12)
    assert res["pao2_255"] < 50.0 < res["pao2_285"]


def test_wasm_vs_scipy_deconvolution_nnls_and_g25_ols_parity():
    rng = np.random.default_rng(20261226)
    n_rows, n_cols = 18, 4
    basis = rng.uniform(0.1, 1.0, size=(n_rows, n_cols))
    for i in range(n_rows):
        basis[i, i % n_cols] += 1.5
    true_w = np.array([0.45, 0.0, 0.35, 0.20], dtype=np.float64)
    target = basis @ true_w + rng.normal(0.0, 0.05, size=n_rows)

    w_ref, rnorm_ref = optimize.nnls(basis, target)
    prop_ref = w_ref / np.sum(w_ref)

    # Guard G25 planted systematic monocyte shift (+15% mean shift, true intracellular = -0.35)
    n_samp = 24
    df_cov = np.column_stack(
        [
            0.15 + rng.normal(0.0, 0.04, size=n_samp),
            -0.08 + rng.normal(0.0, 0.03, size=n_samp),
        ]
    )
    true_int = -0.35
    true_slopes = np.array([3.0, -1.5], dtype=np.float64)
    dy = true_int + df_cov @ true_slopes + rng.normal(0.0, 0.02, size=n_samp)
    x_design = np.column_stack([np.ones(n_samp), df_cov])
    coef_ref, _, _, _ = np.linalg.lstsq(x_design, dy, rcond=None)
    resid_ref = dy - x_design @ coef_ref
    rss_ref = float(np.sum(resid_ref ** 2))
    cov_ref = np.linalg.inv(x_design.T @ x_design)
    se_int_ref = math.sqrt((rss_ref / (n_samp - 3)) * float(cov_ref[0, 0]))
    t_int_ref = float(coef_ref[0]) / se_int_ref

    push_a = "\n".join(f"w.wasm_nnls_push_a({float(v)!r});" for v in basis.ravel())
    push_b = "\n".join(f"w.wasm_nnls_push_b({float(v)!r});" for v in target)
    push_y = "\n".join(f"w.wasm_g25_push_y({float(v)!r});" for v in dy)
    push_x = "\n".join(f"w.wasm_g25_push_x({float(v)!r});" for v in df_cov.ravel())

    res = run_wasm_batch(
        f"""
        w.wasm_nnls_clear();
        {push_a}
        {push_b}
        out.nnls_ok = w.wasm_nnls_simplex_run({n_rows}, {n_cols});
        out.nnls_meta = [w.wasm_out_get(0), w.wasm_out_get(1), w.wasm_out_get(2)];
        out.nnls_props = Array.from({{length: w.wasm_vec_len()}}, (_, i) => w.wasm_vec_get(i));

        w.wasm_g25_clear();
        {push_y}
        {push_x}
        out.g25_ok = w.wasm_g25_ols_run({n_samp}, 2);
        out.g25_meta = Array.from({{length: 5}}, (_, i) => w.wasm_out_get(i));
        out.g25_slopes = Array.from({{length: w.wasm_vec_len()}}, (_, i) => w.wasm_vec_get(i));
        """
    )
    assert res["nnls_ok"] == 1
    assert abs(sum(res["nnls_props"]) - 1.0) < 1e-12
    assert res["nnls_meta"][1] == pytest.approx(float(rnorm_ref), rel=1e-9, abs=1e-9)
    for p_wasm, p_py in zip(res["nnls_props"], prop_ref):
        assert p_wasm == pytest.approx(float(p_py), rel=1e-9, abs=1e-9)

    assert res["g25_ok"] == 1
    assert res["g25_meta"][0] == pytest.approx(float(coef_ref[0]), rel=1e-9, abs=1e-9)
    assert res["g25_meta"][1] == pytest.approx(se_int_ref, rel=1e-9, abs=1e-9)
    assert res["g25_meta"][2] == pytest.approx(t_int_ref, rel=1e-9, abs=1e-9)
    assert res["g25_meta"][3] == float(n_samp - 3)
    assert res["g25_meta"][4] == pytest.approx(rss_ref, rel=1e-9, abs=1e-9)
    for s_wasm, s_py in zip(res["g25_slopes"], coef_ref[1:]):
        assert s_wasm == pytest.approx(float(s_py), rel=1e-9, abs=1e-9)


def test_wasm_vs_python_mr_coloc_and_dec_stokes_parity():
    # Wald & IVW reference
    be = np.array([0.45, 0.30, -0.52], dtype=np.float64)
    se = np.array([0.04, 0.05, 0.06], dtype=np.float64)
    bo = np.array([0.18, 0.14, -0.22], dtype=np.float64)
    so = np.array([0.03, 0.04, 0.05], dtype=np.float64)

    ratios = bo / be
    var_r = (so / be) ** 2 + (bo * se / (be ** 2)) ** 2
    w = 1.0 / var_r
    beta_ivw_ref = float(np.sum(w * ratios) / np.sum(w))
    se_ivw_ref = float(math.sqrt(1.0 / np.sum(w)))
    z_ivw_ref = beta_ivw_ref / se_ivw_ref
    p_ivw_ref = float(2.0 * stats.norm.sf(abs(z_ivw_ref)))
    q_ref = float(np.sum(w * (ratios - beta_ivw_ref) ** 2))
    q_p_ref = float(stats.chi2.sf(q_ref, df=len(be) - 1))

    # Wakefield ABF reference (Giambartolomei 2014)
    b1 = np.array([0.42, 0.03, -0.02, 0.01, -0.04], dtype=np.float64)
    v1 = np.array([0.0015, 0.008, 0.009, 0.010, 0.007], dtype=np.float64)
    b2 = np.array([0.36, -0.01, 0.02, 0.00, 0.03], dtype=np.float64)
    v2 = np.array([0.0018, 0.009, 0.008, 0.011, 0.009], dtype=np.float64)
    w1, w2, p1, p2, p12 = 0.04, 0.04, 1e-4, 1e-4, 1e-5
    r1 = w1 / (v1 + w1)
    r2 = w2 / (v2 + w2)
    la1 = 0.5 * (np.log(v1 / (v1 + w1)) + r1 * (b1 ** 2) / v1)
    la2 = 0.5 * (np.log(v2 / (v2 + w2)) + r2 * (b2 ** 2) / v2)
    lse = lambda arr: float(np.max(arr) + math.log(float(np.sum(np.exp(arr - np.max(arr))))))
    ls1 = lse(la1)
    ls2 = lse(la2)
    ls12 = lse(la1 + la2)
    pair_logs = np.array([la1[i] + la2[j] for i in range(len(b1)) for j in range(len(b2)) if i != j])
    ls_h3 = lse(pair_logs)
    logs = np.array([0.0, math.log(p1) + ls1, math.log(p2) + ls2, math.log(p1) + math.log(p2) + ls_h3, math.log(p12) + ls12])
    denom = lse(logs)
    pp_ref = np.exp(logs - denom)
    pp_ref /= np.sum(pp_ref)

    ivw_js = "\n".join(
        f"w.wasm_mr_ivw_push({float(a)!r}, {float(b)!r}, {float(c)!r}, {float(d)!r});"
        for a, b, c, d in zip(be, se, bo, so)
    )
    coloc_js = "\n".join(
        f"w.wasm_coloc_push({float(a)!r}, {float(b)!r}, {float(c)!r}, {float(d)!r});"
        for a, b, c, d in zip(b1, v1, b2, v2)
    )
    res = run_wasm_batch(
        f"""
        out.wald_ok = w.wasm_mr_wald({float(be[0])!r}, {float(se[0])!r}, {float(bo[0])!r}, {float(so[0])!r});
        out.wald = Array.from({{length: 7}}, (_, i) => w.wasm_out_get(i));

        w.wasm_mr_ivw_clear();
        {ivw_js}
        out.ivw_ok = w.wasm_mr_ivw_run();
        out.ivw = Array.from({{length: 8}}, (_, i) => w.wasm_out_get(i));

        out.st_fwd_ok = w.wasm_mr_steiger(10.0, 500.0, 4.0, 50000.0);
        out.st_fwd = Array.from({{length: 4}}, (_, i) => w.wasm_out_get(i));
        out.st_rev_ok = w.wasm_mr_steiger(4.0, 50000.0, 10.0, 500.0);
        out.st_rev = Array.from({{length: 4}}, (_, i) => w.wasm_out_get(i));

        w.wasm_coloc_clear();
        {coloc_js}
        out.coloc_ok = w.wasm_coloc_run({w1!r}, {w2!r}, {p1!r}, {p2!r}, {p12!r});
        out.coloc = Array.from({{length: 7}}, (_, i) => w.wasm_out_get(i));

        // Closed tetrahedron DEC zero total vortex charge & Stokes residual < 1e-12
        w.wasm_dec_clear();
        for (const [a,b,c] of [[0,2,1],[0,1,3],[0,3,2],[1,2,3]]) w.wasm_dec_push_face(a,b,c);
        for (const p of [0.1, 2.2, -1.7, 0.9]) w.wasm_dec_push_phase(p);
        out.dec_ok = w.wasm_dec_run(4);
        out.dec = Array.from({{length: 9}}, (_, i) => w.wasm_out_get(i));
        """
    )
    assert res["wald_ok"] == 1
    assert res["wald"][0] == pytest.approx(float(ratios[0]), rel=1e-12)
    assert res["wald"][2] == pytest.approx(float(math.sqrt(var_r[0])), rel=1e-12)
    assert res["wald"][5] == pytest.approx(float((be[0] / se[0]) ** 2), rel=1e-12)
    assert res["wald"][6] == 1.0

    assert res["ivw_ok"] == 1
    assert res["ivw"][0] == pytest.approx(beta_ivw_ref, rel=1e-11)
    assert res["ivw"][1] == pytest.approx(se_ivw_ref, rel=1e-11)
    assert res["ivw"][3] == pytest.approx(p_ivw_ref, rel=1e-10, abs=1e-12)
    assert res["ivw"][4] == pytest.approx(q_ref, rel=1e-11)
    assert res["ivw"][5] == pytest.approx(q_p_ref, rel=1e-10, abs=1e-12)

    assert res["st_fwd_ok"] == 1 and res["st_rev_ok"] == 1
    assert res["st_fwd"][3] == 1.0 and res["st_rev"][3] == 0.0

    assert res["coloc_ok"] == 1
    assert abs(sum(res["coloc"][:5]) - 1.0) < 1e-12
    for pw, pp in zip(res["coloc"][:5], pp_ref):
        assert pw == pytest.approx(float(pp), rel=1e-10, abs=1e-12)
    assert res["coloc"][4] > 0.95 and res["coloc"][6] == 1.0

    assert res["dec_ok"] == 1
    assert res["dec"][2] == 0.0  # closed surface net chirality == 0
    assert res["dec"][3] < 1e-12  # Discrete Stokes residual
    assert res["dec"][6] == 2.0  # Tetrahedron Euler chi == 2


def test_wasm_vs_scipy_forensic_stats_and_docking_mmgbsa_parity():
    # Statcheck reference values via scipy.stats (t, chi2, r, and non-trivial F(df1, df2) for b != 0.5)
    p_t_ref = float(2.0 * stats.t.sf(abs(2.45), df=28.0))
    p_chi2_ref = float(stats.chi2.sf(11.34, df=3.0))
    r_val, df_r = 0.42, 38.0
    t_from_r = r_val * math.sqrt(df_r / (1.0 - r_val ** 2))
    p_r_ref = float(2.0 * stats.t.sf(abs(t_from_r), df=df_r))
    f_cases = [
        (3.0, 2.0, 2.0),
        (1.0, 7.0, 7.0),
        (4.15, 3.0, 28.0),
        (2.80, 5.0, 120.0),
        (3.40, 12.0, 8.0),
        (1.95, 50.0, 500.0),
        (6.50, 10.0, 15.0),
    ]
    f_refs = [float(stats.f.sf(fv, d1, d2)) for fv, d1, d2 in f_cases]

    # Simonsohn P-curve reference
    ps = [0.0004, 0.0012, 0.0028, 0.0065, 0.0110, 0.0190, 0.0380]
    pp_full = np.clip(np.array(ps) / 0.05, 1e-12, 1.0 - 1e-12)
    z_full_ref = float(np.sum(stats.norm.isf(pp_full)) / math.sqrt(len(pp_full)))
    p_full_ref = float(stats.norm.sf(z_full_ref))
    ps_half = [p for p in ps if p < 0.025]
    pp_half = np.clip(np.array(ps_half) / 0.025, 1e-12, 1.0 - 1e-12)
    z_half_ref = float(np.sum(stats.norm.isf(pp_half)) / math.sqrt(len(pp_half)))
    p_half_ref = float(stats.norm.sf(z_half_ref))

    # Multi-replica MM-GBSA & Welch t-test reference
    rep1 = np.array([-23.4, -24.1, -22.9, -25.0, -23.8, -24.5], dtype=np.float64)
    rep2 = np.array([-21.2, -22.0, -20.8, -21.9, -22.4, -21.5], dtype=np.float64)
    pooled = np.concatenate([rep1, rep2])
    pooled_mean_ref = float(np.mean(pooled))
    pooled_sd_ref = float(np.std(pooled, ddof=1))
    rep_sem_ref = float(np.std([np.mean(rep1), np.mean(rep2)], ddof=1) / math.sqrt(2.0))
    welch_t_ref, welch_p_ref = stats.ttest_ind(rep1, rep2, equal_var=False)

    ps_js = "\n".join(f"w.wasm_pcurve_push({p!r});" for p in ps)
    r1_js = "\n".join(f"w.wasm_mmgbsa_push_snapshot({float(x)!r}); w.wasm_welch_push_a({float(x)!r});" for x in rep1)
    r2_js = "\n".join(f"w.wasm_mmgbsa_push_snapshot({float(x)!r}); w.wasm_welch_push_b({float(x)!r});" for x in rep2)

    f_js_lines = "\n".join(
        f"out.st_f_ok_{i} = w.wasm_statcheck_f({fv!r}, {d1!r}, {d2!r}, {pref!r}, 0.05);\n"
        f"out.st_f_{i} = Array.from({{length: 5}}, (_, k) => w.wasm_out_get(k));"
        for i, ((fv, d1, d2), pref) in enumerate(zip(f_cases, f_refs))
    )

    res = run_wasm_batch(
        f"""
        out.g345_ok = w.wasm_grim_test(3.45, 10, 2, 1);
        out.g345 = Array.from({{length: 5}}, (_, i) => w.wasm_out_get(i));
        out.g340_ok = w.wasm_grim_test(3.40, 10, 2, 1);
        out.g340 = Array.from({{length: 5}}, (_, i) => w.wasm_out_get(i));
        out.grimmer_bad_ok = w.wasm_grimmer_test(3.50, 0.00, 10, 2, 1);
        out.grimmer_bad = Array.from({{length: 4}}, (_, i) => w.wasm_out_get(i));

        out.st_t_ok = w.wasm_statcheck_t(2.45, 28.0, {p_t_ref!r}, 0.05);
        out.st_t = Array.from({{length: 5}}, (_, i) => w.wasm_out_get(i));
        out.st_c_ok = w.wasm_statcheck_chi2(11.34, 3.0, {p_chi2_ref!r}, 0.05);
        out.st_c = Array.from({{length: 5}}, (_, i) => w.wasm_out_get(i));
        out.st_r_ok = w.wasm_statcheck_r({r_val!r}, {df_r!r}, {p_r_ref!r}, 0.05);
        out.st_r = Array.from({{length: 5}}, (_, i) => w.wasm_out_get(i));
        {f_js_lines}
        out.st_f_gross_ok = w.wasm_statcheck_f(1.2, 3.0, 40.0, 0.01, 0.05);
        out.st_f_gross = Array.from({{length: 5}}, (_, i) => w.wasm_out_get(i));
        out.st_f_bad_ok = w.wasm_statcheck_f(-1.0, 3.0, 40.0, 0.05, 0.05);

        w.wasm_pcurve_clear();
        {ps_js}
        out.pc_ok = w.wasm_pcurve_run(0.05);
        out.pc = Array.from({{length: 7}}, (_, i) => w.wasm_out_get(i));

        out.ddg = w.wasm_decoy_selectivity(-9.4, -5.9);
        out.le_apig = w.wasm_le_bind(-24.0, 20);
        out.dom_ok = w.wasm_le_gbsa_dominance(-24.0, 20, -28.0, 28);
        out.dom = Array.from({{length: 4}}, (_, i) => w.wasm_out_get(i));

        w.wasm_mmgbsa_clear();
        w.wasm_welch_clear();
        w.wasm_mmgbsa_new_replica();
        {r1_js}
        w.wasm_mmgbsa_new_replica();
        {r2_js}
        out.mm_ok = w.wasm_mmgbsa_run(20);
        out.mm = Array.from({{length: 9}}, (_, i) => w.wasm_out_get(i));
        out.welch_ok = w.wasm_welch_run();
        out.welch = Array.from({{length: 4}}, (_, i) => w.wasm_out_get(i));
        """
    )

    # GRIM & GRIMMER exact Lean witnesses
    assert res["g345_ok"] == 1 and res["g345"][0] == 0.0
    assert res["g340_ok"] == 1 and res["g340"][0] == 1.0 and res["g340"][2] == 34.0
    assert res["grimmer_bad_ok"] == 1 and res["grimmer_bad"][0] == 0.0 and res["grimmer_bad"][1] == 1.0

    # Statcheck SciPy parity (< 1e-10), including F(df1, df2) for b = df1/2 != 0.5
    assert res["st_t_ok"] == 1 and res["st_t"][0] == pytest.approx(p_t_ref, rel=1e-10, abs=1e-12)
    assert res["st_c_ok"] == 1 and res["st_c"][0] == pytest.approx(p_chi2_ref, rel=1e-10, abs=1e-12)
    assert res["st_r_ok"] == 1 and res["st_r"][0] == pytest.approx(p_r_ref, rel=1e-10, abs=1e-12)
    assert res["st_t"][4] == 0.0 and res["st_c"][4] == 0.0 and res["st_r"][4] == 0.0
    for i, pref in enumerate(f_refs):
        assert res[f"st_f_ok_{i}"] == 1
        assert res[f"st_f_{i}"][0] == pytest.approx(pref, rel=1e-10, abs=1e-12)
        assert res[f"st_f_{i}"][3] == 0.0 and res[f"st_f_{i}"][4] == 0.0
    assert res["st_f_gross_ok"] == 1
    assert res["st_f_gross"][0] == pytest.approx(float(stats.f.sf(1.2, 3.0, 40.0)), rel=1e-10, abs=1e-12)
    assert res["st_f_gross"][3] == 1.0 and res["st_f_gross"][4] == 1.0
    assert res["st_f_bad_ok"] == 0

    # Simonsohn P-curve SciPy parity (< 1e-9)
    assert res["pc_ok"] == 1
    assert res["pc"][0] == float(len(ps))
    assert res["pc"][1] == float(len(ps_half))
    assert res["pc"][2] == pytest.approx(z_full_ref, rel=1e-9, abs=1e-9)
    assert res["pc"][3] == pytest.approx(p_full_ref, rel=1e-9, abs=1e-12)
    assert res["pc"][4] == pytest.approx(z_half_ref, rel=1e-9, abs=1e-9)
    assert res["pc"][5] == pytest.approx(p_half_ref, rel=1e-9, abs=1e-12)
    assert res["pc"][6] == 1.0

    # Docking, MM-GBSA Law of Total Variance, and Welch t-test SciPy parity
    assert res["ddg"] == pytest.approx(-3.5, abs=1e-12)
    assert res["le_apig"] == pytest.approx(1.2, abs=1e-12)
    assert res["dom_ok"] == 1 and res["dom"][3] == 1.0

    assert res["mm_ok"] == 1
    assert res["mm"][0] == pytest.approx(pooled_mean_ref, rel=1e-12)
    assert res["mm"][1] == pytest.approx(pooled_sd_ref, rel=1e-12)
    assert res["mm"][2] == pytest.approx(rep_sem_ref, rel=1e-12)
    assert res["mm"][6] == pytest.approx(res["mm"][4] + res["mm"][5], rel=1e-12, abs=1e-12)
    assert res["mm"][5] > 0.0 and res["mm"][2] > 0.0

    assert res["welch_ok"] == 1
    assert res["welch"][1] == pytest.approx(float(welch_t_ref), rel=1e-10)
    assert res["welch"][3] == pytest.approx(float(welch_p_ref), rel=1e-10, abs=1e-12)
