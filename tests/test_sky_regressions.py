import importlib.util
import pathlib
import sys
from fractions import Fraction

import numpy as np
import pytest

ROOT = pathlib.Path(__file__).resolve().parents[1]


def load(rel):
    path = ROOT / rel
    sys.path.insert(0, str(path.parent))
    spec = importlib.util.spec_from_file_location(path.stem, path)
    module = importlib.util.module_from_spec(spec)
    try:
        spec.loader.exec_module(module)
    except (FileNotFoundError, ModuleNotFoundError) as exc:
        pytest.skip(f"{rel} needs unshipped inputs: {exc}")
    return module


def test_wrap_edge_is_antisymmetric_and_stokes_holds_on_the_cut():
    eng = load("code/eeg_topology/cartan_dec_eeg_engine.py")
    phi = np.array([0.0, np.pi / 2, np.pi, np.pi / 2])  # square a, b, c, d split along a-c

    def charge(tri, wrap):
        i, j, k = tri
        total = wrap(phi[j] - phi[i], i, j) + wrap(phi[k] - phi[j], j, k) + wrap(phi[i] - phi[k], k, i)
        return int(np.round(total / (2 * np.pi)))

    legacy = lambda d, s, t: eng.wrap_angle(d)
    assert charge((0, 1, 2), legacy) + charge((0, 2, 3), legacy) == -1  # the defect
    assert charge((0, 1, 2), eng.wrap_edge) + charge((0, 2, 3), eng.wrap_edge) == 0
    for step in (np.pi, -np.pi, 0.3, -2.9, 7.0):
        assert eng.wrap_edge(step, 0, 5) == pytest.approx(-eng.wrap_edge(-step, 5, 0), abs=1e-12)


def test_reml_matches_the_restricted_likelihood_and_dl_is_still_available():
    meta = load("code/blood_genomics/meta_gene_level_reml_6cohort.py")
    rng = np.random.default_rng(7)
    V = rng.uniform(0.02, 0.2, size=(40, 5))
    G = rng.normal(0.3, np.sqrt(V + 0.15))
    tau2 = meta.reml_or_dl_meta(G, V, method="reml")[4]
    grid = np.linspace(0.0, 3.0, 30001)
    for g, v, t in zip(G[:8], V[:8], tau2[:8]):
        w = 1.0 / (v[None, :] + grid[:, None])
        mu = (w * g).sum(axis=1) / w.sum(axis=1)
        ll = -0.5 * (np.log(v[None, :] + grid[:, None]).sum(axis=1) + np.log(w.sum(axis=1))
                     + (w * (g - mu[:, None]) ** 2).sum(axis=1))
        assert abs(grid[ll.argmax()] - t) < 2e-4
    assert meta.reml_or_dl_meta(G, V, method="dl")[4].shape == tau2.shape
    with np.errstate(all="raise"):  # identical effects: Q == 0 must not divide
        assert meta.reml_or_dl_meta(np.ones((2, 4)), np.full((2, 4), 0.1))[5].tolist() == [0.0, 0.0]
    with pytest.raises(ValueError):
        meta.t_to_hedges_g_paired(2.0, 2)


def test_equilibrium_matches_the_lean_constants_and_is_undefined_at_dead_space():
    sim = load("code/biophysics/simulate_sky_dynamics.py")
    eq = sim.alveolar_equilibrium
    assert eq(0.95, 0.255) == pytest.approx(36.048, abs=1e-3)
    assert eq(0.95, 0.36) == pytest.approx(18.024, abs=1e-3)
    assert eq(0.95, 0.58) == pytest.approx(8.802, abs=1e-3)
    assert eq(0.95, float(Fraction(8419, 27360))) == pytest.approx(24.0, abs=1e-9)
    assert eq(0.95, sim.V_D) is None and eq(0.95, 0.10) is None and eq(0.0, 0.5) is None


def test_offline_citation_mode_claims_nothing_verified():
    audit = load("engine/integrity_audit.py")
    report = audit.pillar3_citation_verification(offline=True)
    assert report["total_identifiers_verified"] == 0
    assert report["n_unverified"] == report["total_identifiers_syntax_checked"] > 0
