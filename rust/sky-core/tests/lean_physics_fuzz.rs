//! Seeded SplitMix64 property traces of the Lean 4 invariants behind `sky-core`: 16,000
//! randomized traces plus exhaustive integer sweeps. Tolerances are stated per assertion.

use sky_core::biophysics::{
    alveolar_equilibrium, crit_dead_space, crit_tidal_volume, eq_paco2, floor_verdict, integrate,
    simulate_breathing, BioError, Breath, Scheme, TAU_CO2_S,
};
use sky_core::cartan_dec::{
    biosemi64_lookup, no_duplicates, wrap_angle, wrap_edge, wrap_int, wrap_oriented, wrap_py,
    wrapped_curv, DecError, TriMesh, BIOSEMI64,
};
use sky_core::meta_reml::{hedges_g_paired, random_effects, simonsohn_pp, MetaError, Method};
use std::error::Error;
use std::f64::consts::{PI, TAU};

type TestResult = Result<(), Box<dyn Error>>;

const N_DEC: usize = 4_000;
const N_INT: usize = 4_000;
const N_BIO: usize = 4_000;
const N_META: usize = 4_000;
const _: () = assert!(N_DEC + N_INT + N_BIO + N_META >= 10_000);
const TWO_POW_M53: f64 = 1.0 / 9_007_199_254_740_992.0;
/// Outward-oriented tetrahedron surface (chi = 2, b2 = 1).
const TETRA: [[usize; 3]; 4] = [[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]];

/// Vigna's SplitMix64: deterministic, seedable, std-only.
struct SplitMix64(u64);

impl SplitMix64 {
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
        z ^ (z >> 31)
    }

    fn range(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * ((self.next_u64() >> 11) as f64 * TWO_POW_M53)
    }

    fn below(&mut self, n: usize) -> usize {
        (self.next_u64() % (n as u64)) as usize
    }

    fn int(&mut self, lo: i64, hi: i64) -> i64 {
        lo + (self.next_u64() % ((hi - lo + 1) as u64)) as i64
    }
}

/// CCW grid disk on integer coordinates: `nx * ny` vertices, `2 (nx - 1)(ny - 1)` faces.
fn grid(nx: usize, ny: usize) -> Result<(TriMesh, Vec<[f64; 2]>), DecError> {
    let id = |i: usize, j: usize| j * nx + i;
    let mut faces = Vec::new();
    for j in 0..ny - 1 {
        for i in 0..nx - 1 {
            let (a, b, c, d) = (id(i, j), id(i + 1, j), id(i + 1, j + 1), id(i, j + 1));
            faces.extend([[a, b, c], [a, c, d]]);
        }
    }
    let xy = (0..nx * ny).map(|v| [(v % nx) as f64, (v / nx) as f64]).collect();
    Ok((TriMesh::new(nx * ny, &faces)?, xy))
}

/// Moebius-Csaszar 7-vertex torus, coherently oriented (chi = 0, b1 = 2).
fn torus7() -> Vec<[usize; 3]> {
    (0..7)
        .flat_map(|i| [[i, (i + 1) % 7, (i + 3) % 7], [i, (i + 3) % 7, (i + 2) % 7]])
        .collect()
}

fn close(a: f64, b: f64, what: &str) -> TestResult {
    if (a - b).abs() <= 1e-6 * (1.0 + a.abs().max(b.abs())) {
        Ok(())
    } else {
        Err(format!("{what}: {a} vs {b}").into())
    }
}

#[test]
fn wrap_conventions_match_lean_exhaustively() -> TestResult {
    for m in 1..=6_i64 {
        for d in -40..=40_i64 {
            let w = wrap_int(m, d).ok_or("wrap_int refused a valid input")?;
            assert!(w > -m && w <= m, "Theorem 13: range (-m, m]");
            assert_eq!((d - w).rem_euclid(2 * m), 0, "Theorem 12: d = w + 2m q");
            if d > -m && d <= m {
                assert_eq!(w, d, "Theorem 6: small steps are fixed");
            }
            for n in -3..=3 {
                assert_eq!(wrap_int(m, d + 2 * m * n), Some(w), "Theorem 15: periodic");
            }
            assert_eq!(wrap_int(m, w), Some(w), "Theorem 16: idempotent");
            let neg = wrap_int(m, -d).ok_or("wrap_int(-d)")?;
            assert_eq!(neg == -w, w != m, "Theorem 22: antisymmetric iff off the cut");
            assert_eq!(wrap_py(m, d), Some(-neg), "Theorem 28: engine convention mirror");
            let fwd = wrap_oriented(m, 3, 7, d).ok_or("wrap_oriented")?;
            assert_eq!(wrap_oriented(m, 7, 3, -d), Some(-fwd), "Theorem 30: oriented antisymmetry");
        }
    }
    assert_eq!([wrapped_curv(2, 0, 2, 4), wrapped_curv(2, 0, 4, 2)], [Some(4); 2], "Theorem 25");
    assert_eq!([wrapped_curv(3, 0, 2, 4), wrapped_curv(3, 0, 4, 2)], [Some(6), Some(-6)], "Theorem 26");
    let split: Option<i64> = [wrapped_curv(2, 0, 1, 2), wrapped_curv(2, 0, 2, 1)].into_iter().sum();
    let ring: Option<i64> = [(0, 1), (1, 2), (2, 1), (1, 0)].into_iter().map(|(a, b)| wrap_int(2, b - a)).sum();
    assert_eq!((split, ring), (Some(4), Some(0)), "Theorem 27: unoriented wrap breaks Stokes on the cut");
    assert_eq!([wrap_int(0, 5), wrap_py(-3, 5), wrap_int(2, i64::MAX)], [None; 3], "fail closed");
    let cut = [wrap_edge(PI, 1, 2), wrap_edge(-PI, 2, 1), wrap_edge(PI, 2, 1)];
    assert_eq!(cut, [PI, -PI, -PI], "engine cut convention: +pi from lower to higher index");
    for d in [-PI - 2.0 * f64::EPSILON, -PI - 4.0 * f64::EPSILON] {
        assert!((-PI..PI).contains(&wrap_angle(d)), "rem_euclid round-up folded into [-pi, pi)");
    }
    assert!(wrap_angle(f64::NAN).is_nan());
    Ok(())
}

#[test]
fn integer_holonomy_quantized_and_gauge_invariant_fuzz() -> TestResult {
    let mut rng = SplitMix64(0x5EED_0001);
    for _ in 0..N_INT {
        let m = rng.int(1, 1_000);
        let [pi, pj, pk, c] = [(); 4].map(|()| rng.int(-1_000_000, 1_000_000));
        let omega = wrapped_curv(m, pi, pj, pk).ok_or("wrapped_curv")?;
        assert!([-2 * m, 0, 2 * m].contains(&omega), "Theorem 9: charge in -1, 0, +1");
        let rewrap = |p: i64| wrap_int(m, p + c).ok_or("rewrap");
        let gauge = wrapped_curv(m, rewrap(pi)?, rewrap(pj)?, rewrap(pk)?);
        assert_eq!(gauge, Some(omega), "Theorem 19: re-wrapped global gauge invariance");
        let [ni, nj, nk] = [(); 3].map(|()| 2 * m * rng.int(-50, 50));
        assert_eq!(wrapped_curv(m, pi + ni, pj + nj, pk + nk), Some(omega), "Theorem 17: large gauge");
        if [(pi, pj), (pj, pk), (pk, pi)].iter().all(|&(a, b)| wrap_int(m, b - a) != Some(m)) {
            assert_eq!(wrapped_curv(m, pi, pk, pj), Some(-omega), "Theorem 24: orientation flip");
        }
        let base = rng.int(-1_000, 1_000);
        let [a, b, d] = [(); 3].map(|()| base + rng.int(0, m - 1));
        assert_eq!(wrapped_curv(m, a, b, d), Some(0), "Theorem 7: small steps carry no vortex");
    }
    Ok(())
}

#[test]
fn mesh_topology_and_guards() -> TestResult {
    let cases = [
        (TriMesh::new(4, &TETRA)?, 2, [1, 0, 1]),
        (TriMesh::new(7, &torus7())?, 0, [1, 2, 1]),
        (grid(6, 5)?.0, 1, [1, 0, 0]),
        (TriMesh::new(6, &[[0, 1, 2], [3, 4, 5]])?, 2, [2, 0, 0]),
    ];
    for (mesh, chi, betti) in &cases {
        let [b0, b1, b2] = mesh.betti();
        assert_eq!((mesh.euler_characteristic(), [b0, b1, b2]), (*chi, *betti), "chi and Betti");
        assert_eq!(b0 as i64 - b1 as i64 + b2 as i64, *chi, "Euler-Poincare: chi = b0 - b1 + b2");
    }
    assert_eq!(TriMesh::new(3, &[]), Err(DecError::EmptyMesh));
    assert_eq!(TriMesh::new(3, &[[0, 1, 3]]), Err(DecError::VertexOutOfRange { face: 0 }));
    assert_eq!(TriMesh::new(3, &[[0, 1, 1]]), Err(DecError::DuplicateVertex { face: 0 }));
    let clash = TriMesh::new(4, &[[0, 1, 2], [0, 1, 3]]);
    assert_eq!(clash, Err(DecError::InconsistentOrientation { face: 1 }), "coherent orientation");
    let tetra = &cases[0].0;
    assert_eq!(tetra.d0(&[0.0; 3]), Err(DecError::LengthMismatch { expected: 4, got: 3 }));
    assert_eq!(tetra.d1(&[0.0; 5]), Err(DecError::LengthMismatch { expected: 6, got: 5 }));
    assert_eq!(tetra.d0_wrapped(&[0.0, f64::NAN, 0.0, 0.0]), Err(DecError::NonFinite { index: 1 }));
    let overflow = tetra.d0_wrapped(&[1e308, -1e308, 0.0, 0.0]);
    assert!(matches!(overflow, Err(DecError::NonFinite { .. })), "overflowing step fails closed");
    let keys: Vec<&str> = BIOSEMI64.iter().map(|pair| pair.0).collect();
    let values: Vec<&str> = BIOSEMI64.iter().map(|pair| pair.1).collect();
    assert!(no_duplicates(&keys) && no_duplicates(&values), "Theorem 10: 64-to-64 bijection");
    assert!(!no_duplicates(&["Cz", "Fp1", "Cz"]), "duplicate channel label refused");
    for (abc, ten20) in [("A1", "Fp1"), ("B16", "Cz"), ("A31", "Pz")] {
        assert_eq!(biosemi64_lookup(abc), Some(ten20), "Theorem 10: landmarks");
    }
    assert_eq!(biosemi64_lookup("C1"), None);
    Ok(())
}

#[test]
fn dec_stokes_and_winding_fuzz() -> TestResult {
    let mut rng = SplitMix64(0x5EED_0002);
    let closed = [TriMesh::new(4, &TETRA)?, TriMesh::new(7, &torus7())?];
    for _ in 0..N_DEC {
        let (mesh, xy) = grid(2 + rng.below(7), 2 + rng.below(7))?;
        assert_eq!((mesh.euler_characteristic(), mesh.betti()), (1, [1, 0, 0]), "grid is a disk");
        let n = mesh.n_vertices();
        let amp = rng.range(0.1, TAU);
        let phi: Vec<f64> = (0..n).map(|_| rng.range(-amp, amp)).collect();
        // Exact 1-forms (Lean Theorem 11, d1 d0 = 0): |sum d1| < 1e-12.
        let exact = mesh.d0(&phi)?;
        assert!(mesh.d1(&exact)?.iter().all(|c| c.abs() < 1e-12), "d1 d0 phi = 0 per face");
        assert!(mesh.total_curvature(&exact)?.abs() < 1e-12, "|sum d1| < 1e-12 on exact forms");
        // Wrapped 1-forms: integer winding per face (Theorem 9), wrapped Stokes (Theorem 31).
        let omega = mesh.d0_wrapped(&phi)?;
        let q = mesh.winding_numbers(&phi)?;
        for (c, &qf) in mesh.d1(&omega)?.iter().zip(&q) {
            assert!((c - f64::from(qf) * TAU).abs() < 1e-12, "holonomy on the 2 pi lattice");
        }
        let (lhs, rhs) = (mesh.total_curvature(&omega)?, mesh.boundary_circulation(&omega)?);
        assert!((lhs - rhs).abs() < 1e-12, "wrapped Stokes: face holonomies sum to the boundary");
        assert_eq!((rhs / TAU).round() as i32, q.iter().sum::<i32>(), "boundary winding = charge");
        let any: Vec<f64> = mesh.edges().iter().map(|_| rng.range(-PI, PI)).collect();
        let defect = mesh.total_curvature(&any)? - mesh.boundary_circulation(&any)?;
        assert!(defect.abs() < 1e-12, "Theorem 5: Stokes for every antisymmetric 1-form");
        // Re-wrapped global gauge shift (Theorem 19) and orientation reversal (Theorems 4, 30).
        let c = rng.range(-50.0, 50.0);
        let shifted: Vec<f64> = phi.iter().map(|p| wrap_angle(p + c)).collect();
        assert_eq!(mesh.winding_numbers(&shifted)?, q, "gauge invariance of vortex charges");
        let flipped: Vec<[usize; 3]> = mesh.faces().iter().map(|&[i, j, k]| [i, k, j]).collect();
        let reversed = TriMesh::new(n, &flipped)?.winding_numbers(&phi)?;
        assert!(reversed.iter().zip(&q).all(|(r, o)| *r == -*o), "orientation flip negates charge");
        // Planar wave: every edge step is below pi, so no vortex (Theorem 7).
        let (kx, ky) = (rng.range(-1.0, 1.0), rng.range(-1.0, 1.0));
        let wave: Vec<f64> = xy.iter().map(|p| wrap_angle(kx * p[0] + ky * p[1] + c)).collect();
        assert!(mesh.winding_numbers(&wave)?.iter().all(|&w| w == 0), "planar wave is vortex-free");
        // Planted vortex at the centroid of one CCW face: that face alone winds +1.
        let f = rng.below(mesh.faces().len());
        let [a, b, d] = mesh.faces()[f];
        let centroid = |axis: usize| (xy[a][axis] + xy[b][axis] + xy[d][axis]) / 3.0;
        let (cx, cy) = (centroid(0), centroid(1));
        let vortex: Vec<f64> = xy.iter().map(|p| (p[1] - cy).atan2(p[0] - cx)).collect();
        let qv = mesh.winding_numbers(&vortex)?;
        assert!(qv[f] == 1 && qv.iter().filter(|&&w| w != 0).count() == 1, "planted vortex");
        // Closed surfaces have no boundary: total charge and total curvature vanish.
        for surface in &closed {
            let p: Vec<f64> = (0..surface.n_vertices()).map(|_| rng.range(-PI, PI)).collect();
            assert_eq!(surface.winding_numbers(&p)?.iter().sum::<i32>(), 0, "closed: zero charge");
            assert!(surface.total_curvature(&surface.d0_wrapped(&p)?)?.abs() < 1e-12);
        }
    }
    Ok(())
}

#[test]
fn deadspace_fail_closed_margins_and_floor_fuzz() -> TestResult {
    let mut rng = SplitMix64(0x5EED_0003);
    for _ in 0..N_BIO {
        let (k, f, vd, vt) = (rng.range(1.0, 500.0), rng.range(-0.5, 2.0), rng.range(0.0, 0.5), rng.range(0.0, 1.5));
        let p_min = rng.range(5.0, 60.0);
        let p = eq_paco2(k, f, vt, vd);
        assert_eq!(p.is_some(), f > 0.0 && vt > vd, "Lean eqPaCO2_some_iff / eqPaCO2_none_iff");
        if let Some(p) = p {
            assert!(p > 0.0 && p.is_finite(), "Theorem 13: every defined equilibrium is positive");
            let crit_vt = crit_tidal_volume(k, f, vd, p_min).ok_or("crit_vt")?;
            if (vt - crit_vt).abs() > 1e-9 * (1.0 + crit_vt.abs()) {
                assert_eq!(p >= p_min, vt <= crit_vt, "Theorem 15: floor iff V_T <= V_crit");
            }
            let crit_vd = crit_dead_space(k, f, vt, p_min).ok_or("crit_vd")?;
            if (vd - crit_vd).abs() > 1e-9 * (1.0 + crit_vd.abs()) {
                assert_eq!(p >= p_min, crit_vd <= vd, "Theorem 21: dead-space margin");
            }
            assert_eq!(floor_verdict(k, f, vt, vd, p_min), Some(p >= p_min), "verdict = floor test");
            let deeper = eq_paco2(k, f, vt + rng.range(1e-6, 0.5), vd).ok_or("deeper")?;
            assert!(deeper < p, "Theorem 14: a deeper breath lowers PaCO2");
        } else {
            assert_eq!(floor_verdict(k, f, vt, vd, p_min), None, "Theorem 19: no verdict at all");
        }
        let slot = rng.below(4);
        let mut args = [k, f.abs() + 0.1, vd + 0.6, vd];
        args[slot] = [f64::NAN, f64::INFINITY, f64::NEG_INFINITY][rng.below(3)];
        assert_eq!(eq_paco2(args[0], args[1], args[2], args[3]), None, "non-finite input fails closed");
        assert_eq!(eq_paco2(k, f.abs() + 0.1, vd - rng.range(0.0, 0.1), vd), None, "Theorem 9: V_T <= V_D");
        assert_eq!(eq_paco2(k, -f.abs(), vd + 0.3, vd), None, "Theorem 10: no breathing");
        // Theorem 23: bit-exact floor preservation for Euler and RK4 at 0 <= dt / tau <= 1.
        let steps = 1 + rng.below(64);
        let targets: Vec<f64> = (0..steps).map(|_| p_min + rng.range(0.0, 40.0)).collect();
        let c0 = p_min + rng.range(0.0, 40.0);
        let dt = rng.range(0.0, 1.0) * TAU_CO2_S;
        for scheme in [Scheme::Euler, Scheme::Rk4] {
            let traj = integrate(scheme, c0, &targets, dt, TAU_CO2_S).ok_or("integrate")?;
            assert!(traj.len() == steps + 1 && traj.iter().all(|&c| c >= p_min), "floor preserved");
        }
        assert_eq!(integrate(Scheme::Euler, c0, &targets, 2.0 * TAU_CO2_S, TAU_CO2_S), None, "dt > tau");
        let mut schedule = vec![Breath { f_hz: 0.25, vt: vd + 0.35 }; steps];
        let fine = simulate_breathing(Scheme::Euler, k, vd, &schedule, c0, 1.0, TAU_CO2_S)?;
        assert_eq!(fine.len(), steps + 1);
        let bad = rng.below(steps);
        schedule[bad].vt = vd;
        let refused = simulate_breathing(Scheme::Rk4, k, vd, &schedule, c0, 1.0, TAU_CO2_S);
        assert_eq!(refused, Err(BioError::NoEquilibrium { step: bad }), "dead-space step fails closed");
    }
    Ok(())
}

#[test]
fn fast_kriya_matches_lean_constants() -> TestResult {
    let (k, f, vd) = (863.0 / 4.0, 57.0 / 60.0, 0.15);
    let p = |vt: f64| eq_paco2(k, f, vt, vd).ok_or("no equilibrium");
    assert!(p(0.255)? > 24.0 && p(0.36)? < 24.0 && p(0.58)? < 24.0, "Theorem 16: shallow safe, deep breach");
    let cvt = crit_tidal_volume(k, f, vd, 24.0).ok_or("crit_vt")?;
    assert!((cvt - 8419.0 / 27360.0).abs() < 1e-15, "Theorem 20: V_crit = 8419/27360 L");
    let cvd = crit_dead_space(k, f, 0.255, 24.0).ok_or("crit_vd")?;
    assert!((cvd - 13309.0 / 136_800.0).abs() < 1e-15, "Theorem 22: margin = 13309/136800 L");
    assert_eq!(alveolar_equilibrium(0.95, 0.255), eq_paco2(863.0 * 0.25, 0.95, 0.255, 0.15));
    Ok(())
}

#[test]
fn reml_dl_invariance_and_bounds_fuzz() -> TestResult {
    let mut rng = SplitMix64(0x5EED_0004);
    for _ in 0..N_META {
        let k = 2 + rng.below(11);
        let spread = rng.range(0.0, 2.0);
        let y: Vec<f64> = (0..k).map(|_| spread * rng.range(-1.0, 1.0)).collect();
        let v: Vec<f64> = (0..k).map(|_| rng.range(0.01, 1.0)).collect();
        let (shift, scale) = (rng.range(-5.0, 5.0), rng.range(0.5, 2.0));
        let mut order: Vec<usize> = (0..k).collect();
        for i in (1..k).rev() {
            order.swap(i, rng.below(i + 1));
        }
        let (yp, vp): (Vec<f64>, Vec<f64>) = order.iter().map(|&i| (y[i], v[i])).unzip();
        let ys: Vec<f64> = y.iter().map(|x| x + shift).collect();
        let (yc, vc): (Vec<f64>, Vec<f64>) = y.iter().zip(&v).map(|(a, b)| (a * scale, b * scale * scale)).unzip();
        let (lo, hi) = y.iter().fold((f64::INFINITY, f64::NEG_INFINITY), |(l, h), &x| (l.min(x), h.max(x)));
        for method in [Method::DerSimonianLaird, Method::Reml] {
            let r = random_effects(&y, &v, method)?;
            assert!(r.tau2 >= 0.0 && r.q >= 0.0 && r.se > 0.0, "tau^2 >= 0, Q >= 0, se > 0");
            assert!((0.0..=100.0).contains(&r.i2), "I^2 in [0, 100]");
            assert!((lo - 1e-12..=hi + 1e-12).contains(&r.mu), "pooled mean inside the cohort hull");
            let rp = random_effects(&yp, &vp, method)?;
            close(rp.tau2, r.tau2, "permutation: tau^2")?;
            close(rp.mu, r.mu, "permutation: mu")?;
            let rs = random_effects(&ys, &v, method)?;
            close(rs.tau2, r.tau2, "shift: tau^2 invariant")?;
            close(rs.mu, r.mu + shift, "shift: mu equivariant")?;
            close(rs.i2, r.i2, "shift: I^2 invariant")?;
            let rc = random_effects(&yc, &vc, method)?;
            close(rc.tau2, r.tau2 * scale * scale, "scale: tau^2 ~ s^2")?;
            close(rc.mu, r.mu * scale, "scale: mu ~ s")?;
            close(rc.z, r.z, "scale: z invariant")?;
            close(rc.i2, r.i2, "scale: I^2 invariant")?;
            if method == Method::Reml && r.tau2 > 1e-8 {
                let w: Vec<f64> = v.iter().map(|vi| (vi + r.tau2).recip()).collect();
                let (sw, sw2) = (w.iter().sum::<f64>(), w.iter().map(|x| x * x).sum::<f64>());
                let score: f64 = w.iter().zip(&y).map(|(wi, yi)| wi * wi * (yi - r.mu).powi(2)).sum();
                close(score, sw - sw2 / sw, "REML score equation holds at the optimum")?;
            }
        }
        let same = vec![spread; k];
        for method in [Method::DerSimonianLaird, Method::Reml] {
            let r = random_effects(&same, &v, method)?;
            assert_eq!((r.tau2, r.i2), (0.0, 0.0), "identical cohorts: zero heterogeneity");
        }
        let (p, alpha) = (rng.range(-0.02, 0.12), rng.range(1e-3, 0.1));
        let pp = simonsohn_pp(p, alpha);
        assert_eq!(pp.is_some(), (0.0..alpha).contains(&p), "Lean simonsohnPPGuarded domain");
        if let Some(x) = pp {
            assert!((0.0..1.0).contains(&x), "Theorem 12: guarded pp in [0, 1)");
        }
    }
    Ok(())
}

#[test]
fn meta_guards_fail_closed() {
    fn reml(y: &[f64], v: &[f64]) -> Option<MetaError> {
        random_effects(y, v, Method::Reml).err()
    }
    assert_eq!(reml(&[0.1, 0.2], &[0.1, 0.0]), Some(MetaError::NonPositiveVariance { index: 1 }));
    assert_eq!(reml(&[0.1, 0.2], &[-0.1, 0.1]), Some(MetaError::NonPositiveVariance { index: 0 }));
    assert_eq!(reml(&[0.1, f64::NAN], &[0.1, 0.1]), Some(MetaError::NonFinite { index: 1 }));
    assert_eq!(reml(&[0.1, 0.2], &[0.1, f64::INFINITY]), Some(MetaError::NonFinite { index: 1 }));
    assert_eq!(reml(&[0.1], &[0.1]), Some(MetaError::TooFewCohorts { k: 1 }));
    assert_eq!(reml(&[0.1, 0.2], &[0.1]), Some(MetaError::LengthMismatch { effects: 2, variances: 1 }));
    let subnormal = f64::MIN_POSITIVE / 1024.0;
    assert_eq!(reml(&[0.1, 0.2], &[subnormal, 0.1]), Some(MetaError::DegenerateWeights));
    assert_eq!((hedges_g_paired(2.0, 2), hedges_g_paired(f64::NAN, 10)), (None, None), "n >= 3, finite t");
    assert!(hedges_g_paired(2.0, 10).is_some_and(|(g, v)| g > 0.0 && v > 0.1));
    let table = [(0.0, 0.05, true), (0.049, 0.05, true), (0.05, 0.05, false), (-0.01, 0.05, false), (f64::NAN, 0.05, false), (0.01, -0.05, false)];
    for (p, alpha, defined) in table {
        assert_eq!(simonsohn_pp(p, alpha).is_some(), defined, "Lean simonsohnPPGuarded domain");
    }
}
