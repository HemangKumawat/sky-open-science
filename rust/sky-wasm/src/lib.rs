//! Zero-`unsafe`-block WebAssembly (`wasm32-unknown-unknown`) browser kernel wrapping `sky-core`.
//!
//! All mathematical computation lives in `#![forbid(unsafe_code)]` crate `sky-core`; this
//! thin `cdylib` shim allows `unsafe_code` strictly on the `#[no_mangle]` ABI export attributes.
#![deny(unsafe_code)]

use std::sync::{Mutex, OnceLock};

use sky_core::biophysics::{alveolar_ventilation, crit_tidal_volume, eq_paco2};
use sky_core::cartan_dec::TriMesh;
use sky_core::meta_reml::{random_effects, simonsohn_pp, Method};

/// Exact physiological constant `K = 863 * 0.25` (L/min * mmHg) from `simulate_sky_dynamics.py`.
const K_CO2: f64 = 863.0 * 0.25;

#[derive(Default)]
struct Scratch {
    ys: Vec<f64>,
    vs: Vec<f64>,
    faces: Vec<[usize; 3]>,
    phases: Vec<f64>,
    out: [f64; 16],
}

fn scratch() -> &'static Mutex<Scratch> {
    static BUF: OnceLock<Mutex<Scratch>> = OnceLock::new();
    BUF.get_or_init(|| Mutex::new(Scratch::default()))
}

fn with_scratch<R>(default: R, f: impl FnOnce(&mut Scratch) -> R) -> R {
    match scratch().lock() {
        Ok(mut guard) => f(&mut guard),
        Err(_) => default,
    }
}

/// Read output slot `idx` (`0..16`) populated by the most recent WASM kernel call.
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_out_get(idx: u32) -> f64 {
    with_scratch(f64::NAN, |s| s.out.get(idx as usize).copied().unwrap_or(f64::NAN))
}

/// Steady-state arterial PaCO2 (mmHg) at cadence `f_hz`, tidal volume `vt` (L), dead space `vd` (L).
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_eq_paco2(f_hz: f64, vt: f64, vd: f64) -> f64 {
    eq_paco2(K_CO2, f_hz, vt, vd).unwrap_or(f64::NAN)
}

/// Alveolar ventilation V_A (L/min) = 60 * f_hz * max(0, vt - vd).
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_alveolar_ventilation(f_hz: f64, vt: f64, vd: f64) -> f64 {
    alveolar_ventilation(f_hz, vt, vd)
}

/// Critical alkalosis tidal-volume ceiling `V_crit` (L) for floor `p_min` (mmHg).
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_crit_vt(f_hz: f64, vd: f64, p_min: f64) -> f64 {
    crit_tidal_volume(K_CO2, f_hz, vd, p_min).unwrap_or(f64::NAN)
}

/// High-altitude Alveolar Gas Equation `PAO2` (mmHg) at elevation `alt_m` (ISA barometric law, FiO2=0.2093, RQ=0.82).
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_altitude_pao2(alt_m: f64, f_hz: f64, vt: f64, vd: f64) -> f64 {
    let Some(paco2) = eq_paco2(K_CO2, f_hz, vt, vd) else {
        return f64::NAN;
    };
    if !alt_m.is_finite() || alt_m < -500.0 || alt_m > 9000.0 {
        return f64::NAN;
    }
    let pb = 760.0 * (1.0 - 2.25577e-5 * alt_m).powf(5.25588);
    let pio2 = 0.2093 * (pb - 47.0);
    pio2 - paco2 / 0.82
}

/// Simonsohn continuous P-curve pp-value (`p / alpha`) for Guard G16.
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_simonsohn_pp(p: f64, alpha: f64) -> f64 {
    simonsohn_pp(p, alpha).unwrap_or(f64::NAN)
}

/// Clear buffered `(effect, se)` pairs for REML/DL meta-analysis.
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_reml_clear() {
    with_scratch((), |s| {
        s.ys.clear();
        s.vs.clear();
    });
}

/// Push one cohort `(effect_y, se)` pair into the REML buffer (stores `v = se^2`).
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_reml_push(y: f64, se: f64) {
    with_scratch((), |s| {
        s.ys.push(y);
        s.vs.push(se * se);
    });
}

/// Run random-effects meta-analysis (`use_reml != 0` -> REML, else DerSimonian-Laird).
/// Returns `1` on success (`out[0..7] = [mu, se, z, tau2, q, i2, k]`), `0` on fail-closed error.
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_reml_run(use_reml: i32) -> i32 {
    with_scratch(0, |s| {
        let method = if use_reml != 0 {
            Method::Reml
        } else {
            Method::DerSimonianLaird
        };
        match random_effects(&s.ys, &s.vs, method) {
            Ok(res) => {
                s.out[0] = res.mu;
                s.out[1] = res.se;
                s.out[2] = res.z;
                s.out[3] = res.tau2;
                s.out[4] = res.q;
                s.out[5] = res.i2;
                s.out[6] = res.k as f64;
                1
            }
            Err(_) => {
                s.out.fill(f64::NAN);
                0
            }
        }
    })
}

/// Clear buffered triangle faces and electrode phases for Cartan-DEC evaluation.
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_dec_clear() {
    with_scratch((), |s| {
        s.faces.clear();
        s.phases.clear();
    });
}

/// Push one coherently oriented CCW triangle face `(v0, v1, v2)`.
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_dec_push_face(v0: u32, v1: u32, v2: u32) {
    with_scratch((), |s| s.faces.push([v0 as usize, v1 as usize, v2 as usize]));
}

/// Push one electrode phase `phi` (radians).
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_dec_push_phase(phi: f64) {
    with_scratch((), |s| s.phases.push(phi));
}

/// Evaluate exact `sky-core` Cartan-DEC winding numbers, vortex density, chirality,
/// Discrete Stokes residual, Euler characteristic, and Betti numbers over `n_vertices`.
/// Returns `1` on success (`out[0..9] = [vortex_density, n_vortices, net_chirality,
/// stokes_residual, n_faces, n_edges, euler_chi, b0, b1]`), `0` on fail-closed error.
#[allow(unsafe_code)]
#[no_mangle]
pub extern "C" fn wasm_dec_run(n_vertices: u32) -> i32 {
    with_scratch(0, |s| {
        let Ok(mesh) = TriMesh::new(n_vertices as usize, &s.faces) else {
            s.out.fill(f64::NAN);
            return 0;
        };
        let Ok(omega) = mesh.d0_wrapped(&s.phases) else {
            s.out.fill(f64::NAN);
            return 0;
        };
        let Ok(windings) = mesh.winding_numbers(&s.phases) else {
            s.out.fill(f64::NAN);
            return 0;
        };
        let Ok(tot_curv) = mesh.total_curvature(&omega) else {
            s.out.fill(f64::NAN);
            return 0;
        };
        let Ok(bnd_circ) = mesh.boundary_circulation(&omega) else {
            s.out.fill(f64::NAN);
            return 0;
        };
        let n_faces = windings.len();
        let n_vort = windings.iter().filter(|&&q| q != 0).count();
        let chirality: i32 = windings.iter().sum();
        let betti = mesh.betti();
        s.out[0] = if n_faces > 0 { n_vort as f64 / n_faces as f64 } else { 0.0 };
        s.out[1] = n_vort as f64;
        s.out[2] = chirality as f64;
        s.out[3] = (tot_curv - bnd_circ).abs();
        s.out[4] = n_faces as f64;
        s.out[5] = mesh.edges().len() as f64;
        s.out[6] = mesh.euler_characteristic() as f64;
        s.out[7] = betti[0] as f64;
        s.out[8] = betti[1] as f64;
        1
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn wasm_exports_match_sky_core_invariants() {
        let p_safe = wasm_eq_paco2(0.95, 0.255, 0.15);
        let p_breach = wasm_eq_paco2(0.95, 0.36, 0.15);
        assert!(p_safe > 34.0 && p_breach < 24.0);
        assert!(wasm_altitude_pao2(3500.0, 0.95, 0.255, 0.15) < 50.0);
        assert!(wasm_altitude_pao2(3500.0, 0.95, 0.285, 0.15) > 50.0);

        wasm_reml_clear();
        wasm_reml_push(0.40, 0.12);
        wasm_reml_push(0.38, 0.14);
        wasm_reml_push(0.42, 0.15);
        assert_eq!(wasm_reml_run(1), 1);
        assert!((wasm_out_get(0) - 0.399).abs() < 0.02);

        // Single triangle vortex: phases 0, 2pi/3, 4pi/3 -> exact q = +1, Stokes residual ~ 0
        wasm_dec_clear();
        wasm_dec_push_face(0, 1, 2);
        wasm_dec_push_phase(0.0);
        wasm_dec_push_phase(2.0 * std::f64::consts::PI / 3.0);
        wasm_dec_push_phase(4.0 * std::f64::consts::PI / 3.0);
        assert_eq!(wasm_dec_run(3), 1);
        assert_eq!(wasm_out_get(1), 1.0);
        assert_eq!(wasm_out_get(2), 1.0);
        assert!(wasm_out_get(3) < 1e-12);
    }
}
