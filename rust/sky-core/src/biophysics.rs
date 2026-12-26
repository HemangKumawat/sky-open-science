//! Alveolar dead-space gas exchange and floor-preserving PaCO2 relaxation.
//!
//! Lean spec: `proof/BiophysicsDeadspace.lean`; engine: `code/biophysics/simulate_sky_dynamics.py`.
//! Bulk-flow model `V_A = 60 f (V_T - V_D)`. Without breathing, or at or below dead space, there
//! is no equilibrium (`None`), never the total quotient `K / 0`, which Lean reads as `0` (false
//! hypocapnia) and IEEE-754 as `inf`. Every verdict is conditional on the bulk-flow model, which
//! ignores convective dispersion and pendelluft near `V_D`.

use std::fmt;

/// Anatomical dead space `V_D` (L).
pub const DEAD_SPACE_L: f64 = 0.15;
/// Resting metabolic CO2 production `V_CO2` (L/min).
pub const VCO2_L_PER_MIN: f64 = 0.25;
/// PaCO2 conversion constant (mmHg), so that `K = 863 * V_CO2`.
pub const PACO2_CONST: f64 = 863.0;
/// Arterial-tissue CO2 equilibration time constant `tau` (s).
pub const TAU_CO2_S: f64 = 35.0;
/// Tetany / vasospasm floor `P_min` (mmHg).
pub const TETANY_FLOOR_MMHG: f64 = 24.0;

fn all_finite(xs: &[f64]) -> bool {
    xs.iter().all(|x| x.is_finite())
}

/// Lean `alveolarVent`: alveolar ventilation (L/min), exactly `0` at or below dead space.
pub fn alveolar_ventilation(f_hz: f64, vt: f64, vd: f64) -> f64 {
    if vt <= vd {
        0.0
    } else {
        60.0 * f_hz * (vt - vd)
    }
}

/// Lean `eqPaCO2`: steady-state PaCO2 `K / V_A` (mmHg). `Some` iff every input is finite, `f > 0`
/// and `V_T > V_D` (Lean `eqPaCO2_some_iff`, `eqPaCO2_none_iff`) and the quotient is
/// representable: overflow, or underflow that would erase the sign of `K`, fails closed.
pub fn eq_paco2(k: f64, f_hz: f64, vt: f64, vd: f64) -> Option<f64> {
    if !all_finite(&[k, f_hz, vt, vd]) || f_hz <= 0.0 || vt <= vd {
        return None;
    }
    let va = alveolar_ventilation(f_hz, vt, vd);
    let p = k / va;
    (va.is_finite() && va > 0.0 && p.is_finite() && (p > 0.0) == (k > 0.0)).then_some(p)
}

/// Engine `alveolar_equilibrium` at the published constants (`K = 863 * 0.25`, `V_D = 0.15 L`).
pub fn alveolar_equilibrium(f_hz: f64, vt: f64) -> Option<f64> {
    eq_paco2(PACO2_CONST * VCO2_L_PER_MIN, f_hz, vt, DEAD_SPACE_L)
}

/// `K / (60 f P_min)`: the tidal volume above dead space at which PaCO2 equals `P_min`.
fn floor_volume(k: f64, f_hz: f64, p_min: f64) -> Option<f64> {
    if !all_finite(&[k, f_hz, p_min]) || f_hz <= 0.0 || p_min <= 0.0 {
        return None;
    }
    let m = k / (60.0 * f_hz * p_min);
    m.is_finite().then_some(m)
}

/// Lean `critTidalVolume`: `V_D + K / (60 f P_min)`. Above dead space the floor holds iff
/// `V_T` is at most this value (Lean `safety_floor_iff_crit_vt`).
pub fn crit_tidal_volume(k: f64, f_hz: f64, vd: f64, p_min: f64) -> Option<f64> {
    let c = vd + floor_volume(k, f_hz, p_min)?;
    c.is_finite().then_some(c)
}

/// Lean `critDeadSpace`: `V_T - K / (60 f P_min)`. The floor holds iff effective dead space is
/// at least this value (Lean `safety_floor_iff_crit_deadspace`).
pub fn crit_dead_space(k: f64, f_hz: f64, vt: f64, p_min: f64) -> Option<f64> {
    let c = vt - floor_volume(k, f_hz, p_min)?;
    c.is_finite().then_some(c)
}

/// Safety verdict `PaCO2 >= P_min`; `None` (no verdict) whenever [`eq_paco2`] is `None` or
/// `P_min` is not finite (Lean `deadspace_has_no_verdict`).
pub fn floor_verdict(k: f64, f_hz: f64, vt: f64, vd: f64, p_min: f64) -> Option<bool> {
    eq_paco2(k, f_hz, vt, vd).filter(|_| p_min.is_finite()).map(|p| p >= p_min)
}

/// Explicit one-step scheme for `dc/dt = (p_eq - c) / tau` with a zero-order-hold target.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Scheme {
    /// Forward Euler with gain `lambda = dt / tau` (Lean `eulerStep`).
    Euler,
    /// Classical RK4: exactly an Euler step with gain `1 - R(-lambda)`.
    Rk4,
}

/// Lean `eulerStep`: `c + (p_eq - c) * lambda`; `None` unless `0 <= lambda <= 1` and every input
/// is finite. The exact convex combination lies in `[min(c, p_eq), max(c, p_eq)]`; clamping the
/// rounded value to that hull makes `eulerStep_preserves_floor` hold bit-exactly in `f64`.
pub fn euler_step(lambda: f64, c: f64, p_eq: f64) -> Option<f64> {
    if !(all_finite(&[lambda, c, p_eq]) && (0.0..=1.0).contains(&lambda)) {
        return None;
    }
    let next = c + (p_eq - c) * lambda;
    if next.is_finite() {
        Some(next.clamp(c.min(p_eq), c.max(p_eq)))
    } else {
        None
    }
}

/// RK4 step for the linear relaxation with constant target. With `R(z) = 1 + z + z^2/2 + z^3/6 +
/// z^4/24` the step is `c + (p_eq - c)(1 - R(-lambda))`, and `1 - R(-lambda)` lies in
/// `[0, 0.625]` for `lambda` in `[0, 1]`, so the Lean floor theorem applies unchanged.
pub fn rk4_step(lambda: f64, c: f64, p_eq: f64) -> Option<f64> {
    if !(0.0..=1.0).contains(&lambda) {
        return None;
    }
    let z = -lambda;
    let r = 1.0 + z * (1.0 + z * (0.5 + z * (1.0 / 6.0 + z / 24.0)));
    euler_step(1.0 - r, c, p_eq)
}

/// Integrates PaCO2 over zero-order-hold targets: returns `targets.len() + 1` states from `c0`,
/// or `None` if any guard fails (`dt > tau` included, the engine's `dt <= tau_co2`). If `c0` and
/// every target are at least `P_min`, every returned state is too.
pub fn integrate(scheme: Scheme, c0: f64, targets: &[f64], dt: f64, tau: f64) -> Option<Vec<f64>> {
    let valid = c0.is_finite() && dt.is_finite() && tau.is_finite() && dt >= 0.0 && tau > 0.0;
    if !valid {
        return None;
    }
    let lambda = dt / tau;
    let step: fn(f64, f64, f64) -> Option<f64> = match scheme {
        Scheme::Euler => euler_step,
        Scheme::Rk4 => rk4_step,
    };
    let mut c = c0;
    let mut states = vec![c0];
    for &p in targets {
        c = step(lambda, c, p)?;
        states.push(c);
    }
    Some(states)
}

/// One zero-order-hold breathing segment.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct Breath {
    /// Respiratory frequency (Hz).
    pub f_hz: f64,
    /// Tidal volume (L).
    pub vt: f64,
}

/// Why a breathing simulation refused to produce a trajectory.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum BioError {
    /// The step has no equilibrium (apnea or `V_T <= V_D`): the model gives no verdict.
    NoEquilibrium {
        /// Index of the refused step.
        step: usize,
    },
    /// `c0`, `dt` or `tau` violates the integrator guards (finite, `0 <= dt / tau <= 1`).
    InvalidIntegration,
}

impl fmt::Display for BioError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NoEquilibrium { step } => {
                write!(f, "no PaCO2 equilibrium at step {step} (apnea or V_T <= V_D)")
            }
            Self::InvalidIntegration => f.write_str("integrator guard: need finite inputs, 0 <= dt/tau <= 1"),
        }
    }
}

impl std::error::Error for BioError {}

/// Simulates PaCO2 over `schedule` at constant `K` and `V_D`. Refuses at the first step without
/// an equilibrium instead of inventing one (the engine floors `V_A` at 0.30 L/min instead).
pub fn simulate_breathing(
    scheme: Scheme,
    k: f64,
    vd: f64,
    schedule: &[Breath],
    c0: f64,
    dt: f64,
    tau: f64,
) -> Result<Vec<f64>, BioError> {
    let targets = schedule
        .iter()
        .enumerate()
        .map(|(step, b)| eq_paco2(k, b.f_hz, b.vt, vd).ok_or(BioError::NoEquilibrium { step }))
        .collect::<Result<Vec<f64>, BioError>>()?;
    integrate(scheme, c0, &targets, dt, tau).ok_or(BioError::InvalidIntegration)
}
