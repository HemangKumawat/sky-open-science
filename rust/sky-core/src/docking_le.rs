//! Structural pharmacology & MM-GBSA free-energy guards: decoy-box selectivity `ddG`,
//! heavy-atom Ligand Efficiency `LE`, multi-replica MM-GBSA variance decomposition
//! (Law of Total Variance), Welch two-sample `t`-test, and `LE_GBSA` compact-lead dominance.
//!
//! Engine: `code/phytochem_docking/run_f8_mmgbsa_binding_free_energy.py`. Lean specs:
//! `proof/MetaAndConfoundGuards.lean` (Guard G20), `proof/SingleCellAndFreeEnergyGuards.lean`
//! (Guard G29), and `proof/DiscreteHelmholtzAndMR.lean` (`law_of_total_variance_replicas`).

use std::fmt;

use crate::forensic_stats::student_t_two_sided_p;

/// Fail-closed refusals for docking selectivity and MM-GBSA analysis.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum DockingError {
    /// An input floating-point value is NaN or infinite.
    NonFinite,
    /// Heavy-atom count is zero (Ligand Efficiency division by zero).
    ZeroHeavyAtoms,
    /// Empty replica list, empty replica, or fewer than 2 snapshots for variance/Welch tests.
    InsufficientSamples,
    /// Both samples have zero variance, making the Welch standard error zero.
    ZeroVariance,
    /// Numerical failure computing Welch degrees of freedom or Student `t` p-value.
    NumericalFailure,
}

impl fmt::Display for DockingError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "docking-le guard refused input: {self:?}")
    }
}

impl std::error::Error for DockingError {}

/// Free-energy Ligand Efficiency dominance comparison between ligands A and B.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct LeDominanceResult {
    /// Ligand Efficiency of ligand A (`-dg_a / n_heavy_a`, kcal/mol/heavy atom).
    pub le_a: f64,
    /// Ligand Efficiency of ligand B (`-dg_b / n_heavy_b`, kcal/mol/heavy atom).
    pub le_b: f64,
    /// Difference `le_a - le_b`.
    pub delta_le: f64,
    /// Exact cross-multiplied Lean criterion `(-dg_a) * n_heavy_b > (-dg_b) * n_heavy_a`.
    pub a_dominates_b: bool,
}

/// Multi-replica MM-GBSA pooled free-energy and ANOVA variance decomposition summary.
#[derive(Debug, Clone, PartialEq)]
pub struct MmgbsaReplicaSummary {
    /// Pooled mean binding free energy across all snapshots (kcal/mol).
    pub pooled_mean: f64,
    /// Pooled sample standard deviation (`ddof = 1`, kcal/mol).
    pub pooled_sd: f64,
    /// Inter-replica standard error of the mean across independent replicas (`0.0` for 1 replica).
    pub replica_sem: f64,
    /// Free-energy Ligand Efficiency `-pooled_mean / n_heavy` (kcal/mol/heavy atom).
    pub le_gbsa: f64,
    /// Mean binding free energy of each individual replica.
    pub replica_means: Vec<f64>,
    /// Within-replica sum of squares `sum_r sum_j (x_{r,j} - mu_r)^2`.
    pub ss_within: f64,
    /// Between-replica sum of squares `sum_r n_r (mu_r - mu_all)^2`.
    pub ss_between: f64,
    /// Total pooled sum of squares `sum_i (x_i - mu_all)^2 = ss_within + ss_between`.
    pub ss_total: f64,
    /// Total number of snapshots across all replicas.
    pub n_snapshots: usize,
    /// Number of independent replicas.
    pub n_replicas: usize,
}

/// Welch two-sample unequal-variance `t`-test result.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct WelchTestResult {
    /// Difference of sample means `mean_a - mean_b`.
    pub delta_mean: f64,
    /// Welch `t`-statistic.
    pub t_stat: f64,
    /// Welch-Satterthwaite effective degrees of freedom.
    pub df: f64,
    /// Exact two-sided Student's `t` p-value.
    pub p_value: f64,
}

/// Guard G20 decoy-box selectivity `ddG = dG_pocket - dG_decoy` (kcal/mol).
/// More negative values indicate stronger pocket-specific binding over surface stickiness.
pub fn decoy_selectivity(dg_pocket: f64, dg_decoy: f64) -> Result<f64, DockingError> {
    if !(dg_pocket.is_finite() && dg_decoy.is_finite()) {
        return Err(DockingError::NonFinite);
    }
    let ddg = dg_pocket - dg_decoy;
    if !ddg.is_finite() {
        return Err(DockingError::NonFinite);
    }
    Ok(ddg)
}

/// Heavy-atom Ligand Efficiency `LE = -dG_bind / N_heavy` (kcal/mol per heavy atom).
pub fn le_bind(dg_bind: f64, n_heavy: usize) -> Result<f64, DockingError> {
    if !dg_bind.is_finite() {
        return Err(DockingError::NonFinite);
    }
    if n_heavy == 0 {
        return Err(DockingError::ZeroHeavyAtoms);
    }
    let le = -dg_bind / (n_heavy as f64);
    if !le.is_finite() {
        return Err(DockingError::NonFinite);
    }
    Ok(le)
}

/// Guard G29 / Frontier F8 Free-Energy Ligand Efficiency dominance test
/// (Lean `SingleCellAndFreeEnergyGuards.le_gbsa_compact_dominance`).
pub fn le_gbsa_dominance(
    dg_a: f64,
    n_heavy_a: usize,
    dg_b: f64,
    n_heavy_b: usize,
) -> Result<LeDominanceResult, DockingError> {
    let le_a = le_bind(dg_a, n_heavy_a)?;
    let le_b = le_bind(dg_b, n_heavy_b)?;
    let lhs = (-dg_a) * (n_heavy_b as f64);
    let rhs = (-dg_b) * (n_heavy_a as f64);
    if !(lhs.is_finite() && rhs.is_finite()) {
        return Err(DockingError::NonFinite);
    }
    Ok(LeDominanceResult {
        le_a,
        le_b,
        delta_le: le_a - le_b,
        a_dominates_b: lhs > rhs,
    })
}

/// Multi-replica MM-GBSA pooled mean, pooled SD, inter-replica SEM, `LE_GBSA`, and exact
/// Law of Total Variance decomposition (`ss_total = ss_within + ss_between`).
pub fn mmgbsa_multi_replica(
    replicas: &[&[f64]],
    n_heavy: usize,
) -> Result<MmgbsaReplicaSummary, DockingError> {
    if n_heavy == 0 {
        return Err(DockingError::ZeroHeavyAtoms);
    }
    if replicas.is_empty() || replicas.iter().any(|r| r.is_empty()) {
        return Err(DockingError::InsufficientSamples);
    }
    let mut n_snapshots = 0usize;
    let mut grand_sum = 0.0;
    let mut replica_means = Vec::with_capacity(replicas.len());

    for &rep in replicas {
        if rep.iter().any(|x| !x.is_finite()) {
            return Err(DockingError::NonFinite);
        }
        let s: f64 = rep.iter().sum();
        if !s.is_finite() {
            return Err(DockingError::NonFinite);
        }
        replica_means.push(s / (rep.len() as f64));
        grand_sum += s;
        n_snapshots += rep.len();
    }
    if n_snapshots < 2 {
        return Err(DockingError::InsufficientSamples);
    }
    let pooled_mean = grand_sum / (n_snapshots as f64);
    let mut ss_within = 0.0;
    let mut ss_between = 0.0;
    let mut ss_total = 0.0;

    for (&rep, &mu_r) in replicas.iter().zip(&replica_means) {
        ss_between += (rep.len() as f64) * (mu_r - pooled_mean).powi(2);
        for &x in rep {
            ss_within += (x - mu_r).powi(2);
            ss_total += (x - pooled_mean).powi(2);
        }
    }
    let pooled_sd = (ss_total / ((n_snapshots - 1) as f64)).sqrt();
    let n_replicas = replicas.len();
    let replica_sem = if n_replicas >= 2 {
        let mean_of_means: f64 = replica_means.iter().sum::<f64>() / (n_replicas as f64);
        let rep_var: f64 = replica_means
            .iter()
            .map(|&m| (m - mean_of_means).powi(2))
            .sum::<f64>()
            / ((n_replicas - 1) as f64);
        (rep_var / (n_replicas as f64)).sqrt()
    } else {
        0.0
    };
    let le_gbsa = le_bind(pooled_mean, n_heavy)?;
    if !([pooled_mean, pooled_sd, replica_sem, ss_within, ss_between, ss_total]
        .iter()
        .all(|v| v.is_finite()))
    {
        return Err(DockingError::NonFinite);
    }

    Ok(MmgbsaReplicaSummary {
        pooled_mean,
        pooled_sd,
        replica_sem,
        le_gbsa,
        replica_means,
        ss_within,
        ss_between,
        ss_total,
        n_snapshots,
        n_replicas,
    })
}

/// Welch unequal-variance two-sample `t`-test (matching `scipy.stats.ttest_ind(..., equal_var=False)`).
pub fn welch_t_test(sample_a: &[f64], sample_b: &[f64]) -> Result<WelchTestResult, DockingError> {
    if sample_a.len() < 2 || sample_b.len() < 2 {
        return Err(DockingError::InsufficientSamples);
    }
    if sample_a.iter().any(|x| !x.is_finite()) || sample_b.iter().any(|x| !x.is_finite()) {
        return Err(DockingError::NonFinite);
    }
    let na = sample_a.len() as f64;
    let nb = sample_b.len() as f64;
    let ma = sample_a.iter().sum::<f64>() / na;
    let mb = sample_b.iter().sum::<f64>() / nb;
    let va = sample_a.iter().map(|&x| (x - ma).powi(2)).sum::<f64>() / (na - 1.0);
    let vb = sample_b.iter().map(|&x| (x - mb).powi(2)).sum::<f64>() / (nb - 1.0);
    let se_a2 = va / na;
    let se_b2 = vb / nb;
    let se2 = se_a2 + se_b2;
    if !se2.is_finite() || se2 <= 0.0 {
        return Err(DockingError::ZeroVariance);
    }
    let delta_mean = ma - mb;
    let t_stat = delta_mean / se2.sqrt();
    let df_denom = (se_a2 * se_a2) / (na - 1.0) + (se_b2 * se_b2) / (nb - 1.0);
    if !df_denom.is_finite() || df_denom <= 0.0 {
        return Err(DockingError::NumericalFailure);
    }
    let df = (se2 * se2) / df_denom;
    let p_value = student_t_two_sided_p(t_stat, df).ok_or(DockingError::NumericalFailure)?;
    Ok(WelchTestResult { delta_mean, t_stat, df, p_value })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn docking_and_mmgbsa_exact_identities() {
        assert!(decoy_selectivity(-9.0, -5.5).is_ok_and(|d| (d - (-3.5)).abs() < 1e-12));
        assert!(le_bind(-24.0, 20).is_ok_and(|le| (le - 1.2).abs() < 1e-12));
        assert!(le_gbsa_dominance(-24.0, 20, -28.0, 28).is_ok_and(|r| r.a_dominates_b));
        // Two equal-sized replicas [-20, -22] (mean -21) and [-24, -26] (mean -25) => grand -23
        // ss_within = 2 + 2 = 4, ss_between = 2*4 + 2*4 = 16, ss_total = 20, rep_sem = |(-21)-(-25)|/2 = 2
        let sum = mmgbsa_multi_replica(&[&[-20.0, -22.0], &[-24.0, -26.0]], 20);
        assert!(sum.is_ok());
        if let Ok(s) = sum {
            assert!((s.pooled_mean - (-23.0)).abs() < 1e-12);
            assert!((s.ss_within - 4.0).abs() < 1e-12);
            assert!((s.ss_between - 16.0).abs() < 1e-12);
            assert!((s.ss_total - 20.0).abs() < 1e-12);
            assert!((s.replica_sem - 2.0).abs() < 1e-12);
        }
    }
}
