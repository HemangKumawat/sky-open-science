//! `sky-core`: std-only, `unsafe`-free scientific kernels of `sky-open-science`. Each module
//! mirrors kernel-checked Lean 4 specifications in `proof/` and fails closed (`Option` /
//! `Result`) wherever the Lean definition is partial or carries a hypothesis.
//!
//! | module | Lean spec | Python engine |
//! |---|---|---|
//! | [`cartan_dec`] | `CartanDecTopology.lean`, `DiscreteHelmholtzAndMR.lean` | `code/eeg_topology/cartan_dec_eeg_engine.py` |
//! | [`biophysics`] | `BiophysicsDeadspace.lean`, `HighAltitudeGasExchange.lean` | `code/biophysics/simulate_sky_dynamics.py` |
//! | [`meta_reml`] | `MetaAndConfoundGuards.lean`, `ForensicStatsAndDeconv.lean` | `code/blood_genomics/meta_gene_level_reml_6cohort.py` |
//! | [`deconvolution`] | `DeconvolutionConfoundGuard.lean`, `ForensicStatsAndDeconv.lean` | `code/blood_genomics/audit_f1_blood_deconvolution_N709.py` |
//! | [`mr_coloc`] | `MendelianRandomizationGuards.lean`, `DiscreteHelmholtzAndMR.lean` | `code/blood_genomics/run_f5_twosample_cis_mr.py` |
//! | [`forensic_stats`] | `ForensicStatsAndDeconv.lean`, `MetaAndConfoundGuards.lean` | `code/meta_epidemiology/run_full_285_corpus_meta_audit.py` |
//! | [`docking_le`] | `SingleCellAndFreeEnergyGuards.lean`, `DiscreteHelmholtzAndMR.lean` | `code/phytochem_docking/run_f8_mmgbsa_binding_free_energy.py` |
//!
//! Boundary: the Lean theorems are over `Int` / `Rat`; this crate implements the same
//! definitions in `f64`. Floating-point agreement is established by the seeded property traces
//! in `tests/lean_physics_fuzz.rs` and `tests/v3_property_fuzz.rs`, not by proof.
#![forbid(unsafe_code)]

pub mod biophysics;
pub mod cartan_dec;
pub mod deconvolution;
pub mod docking_le;
pub mod forensic_stats;
pub mod meta_reml;
pub mod mr_coloc;

pub use biophysics::{eq_paco2, integrate, BioError, Breath, Scheme};
pub use cartan_dec::{wrap_angle, wrap_edge, DecError, TriMesh};
pub use deconvolution::{
    deconvolve_simplex, nnls_solve, uncentered_ols_intercept, DeconvError, NnlsResult,
    SimplexResult, UncenteredOlsResult,
};
pub use docking_le::{
    decoy_selectivity, le_bind, le_gbsa_dominance, mmgbsa_multi_replica, welch_t_test,
    DockingError, LeDominanceResult, MmgbsaReplicaSummary, WelchTestResult,
};
pub use forensic_stats::{
    f_upper_p, grim_test, grimmer_test, pcurve_test, statcheck_chi2, statcheck_f, statcheck_r,
    statcheck_t, ForensicError, GrimResult, GrimmerResult, PcurveResult, StatcheckResult,
};
pub use meta_reml::{random_effects, MetaError, MetaResult, Method};
pub use mr_coloc::{
    coloc_abf, instrument_f_stat, ivw_mr, steiger_direction, wald_mr, ColocResult, IvwMrResult,
    MrError, SteigerResult, WaldMrResult,
};
