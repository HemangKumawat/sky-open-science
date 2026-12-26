//! `sky-core`: std-only, `unsafe`-free scientific kernels of `sky-open-science`. Each module
//! mirrors a kernel-checked Lean 4 specification in `proof/` and fails closed (`Option` /
//! `Result`) wherever the Lean definition is partial or carries a hypothesis.
//!
//! | module | Lean spec | Python engine |
//! |---|---|---|
//! | [`cartan_dec`] | `CartanDecTopology.lean` | `code/eeg_topology/cartan_dec_eeg_engine.py` |
//! | [`biophysics`] | `BiophysicsDeadspace.lean` | `code/biophysics/simulate_sky_dynamics.py` |
//! | [`meta_reml`] | `MetaAndConfoundGuards.lean` | `code/blood_genomics/meta_gene_level_reml_6cohort.py` |
//!
//! Boundary: the Lean theorems are over `Int` / `Rat`; this crate implements the same
//! definitions in `f64`. Floating-point agreement is established by the seeded property traces
//! in `tests/lean_physics_fuzz.rs`, not by proof.
#![forbid(unsafe_code)]

pub mod biophysics;
pub mod cartan_dec;
pub mod meta_reml;

pub use biophysics::{eq_paco2, integrate, BioError, Breath, Scheme};
pub use cartan_dec::{wrap_angle, wrap_edge, DecError, TriMesh};
pub use meta_reml::{random_effects, MetaError, MetaResult, Method};
