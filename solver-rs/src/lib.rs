//! Low-rank Burer–Monteiro augmented-Lagrangian SDP solver for photonic
//! bounds. The algorithm and interfaces are described in
//! `../docs/solver-design.md`.
//!
//! `unsafe` appears only in the feature-gated `gpu` module, where cudarc's
//! kernel launches and cuBLAS calls require it.

#![deny(unsafe_code)]

pub mod alm;
pub mod certify;
pub mod dualio;
pub mod eig;
pub mod error;
#[cfg(feature = "gpu")]
pub mod gpu;
pub mod factors;
pub mod fdfd;
pub mod green;
pub mod green_op;
pub mod layout;
pub mod lbfgs;
pub mod ldos;
pub mod linesearch;
pub mod meta;
pub mod model;
pub mod operator;
pub mod profile;
pub mod recover;
pub mod rng;
pub mod scalar;
pub mod sdpa;
pub mod trace;
pub mod types;

pub use error::SolverError;
