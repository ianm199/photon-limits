//! Low-rank Burer–Monteiro augmented-Lagrangian SDP solver for photonic
//! bounds. The algorithm and interfaces are described in
//! `../docs/solver-design.md`.

pub mod alm;
pub mod certify;
pub mod dualio;
pub mod eig;
pub mod error;
pub mod factors;
pub mod layout;
pub mod lbfgs;
pub mod linesearch;
pub mod meta;
pub mod model;
pub mod operator;
pub mod profile;
pub mod rng;
pub mod scalar;
pub mod sdpa;
pub mod trace;
pub mod types;

pub use error::SolverError;
