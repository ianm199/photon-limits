//! Index and objective newtypes.

use serde::Serialize;

/// 0-based block index.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize)]
pub struct BlockIdx(pub(crate) u32);

impl BlockIdx {
    pub fn new(i: usize) -> Self {
        BlockIdx(i as u32)
    }
    pub fn get(self) -> usize {
        self.0 as usize
    }
}

/// Row of the stacked operator: row 0 is the objective C, row i ≥ 1 is A_i.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord, Hash, Serialize)]
pub struct Row(pub(crate) u32);

impl Row {
    pub const OBJECTIVE: Row = Row(0);
    pub fn constraint(one_based: usize) -> Self {
        Row(one_based as u32)
    }
    pub fn get(self) -> usize {
        self.0 as usize
    }
}

/// ⟨F₀, X⟩: the SDPA X-problem objective (maximization form).
#[derive(Clone, Copy, Debug, PartialEq, PartialOrd, Serialize)]
pub struct PrimalObjective(pub f64);

/// cᵀy for the current y. It bounds nothing until the certifier accepts y.
#[derive(Clone, Copy, Debug, PartialEq, PartialOrd, Serialize)]
pub struct DualObjective(pub f64);

/// A physical bound the certifier proved. Built only from certifier output.
#[derive(Clone, Copy, Debug, PartialEq, PartialOrd, Serialize)]
pub struct CertifiedBound(f64);

impl CertifiedBound {
    pub(crate) fn from_certifier(x: f64) -> Self {
        CertifiedBound(x)
    }
    pub fn get(self) -> f64 {
        self.0
    }
}

/// Augmented-Lagrangian penalty. Always finite and positive.
#[derive(Clone, Copy, Debug, PartialEq, PartialOrd, Serialize)]
pub struct Rho(f64);

impl Rho {
    pub fn new(x: f64) -> Option<Self> {
        (x.is_finite() && x > 0.0).then_some(Rho(x))
    }
    pub fn get(self) -> f64 {
        self.0
    }
    pub fn grow(self, factor: f64, cap: f64) -> Self {
        Rho((self.0 * factor).min(cap))
    }
    pub fn shrink(self, factor: f64, floor: f64) -> Self {
        Rho((self.0 / factor).max(floor))
    }
}
