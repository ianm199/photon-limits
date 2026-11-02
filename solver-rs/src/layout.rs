//! Block structure of the matrix variable.

use serde::Serialize;

#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize)]
#[serde(rename_all = "lowercase")]
pub enum BlockKind {
    /// Real symmetric PSD block, X = VVᵀ.
    Sym,
    /// Complex Hermitian PSD block, X = VVᴴ, stored interleaved (re, im).
    Herm,
    /// Nonnegative diagonal block, x = v∘v.
    Lp,
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct BlockSpec {
    pub kind: BlockKind,
    pub n: usize,
    /// ⟨Aᵢ, X⟩ = mult · Re tr(Aᵢ X). 2 for a Hermitian block recovered from
    /// its real embedding, 1 otherwise.
    pub mult: f64,
}

impl BlockSpec {
    /// Reals stored per factor entry.
    pub fn width(&self) -> usize {
        match self.kind {
            BlockKind::Herm => 2,
            BlockKind::Sym | BlockKind::Lp => 1,
        }
    }

    /// LoRADS rule: min(⌈factor·ln n⌉, ⌊√(2 m_b)⌋ + 1, n), at least 1.
    /// The Hermitian Pataki count is r² ≤ m_b, so it uses √m_b.
    pub fn initial_rank(&self, touching: usize, factor: f64) -> usize {
        match self.kind {
            BlockKind::Lp => 1,
            BlockKind::Sym | BlockKind::Herm => {
                let log_rank = (factor * (self.n.max(2) as f64).ln()).ceil() as usize;
                log_rank.min(self.max_rank(touching)).max(1)
            }
        }
    }

    /// Pataki bound plus one: some optimal X has rank at most this.
    pub fn max_rank(&self, touching: usize) -> usize {
        let t = touching as f64;
        let r = match self.kind {
            BlockKind::Lp => return 1,
            BlockKind::Sym => (2.0 * t).sqrt().floor() as usize + 1,
            BlockKind::Herm => t.sqrt().floor() as usize + 1,
        };
        r.min(self.n).max(1)
    }
}

#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Layout {
    pub m: usize,
    pub blocks: Vec<BlockSpec>,
}
