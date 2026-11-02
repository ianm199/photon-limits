//! Assembly of one block of `sum_i coef_i F_i` in binary64 with a rigorous
//! bound on the assembly error.

use crate::error::CertError;
use crate::exact::{SymNormAcc, TINY, gamma_bound};
use crate::sdpa::{Block, BlockKind};

/// Lower triangle (row >= col) of a symmetric matrix in compressed sparse
/// column form. Row indices are sorted and unique within each column.
#[derive(Clone, Debug)]
pub struct LowerCsc {
    pub n: usize,
    pub col_ptr: Vec<usize>,
    pub row: Vec<usize>,
    pub val: Vec<f64>,
}

impl LowerCsc {
    pub fn col(&self, j: usize) -> impl Iterator<Item = (usize, f64)> + '_ {
        let (a, b) = (self.col_ptr[j], self.col_ptr[j + 1]);
        self.row[a..b]
            .iter()
            .copied()
            .zip(self.val[a..b].iter().copied())
    }

    /// Position of the diagonal entry of column j. Every column built by
    /// `assemble` stores its diagonal first.
    pub fn diag_pos(&self, j: usize) -> usize {
        self.col_ptr[j]
    }
}

/// One assembled block: `lower` holds the computed binary64 matrix A~, and
/// `err_norm` is a rigorous bound on ||A~ - A||_2, where A is the block
/// evaluated exactly from the file's decimal values and the binary64
/// coefficients.
#[derive(Clone, Debug)]
pub struct Assembled {
    pub kind: BlockKind,
    pub lower: LowerCsc,
    /// Per-entry rigorous bound on |A~_rc - A_rc|, parallel to `lower.val`.
    pub entry_err: Vec<f64>,
    pub err_norm: f64,
}

/// Assembles `sum_{i=0..m} coef[i] F_i` for one block.
///
/// Every diagonal position is stored, as the first entry of its column, so
/// that diagonal shifts and diagonal blocks need no structural changes.
///
/// Error model for an entry with K contributing terms coef_i * v_i, where
/// v_i is the decimal value in the file and f_i = fl(v_i): parsing costs one
/// relative rounding (the parser refuses nonzero values below 2^-1022, whose
/// parse error is absolute), the product one more, and recursive summation
/// K - 1 more, so |A~ - A| <= gamma_{K+1} * sum |coef_i||f_i| / (1 - u) plus
/// K * 2^-1074 for underflow in the products. We charge gamma_bound(K + 2), which
/// covers both and the rounding in evaluating the bound itself.
pub fn assemble(block: &Block, coef: &[f64]) -> Result<Assembled, CertError> {
    let n = block.size;
    let mut col_ptr = Vec::with_capacity(n + 1);
    let mut row = Vec::new();
    let mut val = Vec::new();
    let mut err = Vec::new();
    let mut norm = SymNormAcc::new(n);
    col_ptr.push(0);

    let entries = &block.entries;
    let mut p = 0;
    for j in 0..n {
        // Diagonal slot first.
        row.push(j);
        val.push(0.0);
        err.push(0.0);
        let diag_slot = val.len() - 1;
        while p < entries.len() && entries[p].col == j {
            let r = entries[p].row;
            let mut sum = 0.0f64;
            let mut abs = 0.0f64;
            let mut k = 0usize;
            while p < entries.len() && entries[p].col == j && entries[p].row == r {
                let e = entries[p];
                let a = coef[e.mat.0];
                if a != 0.0 {
                    let t = a * e.val;
                    sum += t;
                    abs += t.abs();
                    k += 1;
                }
                p += 1;
            }
            let e_bound = if k == 0 {
                0.0
            } else {
                gamma_bound(k + 2)? * abs + (k as f64 + 2.0) * TINY
            };
            if !sum.is_finite() || !e_bound.is_finite() {
                return Err(CertError::Numerical(
                    "overflow while assembling F(y); the dual vector is out of range".into(),
                ));
            }
            if r == j {
                val[diag_slot] = sum;
                err[diag_slot] = e_bound;
            } else {
                row.push(r);
                val.push(sum);
                err.push(e_bound);
            }
            norm.add(r, j, e_bound);
        }
        col_ptr.push(row.len());
    }

    Ok(Assembled {
        kind: block.kind,
        lower: LowerCsc {
            n,
            col_ptr,
            row,
            val,
        },
        entry_err: err,
        err_norm: norm.bound()?,
    })
}
