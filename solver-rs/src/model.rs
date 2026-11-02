//! The X-problem in minimization form, built from an SDPA y-problem:
//! minimize ⟨C, X⟩ s.t. ⟨Aᵢ, X⟩ = bᵢ, X ⪰ 0, with C = −F₀, Aᵢ = Fᵢ, b = c.
//!
//! With `complex_native`, a real block of size 2n whose every matrix has
//! the exact form [[A, −B], [B, A]] becomes a Hermitian block of size n
//! holding H = A + iB with mult 2. ⟨F_emb, X_emb⟩ = 2·Re tr(HX), so b and
//! y are unchanged and a y from the complex solve certifies against the
//! original embedded file.

use std::collections::BTreeMap;

use serde::Serialize;

use crate::layout::{BlockKind, BlockSpec, Layout};
use crate::sdpa::SdpaProblem;

#[derive(Clone, Debug, PartialEq)]
pub struct ModelEntry {
    /// 0 for C, i for Aᵢ.
    pub row: u32,
    pub block: u32,
    /// i ≤ j. The value is the matrix entry (i, j), complex for Hermitian blocks.
    pub i: u32,
    pub j: u32,
    pub re: f64,
    pub im: f64,
}

#[derive(Clone, Debug)]
pub struct Model {
    pub layout: Layout,
    pub b: Vec<f64>,
    /// Sorted by (block, i, j, row).
    pub entries: Vec<ModelEntry>,
    pub conversions: Vec<Conversion>,
}

/// What happened to each SDPA block.
#[derive(Clone, Debug, PartialEq, Serialize)]
pub struct Conversion {
    pub sdpa_block: usize,
    pub sdpa_size: i64,
    pub kind: BlockKind,
    pub n: usize,
    /// Why a candidate 2n block stayed real; empty when converted or not tried.
    pub note: String,
}

pub fn build(p: &SdpaProblem, complex_native: bool) -> Model {
    let mut by_block: Vec<Vec<&crate::sdpa::Entry>> = vec![Vec::new(); p.block_sizes.len()];
    for e in &p.entries {
        by_block[e.block as usize].push(e);
    }
    let mut blocks = Vec::new();
    let mut entries = Vec::new();
    let mut conversions = Vec::new();
    for (b, &size) in p.block_sizes.iter().enumerate() {
        let n = size.unsigned_abs() as usize;
        let sign = |mat: u32| if mat == 0 { -1.0 } else { 1.0 };
        if size < 0 {
            blocks.push(BlockSpec { kind: BlockKind::Lp, n, mult: 1.0 });
            for e in &by_block[b] {
                entries.push(ModelEntry { row: e.mat, block: b as u32, i: e.i, j: e.j, re: sign(e.mat) * e.v, im: 0.0 });
            }
            conversions.push(Conversion { sdpa_block: b + 1, sdpa_size: size, kind: BlockKind::Lp, n, note: String::new() });
            continue;
        }
        let herm = if complex_native && n % 2 == 0 { Some(deembed(&by_block[b], n / 2)) } else { None };
        match herm {
            Some(Ok(h)) => {
                blocks.push(BlockSpec { kind: BlockKind::Herm, n: n / 2, mult: 2.0 });
                for ((mat, i, j), (re, im)) in h {
                    entries.push(ModelEntry { row: mat, block: b as u32, i, j, re: sign(mat) * re, im: sign(mat) * im });
                }
                conversions.push(Conversion {
                    sdpa_block: b + 1,
                    sdpa_size: size,
                    kind: BlockKind::Herm,
                    n: n / 2,
                    note: String::new(),
                });
            }
            other => {
                let note = match other {
                    Some(Err(why)) => why,
                    _ => String::new(),
                };
                blocks.push(BlockSpec { kind: BlockKind::Sym, n, mult: 1.0 });
                for e in &by_block[b] {
                    entries.push(ModelEntry { row: e.mat, block: b as u32, i: e.i, j: e.j, re: sign(e.mat) * e.v, im: 0.0 });
                }
                conversions.push(Conversion { sdpa_block: b + 1, sdpa_size: size, kind: BlockKind::Sym, n, note });
            }
        }
    }
    entries.sort_by(|a, b| (a.block, a.i, a.j, a.row).cmp(&(b.block, b.i, b.j, b.row)));
    Model { layout: Layout { m: p.m, blocks }, b: p.c.clone(), entries, conversions }
}

type HermEntries = BTreeMap<(u32, u32, u32), (f64, f64)>;

/// Recovers H = A + iB from [[A, −B], [B, A]] stored as an upper triangle
/// of size 2n, or says which entry breaks the pattern.
fn deembed(es: &[&crate::sdpa::Entry], n: usize) -> Result<HermEntries, String> {
    let n = n as u32;
    let mut tl = BTreeMap::new();
    let mut br = BTreeMap::new();
    let mut tr = BTreeMap::new();
    for e in es {
        match (e.i < n, e.j < n) {
            (true, true) => {
                tl.insert((e.mat, e.i, e.j), e.v);
            }
            (false, false) => {
                br.insert((e.mat, e.i - n, e.j - n), e.v);
            }
            (true, false) => {
                tr.insert((e.mat, e.i, e.j - n), e.v);
            }
            (false, true) => return Err(format!("matrix {} entry ({}, {}) is below the diagonal", e.mat, e.i + 1, e.j + 1)),
        }
    }
    if tl != br {
        return Err("top-left and bottom-right blocks differ".into());
    }
    for (&(mat, i, j), &v) in &tr {
        if i == j {
            return Err(format!("matrix {mat} has a nonzero imaginary diagonal at {}", i + 1));
        }
        match tr.get(&(mat, j, i)) {
            Some(&w) if w == -v => {}
            _ => return Err(format!("matrix {mat} imaginary part is not antisymmetric at ({}, {})", i + 1, j + 1)),
        }
    }
    let mut h: HermEntries = BTreeMap::new();
    for (&(mat, i, j), &v) in &tl {
        h.entry((mat, i, j)).or_insert((0.0, 0.0)).0 = v;
    }
    // Top-right is −B, so B_ij = −TR_ij; keep the upper triangle i < j.
    for (&(mat, i, j), &v) in &tr {
        if i < j {
            h.entry((mat, i, j)).or_insert((0.0, 0.0)).1 = -v;
        }
    }
    Ok(h)
}
