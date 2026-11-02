//! Strict parser for the SDPA sparse format (`.dat-s`).
//!
//! The instance is `minimize c^T y  s.t.  F(y) = sum_i y_i F_i - F_0  PSD`.
//! The decimal text in the file is the instance: every value is kept as its
//! nearest binary64 number, and the parse rounding is charged to the
//! assembly error bound.

use num_rational::BigRational;

use crate::error::CertError;
use crate::exact::{below_normal_range, parse_f64_strict, parse_number};

/// 0-based index of a block in the file's block structure.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct BlockIdx(pub usize);

/// Index of a constraint matrix: 0 is F_0, 1..=m are the multipliers' F_i.
#[derive(Clone, Copy, Debug, PartialEq, Eq, PartialOrd, Ord)]
pub struct MatIdx(pub usize);

/// 1-based index of a dual multiplier y_i, checked against m.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct VarIdx(usize);

impl VarIdx {
    pub fn new(one_based: u64, m: usize) -> Result<Self, CertError> {
        match usize::try_from(one_based) {
            Ok(v) if v >= 1 && v <= m => Ok(Self(v)),
            _ => Err(CertError::Meta(format!(
                "identity_direction_index {one_based} outside 1..={m}"
            ))),
        }
    }
    pub fn one_based(self) -> usize {
        self.0
    }
    pub fn zero_based(self) -> usize {
        self.0 - 1
    }
    pub fn mat(self) -> MatIdx {
        MatIdx(self.0)
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum BlockKind {
    /// A symmetric matrix block (positive size in the file).
    Matrix,
    /// A diagonal (LP) block (negative size in the file).
    Diagonal,
}

/// One stored entry, normalized to the lower triangle (row >= col), 0-based.
#[derive(Clone, Copy, Debug)]
pub struct Entry {
    pub mat: MatIdx,
    pub row: usize,
    pub col: usize,
    pub val: f64,
}

#[derive(Debug)]
pub struct Block {
    pub size: usize,
    pub kind: BlockKind,
    /// Sorted by (col, row, mat); no duplicate (mat, row, col).
    pub entries: Vec<Entry>,
}

impl Block {
    pub fn signed_size(&self) -> i64 {
        match self.kind {
            BlockKind::Matrix => self.size as i64,
            BlockKind::Diagonal => -(self.size as i64),
        }
    }
}

#[derive(Debug)]
pub struct Instance {
    pub m: usize,
    /// Exact decimal values of c.
    pub c: Vec<BigRational>,
    pub blocks: Vec<Block>,
}

const MAX_M: usize = 100_000_000;
const MAX_BLOCK: usize = 10_000_000;

fn strip_punct(line: &str) -> String {
    line.chars()
        .map(|ch| {
            if matches!(ch, ',' | '{' | '}' | '(' | ')') {
                ' '
            } else {
                ch
            }
        })
        .collect()
}

fn bad(msg: impl Into<String>) -> CertError {
    CertError::Sdpa(msg.into())
}

fn parse_count(tok: &str, what: &str) -> Result<usize, CertError> {
    if tok.is_empty() || !tok.bytes().all(|b| b.is_ascii_digit()) {
        return Err(bad(format!("{what} '{tok}' is not a non-negative integer")));
    }
    tok.parse::<usize>()
        .map_err(|_| bad(format!("{what} '{tok}' out of range")))
}

pub fn parse(text: &str) -> Result<Instance, CertError> {
    let mut lines = text
        .lines()
        .enumerate()
        .map(|(i, l)| (i + 1, l.trim()))
        .filter(|(_, l)| !l.is_empty())
        .skip_while(|(_, l)| l.starts_with('"') || l.starts_with('*'))
        .peekable();

    // Line 1: m (anything after the first token is a comment, as in SDPA).
    let (_, l) = lines.next().ok_or_else(|| bad("missing m"))?;
    let tok = strip_punct(l);
    let tok = tok.split_whitespace().next().unwrap_or("");
    let m = parse_count(tok, "m")?;
    if m == 0 || m > MAX_M {
        return Err(bad(format!("m = {m} out of range")));
    }

    // Line 2: number of blocks.
    let (_, l) = lines.next().ok_or_else(|| bad("missing nBlocks"))?;
    let tok = strip_punct(l);
    let tok = tok.split_whitespace().next().unwrap_or("");
    let nblocks = parse_count(tok, "nBlocks")?;
    if nblocks == 0 || nblocks > 1_000_000 {
        return Err(bad(format!("nBlocks = {nblocks} out of range")));
    }

    // Line 3: block structure.
    let (ln, l) = lines.next().ok_or_else(|| bad("missing block structure"))?;
    let toks: Vec<String> = strip_punct(l)
        .split_whitespace()
        .map(str::to_owned)
        .collect();
    if toks.len() != nblocks {
        return Err(bad(format!(
            "line {ln}: block structure has {} entries, nBlocks is {nblocks}",
            toks.len()
        )));
    }
    let mut blocks = Vec::with_capacity(nblocks);
    for t in &toks {
        let (neg, digits) = match t.strip_prefix('-') {
            Some(d) => (true, d),
            None => (false, t.strip_prefix('+').unwrap_or(t)),
        };
        let size = parse_count(digits, "block size")?;
        if size == 0 || size > MAX_BLOCK {
            return Err(bad(format!("block size {t} out of range")));
        }
        blocks.push(Block {
            size,
            kind: if neg {
                BlockKind::Diagonal
            } else {
                BlockKind::Matrix
            },
            entries: Vec::new(),
        });
    }

    // c vector, on one line. A c split over lines cannot be told apart from
    // a short c followed by an entry line, so both are refused.
    let (ln, l) = lines.next().ok_or_else(|| bad("missing c vector"))?;
    let toks: Vec<String> = strip_punct(l)
        .split_whitespace()
        .map(str::to_owned)
        .collect();
    if toks.len() != m {
        return Err(bad(format!(
            "c vector has {} entries on line {ln}, m is {m}",
            toks.len()
        )));
    }
    let mut c = Vec::with_capacity(m);
    for t in &toks {
        let (_, exact) = parse_number(t)
            .ok_or_else(|| bad(format!("line {ln}: c entry '{t}' is not a finite decimal")))?;
        c.push(exact);
    }

    // Entries.
    for (ln, l) in lines {
        let toks: Vec<&str> = l.split_whitespace().collect();
        if toks.len() != 5 {
            return Err(bad(format!(
                "line {ln}: expected 5 fields, found {}",
                toks.len()
            )));
        }
        let mat = parse_count(toks[0], "matrix number")?;
        let blk = parse_count(toks[1], "block number")?;
        let i = parse_count(toks[2], "row index")?;
        let j = parse_count(toks[3], "column index")?;
        let val = parse_f64_strict(toks[4]).ok_or_else(|| {
            bad(format!(
                "line {ln}: value '{}' is not a finite decimal",
                toks[4]
            ))
        })?;
        if below_normal_range(toks[4], val) {
            return Err(bad(format!(
                "line {ln}: value '{}' is nonzero and below the normal range of binary64 \
                 (magnitude < 2^-1022), where its rounding error is not relative",
                toks[4]
            )));
        }
        if mat > m {
            return Err(bad(format!("line {ln}: matrix number {mat} > m = {m}")));
        }
        if blk == 0 || blk > nblocks {
            return Err(bad(format!(
                "line {ln}: block number {blk} outside 1..={nblocks}"
            )));
        }
        let b = &mut blocks[blk - 1];
        if i == 0 || j == 0 || i > b.size || j > b.size {
            return Err(bad(format!(
                "line {ln}: index ({i},{j}) outside block {blk} of size {}",
                b.size
            )));
        }
        if b.kind == BlockKind::Diagonal && i != j {
            return Err(bad(format!(
                "line {ln}: off-diagonal entry ({i},{j}) in diagonal block {blk}"
            )));
        }
        b.entries.push(Entry {
            mat: MatIdx(mat),
            row: i.max(j) - 1,
            col: i.min(j) - 1,
            val,
        });
    }

    for (k, b) in blocks.iter_mut().enumerate() {
        b.entries.sort_by_key(|e| (e.col, e.row, e.mat));
        for w in b.entries.windows(2) {
            if w[0].col == w[1].col && w[0].row == w[1].row && w[0].mat == w[1].mat {
                return Err(bad(format!(
                    "duplicate entry: matrix {}, block {}, ({},{})",
                    w[0].mat.0,
                    k + 1,
                    w[0].col + 1,
                    w[0].row + 1
                )));
            }
        }
    }

    Ok(Instance { m, c, blocks })
}
