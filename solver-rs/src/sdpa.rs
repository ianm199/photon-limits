//! SDPA sparse (`.dat-s`) reader.
//!
//! The file holds the y-problem: minimize cᵀy subject to
//! Σ yᵢFᵢ − F₀ ⪰ 0. A negative block size marks a diagonal (LP) block.
//! Entries are normalized to the upper triangle. Duplicate entries and
//! off-diagonal LP entries are refused.

use std::collections::BTreeSet;
use std::path::{Path, PathBuf};

use crate::error::SolverError;

#[derive(Clone, Debug, PartialEq)]
pub struct Entry {
    /// 0 for F₀, i for Fᵢ.
    pub mat: u32,
    /// 0-based block.
    pub block: u32,
    /// 0-based, i ≤ j.
    pub i: u32,
    pub j: u32,
    pub v: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct SdpaProblem {
    pub m: usize,
    /// SDPA block sizes; negative for LP blocks.
    pub block_sizes: Vec<i64>,
    pub c: Vec<f64>,
    pub entries: Vec<Entry>,
}

struct Tokens<'a> {
    path: PathBuf,
    lines: Vec<(usize, &'a str)>,
    line: usize,
    col: usize,
}

impl<'a> Tokens<'a> {
    fn err(&self, line: usize, msg: impl Into<String>) -> SolverError {
        SolverError::Sdpa { path: self.path.clone(), line, msg: msg.into() }
    }

    fn current_line_no(&self) -> usize {
        self.lines.get(self.line).map(|l| l.0).unwrap_or(self.lines.last().map(|l| l.0).unwrap_or(0))
    }

    /// Next whitespace-separated token, treating `,{}()` as whitespace.
    fn next(&mut self) -> Option<(usize, &'a str)> {
        while self.line < self.lines.len() {
            let (no, text) = self.lines[self.line];
            let rest = &text[self.col..];
            let start = rest.find(|ch: char| !is_sep(ch));
            match start {
                None => {
                    self.line += 1;
                    self.col = 0;
                }
                Some(s) => {
                    let tail = &rest[s..];
                    let len = tail.find(is_sep).unwrap_or(tail.len());
                    self.col += s + len;
                    return Some((no, &tail[..len]));
                }
            }
        }
        None
    }

    /// First token of the next line; the rest of that line is ignored, as
    /// SDPA allows trailing text such as "=mDIM".
    fn header_int(&mut self, what: &str) -> Result<(usize, i64), SolverError> {
        if self.col != 0 {
            self.line += 1;
            self.col = 0;
        }
        let (no, tok) = self.next().ok_or_else(|| self.err(self.current_line_no(), format!("missing {what}")))?;
        let v = tok.parse::<i64>().map_err(|_| self.err(no, format!("{what} '{tok}' is not an integer")))?;
        self.line += 1;
        self.col = 0;
        Ok((no, v))
    }

    fn int(&mut self, what: &str) -> Result<(usize, i64), SolverError> {
        let (no, tok) = self.next().ok_or_else(|| self.err(self.current_line_no(), format!("missing {what}")))?;
        let v = tok.parse::<i64>().map_err(|_| self.err(no, format!("{what} '{tok}' is not an integer")))?;
        Ok((no, v))
    }

    fn real(&mut self, what: &str) -> Result<(usize, f64), SolverError> {
        let (no, tok) = self.next().ok_or_else(|| self.err(self.current_line_no(), format!("missing {what}")))?;
        let v = tok.parse::<f64>().map_err(|_| self.err(no, format!("{what} '{tok}' is not a number")))?;
        if !v.is_finite() {
            return Err(self.err(no, format!("{what} '{tok}' is not finite")));
        }
        Ok((no, v))
    }
}

fn is_sep(ch: char) -> bool {
    ch.is_whitespace() || matches!(ch, ',' | '{' | '}' | '(' | ')')
}

pub fn read(path: &Path) -> Result<SdpaProblem, SolverError> {
    let bytes = std::fs::read(path).map_err(|e| SolverError::io(path, e))?;
    let text = std::str::from_utf8(&bytes)
        .map_err(|_| SolverError::Sdpa { path: path.into(), line: 0, msg: "file is not UTF-8".into() })?;
    parse(path, text)
}

pub fn parse(path: &Path, text: &str) -> Result<SdpaProblem, SolverError> {
    let lines: Vec<(usize, &str)> = text
        .lines()
        .enumerate()
        .map(|(i, l)| (i + 1, l))
        .skip_while(|(_, l)| {
            let t = l.trim_start();
            t.is_empty() || t.starts_with('"') || t.starts_with('*')
        })
        .collect();
    let mut tk = Tokens { path: path.into(), lines, line: 0, col: 0 };

    let (no, m) = tk.header_int("m")?;
    if m < 1 {
        return Err(tk.err(no, format!("m = {m} must be positive")));
    }
    let (no, nb) = tk.header_int("number of blocks")?;
    if nb < 1 {
        return Err(tk.err(no, format!("number of blocks = {nb} must be positive")));
    }
    let mut block_sizes = Vec::with_capacity(nb as usize);
    for _ in 0..nb {
        let (no, s) = tk.int("block size")?;
        if s == 0 || s.unsigned_abs() > u32::MAX as u64 {
            return Err(tk.err(no, format!("block size {s} is invalid")));
        }
        block_sizes.push(s);
    }
    let mut c = Vec::with_capacity(m as usize);
    for _ in 0..m {
        c.push(tk.real("c entry")?.1);
    }

    let mut entries = Vec::new();
    let mut seen = BTreeSet::new();
    while let Some((no, tok)) = tk.next() {
        let mat = tok.parse::<i64>().map_err(|_| tk.err(no, format!("matrix number '{tok}' is not an integer")))?;
        let (_, blk) = tk.int("block number")?;
        let (_, i) = tk.int("row")?;
        let (_, j) = tk.int("column")?;
        let (_, v) = tk.real("value")?;
        if mat < 0 || mat > m {
            return Err(tk.err(no, format!("matrix number {mat} outside 0..={m}")));
        }
        if blk < 1 || blk > nb {
            return Err(tk.err(no, format!("block number {blk} outside 1..={nb}")));
        }
        let size = block_sizes[(blk - 1) as usize];
        let n = size.abs();
        if i < 1 || i > n || j < 1 || j > n {
            return Err(tk.err(no, format!("entry ({i}, {j}) outside block {blk} of size {n}")));
        }
        if size < 0 && i != j {
            return Err(tk.err(no, format!("LP block {blk} has off-diagonal entry ({i}, {j})")));
        }
        let (i, j) = if i <= j { (i, j) } else { (j, i) };
        let key = (mat as u32, (blk - 1) as u32, (i - 1) as u32, (j - 1) as u32);
        if !seen.insert(key) {
            return Err(tk.err(no, format!("duplicate entry for matrix {mat} block {blk} ({i}, {j})")));
        }
        if v != 0.0 {
            entries.push(Entry { mat: key.0, block: key.1, i: key.2, j: key.3, v });
        }
    }
    Ok(SdpaProblem { m: m as usize, block_sizes, c, entries })
}
