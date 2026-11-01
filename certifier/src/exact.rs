//! Exact rational arithmetic and floating-point error constants.

use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::{ToPrimitive, Zero};

use crate::error::CertError;

/// Unit roundoff of IEEE 754 binary64 with round-to-nearest: 2^-53.
pub const U: f64 = f64::EPSILON / 2.0;

/// Smallest positive subnormal binary64 number: 2^-1074.
pub const TINY: f64 = f64::from_bits(1);

/// Smallest positive normal binary64 number: 2^-1022.
pub const MIN_NORMAL: f64 = f64::MIN_POSITIVE;

/// Upper bound on Higham's gamma_k = k u / (1 - k u).
///
/// Returns 2 k u, which exceeds gamma_k by a factor of at least 1.9 while
/// k u <= 0.01. The slack absorbs the relative rounding error, at most a
/// few u, made when the bound is multiplied by a computed quantity.
pub fn gamma_bound(k: usize) -> Result<f64, CertError> {
    let kf = k as f64;
    if (kf * U).partial_cmp(&0.01) == Some(std::cmp::Ordering::Greater) {
        return Err(CertError::Numerical(format!(
            "error-bound term count {k} too large for gamma_k"
        )));
    }
    Ok(2.0 * kf * U)
}

/// Exact rational value of a finite binary64 number.
pub fn rat(x: f64) -> Result<BigRational, CertError> {
    BigRational::from_float(x)
        .ok_or_else(|| CertError::Numerical(format!("non-finite value {x} in exact arithmetic")))
}

/// Parses a strict decimal literal `[+-]digits[.digits][(e|E)[+-]digits]`
/// into its exact rational value. Returns `None` for anything else,
/// including `nan`, `inf`, hex and digit separators.
pub fn parse_decimal(s: &str) -> Option<BigRational> {
    let b = s.as_bytes();
    let mut i = 0;
    let mut neg = false;
    if i < b.len() && (b[i] == b'+' || b[i] == b'-') {
        neg = b[i] == b'-';
        i += 1;
    }
    let mut digits = String::new();
    let mut frac_len: i64 = 0;
    let mut n_int = 0;
    while i < b.len() && b[i].is_ascii_digit() {
        digits.push(b[i] as char);
        i += 1;
        n_int += 1;
    }
    let mut n_frac = 0;
    if i < b.len() && b[i] == b'.' {
        i += 1;
        while i < b.len() && b[i].is_ascii_digit() {
            digits.push(b[i] as char);
            i += 1;
            n_frac += 1;
        }
        frac_len = n_frac;
    }
    if n_int == 0 && n_frac == 0 {
        return None;
    }
    let mut exp: i64 = 0;
    if i < b.len() && (b[i] == b'e' || b[i] == b'E') {
        i += 1;
        let mut eneg = false;
        if i < b.len() && (b[i] == b'+' || b[i] == b'-') {
            eneg = b[i] == b'-';
            i += 1;
        }
        let start = i;
        while i < b.len() && b[i].is_ascii_digit() {
            i += 1;
        }
        if i == start || i - start > 6 {
            return None;
        }
        exp = s[start..i].parse::<i64>().ok()?;
        if eneg {
            exp = -exp;
        }
    }
    if i != b.len() {
        return None;
    }
    let e = exp - frac_len;
    if e.abs() > 2000 {
        return None;
    }
    let mut num: BigInt = digits.parse().ok()?;
    if neg {
        num = -num;
    }
    let ten = BigInt::from(10u32);
    let p = ten.pow(e.unsigned_abs() as u32);
    Some(if e >= 0 {
        BigRational::from_integer(num * p)
    } else {
        BigRational::new(num, p)
    })
}

/// Parses a strict decimal literal into the nearest binary64 value and its
/// exact rational value. Refuses non-finite results.
pub fn parse_number(s: &str) -> Option<(f64, BigRational)> {
    let exact = parse_decimal(s)?;
    let x: f64 = s.parse().ok()?;
    if !x.is_finite() {
        return None;
    }
    Some((x, exact))
}

/// True when `s` is a strict decimal literal as accepted by `parse_decimal`.
pub fn is_decimal_literal(s: &str) -> bool {
    let b = s.as_bytes();
    let mut i = 0;
    if i < b.len() && (b[i] == b'+' || b[i] == b'-') {
        i += 1;
    }
    let mut nd = 0;
    while i < b.len() && b[i].is_ascii_digit() {
        i += 1;
        nd += 1;
    }
    if i < b.len() && b[i] == b'.' {
        i += 1;
        while i < b.len() && b[i].is_ascii_digit() {
            i += 1;
            nd += 1;
        }
    }
    if nd == 0 {
        return false;
    }
    if i < b.len() && (b[i] == b'e' || b[i] == b'E') {
        i += 1;
        if i < b.len() && (b[i] == b'+' || b[i] == b'-') {
            i += 1;
        }
        let start = i;
        while i < b.len() && b[i].is_ascii_digit() {
            i += 1;
        }
        if i == start || i - start > 6 {
            return false;
        }
    }
    i == b.len()
}

/// Parses a strict decimal literal into the nearest finite binary64 value.
pub fn parse_f64_strict(s: &str) -> Option<f64> {
    if !is_decimal_literal(s) {
        return None;
    }
    let x: f64 = s.parse().ok()?;
    x.is_finite().then_some(x)
}

fn approx(q: &BigRational) -> Result<f64, CertError> {
    if q.is_zero() {
        return Ok(0.0);
    }
    match q.to_f64() {
        Some(x) if x.is_finite() => Ok(x),
        _ => Err(CertError::Numerical(
            "rational value outside binary64 range".into(),
        )),
    }
}

/// Smallest binary64 number >= q.
pub fn round_up(q: &BigRational) -> Result<f64, CertError> {
    let mut x = approx(q)?;
    for _ in 0..128 {
        if rat(x)? >= *q {
            let below = x.next_down();
            if below.is_finite() && rat(below)? >= *q {
                x = below;
                continue;
            }
            return Ok(x);
        }
        x = x.next_up();
        if !x.is_finite() {
            break;
        }
    }
    Err(CertError::Numerical(
        "could not round rational upward".into(),
    ))
}

/// Largest binary64 number <= q.
pub fn round_down(q: &BigRational) -> Result<f64, CertError> {
    let neg = -q.clone();
    Ok(-round_up(&neg)?)
}

/// Upper bound on the 2-norm of a symmetric matrix given the absolute
/// values of its lower-triangle entries `(row, col, |a|)`.
///
/// Uses min(Frobenius norm, max absolute row sum); both bound the 2-norm of
/// a symmetric matrix. Each square is padded by 2^-1022 so that underflow in
/// squaring cannot lower the Frobenius sum, and the result is doubled to
/// cover rounding in these sums (relative error below 1e-6 for fewer than
/// 1e9 terms).
pub struct SymNormAcc {
    frob: f64,
    terms: f64,
    row: Vec<f64>,
}

impl SymNormAcc {
    pub fn new(n: usize) -> Self {
        Self {
            frob: 0.0,
            terms: 0.0,
            row: vec![0.0; n],
        }
    }

    pub fn add(&mut self, r: usize, c: usize, a: f64) {
        let sq = a * a;
        if r == c {
            self.frob += sq;
            self.terms += 1.0;
            self.row[r] += a;
        } else {
            self.frob += 2.0 * sq;
            self.terms += 2.0;
            self.row[r] += a;
            self.row[c] += a;
        }
    }

    pub fn bound(&self) -> Result<f64, CertError> {
        let frob = (self.frob + self.terms * MIN_NORMAL).sqrt();
        let inf = self.row.iter().fold(0.0f64, |m, &x| m.max(x));
        let b = 2.0 * frob.min(inf);
        if b.is_finite() {
            Ok(b)
        } else {
            Err(CertError::Numerical("non-finite norm bound".into()))
        }
    }
}
