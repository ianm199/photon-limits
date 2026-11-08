//! Exact rational arithmetic and floating-point error constants.

use num_bigint::BigInt;
use num_rational::BigRational;
use num_traits::{Signed, ToPrimitive, Zero};

use crate::error::CertError;

/// Unit roundoff of IEEE 754 binary64 with round-to-nearest: 2^-53.
pub const U: f64 = f64::EPSILON / 2.0;

/// Smallest positive subnormal binary64 number: 2^-1074.
pub const TINY: f64 = f64::from_bits(1);

/// Smallest positive normal binary64 number: 2^-1022.
pub const MIN_NORMAL: f64 = f64::MIN_POSITIVE;

/// Checks the floating-point environment every error bound assumes:
/// round-to-nearest-even and gradual underflow (no flush-to-zero or
/// denormals-are-zero). The operands pass through `black_box` so the
/// compiler cannot fold them.
pub fn check_fp_env() -> Result<(), CertError> {
    use std::hint::black_box;
    let one = black_box(1.0f64);
    let t = black_box(0.75 * f64::EPSILON);
    // Ties and directed modes differ here: nearest gives 1 + eps and
    // -(1 + eps); toward zero, down or up gets one of them wrong.
    let up = one + t;
    let dn = -one - t;
    let half_ulp = black_box(f64::EPSILON / 2.0);
    let tie = one + half_ulp;
    let sub = black_box(MIN_NORMAL) / black_box(2.0);
    let sub_in = black_box(TINY) * black_box(1.0);
    if up != 1.0 + f64::EPSILON || dn != -(1.0 + f64::EPSILON) || tie != 1.0 {
        return Err(CertError::Numerical("rounding mode is not round-to-nearest-even".into()));
    }
    if sub == 0.0 || sub_in == 0.0 || sub * black_box(2.0) != MIN_NORMAL {
        return Err(CertError::Numerical("subnormals are flushed to zero".into()));
    }
    Ok(())
}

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

/// True when the decimal literal `s`, whose nearest binary64 value is `x`,
/// is nonzero with magnitude below 2^-1022. Parsing such a literal makes an
/// absolute error of up to 2^-1075 instead of one relative to |x|, so a
/// relative error model does not cover it. At magnitude 2^-1022 and above,
/// and for exact zeros, |fl(v) - v| <= u |fl(v)| holds.
pub fn below_normal_range(s: &str, x: f64) -> bool {
    if x != 0.0 {
        return x.abs() < MIN_NORMAL;
    }
    s.bytes()
        .take_while(|&b| b != b'e' && b != b'E')
        .any(|b| (b'1'..=b'9').contains(&b))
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

/// JSON number for the binary64 bound `x`. The printed decimal is at or
/// above `x` when `up` is true and at or below it otherwise, and it parses
/// back to `x`. The shortest round-trip form is used when it already lies
/// on the right side; otherwise the shortest decimal rounded in direction
/// `up` that still parses back to `x`.
pub fn json_directed(x: f64, up: bool) -> Result<serde_json::Value, CertError> {
    let q = rat(x)?;
    let side_ok = |t: &str| {
        parse_decimal(t).is_some_and(|d| if up { d >= q } else { d <= q })
            && t.parse::<f64>() == Ok(x)
    };
    let shortest = serde_json::json!(x);
    if side_ok(&shortest.to_string()) {
        return Ok(shortest);
    }
    for digits in 1..=40 {
        let t = directed_decimal(&q, digits, up);
        if side_ok(&t) {
            let n: serde_json::Number = t
                .parse()
                .map_err(|_| CertError::Numerical(format!("cannot print {t} as JSON")))?;
            return Ok(serde_json::Value::Number(n));
        }
    }
    Err(CertError::Numerical(format!("no directed decimal for {x}")))
}

/// `json_directed` for an upper bound: the smallest binary64 number >= q,
/// printed at or above it.
pub fn json_up(q: &BigRational) -> Result<serde_json::Value, CertError> {
    json_directed(round_up(q)?, true)
}

/// `json_directed` for a lower bound: the largest binary64 number <= q,
/// printed at or below it.
pub fn json_down(q: &BigRational) -> Result<serde_json::Value, CertError> {
    json_directed(round_down(q)?, false)
}

/// q rounded to `digits` significant decimal digits, toward +inf when `up`
/// and toward -inf otherwise, as a JSON number literal. q must be nonzero.
fn directed_decimal(q: &BigRational, digits: i64, up: bool) -> String {
    let pow = |k: i64| -> BigRational {
        let p = BigRational::from_integer(BigInt::from(10u32).pow(k.unsigned_abs() as u32));
        if k >= 0 { p } else { p.recip() }
    };
    let a = q.abs();
    // e = floor(log10 |q|).
    let mut e = a.to_f64().map_or(0.0, |v| v.log10().floor()) as i64;
    while pow(e) > a {
        e -= 1;
    }
    while pow(e + 1) <= a {
        e += 1;
    }
    let k = digits - 1 - e;
    let scaled = q * pow(k);
    let n = if up { scaled.ceil() } else { scaled.floor() };
    let n = n.to_integer();
    let neg = n < BigInt::zero();
    let mut d = n.abs().to_string();
    let mut exp = -k;
    while d.len() > 1 && d.ends_with('0') {
        d.pop();
        exp += 1;
    }
    format_decimal(neg, &d, exp)
}

/// Formats (-1)^neg * D * 10^exp, D a digit string without leading zeros.
fn format_decimal(neg: bool, d: &str, exp: i64) -> String {
    let sign = if neg { "-" } else { "" };
    let point = d.len() as i64 + exp;
    let body = if exp >= 0 && point <= 17 {
        format!("{d}{}.0", "0".repeat(exp as usize))
    } else if exp < 0 && point > 0 {
        let (i, f) = d.split_at(point as usize);
        format!("{i}.{f}")
    } else if point <= 0 && point > -5 {
        format!("0.{}{d}", "0".repeat((-point) as usize))
    } else {
        let (h, t) = d.split_at(1);
        if t.is_empty() {
            format!("{h}e{}", point - 1)
        } else {
            format!("{h}.{t}e{}", point - 1)
        }
    };
    format!("{sign}{body}")
}
