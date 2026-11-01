//! Checks a design's figure of merit against a certified bound.

use num_rational::BigRational;
use num_traits::{Signed, ToPrimitive};
use serde_json::{Value, json};

use crate::exact::parse_decimal;

pub struct SandwichOutcome {
    pub json: Value,
    pub consistent: bool,
}

fn fail(msg: String) -> SandwichOutcome {
    SandwichOutcome {
        json: json!({ "status": format!("FAILED: {msg}") }),
        consistent: false,
    }
}

/// `fom` and `tolerance` are decimal literals. The comparison is exact.
pub fn sandwich(result: &[u8], fom: &str, tolerance: &str) -> SandwichOutcome {
    let v: Value = match serde_json::from_slice(result) {
        Ok(v) => v,
        Err(e) => return fail(format!("result is not JSON: {e}")),
    };
    let status = v.get("status").and_then(Value::as_str).unwrap_or("");
    if status != "certified" {
        return fail(format!("result is not certified (status: {status:?})"));
    }
    let bound_text = match v.get("certified_physical_bound") {
        Some(Value::Number(n)) => n.to_string(),
        _ => return fail("result has no certified_physical_bound".into()),
    };
    let Some(bound) = parse_decimal(&bound_text) else {
        return fail(format!("bound '{bound_text}' is not a decimal"));
    };
    let dir = v
        .get("physical_bound_direction")
        .and_then(Value::as_str)
        .unwrap_or("");
    let Some(x) = parse_decimal(fom.trim()) else {
        return fail(format!("figure of merit '{fom}' is not a finite decimal"));
    };
    let Some(tol) = parse_decimal(tolerance.trim()) else {
        return fail(format!("tolerance '{tolerance}' is not a finite decimal"));
    };
    if tol.is_negative() {
        return fail("tolerance must be >= 0".into());
    }
    let (violated, relation): (bool, &str) = match dir {
        "upper" => (x > &bound + &tol, "above the certified upper bound"),
        "lower" => (x < &bound - &tol, "below the certified lower bound"),
        _ => return fail(format!("unknown physical_bound_direction {dir:?}")),
    };
    let gap: BigRational = &bound - &x;
    let status = if violated {
        format!(
            "VIOLATION: design figure of merit {} is {relation} {bound_text}",
            fom.trim()
        )
    } else {
        "consistent".to_owned()
    };
    SandwichOutcome {
        json: json!({
            "status": status,
            "figure_of_merit": fom.trim(),
            "tolerance": tolerance.trim(),
            "certified_physical_bound": bound_text,
            "physical_bound_direction": dir,
            "bound_minus_fom": gap.to_f64(),
            "sdpa_sha256": v.pointer("/inputs/sdpa_sha256").cloned().unwrap_or(Value::Null),
            "certifier_source_sha256": v.pointer("/certifier/source_sha256").cloned().unwrap_or(Value::Null),
        }),
        consistent: !violated,
    }
}
