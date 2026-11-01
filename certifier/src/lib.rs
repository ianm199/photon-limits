//! Independent fp64 certifier for SDPA-format semidefinite programming bounds.

pub mod assemble;
pub mod bound;
pub mod certify;
pub mod error;
pub mod exact;
pub mod inputs;
pub mod sandwich;
pub mod sdpa;

/// Serializes a report deterministically: keys sorted (serde_json's map is a
/// BTreeMap), floats in shortest round-trip form, two-space indent, trailing
/// newline.
pub fn to_canonical_json(v: &serde_json::Value) -> String {
    let mut s = serde_json::to_string_pretty(v).unwrap_or_else(|_| "{}".to_owned());
    s.push('\n');
    s
}
