//! Independent fp64 certifier for SDPA-format semidefinite programming bounds.

pub mod assemble;
pub mod bound;
pub mod certify;
pub mod dd_ldl;
pub mod dense_assemble;
pub mod dense_bound;
pub mod dense_certify;
pub mod dense_input;
pub mod error;
pub mod exact;
pub mod inputs;
pub mod par;
pub mod sandwich;
pub mod sdpa;
pub mod sparse_bound;
pub mod sparse_certify;
pub mod sparse_input;

/// Serializes a report deterministically: keys sorted (serde_json's map is a
/// BTreeMap), floats in shortest round-trip form, two-space indent, trailing
/// newline.
pub fn to_canonical_json(v: &serde_json::Value) -> String {
    let mut s = serde_json::to_string_pretty(v).unwrap_or_else(|_| "{}".to_owned());
    s.push('\n');
    s
}
