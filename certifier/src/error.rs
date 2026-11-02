use thiserror::Error;

/// Every reason the certifier refuses. The message becomes the
/// `refused: <reason>` status, so it must be deterministic.
#[derive(Debug, Error)]
pub enum CertError {
    #[error("cannot read {what}: {msg}")]
    Io { what: &'static str, msg: String },
    #[error("malformed SDPA file: {0}")]
    Sdpa(String),
    #[error("malformed metadata: {0}")]
    Meta(String),
    #[error("malformed dual vector: {0}")]
    Dual(String),
    #[error("sdpa sha256 mismatch: metadata says {expected}, file is {actual}")]
    HashMismatch { expected: String, actual: String },
    #[error("identity direction claim failed: {0}")]
    IdentityClaim(String),
    #[error("numerical failure: {0}")]
    Numerical(String),
    #[error("verification failed: {0}")]
    Verification(String),
    #[error("trace bound not proven: {0}")]
    TraceBound(String),
}
