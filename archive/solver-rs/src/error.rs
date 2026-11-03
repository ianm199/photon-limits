use std::path::PathBuf;

#[derive(Debug, thiserror::Error)]
pub enum SolverError {
    #[error("{path}:{line}: {msg}")]
    Sdpa { path: PathBuf, line: usize, msg: String },
    #[error("cannot access {path}: {source}")]
    Io {
        path: PathBuf,
        #[source]
        source: std::io::Error,
    },
    #[error("metadata: {0}")]
    Meta(String),
    #[error("invalid option: {0}")]
    Options(String),
    #[error("infeasible input: {0}")]
    Infeasible(String),
    #[error("numerical failure: {0}")]
    Numerical(String),
    #[error("eigensolver failed on block {block}: {msg}")]
    Eig { block: usize, msg: String },
    #[error("certifier: {0}")]
    Certifier(String),
}

impl SolverError {
    pub fn io(path: impl Into<PathBuf>, source: std::io::Error) -> Self {
        SolverError::Io { path: path.into(), source }
    }
}
