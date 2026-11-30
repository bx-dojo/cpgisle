//! Error type of the core crate.

/// Errors produced by core algorithms.
#[derive(Debug, thiserror::Error)]
pub enum CoreError {
    /// A parameter value is out of its valid range.
    #[error("invalid parameter: {0}")]
    InvalidParameter(String),
}
