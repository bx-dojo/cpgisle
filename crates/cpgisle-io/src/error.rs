//! Error type of the I/O crate.

/// Errors produced while reading inputs or writing outputs.
#[derive(Debug, thiserror::Error)]
pub enum IoError {
    /// A file could not be opened.
    #[error("cannot open {path}: {source}")]
    Open {
        /// The path as given.
        path: String,
        /// Underlying error.
        #[source]
        source: std::io::Error,
    },
    /// The input is malformed.
    #[error("{input}: {msg}")]
    Parse {
        /// Input name (path or `-`).
        input: String,
        /// What went wrong.
        msg: String,
    },
    /// The input format or compression is recognised but not supported.
    #[error("{input}: {msg}")]
    Unsupported {
        /// Input name (path or `-`).
        input: String,
        /// What is unsupported.
        msg: String,
    },
    /// Any other I/O error.
    #[error(transparent)]
    Io(#[from] std::io::Error),
}
