//! Input and output for `cpgisle`: format sniffing, sequence readers (FASTA and
//! its compressed variants, indexed FASTA, 2bit) and feature writers (BED, UCSC
//! `cpgIslandExt` table, TSV, GFF3, JSON/NDJSON, bedGraph).
//!
//! Readers hand normalized sequences to `cpgisle-core`; writers are the only
//! place where internal 0-based half-open coordinates are converted to a
//! format's own convention. See `docs/DESIGN.md` §9–10.

pub mod error;
pub mod hmm_params;
pub mod input;
pub mod output;

pub use error::IoError;
