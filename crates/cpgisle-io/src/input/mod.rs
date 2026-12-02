//! Sequence input (DESIGN §9).

pub mod bed;
pub mod fasta;
pub mod sniff;

pub use fasta::{Contig, FastaReader, RawContig};

/// Input format selection (`--input-format`).
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum InputFormat {
    /// Detect from content.
    #[default]
    Auto,
    /// FASTA (plain or gzip-compressed).
    Fasta,
    /// UCSC 2bit (M5).
    TwoBit,
}
