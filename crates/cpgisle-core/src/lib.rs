//! Core logic for `cpgisle`: sequence normalization, composition statistics,
//! CpG island detectors, annotation (shores/shelves, merge, cluster) and the
//! per-contig pipeline.
//!
//! This crate performs **no file I/O**; every algorithm operates on normalized
//! byte slices (`A C G T N`). See `docs/DESIGN.md` for the architecture and
//! `docs/ALGORITHMS.md` for the algorithm specifications.
//!
//! Coordinates are 0-based, half-open `[start, end)`, `u64` throughout.

pub mod annotate;
pub mod chunk;
pub mod detect;
pub mod error;
pub mod interval;
pub mod measures;
pub mod pipeline;
pub mod profile;
pub mod region;
pub mod seq;
pub mod stats;

pub use error::CoreError;
