//! The command line of `cpgisle`: its clap definition ([`cli`]), validation
//! into run configurations ([`config`]), contig selection ([`select`]),
//! features held back for the k-mer counts ([`held`]), and the checks and
//! messages of a run ([`report`]).
//!
//! This library exists so that the web version (`cpgisle-web`, DESIGN §16)
//! accepts exactly the command line of the binary, with the same defaults,
//! messages and provenance. It is **not a stable API**; programs should use
//! `cpgisle-core` and `cpgisle-io`.

pub mod cli;
pub mod config;
pub mod held;
pub mod report;
pub mod select;
