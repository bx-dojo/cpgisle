//! `cpgisle` in the browser (DESIGN §16): the `detect` and `annotate`
//! pipeline compiled to WebAssembly for the page at `/cpgisle/app/`.
//!
//! The page builds a `cpgisle` command line; [`run::run`] parses it with the
//! binary's own definition (`cpgisle::cli`, `cpgisle::config`), reads the
//! files the user added to the page ([`files::FileSet`]) and writes the
//! outputs with the `cpgisle-io` writers, contig by contig on one thread.
//! The output is byte-identical to the CLI's (tested in
//! `crates/cpgisle/tests/web.rs`). [`schema`] describes the command line for
//! the page's form. The JavaScript bindings (`wasm` module) exist only on
//! `wasm32`.

pub mod files;
pub mod run;
pub mod schema;

#[cfg(target_arch = "wasm32")]
mod wasm;
