# cpgisle-io

Input and output for [cpgisle](https://github.com/bx-dojo/cpgisle): format
sniffing; sequence readers for FASTA (plain, gzip, bgzip, bzip2, xz, zstd),
indexed FASTA (`.fai`, `.gzi`) and UCSC 2bit (versions 0 and 1); feature
writers for BED, the UCSC `cpgIslandExt` table, TSV, GFF3, JSON/NDJSON and
bedGraph (optionally bgzip-compressed); and the TOML parameter files of the
`cpgisle` HMM.

Features `xz` and `zstd` (default on) enable the two codecs that are C
libraries; without them the crate is pure Rust and builds for
`wasm32-unknown-unknown`. Random-access readers read through `ByteSource`,
so inputs need not be files on disk.

Readers hand normalized sequences to
[`cpgisle-core`](https://crates.io/crates/cpgisle-core). The API follows the
needs of the `cpgisle` binary and may change between 0.x versions.

License: MIT.
