# cpgisle-core

Core algorithms of [cpgisle](https://github.com/bx-dojo/cpgisle): sequence
normalization, composition statistics, CpG island detectors (UCSC running
score, Gardiner-Garden & Frommer, Takai & Jones, CpGcluster, two-state HMM),
shore/shelf/open-sea annotation, merging, clustering, and exact chunked
(parallel) detection within a contig.

The crate does no file I/O: every algorithm works on normalized byte slices
(`A C G T N`), with 0-based half-open `u64` coordinates. Readers and writers
are in [`cpgisle-io`](https://crates.io/crates/cpgisle-io); the command-line
tool is [`cpgisle`](https://crates.io/crates/cpgisle).

The API follows the needs of the `cpgisle` binary and may change between 0.x
versions. Algorithm specifications: `docs/ALGORITHMS.md` in the repository.

License: MIT.
