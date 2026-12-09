# Packaging

- `bioconda/cpgisle/`: recipe for [Bioconda](https://bioconda.github.io/),
  submitted as a pull request to `bioconda/bioconda-recipes`
  (`recipes/cpgisle/`) after each release. The `sha256` is that of the tag
  archive; see [docs/RELEASING.md](../docs/RELEASING.md).
- Binaries for Linux, macOS and Windows are built by
  `.github/workflows/release.yml` when a `v*` tag is pushed.
