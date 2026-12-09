# Releasing cpgisle

Gitflow (CLAUDE.md): `release/<x.y.z>` from `develop` → `main` (tagged
`v<x.y.z>`) → back into `develop`. Steps marked **(maintainer)** publish
something and are done by hand.

Commands use the shell variable `v` for the version, e.g. `v=0.3.0`.

## 1. Release branch

```bash
git checkout -b "release/$v" develop
```

- Version in `Cargo.toml`: `[workspace.package] version` and the `version` of
  `cpgisle-core` / `cpgisle-io` in `[workspace.dependencies]`.
- `CHANGELOG.md`: rename `[Unreleased]` to `[$v] — <date>` and add the link
  at the bottom.
- `CITATION.cff`: `version`, and `date-released: <date>`.
- `packaging/bioconda/cpgisle/meta.yaml`: `version`.
- `cargo update --workspace` (lock file entries of the workspace crates).
- Checks:

  ```bash
  cargo fmt --all -- --check
  cargo clippy --workspace --all-targets -- -D warnings
  cargo test --workspace
  cargo +1.85 check --workspace --all-targets      # MSRV
  cargo publish --workspace --dry-run              # packages and builds all three crates
  ```

## 2. Platform tests (maintainer)

```bash
git push -u origin "release/$v"
```

This runs `ci.yml` (Linux x86_64: fmt, clippy, tests, MSRV),
`platforms.yml` (tests on Linux aarch64, macOS arm64 and Windows; x86_64
macOS cross-built) and the build matrix of `release.yml` (all five release
binaries, no GitHub release). Fix failures on the release branch.

## 3. Merge and tag (maintainer)

```bash
git checkout main && git merge --no-ff "release/$v"
git tag -a "v$v" -m "cpgisle $v"
git checkout develop && git merge --no-ff "release/$v"
git push origin main develop "v$v"
```

The tag starts `release.yml`. It tests and builds binaries for Linux
x86_64/aarch64, macOS arm64/x86_64 and Windows x86_64, then creates a **draft**
GitHub release with the archives, `SHA256SUMS` and the CHANGELOG section as
notes. Check it, then publish it on GitHub.

Pushing `main` also runs `pages.yml`, which rebuilds the website
(`https://bx-dojo.github.io/cpgisle/`) from the released docs. One-time setup:
Settings → Pages → Source: GitHub Actions (Pages needs a public repository or
a paid plan).

## 4. crates.io (maintainer)

In dependency order (each must be on the index before the next one builds):

```bash
cargo publish -p cpgisle-core
cargo publish -p cpgisle-io
cargo publish -p cpgisle
```

(or `cargo publish --workspace`, which does the same in order). A published
version cannot be replaced, only yanked.

## 5. Bioconda (maintainer)

1. `curl -sL "https://github.com/bx-dojo/cpgisle/archive/refs/tags/v$v.tar.gz" | sha256sum`
2. Put the checksum into `packaging/bioconda/cpgisle/meta.yaml` (commit it on
   `develop`).
3. Fork `bioconda/bioconda-recipes`, copy `packaging/bioconda/cpgisle/` to
   `recipes/cpgisle/` and open a pull request. Bioconda CI builds Linux x86_64
   and aarch64 and macOS x86_64 and arm64 (`extra.additional-platforms`).
   Later versions are picked up by the Bioconda autobump bot.

## 6. Afterwards

- Check `cargo install cpgisle` and `conda install -c bioconda cpgisle`.
- README install instructions match what is published.
