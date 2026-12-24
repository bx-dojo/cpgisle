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
- `CHANGELOG.md`: rename `[Unreleased]` to `[$v] - <date>` and add the link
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
binaries, no GitHub release; one job builds both macOS binaries). Fix failures
on the release branch.

A macOS job that is cancelled after about 15 minutes with no steps run got no
runner from GitHub. Nothing is wrong with the build: run it again later
(`gh run rerun <id> --failed`).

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
notes. Check it, then publish it on GitHub
(`gh release edit "v$v" --draft=false --latest`). Publishing it starts the
crates.io upload (§4) and the Zenodo archive.

Pushing `main` also runs `pages.yml`, which rebuilds the website
(`https://bx-dojo.github.io/cpgisle/`) from the released docs. One-time setup:
Settings → Pages → Source: GitHub Actions (Pages needs a public repository or
a paid plan).

## 4. crates.io (automatic)

Publishing the GitHub release starts `crates.yml`, which checks that the tag
matches the version in `Cargo.toml` and runs `cargo publish --workspace`
(cpgisle-core, cpgisle-io, cpgisle, in dependency order; `cpgisle-web` is not
published). It authenticates with crates.io Trusted Publishing, so no API
token is stored in the repository. Check the run under Actions → crates.io. A
published version cannot be replaced, only yanked.

The release must be published by a person (in the browser or with `gh`):
GitHub does not start workflows for events caused by a workflow's own token.

If the run fails, fix the cause and run it again by hand (Actions →
crates.io → Run workflow, with the tag), or publish locally with
`cargo publish -p <crate>` for the crates that are still missing.

One-time setup (done for cpgisle-core, cpgisle-io and cpgisle): on
crates.io, each crate's Settings → Trusted Publishing names the repository
`bx-dojo/cpgisle`, the workflow `crates.yml` and the environment `crates-io`.
A new crate in the workspace must be published once by hand before it can be
set up this way.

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
