# Releasing

The canonical workflow is `.github/workflows/release.yml`. A tag that
matches the manifest version triggers exact-toolchain validation, the test
matrix, pinned BEDTools comparisons, and RustSec. The workflow then builds
and smoke-tests the declared platform binaries, produces archives, SHA-256
checksums and CycloneDX SBOMs, and attests the archives before attaching them
to a GitHub release.

## Repository owner setup

- Require the CI, compatibility and security jobs for changes to the
  protected branch. Restrict creation and modification of version tags.
- Create a protected GitHub environment named `crates-io` and limit it to
  reviewed version tags. Enable the release workflow permissions for contents
  and attestations.
- Register the crate if it has no owner yet, following
  [crates.io Trusted Publishing](https://crates.io/docs/trusted-publishing).
  Configure the repository `ARyaskov/kira-intervals`, workflow
  `release.yml`, and environment `crates-io` as the trusted publisher.
- Before a tag, verify native runner availability and use the package dry-run
  on the release commit. Tag the reviewed commit with the exact package
  version, such as `v0.1.0`.

A release re-run compares existing asset bytes before accepting them and
checks an existing crates.io version's embedded commit ID. If an existing
artifact differs, inspect the original workflow and provenance. Use its
original verified artifacts or create a corrected version. A registry
version cannot be overwritten. A failed crates.io step leaves a draft
GitHub release with the verified assets.

## Local packaging

```sh
cargo package --locked
cargo publish --dry-run --locked --all-features
docker build -t kira-intervals:local .
```

The Dockerfile uses the default feature set. Docker users still need the
native SIMD baseline. `packaging/bioconda` contains a local recipe draft.
A submission needs the real release URL and checksum, and channel
verification of the exact compiler and runtime targets. The workflow and
recipe are prepared for validation. No release tag or package was published
during implementation.
