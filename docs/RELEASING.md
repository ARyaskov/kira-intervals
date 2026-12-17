# CI and releases

Every branch push, pull request and merge queue entry runs formatting,
Clippy, documentation, Python regressions, Cargo packaging and Rust tests.
The matrix covers Linux and macOS on x86-64 and ARM64, plus Windows x86-64.
It exercises the default, minimal and full feature sets and optimized builds.
Security checks scan both lockfiles against the same fresh RustSec snapshot
and run cargo-deny on the full crate graph. They also run daily at 04:35 UTC.
Dependabot checks Cargo and GitHub Actions weekly. Update the security
tool versions and both upstream archive digests together in security.yml.

Compatibility runs on pull requests, merge queue entries, pushes to main,
and the weekly schedule. Release runs include the extended scientific
checks and the performance comparison. Fuzzing runs on its own schedule.
Use the Actions tab for manual CI, security, compatibility or fuzz runs.

## One-time setup

1. Protect the default branch and restrict creation, movement and deletion
   of release tags. Require CI, compatibility and security checks.
2. Create the GitHub Actions environment `crates-io`. Restrict deployments
   to reviewed version tags. Add required reviewers if desired.
3. For a new crate, [crates.io requires an initial publication with an API
   token](https://crates.io/docs/trusted-publishing). Run the local checks
   below on a clean checkout of the reviewed commit, then use
   `cargo publish --locked --all-features --registry crates-io` with local
   credentials once. Do not store a registry API token in GitHub.
4. In the crate settings on crates.io add a GitHub trusted publisher.
   Set owner to `ARyaskov`, repository to `kira-intervals`, workflow filename
   to `release.yml` and environment to `crates-io`. The environment binds
   the publisher to the registry job, separate from artifact attestation.

## Release process

Push a tag matching the package version exactly (for example `v0.1.0` or
`0.1.0`) or publish a GitHub Release for that tag. Both events enter
[release.yml](../.github/workflows/release.yml). Use one spelling per version.
A tag must resolve to the event commit in the original repository.
A missing crate, malformed registry response, yanked version or conflicting
package checksum stops the workflow.

The workflow verifies the package without registry credentials, runs CI,
compatibility and security, then builds and smoke-tests seven native targets.
It attaches archives, SHA-256 checksums and CycloneDX SBOMs to the release
and attests the archives. Existing assets must match byte for byte.

For a new version the protected job rechecks the tag and package checksum
after approval. It exchanges GitHub OIDC credentials for a short-lived
crates.io token scoped to the upload step. The job waits for the sparse
index to report the matching SHA-256. Matching published packages skip
the token exchange and upload. This also supports tagging the manually
published first version. A tag-created draft becomes public only after
registry verification. An already public release stays public on failure.

## Local packaging

```sh
cargo package --locked --all-features
cargo publish --dry-run --locked --all-features --registry crates-io
docker build -t kira-intervals:local .
```

The Dockerfile uses the default feature set. Docker users still need the
native SIMD baseline. `packaging/bioconda` contains a local recipe draft.
A submission needs the real release URL and checksum, and channel
verification of the exact compiler and runtime targets. The workflow and
recipe are prepared for validation. No release tag or package was published
during implementation.
