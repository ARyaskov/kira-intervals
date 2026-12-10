# Security policy

Use [GitHub private vulnerability reporting](https://github.com/ARyaskov/kira-intervals/security/advisories/new)
for security findings once the repository owner enables it. Include the
affected version, input format, observable impact and a minimal reproducer
through the private channel. Avoid publicly posting sensitive input.

The security workflow checks RustSec advisories, source restrictions, yanked
dependencies and licenses. Persistent indexes are checked on opening.
Applications opting into mmap must maintain the immutable-file contract
documented in [KINT format](docs/INDEX_FORMAT.md).
