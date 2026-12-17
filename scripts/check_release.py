"""Check a release tag and the immutable crates.io package before exchanging OIDC credentials."""

import argparse
import hashlib
import json
import os
from pathlib import Path
import re
import subprocess
import time
import tomllib

NAME = "kira-intervals"
INDEX = f"https://index.crates.io/ki/ra/{NAME}"


def release_version(package, tag):
    version = package["version"]
    if package["name"] != NAME or tag not in (version, f"v{version}"):
        raise ValueError(f"Expected {NAME} with tag v{version} or {version}")
    return version


def git(*args):
    return subprocess.check_output(["git", *args], text=True).strip()


def check_tag(tag, event_sha):
    ref = f"refs/tags/{tag}"
    remote = git("ls-remote", "--exit-code", "origin", ref, ref + "^{}")
    refs = {name: sha for sha, name in (line.split() for line in remote.splitlines())}
    commit = git("rev-parse", "HEAD")
    current = refs.get(ref + "^{}", refs.get(ref))
    if commit != git("rev-parse", event_sha + "^{commit}") or commit != current:
        raise ValueError("The release tag, event and checkout must refer to the same commit")
    if git("status", "--porcelain"):
        raise ValueError("Release checkout must be clean")


def registry_checksum(index, version):
    rows = [json.loads(line) for line in index.splitlines()]
    if not rows:
        raise ValueError("Empty crates.io index")
    seen = set()
    checksum = None
    for row in rows:
        number = row.get("vers")
        if (row.get("name") != NAME or not isinstance(number, str) or not number or number in seen
                or not re.fullmatch("[0-9a-f]{64}", row.get("cksum", ""))
                or not isinstance(row.get("yanked"), bool)):
            raise ValueError("Invalid crates.io index entry")
        seen.add(number)
        if number == version:
            if row["yanked"]:
                raise ValueError(f"{NAME} {version} was yanked and cannot be republished")
            checksum = row["cksum"]
    return checksum


def fetch_index():
    response = subprocess.check_output([
        "curl", "--silent", "--show-error", "--retry", "3", "--max-time", "30",
        "--header", "Cache-Control: no-cache", "--write-out", "\\n%{http_code}", INDEX,
    ])
    body, status = response.rsplit(b"\n", 1)
    if status == b"404":
        raise ValueError("Publish the first version manually and set up Trusted Publishing (docs/RELEASING.md)")
    if status != b"200":
        raise ValueError(f"Unexpected crates.io index status {status!r}")
    return body


def archive_digest(archive, expected=None):
    with archive.open("rb") as stream:
        digest = hashlib.file_digest(stream, "sha256").hexdigest()
    if expected is not None and digest != expected:
        raise ValueError("The crate differs from the validated release package")
    return digest


def is_published(version, digest, *, wait=False):
    for attempt in range(7 if wait else 1):
        if attempt:
            time.sleep(10)
        checksum = registry_checksum(fetch_index(), version)
        if checksum is not None:
            if digest != checksum:
                raise ValueError("The immutable crates.io version differs from the local package")
            return True
    if wait:
        raise ValueError("The published package did not appear in the crates.io index")
    return False


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--wait", action="store_true", help="Require the published checksum")
    args = parser.parse_args()
    with Path("Cargo.toml").open("rb") as manifest:
        package = tomllib.load(manifest)["package"]
    tag = os.environ["GITHUB_REF_NAME"]
    version = release_version(package, tag)
    check_tag(tag, os.environ["GITHUB_SHA"])
    archive = Path("target/package") / f"{NAME}-{version}.crate"
    digest = archive_digest(archive, os.environ.get("EXPECTED_CHECKSUM"))
    published = is_published(version, digest, wait=args.wait)
    if published:
        print(f"Verified {NAME} {version} on crates.io (SHA-256 {digest})")
    with Path(os.environ["GITHUB_OUTPUT"]).open("a", encoding="utf-8") as output:
        print(f"version={version}", file=output)
        print(f"checksum={digest}", file=output)
        print(f"published={str(published).lower()}", file=output)


if __name__ == "__main__":
    main()
