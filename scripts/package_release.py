#!/usr/bin/env python3
"""Package a Cargo release binary and describe its locked dependency graph."""

import argparse
import gzip
import hashlib
import json
from pathlib import Path
import subprocess
import tarfile
import zipfile


def component(package):
    source = package["source"]
    name, version = package["name"], package["version"]
    result = {
        "type": "library" if source else "application",
        "bom-ref": package["id"],
        "name": name,
        "version": version,
    }
    if source and source.startswith("registry+"):
        result["purl"] = f"pkg:cargo/{name}@{version}"
    if package["license"]:
        result["licenses"] = [{"expression": package["license"]}]
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("tag")
    parser.add_argument("target")
    parser.add_argument("--target-dir", type=Path, default=Path("target"))
    parser.add_argument("--output", type=Path, default=Path("dist"))
    args = parser.parse_args()
    metadata = json.loads(subprocess.check_output(
        ["cargo", "metadata", "--locked", "--format-version", "1", "--all-features", "--filter-platform", args.target]
    ))
    root_id = metadata["resolve"]["root"]
    packages = {package["id"]: package for package in metadata["packages"]}
    root = packages[root_id]
    if args.tag != f"v{root['version']}":
        parser.error("tag must match the manifest version exactly")
    windows = "windows" in args.target
    executable = f"kira-intervals{'.exe' if windows else ''}"
    binary = args.target_dir / args.target / "release" / executable
    with binary.open("rb") as stream:
        binary_hash = hashlib.file_digest(stream, "sha256").hexdigest()
    app = component(root)
    app["hashes"] = [{"alg": "SHA-256", "content": binary_hash}]
    app["properties"] = [{"name": "kira-intervals:rust-target", "value": args.target}]
    bom = {
        "bomFormat": "CycloneDX",
        "specVersion": "1.6",
        "version": 1,
        "metadata": {"component": app},
        "components": [component(package) for key, package in sorted(packages.items()) if key != root_id],
        "dependencies": [{"ref": node["id"], "dependsOn": sorted(node["dependencies"])}
                         for node in sorted(metadata["resolve"]["nodes"], key=lambda entry: entry["id"])],
    }
    args.output.mkdir(exist_ok=True, parents=True)
    backend = "avx2" if args.target.startswith("x86_64-") else "neon"
    basename = f"kira-intervals-{args.tag}-{args.target}-{backend}"
    sbom_name = f"{basename}.cdx.json"
    sbom_data = (json.dumps(bom, indent=2) + "\n").encode()
    (args.output / sbom_name).write_bytes(sbom_data)
    files = {executable: binary.read_bytes(), "README.md": Path("README.md").read_bytes(),
             "LICENSE": Path("LICENSE").read_bytes(), sbom_name: sbom_data}
    if windows:
        archive = args.output / f"{basename}.zip"
        with zipfile.ZipFile(archive, "w") as output:
            for name, data in files.items():
                output.writestr(zipfile.ZipInfo(f"{basename}/{name}"), data, compress_type=zipfile.ZIP_DEFLATED)
    else:
        import io
        archive = args.output / f"{basename}.tar.gz"
        with archive.open("wb") as stream, gzip.GzipFile(filename="", mode="wb", fileobj=stream, mtime=0) as compressed:
            with tarfile.open(fileobj=compressed, mode="w") as output:
                for name, data in files.items():
                    info = tarfile.TarInfo(f"{basename}/{name}")
                    info.size = len(data)
                    info.mode = 0o755 if name == executable else 0o644
                    output.addfile(info, io.BytesIO(data))
    with archive.open("rb") as stream:
        checksum = hashlib.file_digest(stream, "sha256").hexdigest()
    (args.output / f"{archive.name}.sha256").write_text(f"{checksum}  {archive.name}\n", encoding="ascii")


if __name__ == "__main__":
    main()
