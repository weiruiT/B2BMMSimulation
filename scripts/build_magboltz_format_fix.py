#!/usr/bin/env python3
"""Build an isolated Magboltz library for a known Fortran FORMAT error.

This is an opt-in diagnostic workaround, not an installation or a physics
model change. The exact one-byte correction is recorded alongside the
compiler, source and library hashes. Verify an unpatched low-field sample
before using the local library for high-field transport calculations.
"""
import argparse
import hashlib
import json
from pathlib import Path
import subprocess


def sha256(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--source", type=Path, required=True)
    parser.add_argument("--installed-library", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--compiler", default="/usr/bin/f95")
    args = parser.parse_args()
    source = args.source.resolve(strict=True)
    installed = args.installed_library.resolve(strict=True)
    raw = source.read_bytes()
    old = b"FORMAT(/,' ALPHA=',F9.2' +- '"
    new = b"FORMAT(/,' ALPHA=',F9.2,' +- '"
    if raw.count(old) != 1:
        raise SystemExit("Expected exactly one known malformed SST FORMAT; refusing unknown source")
    out = args.output.resolve()
    # No overwrite and no writes outside the designated project results tree.
    results = Path(__file__).resolve().parents[1] / "results"
    if not out.is_relative_to(results.resolve()):
        raise SystemExit("Local workaround must be built inside the project results directory")
    out.mkdir(parents=True, exist_ok=False)
    patched = out / "magboltz.f"
    patched.write_bytes(raw.replace(old, new, 1))
    library = out / "libMagboltz.so.11"
    command = [args.compiler, "-O3", "-DNDEBUG", "-fPIC", "-std=legacy", "-shared",
               "-Wl,-soname,libMagboltz.so.11", "-o", str(library), str(patched)]
    manifest = {
        "scope": "local gas-only FORMAT workaround, does not install or replace any dependency",
        "original_source": str(source), "original_source_sha256": sha256(source),
        "installed_library": str(installed), "installed_library_sha256": sha256(installed),
        "patch": {"before": old.decode(), "after": new.decode(), "changed_bytes": 1},
        "patched_source_sha256": sha256(patched), "compile_command": command,
        "compiler_version": subprocess.check_output([args.compiler, "--version"], text=True).splitlines()[0],
        "status": "building",
    }
    report = out / "local_magboltz_manifest.json"
    report.write_text(json.dumps(manifest, indent=2) + "\n")
    with (out / "compile.log").open("w") as log:
        proc = subprocess.run(command, stdout=log, stderr=subprocess.STDOUT)
    if proc.returncode:
        manifest.update(status="failed", exit_code=proc.returncode)
    else:
        if sha256(source) != manifest["original_source_sha256"] or sha256(installed) != manifest["installed_library_sha256"]:
            raise RuntimeError("Original dependency changed during isolated build")
        manifest.update(status="built", library=str(library), library_sha256=sha256(library))
    report.write_text(json.dumps(manifest, indent=2) + "\n")
    if proc.returncode:
        raise SystemExit(proc.returncode)
    print(library)


if __name__ == "__main__":
    main()
