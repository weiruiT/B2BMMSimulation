"""Paths for classified simulation outputs and immutable legacy provenance.

Old output paths are resolved through results/catalog.json without editing
historical metadata, CSV, ROOT, source hash or loader logs.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import re

PROJECT = Path(__file__).resolve().parents[1]
FIELD = "01_field_validation"
GAS = "02_gas_transport"
SINGLE = "03_single_electron"
PRIMARY = "04_primary_ionisation"
MUON = "05_muon_response"
SCANS = "06_parameter_scans"
VERIFY = "07_verification"
CATEGORIES = (FIELD, GAS, SINGLE, PRIMARY, MUON, SCANS, VERIFY)
ID = re.compile(r"[A-Za-z0-9][A-Za-z0-9_.-]*\Z")


def _moves(project: Path):
    catalog = project / "results/catalog.json"
    return json.loads(catalog.read_text(encoding="utf-8"))["moves"] if catalog.is_file() else []


def resolve_existing(path, project=PROJECT) -> Path:
    """Resolve an existing path, or an old results/... prefix from the catalog.

    Never guess by matching a basename or substitute another physical run.
    Paths outside the project's old results tree are not remapped.
    """
    project = Path(project).resolve()
    p = Path(path).expanduser()
    if p.exists():
        return p.resolve(strict=True)
    if not p.is_absolute() and p.parts and p.parts[0] == "results":
        p = project / p
        if p.exists():
            return p.resolve(strict=True)
    try:
        rel = p.absolute().relative_to(project)
    except ValueError:
        raise FileNotFoundError(path) from None
    if not rel.parts or rel.parts[0] != "results" or ".." in rel.parts:
        raise FileNotFoundError(path)
    for move in sorted(_moves(project), key=lambda m: len(Path(m["old"]).parts), reverse=True):
        old = Path(move["old"])
        if move.get("status") != "moved" or not rel.is_relative_to(old):
            continue
        target = (project / move["new"] / rel.relative_to(old)).resolve(strict=True)
        if not target.is_relative_to(project):
            raise ValueError(f"Catalog target leaves project: {target}")
        return target
    raise FileNotFoundError(path)


def run_id_exists(run_id: str, project=PROJECT) -> bool:
    """Check current categorized runs and legacy IDs (including archived IDs)."""
    if not ID.fullmatch(run_id):
        raise ValueError("Unsafe run ID")
    results = Path(project) / "results"
    if (results / run_id).exists():
        return True
    if any(move["old"] == f"results/{run_id}" for move in _moves(Path(project))):
        return True
    patterns = (f"*/{run_id}", f"*/*/{run_id}", f"{SCANS}/*/points/{run_id}")
    return any(p.exists() for pattern in patterns for p in results.glob(pattern))


def new_run_path(category: str, run_id: str, scan_id: str | None = None, project=PROJECT) -> Path:
    """Allocate a destination name only; the runner creates it exclusively."""
    if category not in CATEGORIES or not ID.fullmatch(run_id):
        raise ValueError("Unsafe result category or run ID")
    if run_id_exists(run_id, project):
        raise FileExistsError(f"Run ID already exists: {run_id}")
    project = Path(project).resolve()
    root = project / "results"
    if not root.resolve().is_relative_to(project):
        raise ValueError("Results directory leaves project")
    if scan_id is not None:
        if category != SINGLE or not ID.fullmatch(scan_id):
            raise ValueError("Invalid scan destination")
        parent = root / SCANS / scan_id / "points"
    else:
        parent = root / category
    if not parent.resolve().is_relative_to(root.resolve()):
        raise ValueError("Result destination leaves results directory")
    return parent / run_id


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    resolver = sub.add_parser("resolve")
    resolver.add_argument("path")
    allocator = sub.add_parser("new-run")
    allocator.add_argument("category", choices=CATEGORIES)
    allocator.add_argument("run_id")
    allocator.add_argument("--scan-id")
    args = parser.parse_args()
    if args.command == "resolve":
        print(resolve_existing(args.path))
    else:
        print(new_run_path(args.category, args.run_id, args.scan_id))


if __name__ == "__main__":
    main()
