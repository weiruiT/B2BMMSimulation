"""Plan and validate an independent uniform-field Magboltz swarm experiment."""
from __future__ import annotations

import argparse
from array import array
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import re
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config.defaults import read_defaults
from config.result_paths import resolve_existing

FIELD = "electric_field_V_per_cm"
COLLISIONS = "magboltz_collision_units"
COEFFICIENTS = ("drift_velocity_cm_per_ns", "longitudinal_diffusion_sqrt_cm",
                "transverse_diffusion_sqrt_cm", "townsend_per_cm", "attachment_per_cm")
ERRORS = ("drift_velocity_error_pct", "longitudinal_diffusion_error_pct",
          "transverse_diffusion_error_pct", "townsend_error_pct", "attachment_error_pct")
EFFECTIVE = "effective_townsend_per_cm"
COLUMNS = (FIELD, *COEFFICIENTS, EFFECTIVE, COLLISIONS, *ERRORS)


def parse_fields(text: str) -> list[float]:
    values = [float(token) for token in re.split(r"[\s,]+", text.strip()) if token]
    if not values or any(not math.isfinite(v) or v <= 0 for v in values):
        raise ValueError("Gas scan requires finite positive fields in V/cm")
    if len(set(values)) != len(values):
        raise ValueError("Duplicate electric field in gas scan")
    return sorted(values)


def derive_fields(report: dict) -> tuple[list[float], dict]:
    """Include both nominal drift/amplification fields and sampled local field range.

    Bulk samples are not an upper bound on the microscopic field near mesh wires.
    A scan with greater extent may be supplied explicitly, independently of the map.
    """
    if report.get("status") != "passed":
        raise ValueError("Cannot derive gas scan from unvalidated field report")
    regions = report["regions"]
    if {(r["side"], r["region"]) for r in regions} != {
            (side, region) for side in ("A", "B") for region in ("drift", "amplification")} or len(regions) != 4:
        raise ValueError("Expected four distinct field regions")
    nominal = [float(r["nominal_field_V_per_cm"]) for r in regions]
    maxima = [float(r["max_sampled_field_magnitude_V_per_cm"]) for r in regions]
    if any(not math.isfinite(v) or v < 0 for v in nominal + maxima):
        raise ValueError("Invalid field magnitude in field validation report")
    nonzero = [v for v in nominal + maxima if v > 0]
    if not nonzero:
        raise ValueError("Both sides unpowered: set explicit positive gas scan fields")
    # Include sampled local fields themselves, nominal values, and six log
    # points with a modest margin. Rounding removes float representations of
    # nominal HV/gap such as 64999.999999999985.
    low, high = min(nonzero) / 2, max(nonzero) * 1.25
    grid = [low * (high / low) ** (i / 5) for i in range(6)]
    values = sorted({float(f"{v:.12g}") for v in nominal + [max(maxima)] + grid if v > 0})
    return values, {"nominal_fields_V_per_cm": nominal, "max_sampled_field_V_per_cm": max(maxima),
                    "sample_definition": report["sample_definition"],
                    "limitation": "Bulk sampled maximum is not a global maximum near wires; scan extent is heuristic."}


def valid_rows(path: Path, expected_fields: list[float], collisions: int) -> list[dict]:
    rows = []
    with path.open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream)
        if tuple(reader.fieldnames or []) != COLUMNS:
            raise ValueError("Unexpected gas transport CSV schema")
        for index, raw in enumerate(reader):
            if index >= len(expected_fields) or None in raw:
                raise ValueError("Extra/malformed gas transport row")
            row = {k: float(raw[k]) for k in COLUMNS if k != COLLISIONS}
            row[COLLISIONS] = int(raw[COLLISIONS])
            if row[COLLISIONS] != collisions or not math.isclose(row[FIELD], expected_fields[index], rel_tol=1e-14):
                raise ValueError("Gas transport row inconsistent with scan plan")
            if any(not math.isfinite(row[k]) or row[k] < 0 for k in COEFFICIENTS):
                raise ValueError("Invalid swarm coefficient")
            if not 0 < row[COEFFICIENTS[0]] < 29.9792458 or any(row[k] <= 0 for k in COEFFICIENTS[1:3]):
                raise ValueError("Nonphysical drift speed or diffusion coefficient")
            if not math.isclose(row[EFFECTIVE], row["townsend_per_cm"] - row["attachment_per_cm"],
                                abs_tol=1e-12, rel_tol=1e-12):
                raise ValueError("Effective Townsend coefficient must equal alpha minus eta")
            for coefficient, error in zip(COEFFICIENTS, ERRORS):
                if math.isnan(row[error]):
                    continue
                if not math.isfinite(row[error]) or row[error] <= 0 or row[coefficient] == 0:
                    raise ValueError("Invalid relative uncertainty")
            rows.append(row)
    if len(rows) != len(expected_fields):
        raise ValueError("Incomplete gas scan")
    return rows


def clean(value):
    if isinstance(value, float) and math.isnan(value):
        return None
    return value


def sha(path: Path) -> str:
    return hashlib.sha256(path.read_bytes()).hexdigest()


def write_root(path: Path, rows: list[dict], metadata: dict, validation: dict | None):
    import ROOT

    path.parent.mkdir(parents=True, exist_ok=True)
    output = ROOT.TFile.Open(str(path), "RECREATE")
    if not output or output.IsZombie():
        raise ValueError("Failed to create gas transport ROOT file")
    tree = ROOT.TTree("GasTransport", "Uniform-field Magboltz swarm coefficients")
    buffers = {key: array("i" if key == COLLISIONS else "d", [0]) for key in COLUMNS}
    for key, buf in buffers.items():
        tree.Branch(key, buf, key + ("/I" if key == COLLISIONS else "/D"))
    for row in rows:
        for key, buf in buffers.items():
            buf[0] = row[key]
        tree.Fill()
    tree.Write()
    ROOT.TNamed("Metadata", json.dumps(metadata, allow_nan=False, indent=2)).Write()
    if validation:
        ROOT.TNamed("FieldValidation", json.dumps(validation, allow_nan=False, indent=2)).Write()
    output.Close()
    check = ROOT.TFile.Open(str(path))
    try:
        tree = check.Get("GasTransport")
        if not tree or tree.GetEntries() != len(rows) or not check.Get("Metadata"):
            raise ValueError("Gas ROOT round-trip entry count/metadata mismatch")
        for entry, row in enumerate(rows):
            tree.GetEntry(entry)
            for key in COLUMNS:
                value = getattr(tree, key)
                if isinstance(row[key], float) and math.isnan(row[key]):
                    if not math.isnan(value):
                        raise ValueError("Missing gas uncertainty lost in ROOT serialization")
                elif value != row[key]:
                    raise ValueError(f"Gas ROOT round-trip mismatch: {key}")
    finally:
        check.Close()


def save_metadata(run: Path):
    plan = json.loads((run / "gas_scan_plan.json").read_text(encoding="utf-8"))
    defaults = read_defaults()
    source_names = ("CMakeLists.txt", "src/Simulation.hh", "src/gas_transport.cc", "src/check_field.cc",
                    "config/defaults.py", "config/result_paths.py", "scripts/run_gas_transport.sh", "scripts/run_common.sh",
                    "scripts/probe_environment.py", "analysis/gas_transport.py", "field/compose_field.py")
    loaded = []
    for line in (run / "logs/gas_dynamic_libraries.txt").read_text().splitlines():
        if "libMagboltz.so" in line:
            candidate = Path(line.split("=>", 1)[-1].strip().split(" (", 1)[0])
            if candidate.is_file():
                loaded.append(candidate.resolve(strict=True))
    if len(loaded) != 1:
        raise ValueError("Cannot uniquely identify the loaded Magboltz library")
    library = loaded[0]
    library_info = {"path": str(library), "sha256": sha(library),
                    "kind": "installed"}
    requested_local = os.environ.get("B2B_MAGBOLTZ_LOCAL_LIB")
    if requested_local:
        expected = Path(requested_local).resolve(strict=True)
        if library != expected:
            raise ValueError("Requested local Magboltz is not the library resolved by ldd")
        manifest_path = expected.parent / "local_magboltz_manifest.json"
        manifest = json.loads(manifest_path.read_text())
        if manifest.get("status") != "built" or manifest.get("library_sha256") != library_info["sha256"]:
            raise ValueError("Local Magboltz provenance/hash mismatch")
        library_info.update(kind="local_format_workaround", manifest=manifest,
                            manifest_sha256=sha(manifest_path))
    metadata = {
        "run_id": run.name, "scope": "macroscopic_uniform_electric_field_gas_transport",
        "gas": {"composition_percent": {g: defaults[f"GAS_{g.upper()}_PERCENT"] for g in ("Ar", "CO2", "CF4")},
                "temperature_K": defaults["GAS_TEMPERATURE_K"], "pressure_Torr": defaults["GAS_PRESSURE_TORR"],
                "penning_enabled": bool(defaults["PENNING_ENABLED"])},
        "magnetic_field_T": 0,
        "magboltz_library": library_info,
        "configuration": {"source": os.environ.get("B2B_DEFAULTS_SOURCE"), "snapshot": "configuration/defaults.env",
                          "snapshot_sha256": sha(run / "configuration/defaults.env"),
                          "generated_cpp_sha256": sha(run / "build/generated/Defaults.hh")},
        "scan_plan": plan,
        "sources_sha256": {name: sha(Path(name)) for name in source_names},
        "executables_sha256": {"gas_transport": sha(run / "build/bin/gas_transport")},
        "random_engine": "Magboltz internal RM48; installed public API does not expose seed setter; field order fixed",
        "magboltz_defaults": {"thermal_gas_motion": False, "automatic_energy_limit": True},
        "electron_collision_tables": "Not generated or consumed by this macroscopic swarm study",
        "units": {FIELD: "V/cm", COEFFICIENTS[0]: "cm/ns (positive longitudinal speed)",
                  COEFFICIENTS[1]: "sqrt(cm)", COEFFICIENTS[2]: "sqrt(cm)",
                  COEFFICIENTS[3]: "1/cm", COEFFICIENTS[4]: "1/cm", EFFECTIVE: "1/cm",
                  COLLISIONS: "requested multiples of 10^7 Monte Carlo collisions; actual internal count can differ",
                  "errors": "native Magboltz relative percentages, NaN if unavailable/zero coefficient"},
        "effective_townsend": "alpha - eta; uncertainty not propagated without their covariance",
    }
    (run / "run_parameters.json").write_text(json.dumps(metadata, indent=2, allow_nan=False) + "\n")


def archive(run: Path):
    metadata = json.loads((run / "run_parameters.json").read_text(encoding="utf-8"))
    plan = metadata["scan_plan"]
    rows = valid_rows(run / "csv/gas_transport.csv", plan["fields_V_per_cm"], plan["magboltz_collision_units"])
    field_report = run / "csv/field_runtime_validation.json"
    validation = json.loads(field_report.read_text()) if field_report.exists() else None
    write_root(run / "root/gas_transport.root", rows, metadata, validation)
    report = {"status": "passed", "point_count": len(rows), "units": metadata["units"],
              "effective_townsend": metadata["effective_townsend"], "root": "root/gas_transport.root",
              "root_entries": len(rows), "points": [{k: clean(v) for k, v in row.items()} for row in rows],
              "csv_sha256": sha(run / "csv/gas_transport.csv"),
              "limitations": ["Swarm coefficients describe uniform fields, not individual avalanche histories.",
                              "Numerical sanity checks are not experimental calibration.",
                              "No independent estimate of alpha/eta covariance is available."]}
    (run / "gas_transport_summary.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    plan = sub.add_parser("plan")
    source = plan.add_mutually_exclusive_group(required=True)
    source.add_argument("--fields")
    source.add_argument("--field-validation", type=resolve_existing)
    plan.add_argument("--collisions", type=int, required=True)
    plan.add_argument("--output", type=Path, required=True)
    result = sub.add_parser("archive")
    result.add_argument("--run", type=resolve_existing, required=True)
    meta = sub.add_parser("metadata")
    meta.add_argument("--run", type=resolve_existing, required=True)
    args = parser.parse_args()
    if args.command == "archive":
        archive(args.run)
        return
    if args.command == "metadata":
        save_metadata(args.run)
        return
    if not 0 < args.collisions <= 2**31 - 1:
        raise ValueError("Invalid collision units")
    if args.fields is not None:
        fields, details = parse_fields(args.fields), {"source": "explicit_fields"}
    else:
        fields, details = derive_fields(json.loads(args.field_validation.read_text()))
        details.update({"source": "field_runtime_validation", "field_validation_sha256": sha(args.field_validation)})
    args.output.write_text(json.dumps({"fields_V_per_cm": fields, "magboltz_collision_units": args.collisions,
                                      **details}, indent=2, allow_nan=False) + "\n")
    print(" ".join(f"{field:.17g}" for field in fields))


if __name__ == "__main__":
    try:
        main()
    except (ValueError, OSError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        sys.exit(1)
