#!/usr/bin/env python3
"""Scan one physical variable through the validated single-electron runner.

Each point is a complete, independently reproducible run. Do not combine
events across different voltages, drift depths, or physical detector sides.
The scan records the explicitly applied off-side voltages as well as the
transported sides. No monotonic trend is assumed by this program.
"""
from __future__ import annotations

import argparse
from array import array
import csv
from datetime import datetime
import hashlib
import json
import math
import os
from pathlib import Path
import re
import subprocess
import sys

PROJECT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT))
from config.defaults import parse_defaults, resolve_path
from config.result_paths import SCANS, run_id_exists


AXIS_UNITS = {"hv": "V", "ed": "V/cm", "depth": "1"}
STRING_COLUMNS = ("run_id", "axis", "axis_unit", "active_sides", "scan_side", "side", "start_mode", "output_level")
RATIOS = ("collection", "drift_survival", "conditional_mesh_transmission", "total_primary_transmission")
INTEGER_COLUMNS = ("point_index", "events", "seed", "positive_gain_count", "zero_gain_count",
                   *(f"{name}_{count}" for name in RATIOS for count in ("numerator", "denominator")))
FLOAT_COLUMNS = ("axis_value", "drift_fraction", "hv_a_V", "ed_a_V_per_cm", "hv_b_V", "ed_b_V_per_cm",
                 "mesh_voltage_a_V", "cathode_voltage_a_V", "mesh_voltage_b_V", "cathode_voltage_b_V",
                 "mean_avalanche_ne", "mean_effective_gain", "effective_gain_standard_error",
                 "effective_gain_sample_std", "effective_gain_relative_std", "positive_gain_mean",
                 "positive_gain_sample_std", "zero_gain_probability", "zero_gain_wilson95_low", "zero_gain_wilson95_high",
                 "conditional_first_arrival_mean_ns", "conditional_first_arrival_sample_std_ns",
                 *(f"{name}_{stat}" for name in RATIOS for stat in ("estimate", "wilson95_low", "wilson95_high")))
COLUMNS = STRING_COLUMNS + INTEGER_COLUMNS + FLOAT_COLUMNS


def sha256(data):
    return hashlib.sha256(data).hexdigest()


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def write_json(path, payload):
    temporary = path.with_suffix(path.suffix + ".tmp")
    temporary.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    temporary.replace(path)


def write_csv(path, rows):
    temporary = path.with_suffix(path.suffix + ".tmp")
    with temporary.open("w", newline="", encoding="utf-8") as out:
        writer = csv.DictWriter(out, COLUMNS)
        writer.writeheader()
        writer.writerows(rows)
    temporary.replace(path)


def ratio_columns(row, name, ratio):
    if ratio is None:
        return  # Empty CSV entry / NaN ROOT entry indicates unavailable, not zero.
    for key in ("numerator", "denominator", "estimate"):
        row[f"{name}_{key}"] = ratio.get(key)
    limits = ratio.get("wilson95")
    if limits:
        row[f"{name}_wilson95_low"], row[f"{name}_wilson95_high"] = limits


def scan_row(point_index, value, axis, scan_side, metadata, summary, side):
    field = metadata["field_settings"]
    a, b = field["side_a"], field["side_b"]
    report = summary[f"validation_{side}"]
    gain = report.get("gain_statistics", {})
    row = {
        "run_id": metadata["run_id"], "point_index": point_index, "axis": axis,
        "axis_value": value, "axis_unit": AXIS_UNITS[axis], "active_sides": metadata["active_sides"],
        "scan_side": scan_side, "side": side, "start_mode": metadata["start_mode"],
        "drift_fraction": metadata["drift_fraction"], "output_level": metadata["output_level"],
        "events": report["events"], "seed": metadata["seeds"][side],
        "hv_a_V": a["hv_V"], "ed_a_V_per_cm": a["edrift_V_cm"],
        "hv_b_V": b["hv_V"], "ed_b_V_per_cm": b["edrift_V_cm"],
        "mesh_voltage_a_V": a["v_mesh_V"], "cathode_voltage_a_V": a["v_cathode_V"],
        "mesh_voltage_b_V": b["v_mesh_V"], "cathode_voltage_b_V": b["v_cathode_V"],
        "mean_avalanche_ne": report["mean_ne"],
        "mean_effective_gain": report["mean_collected_electrons_per_injected_electron"],
        "effective_gain_standard_error": gain.get("standard_error"),
        "effective_gain_sample_std": gain.get("sample_std"), "effective_gain_relative_std": gain.get("relative_std"),
        "positive_gain_count": gain.get("positive_count"), "positive_gain_mean": gain.get("positive_mean"),
        "positive_gain_sample_std": gain.get("positive_sample_std"), "zero_gain_count": gain.get("zero_count"),
        "zero_gain_probability": gain.get("zero_probability"),
        "conditional_first_arrival_mean_ns": report["conditional_first_arrival_mean_ns"],
        "conditional_first_arrival_sample_std_ns": report["conditional_first_arrival_sample_std_ns"],
    }
    if gain.get("zero_wilson95"):
        row["zero_gain_wilson95_low"], row["zero_gain_wilson95_high"] = gain["zero_wilson95"]
    ratio_columns(row, "collection", report.get("collection_efficiency") or {
        "numerator": report["events_with_collected_charge"], "denominator": report["events"],
        "estimate": report["single_electron_collection_probability"],
        "wilson95": report["collection_probability_wilson95"],
    })
    transport = report.get("transport_efficiencies", {})
    for name in RATIOS[1:]:
        ratio_columns(row, name, transport.get(name))
    return row


def export_root(csv_path, root_path):
    """Run under the exact ROOT/PyROOT interpreter selected by a completed point."""
    import ROOT

    with csv_path.open(newline="", encoding="utf-8") as stream:
        rows = list(csv.DictReader(stream))
    if not rows:
        raise ValueError("Cannot export an empty scan")
    root_path.parent.mkdir(parents=True, exist_ok=True)
    temporary = root_path.with_name(root_path.stem + ".tmp.root")
    with ROOT.TFile.Open(str(temporary), "RECREATE") as output:
        if not output or output.IsZombie():
            raise RuntimeError("Cannot create scan ROOT file")
        tree = ROOT.TTree("ScanSummary", "One row per work point and simulated side")
        string_buffers = {key: ROOT.std.string() for key in STRING_COLUMNS}
        count_buffers = {key: array("q", [0]) for key in INTEGER_COLUMNS}
        float_buffers = {key: array("d", [0.]) for key in FLOAT_COLUMNS}
        for key, buffer in string_buffers.items():
            tree.Branch(key, buffer)
        for key, buffer in count_buffers.items():
            tree.Branch(key, buffer, key + "/L")
        for key, buffer in float_buffers.items():
            tree.Branch(key, buffer, key + "/D")
        for row in rows:
            for key, buffer in string_buffers.items():
                buffer.assign(row[key])
            for key, buffer in count_buffers.items():
                buffer[0] = int(row[key]) if row[key] else -1
            for key, buffer in float_buffers.items():
                buffer[0] = float(row[key]) if row[key] else math.nan
            if tree.Fill() <= 0:
                raise RuntimeError("Cannot fill scan tree")
        if tree.Write() <= 0:
            raise RuntimeError("Cannot write scan tree")
        ROOT.TNamed("schema_note", "Missing numeric values: NaN for floats, -1 for integer counts; see scan_manifest.json and scan_summary.csv.").Write()
        ROOT.TNamed("physics_scope", "Single-electron work-point scan; no induced-signal or time-resolution claim.").Write()
    with ROOT.TFile.Open(str(temporary), "READ") as output:
        if not output or output.IsZombie():
            raise RuntimeError("Cannot reopen scan ROOT file")
        tree = output.Get("ScanSummary")
        if not tree or tree.GetEntries() != len(rows):
            raise RuntimeError("Scan ROOT entries do not match CSV")
        for index, row in enumerate(rows):
            if tree.GetEntry(index) <= 0:
                raise RuntimeError(f"Cannot read scan tree row {index}")
            for key in STRING_COLUMNS:
                if str(getattr(tree, key)) != row[key]:
                    raise RuntimeError(f"Scan ROOT string mismatch at {index}: {key}")
            for key in INTEGER_COLUMNS:
                if int(getattr(tree, key)) != (int(row[key]) if row[key] else -1):
                    raise RuntimeError(f"Scan ROOT integer mismatch at {index}: {key}")
            for key in FLOAT_COLUMNS:
                actual = float(getattr(tree, key))
                if row[key]:
                    if actual != float(row[key]):
                        raise RuntimeError(f"Scan ROOT float mismatch at {index}: {key}")
                elif not math.isnan(actual):
                    raise RuntimeError(f"Scan ROOT missing-value mismatch at {index}: {key}")
    temporary.replace(root_path)


def build_point(args, value):
    settings = {"HV_A": args.hv_a, "ED_A": args.ed_a, "HV_B": args.hv_b, "ED_B": args.ed_b}
    mode, fraction = args.start_mode, args.drift_fraction
    if args.axis == "depth":
        mode, fraction = "depth", value
    else:
        for side in args.active_sides:
            if args.scan_side in ("both", side):
                settings[f"{args.axis.upper()}_{side}"] = value
    for side in "AB":
        if side not in args.active_sides:
            settings[f"HV_{side}"] = args.off_hv
            settings[f"ED_{side}"] = args.off_ed
    return {**settings, "START_MODE": mode, "DRIFT_FRACTION": fraction,
            "ACTIVE_SIDES": args.active_sides, "OFF_HV": args.off_hv, "OFF_ED": args.off_ed,
            "EVENTS": args.events, "SEED_A": args.seed_a, "SEED_B": args.seed_b,
            "TIMEOUT": args.timeout, "OUTPUT_LEVEL": args.output_level}


def read_arguments(defaults):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--axis", type=str.lower, choices=AXIS_UNITS, required=True)
    parser.add_argument("--values", nargs="+", type=float, required=True)
    parser.add_argument("--active-sides", choices=("A", "B", "AB"), default=os.environ.get("B2B_ACTIVE_SIDES", defaults["ACTIVE_SIDES"]))
    parser.add_argument("--scan-side", choices=("A", "B", "both"), default="both",
                        help="For hv/ed, vary this active side or all active sides; other values remain fixed")
    parser.add_argument("--start-mode", choices=("mid_drift", "drift", "mesh", "amp_entry", "depth"),
                        default=os.environ.get("B2B_START_MODE", defaults["START_MODE"]))
    for flag, env, key in (("hv-a", "HV_A", "HV_A_V"), ("ed-a", "ED_A", "ED_A_V_PER_CM"),
                           ("hv-b", "HV_B", "HV_B_V"), ("ed-b", "ED_B", "ED_B_V_PER_CM"),
                           ("off-hv", "OFF_HV", "OFF_HV_V"), ("off-ed", "OFF_ED", "OFF_ED_V_PER_CM"),
                           ("drift-fraction", "DRIFT_FRACTION", "DRIFT_FRACTION")):
        parser.add_argument("--" + flag, type=float, default=os.environ.get("B2B_" + env, defaults[key]))
    for flag, env, key in (("events", "EVENTS", "EVENTS"), ("seed-a", "SEED_A", "SEED_A"),
                           ("seed-b", "SEED_B", "SEED_B"), ("timeout", "TIMEOUT", "TIMEOUT_S")):
        parser.add_argument("--" + flag, type=int, default=os.environ.get("B2B_" + env, defaults[key]))
    parser.add_argument("--output-level", choices=("summary", "standard", "debug"),
                        default=os.environ.get("B2B_OUTPUT_LEVEL", defaults["OUTPUT_LEVEL"]))
    parser.add_argument("--basis", type=Path, default=os.environ.get("B2B_BASIS"))
    parser.add_argument("--scan-id", default=datetime.now().strftime("%Y%m%d_%H%M%S") + f"_{os.getpid()}")
    args = parser.parse_args()
    if not re.fullmatch(r"[a-zA-Z0-9][a-zA-Z0-9_.-]*", args.scan_id):
        parser.error("Scan ID must be one safe filename starting with a letter or digit")
    if args.active_sides not in ("A", "B", "AB") or args.output_level not in ("summary", "standard", "debug"):
        parser.error("Invalid active-side/output-level setting")
    if args.start_mode not in ("mid_drift", "drift", "mesh", "amp_entry", "depth"):
        parser.error("Invalid start mode")
    if args.scan_side != "both" and args.scan_side not in args.active_sides:
        parser.error("The scanned side must be active")
    if args.axis == "depth" and args.scan_side != "both":
        parser.error("Depth scan changes the local drift fraction of every active side")
    if any(not math.isfinite(value) or value < 0 for value in
           (args.hv_a, args.ed_a, args.hv_b, args.ed_b, args.off_hv, args.off_ed, *args.values)):
        parser.error("Field magnitudes and scan values must be finite and nonnegative")
    if not 0 < args.drift_fraction < 1 or (args.axis == "depth" and any(not 0 < v < 1 for v in args.values)):
        parser.error("Drift fractions must lie strictly inside the drift gap (0 < f < 1)")
    if not 0 < args.events <= 2**31 - 1 or not 0 < args.timeout <= 2**31 - 1:
        parser.error("Events and timeout must be positive 32-bit integers")
    if any(not 0 < seed <= 2**32 - 1 for seed in (args.seed_a, args.seed_b)):
        parser.error("Seeds must be positive unsigned 32-bit integers")
    return args


def validate_point(point, expected, metadata, summary, status):
    if status.get("status") != "completed" or metadata["run_id"] != point["run_id"]:
        raise RuntimeError("Run did not complete with the expected ID")
    if metadata["active_sides"] != expected["ACTIVE_SIDES"] or metadata["start_mode"] != expected["START_MODE"]:
        raise RuntimeError("Run/scan injection selection mismatch")
    if metadata["events_per_side"] != expected["EVENTS"] or metadata["output_level"] != expected["OUTPUT_LEVEL"]:
        raise RuntimeError("Run/scan events or output-level mismatch")
    if expected["START_MODE"] == "depth" and metadata["drift_fraction"] != expected["DRIFT_FRACTION"]:
        raise RuntimeError("Run/scan depth mismatch")
    for side in "AB":
        actual = metadata["field_settings"][f"side_{side.lower()}"]
        if actual["hv_V"] != expected[f"HV_{side}"] or actual["edrift_V_cm"] != expected[f"ED_{side}"]:
            raise RuntimeError(f"Run/scan applied field mismatch for side {side}")
        if metadata["seeds"][side] != expected[f"SEED_{side}"]:
            raise RuntimeError(f"Run/scan seed mismatch for side {side}")
    actual_report_sides = {key.removeprefix("validation_") for key in summary if key.startswith("validation_")}
    if actual_report_sides != set(expected["ACTIVE_SIDES"]):
        raise RuntimeError("Incorrect report sides")


def main():
    source = resolve_path()
    raw = source.read_bytes()
    args = read_arguments(parse_defaults(source, raw.decode("utf-8")))
    results = PROJECT / "results"
    scan_dir = results / SCANS / args.scan_id
    run_ids = [f"scan_{args.scan_id}_{index:04d}" for index in range(len(args.values))]
    collisions = [rid for rid in run_ids if run_id_exists(rid)]
    if collisions:
        raise FileExistsError(f"Run IDs already exist: {collisions}")
    scan_dir.mkdir(parents=True, exist_ok=False)
    snapshot = scan_dir / "defaults.env"
    snapshot.write_bytes(raw)
    csv_path = scan_dir / "scan_summary.csv"
    root_path = scan_dir / "root/scan_summary.root"
    manifest_path = scan_dir / "scan_manifest.json"
    manifest = {"scan_id": args.scan_id, "status": "running", "axis": args.axis, "axis_unit": AXIS_UNITS[args.axis],
                "values": args.values, "scan_side": args.scan_side, "active_sides": args.active_sides,
                "defaults_source": str(source), "defaults_sha256": sha256(raw),
                "scan_script_sha256": sha256(Path(__file__).read_bytes()),
                "seed_policy": "Fixed per-side seeds at every point; point samples need not be independent across scan points.",
                "physics_scope": "Single-electron transport and collection, not double-sided readout timing.",
                "runs": []}
    rows = []
    env = dict(os.environ, B2B_DEFAULTS_FILE=str(snapshot))
    if args.basis:
        env["B2B_BASIS"] = str(args.basis.expanduser().resolve(strict=True))
    pinned = None
    write_json(manifest_path, manifest)
    try:
        for index, (value, run_id) in enumerate(zip(args.values, run_ids)):
            expected = build_point(args, value)
            point = {"point_index": index, "axis_value": value, "run_id": run_id,
                     "requested_settings": expected, "status": "running"}
            manifest["runs"].append(point)
            write_json(manifest_path, manifest)
            process_env = dict(env, **{f"B2B_{key}": str(value) for key, value in expected.items()}, B2B_RUN_ID=run_id, B2B_SCAN_ID=args.scan_id)
            print(f"Scan {args.scan_id}, point {index + 1}/{len(run_ids)}: {args.axis}={value} {AXIS_UNITS[args.axis]}", flush=True)
            result = subprocess.run(["bash", "scripts/run_validation.sh"], cwd=PROJECT, env=process_env)
            run = scan_dir / "points" / run_id
            point["exit_code"] = result.returncode
            if result.returncode != 0:
                if (run / "run_status.json").is_file():
                    point["run_status"] = read_json(run / "run_status.json")
                raise RuntimeError(f"Point {run_id} failed with {result.returncode}; see its logs/metadata")
            metadata = read_json(run / "run_parameters.json")
            status = read_json(run / "run_status.json")
            summary = read_json(run / "summary.json")
            validate_point(point, expected, metadata, summary, status)
            environment = read_json(run / "environment.json")
            provenance = {"defaults_sha256": metadata["configuration"]["snapshot_sha256"],
                          "sources_sha256": metadata["sources_sha256"],
                          "basis_directory": metadata["field_settings"]["basis_directory"],
                          "field_input_sha256": read_json(run / "case/fieldmap_validation.json")["input_sha256"],
                          "python": environment["selected_environment"]["python"],
                          "environment_prefix": environment["selected_environment"]["prefix"],
                          "root_version": environment["selected_environment"]["pyroot"]["stdout"],
                          "garfield_prefix": environment["selected_garfield"]["prefix"]}
            if provenance["defaults_sha256"] != manifest["defaults_sha256"]:
                raise RuntimeError("Run defaults differ from scan snapshot")
            if pinned is None:
                pinned = provenance
                manifest["pinned_provenance"] = pinned
                env.update(B2B_BASIS=pinned["basis_directory"], B2B_CONDA_ENV=pinned["environment_prefix"],
                           GARFIELD_INSTALL=pinned["garfield_prefix"])
            elif pinned != provenance:
                raise RuntimeError("Basis, configuration, source or software environment changed between points")
            if not (run / "root/validation.root").is_file():
                raise RuntimeError(f"Missing ROOT output for point {run_id}")
            point.update(status="completed", run_status=status, actual_field_settings=metadata["field_settings"], summary=summary)
            rows.extend(scan_row(index, value, args.axis, args.scan_side, metadata, summary, side) for side in args.active_sides)
            write_csv(csv_path, rows)
            write_json(manifest_path, manifest)
        # Reuse the actual validated interpreter, not an arbitrary system Python.
        export_env = dict(env)
        export_env["PATH"] = str(Path(pinned["python"]).parent) + os.pathsep + export_env.get("PATH", "")
        subprocess.run([pinned["python"], str(Path(__file__).resolve()), "--export-root", str(csv_path), str(root_path)],
                       cwd=PROJECT, env=export_env, check=True)
        manifest.update(status="completed", rows=len(rows), summary_csv="scan_summary.csv", summary_root="root/scan_summary.root")
    except (Exception, KeyboardInterrupt) as error:
        if manifest["runs"] and manifest["runs"][-1]["status"] == "running":
            manifest["runs"][-1]["status"] = "failed"
        manifest.update(status="failed", error=str(error), rows=len(rows))
        write_json(manifest_path, manifest)
        raise
    write_json(manifest_path, manifest)
    print(f"Completed scan: {scan_dir}")
    return 0


if __name__ == "__main__":
    if len(sys.argv) == 4 and sys.argv[1] == "--export-root":
        export_root(Path(sys.argv[2]), Path(sys.argv[3]))
    else:
        sys.exit(main())
