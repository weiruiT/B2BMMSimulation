#!/usr/bin/env python3
"""Validate and summarize single-electron records and optionally export ROOT trees."""
import argparse
from array import array
from collections import Counter
import csv
import json
import math
from pathlib import Path
import statistics

ANODE_TOLERANCES_UM = (0.1, 1, 2, 5)
# Garfield::StatusLeftDriftMedium includes gas exits into the anode's PCB.
BOUNDARY_ENDPOINT_STATUS = -5
NOMINAL_ANODE_TOLERANCE_UM = 2


def read_pcb_thickness_cm(path):
    values = path.read_text(encoding="utf-8").split()
    if len(values) != 9:
        raise ValueError(f"{path}: expected the nine-value ANSYS geometry format")
    thickness_mm = float(values[5])
    if not math.isfinite(thickness_mm) or thickness_mm <= 0:
        raise ValueError(f"{path}: invalid PCB thickness")
    return thickness_mm / 10


def collection_summary(counts, first_times, events):
    hits = len(first_times)
    probability = hits / events
    # Wilson 95% interval remains well-defined for zero hits or zero misses.
    z = 1.959963984540054
    denominator = 1 + z * z / events
    center = (probability + z * z / (2 * events)) / denominator
    radius = z * math.sqrt(
        probability * (1 - probability) / events + z * z / (4 * events**2)
    ) / denominator
    return {
        "events_with_collected_charge": hits,
        "single_electron_collection_probability": probability,
        "collection_probability_wilson95": [max(0, center - radius), min(1, center + radius)],
        "mean_collected_electrons_per_injected_electron": sum(counts.values()) / events,
        "conditional_first_arrival_mean_ns": statistics.mean(first_times) if hits else None,
        "conditional_first_arrival_sample_std_ns": statistics.stdev(first_times) if hits > 1 else None,
    }


def summarize(path, expected, pcb_thickness_cm=None):
    with path.open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    if expected <= 0 or len(rows) != expected or {int(r["event"]) for r in rows} != set(range(expected)):
        raise ValueError(f"{path}: incomplete or duplicate events: {len(rows)} vs {expected}")
    sides = {row["side"] for row in rows}
    if sides not in ({"A"}, {"B"}):
        raise ValueError(f"{path}: expected a CSV from one side")
    side = next(iter(sides))

    counts = Counter()
    endpoint_counts = Counter()
    collected_counts = Counter()
    collected_times = {}
    sensitivity_counts = {tolerance: Counter() for tolerance in ANODE_TOLERANCES_UM}
    sensitivity_first = {tolerance: {} for tolerance in ANODE_TOLERANCES_UM}
    classification_mismatches = 0
    z_anode_cm = None
    if pcb_thickness_cm is not None:
        z_anode_cm = pcb_thickness_cm / 2 if side == "A" else -pcb_thickness_cm / 2

    endpoint_path = Path(str(path) + ".endpoints.csv")
    with endpoint_path.open(newline="") as stream:
        for row in csv.DictReader(stream):
            event = int(row["event"])
            endpoint = int(row["endpoint"])
            if event not in range(expected) or endpoint != endpoint_counts[event]:
                raise ValueError(f"{endpoint_path}: unexpected event/endpoint {event}/{endpoint}")
            status = int(row["status"])
            hit = int(row["collected"])
            time = float(row["t1_ns"])
            z_cm = float(row["z1_cm"])
            if hit not in (0, 1) or not math.isfinite(time) or not math.isfinite(z_cm):
                raise ValueError(f"{endpoint_path}: invalid endpoint {event}/{endpoint}")
            counts[str(status)] += 1
            endpoint_counts[event] += 1
            if hit:
                collected_counts[event] += 1
                first, total, last = collected_times.get(event, (time, 0, time))
                collected_times[event] = (min(first, time), total + time, max(last, time))
            if z_anode_cm is None:
                continue
            distance_cm = abs(z_cm - z_anode_cm)
            terminal_boundary = status == BOUNDARY_ENDPOINT_STATUS
            nominal_hit = terminal_boundary and distance_cm < NOMINAL_ANODE_TOLERANCE_UM * 1.0e-4
            classification_mismatches += hit != nominal_hit
            if terminal_boundary:
                for tolerance in ANODE_TOLERANCES_UM:
                    if distance_cm < tolerance * 1.0e-4:
                        sensitivity_counts[tolerance][event] += 1
                        first_times = sensitivity_first[tolerance]
                        first_times[event] = min(first_times.get(event, time), time)

    first_times = []
    for row in rows:
        event = int(row["event"])
        if endpoint_counts[event] != int(row["n_endpoints"]) or collected_counts[event] != int(row["n_collected"]):
            raise ValueError(f"{path}: event/endpoint count mismatch at event {event}")
        measurements = [float(row[key]) for key in ("t_first_ns", "t_mean_ns", "t_last_ns")]
        times = collected_times.get(event)
        if times:
            first, total, last = times
            recomputed = (first, total / collected_counts[event], last)
            if not all(math.isclose(saved, actual, rel_tol=1e-10, abs_tol=1e-10)
                       for saved, actual in zip(measurements, recomputed)):
                raise ValueError(f"{path}: event/endpoint time mismatch at event {event}")
            first_times.append(measurements[0])
        elif not all(math.isnan(t) for t in measurements):
            raise ValueError(f"{path}: arrival time present without collection at event {event}")

    result = {
        "events": expected,
        "side": side,
        **collection_summary(collected_counts, first_times, expected),
        "mean_ne": statistics.mean(int(row["ne"]) for row in rows),
        "endpoint_status_counts": dict(counts),
        "note": "Collection and gain include every injected electron. Arrival time is conditional on collection and describes single-electron transport.",
    }
    if z_anode_cm is not None:
        if classification_mismatches:
            raise ValueError(f"{path}: {classification_mismatches} endpoints disagree with the nominal anode criterion")
        result["anode_tolerance_sensitivity"] = {
            "anode_z_cm": z_anode_cm,
            "boundary_endpoint_status": BOUNDARY_ENDPOINT_STATUS,
            "nominal_tolerance_um": NOMINAL_ANODE_TOLERANCE_UM,
            "endpoints_disagreeing_with_nominal_classification": classification_mismatches,
            "by_tolerance_um": {
                str(tolerance): collection_summary(
                    sensitivity_counts[tolerance], list(sensitivity_first[tolerance].values()), expected
                )
                for tolerance in ANODE_TOLERANCES_UM
            },
        }
    return rows, result


def write_root(path, data):
    import ROOT

    path.parent.mkdir(parents=True, exist_ok=True)
    entries_by_tree = {}
    with ROOT.TFile.Open(str(path), "RECREATE") as output:
        if not output or output.IsZombie():
            raise RuntimeError(f"Cannot create ROOT file: {path}")
        for name, rows in data.items():
            tree = ROOT.TTree(name, "Single-electron avalanche events")
            buffers = {key: array("d", [0]) for key in rows[0] if key not in ("side", "start_mode")}
            for key, value in buffers.items():
                tree.Branch(key, value, key + "/D")
            for row in rows:
                for key, value in buffers.items():
                    value[0] = float(row[key])
                if tree.Fill() <= 0:
                    raise RuntimeError(f"Cannot fill ROOT tree {name}")
            if tree.Write() <= 0:
                raise RuntimeError(f"Cannot write ROOT tree {name}")
            entries_by_tree[name] = len(rows)
        ROOT.TNamed("simulation_scope", "Single-electron microscopic transport and avalanche").Write()

    with ROOT.TFile.Open(str(path), "READ") as output:
        if not output or output.IsZombie():
            raise RuntimeError(f"Cannot reopen ROOT file: {path}")
        for name, expected in entries_by_tree.items():
            tree = output.Get(name)
            if not tree or not tree.InheritsFrom("TTree") or tree.GetEntries() != expected:
                raise RuntimeError(f"ROOT tree {name} did not round-trip with {expected} entries")
            for index, row in enumerate(data[name]):
                if tree.GetEntry(index) <= 0 or int(tree.event) != int(row["event"]):
                    raise RuntimeError(f"ROOT tree {name} failed to read event at entry {index}")
    return entries_by_tree


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", nargs="+", type=Path)
    parser.add_argument("--events", required=True, type=int)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--root", type=Path)
    parser.add_argument("--geometry", type=Path, help="ANSYS geometry.txt for anode tolerance checks")
    args = parser.parse_args()
    pcb_thickness_cm = read_pcb_thickness_cm(args.geometry) if args.geometry else None

    result, data = {}, {}
    for path in args.csv:
        if path.stem in data:
            raise ValueError(f"Duplicate input CSV stem: {path.stem}")
        rows, report = summarize(path, args.events, pcb_thickness_cm)
        result[path.stem] = report
        data[path.stem] = rows
    if args.root:
        result["root_tree_entries"] = write_root(args.root, data)
        result["root_file"] = str(args.root)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    summary = json.dumps(result, indent=2, allow_nan=False)
    args.output.write_text(summary + "\n", encoding="utf-8")
    print(summary)


if __name__ == "__main__":
    main()

