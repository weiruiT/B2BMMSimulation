#!/usr/bin/env python3
"""Validate and summarize paired TrackHeed segments of the same incident particle."""
import argparse
from array import array
from collections import Counter
import csv
import json
import math
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config.result_paths import resolve_existing
from statistics import mean, stdev

SPEED_OF_LIGHT_CM_NS = 29.9792458
SIDES = ("A", "B")
EVENT_INTS = ("n_clusters", "n_electrons", "n_transported", "n_collected")
EVENT_FLOATS = ("track_x_cm", "track_y_cm", "entry_z_cm", "entry_t_ns", "t_first_ns")
POSITION_TOLERANCE_CM = 1e-8
TIME_TOLERANCE_NS = 1e-8


def numeric_rows(path, ints, floats, optional_nan=()):
    with path.open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream)
        required = {"side", *ints, *floats}
        missing = required.difference(reader.fieldnames or ())
        if missing:
            raise ValueError(f"{path}: missing columns {sorted(missing)}")
        for line, raw in enumerate(reader, start=2):
            try:
                row = {"side": raw["side"]}
                row.update({key: int(raw[key]) for key in ints})
                row.update({key: float(raw[key]) for key in floats})
                if row["side"] not in SIDES or any(row[key] < 0 for key in ints):
                    raise ValueError("wrong side or negative integer")
                for key in floats:
                    value = row[key]
                    if not math.isfinite(value) and not (key in optional_nan and math.isnan(value)):
                        raise ValueError(f"invalid {key}")
            except (ValueError, TypeError) as exc:
                raise ValueError(f"{path}:{line}: {exc}") from exc
            yield row


def inside_drift(z, limits):
    low, high = limits
    return low - POSITION_TOLERANCE_CM <= z <= high + POSITION_TOLERANCE_CM


def check_arrival(count, first, start, context):
    if count > 0:
        if not math.isfinite(first) or first < start - TIME_TOLERANCE_NS:
            raise ValueError(f"{context}: collection needs a finite arrival after ionization")
    elif not math.isnan(first):
        raise ValueError(f"{context}: arrival present for zero collection")


def load_events(path, count, beta, limits, transport):
    events = {}
    for row in numeric_rows(path, ("event", *EVENT_INTS), EVENT_FLOATS, ("t_first_ns",)):
        key = (row.pop("event"), row.pop("side"))
        event, side = key
        if event >= count or key in events:
            raise ValueError(f"{path}: unexpected or duplicate event {key}")
        if not inside_drift(row["entry_z_cm"], limits[side]) or row["entry_t_ns"] < -TIME_TOLERANCE_NS:
            raise ValueError(f"{path}: invalid track entrance for {key}")
        if row["n_transported"] > row["n_electrons"] or (
            not transport and (row["n_transported"] or row["n_collected"])
        ):
            raise ValueError(f"{path}: inconsistent transport counts for {key}")
        check_arrival(row["n_collected"], row["t_first_ns"], row["entry_t_ns"], key)
        events[key] = row

    for event in range(count):
        if (event, "A") not in events or (event, "B") not in events:
            raise ValueError(f"{path}: missing an A/B segment for event {event}")
        a, b = (events[event, side] for side in SIDES)
        if any(not math.isclose(a[key], b[key], rel_tol=0, abs_tol=POSITION_TOLERANCE_CM)
               for key in ("track_x_cm", "track_y_cm")):
            raise ValueError(f"{path}: transverse A/B positions differ at event {event}")
        flight = (a["entry_z_cm"] - b["entry_z_cm"]) / (beta * SPEED_OF_LIGHT_CM_NS)
        measured = b["entry_t_ns"] - a["entry_t_ns"]
        if not math.isclose(measured, flight, rel_tol=1e-7, abs_tol=TIME_TOLERANCE_NS):
            raise ValueError(f"{path}: inconsistent A/B flight time at event {event}")
    return events


def check_clusters(path, events, limits):
    clusters = {}
    count = Counter()
    for row in numeric_rows(path, ("event", "cluster", "n_electrons"),
                            ("x_cm", "y_cm", "z_cm", "t_ns", "energy_eV")):
        key = (row["event"], row["side"])
        if key not in events or row["cluster"] != count[key]:
            raise ValueError(f"{path}: unexpected or nonconsecutive cluster in {key}")
        if (not inside_drift(row["z_cm"], limits[row["side"]]) or row["energy_eV"] < 0
                or row["t_ns"] < events[key]["entry_t_ns"] - TIME_TOLERANCE_NS):
            raise ValueError(f"{path}: invalid cluster position, time or energy in {key}")
        clusters[(*key, row["cluster"])] = (row["n_electrons"], row["t_ns"])
        count[key] += 1
    for key, row in events.items():
        if row["n_clusters"] != count[key]:
            raise ValueError(f"{path}: cluster count mismatch in {key}")
    return clusters


def check_electrons(path, events, clusters, limits, transport):
    count = Counter()
    electron_count = Counter()
    transport_count = Counter()
    collected_count = Counter()
    first_times = {}
    for row in numeric_rows(path, ("event", "cluster", "electron", "transported", "n_collected"),
                            ("x_cm", "y_cm", "z_cm", "t_ns", "t_first_ns"), ("t_first_ns",)):
        key = (row["event"], row["side"])
        cluster = (*key, row["cluster"])
        if cluster not in clusters or row["electron"] != count[cluster]:
            raise ValueError(f"{path}: unexpected or nonconsecutive electron in {cluster}")
        _, cluster_time = clusters[cluster]
        if row["t_ns"] < cluster_time - TIME_TOLERANCE_NS:
            raise ValueError(f"{path}: electron precedes its cluster in {cluster}")
        transported = row["transported"]
        collected = row["n_collected"]
        first = row["t_first_ns"]
        if (transported not in (0, 1) or transported and not transport
                or collected and not transported):
            raise ValueError(f"{path}: inconsistent electron transport in {cluster}")
        if transported and not inside_drift(row["z_cm"], limits[row["side"]]):
            raise ValueError(f"{path}: transported electron starts outside drift gas in {cluster}")
        check_arrival(collected, first, row["t_ns"], cluster)
        count[cluster] += 1
        electron_count[key] += 1
        transport_count[key] += transported
        collected_count[key] += collected
        if collected:
            first_times[key] = min(first_times.get(key, first), first)

    for cluster, (expected, _) in clusters.items():
        if count[cluster] != expected:
            raise ValueError(f"{path}: electron multiplicity mismatch in {cluster}")
    for key, row in events.items():
        observed = (electron_count[key], transport_count[key], collected_count[key])
        if observed != (row["n_electrons"], row["n_transported"], row["n_collected"]):
            raise ValueError(f"{path}: event/electron count mismatch in {key}")
        if row["n_collected"] and not math.isclose(
            row["t_first_ns"], first_times[key], rel_tol=1e-10, abs_tol=1e-10
        ):
            raise ValueError(f"{path}: event first arrival differs from electron records in {key}")


def sample_stats(values):
    return {"count": len(values), "mean": mean(values) if values else None,
            "sample_std": stdev(values) if len(values) > 1 else None}


def pair_presence(events, count, field):
    categories = {("A", "B"): "both", ("A",): "a_only", ("B",): "b_only", (): "neither"}
    result = {name: 0 for name in categories.values()}
    for event in range(count):
        active = tuple(side for side in SIDES if events[event, side][field] > 0)
        result[categories[active]] += 1
    return result


def summarize(events, count, settings):
    transport = settings["transport"]
    results = {"events": count, "settings": settings, "sides": {},
               "pairs_by_cluster_presence": pair_presence(events, count, "n_clusters"),
               "pairs_by_electron_presence": pair_presence(events, count, "n_electrons")}
    for side in SIDES:
        rows = [events[event, side] for event in range(count)]
        results["sides"][side] = {
            "tracks_with_zero_clusters": sum(row["n_clusters"] == 0 for row in rows),
            "tracks_with_zero_heed_electrons": sum(row["n_electrons"] == 0 for row in rows),
            "clusters_per_track": sample_stats([row["n_clusters"] for row in rows]),
            "heed_electrons_per_track": sample_stats([row["n_electrons"] for row in rows]),
        }
        if transport:
            results["sides"][side].update({
                "transported_electrons": sum(row["n_transported"] for row in rows),
                "collected_electrons_per_track": sample_stats([row["n_collected"] for row in rows]),
                "conditional_first_arrival_ns": sample_stats(
                    [row["t_first_ns"] for row in rows if row["n_collected"]]
                ),
            })
    if transport:
        results["pairs_by_collection_presence"] = pair_presence(events, count, "n_collected")
        either, both_delta = [], []
        for event in range(count):
            times = [events[event, side]["t_first_ns"]
                     for side in SIDES if events[event, side]["n_collected"]]
            if times:
                either.append(min(times))
            if len(times) == 2:
                both_delta.append(times[1] - times[0])
        results["conditional_first_arrival_either_side_ns"] = sample_stats(either)
        results["conditional_first_arrival_b_minus_a_ns"] = sample_stats(both_delta)
    return results


def write_root(path, events, count):
    import ROOT

    path.parent.mkdir(parents=True, exist_ok=True)
    with ROOT.TFile.Open(str(path), "RECREATE") as output:
        if not output or output.IsZombie():
            raise RuntimeError(f"Cannot create ROOT output: {path}")
        tree = ROOT.TTree("heed_paired", "TrackHeed event with paired A and B drift segments")
        event_buffer = array("i", [0])
        tree.Branch("event", event_buffer, "event/I")
        columns = [(side, key, array(code, [0]), leaf)
                   for side in SIDES
                   for keys, code, leaf in ((EVENT_INTS, "q", "L"), (EVENT_FLOATS, "d", "D"))
                   for key in keys]
        for side, key, value, leaf in columns:
            name = side.lower() + "_" + key
            tree.Branch(name, value, name + "/" + leaf)
        for event in range(count):
            event_buffer[0] = event
            for side, key, value, _ in columns:
                value[0] = events[event, side][key]
            if tree.Fill() <= 0:
                raise RuntimeError(f"Cannot fill ROOT paired event {event}")
        if tree.Write() <= 0:
            raise RuntimeError("Cannot write paired event tree")
    with ROOT.TFile.Open(str(path), "READ") as output:
        if not output or output.IsZombie():
            raise RuntimeError(f"Cannot reopen ROOT output: {path}")
        tree = output.Get("heed_paired")
        if not tree or tree.GetEntries() != count:
            raise RuntimeError("ROOT paired event tree count did not round-trip")
        for event in range(count):
            if (tree.GetEntry(event) <= 0 or tree.event != event
                    or any(getattr(tree, side.lower() + "_n_clusters") != events[event, side]["n_clusters"]
                           for side in SIDES)):
                raise RuntimeError(f"ROOT paired event did not round-trip: {event}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=resolve_existing)
    parser.add_argument("--no-root", action="store_true", help="write JSON only")
    args = parser.parse_args()
    settings = json.loads((args.run / "heed_settings.json").read_text(encoding="utf-8"))
    count, beta, limits, transport = (
        settings[key] for key in ("events", "beta", "drift_bounds_cm", "transport")
    )
    if (type(count) is not int or count <= 0 or not 0 < beta <= 1 or type(transport) is not bool
            or any(len(limits[side]) != 2 or not all(map(math.isfinite, limits[side]))
                   or limits[side][0] >= limits[side][1] for side in SIDES)
            or limits["B"][1] >= limits["A"][0]):
        raise ValueError("Invalid HEED settings or drift bounds")

    directory = args.run / "csv"
    events = load_events(directory / "heed_events.csv", count, beta, limits, transport)
    clusters = check_clusters(directory / "heed_clusters.csv", events, limits)
    check_electrons(directory / "heed_electrons.csv", events, clusters, limits, transport)
    result = summarize(events, count, settings)
    if not args.no_root:
        path = args.run / "root/heed.root"
        write_root(path, events, count)
        result["root"] = {"path": "root/heed.root", "tree": "heed_paired", "entries": count}
    report = json.dumps(result, indent=2, allow_nan=False)
    (args.run / "heed_summary.json").write_text(report + "\n", encoding="utf-8")
    print(report)


if __name__ == "__main__":
    main()

