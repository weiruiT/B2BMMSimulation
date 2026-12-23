#!/usr/bin/env python3
"""Validate and summarize single-electron records and optionally export ROOT trees."""
import argparse
from array import array
from collections import Counter
import csv
import hashlib
import json
import math
from pathlib import Path
import statistics
import sys

# The pipeline exports the exact per-run defaults snapshot to this process.
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config.defaults import read_defaults
from config.result_paths import resolve_existing

# Garfield::StatusLeftDriftMedium includes gas exits into the anode's PCB.
BOUNDARY_ENDPOINT_STATUS = -5
# Before Phase 0 metadata recorded no tolerance/level; its verified definitions
# were 2 um and full endpoint output. New runs record both explicitly.
LEGACY_ANODE_TOLERANCE_UM = 2
BASE_TOLERANCES_UM = (0.1, 1, 2, 5)
ELEMENTARY_CHARGE_FC = 1.602176487e-4  # installed Garfield/FundamentalConstants.hh
TEXT_FIELDS = {"side", "start_mode", "primary_loss_type"}
INTEGER_FIELDS = {
    "event", "seed", "initial_electron_id", "ne", "ni", "n_endpoints", "n_collected",
    "transmission_applicable", "primary_reached_pre", "primary_reached_post", "primary_status",
    "n_ionizations_upstream_post", "descendants_crossed_post", "descendants_born_downstream_post",
}
TIMING_FIELDS = (
    "creation_time_ns", "pre_mesh_time_ns", "post_mesh_time_ns", "pre_cross_bracket_ns",
    "post_cross_bracket_ns", "first_ionization_amp_ns", "drift_time_ns", "mesh_transit_time_ns",
    "first_anode_minus_primary_post_ns", "first_ionization_amp_minus_primary_post_ns",
    "t_first_ns", "t_mean_ns", "t_last_ns", "anode_time_spread_ns", "anode_arrival_range_ns",
)
LEGACY_FIELDS = {"event", "side", "seed", "start_mode", "x0_cm", "y0_cm", "z0_cm",
                 "ne", "ni", "n_endpoints", "n_collected", "t_first_ns", "t_mean_ns", "t_last_ns"}
PHASE1_FIELDS = ({"initial_electron_id", "initial_energy_eV", "initial_kx", "initial_ky", "initial_kz",
                 "pre_mesh_z_cm", "post_mesh_z_cm", "transmission_applicable", "primary_reached_pre",
                 "primary_reached_post", "primary_status", "primary_loss_type", "n_ionizations_upstream_post",
                 "descendants_crossed_post", "descendants_born_downstream_post", "effective_gain",
                 "collected_electron_charge_magnitude_fC"} | set(TIMING_FIELDS))
PRIMARY_LOSS_TYPES = {"anode", "mesh_boundary_inferred", "drift_attachment", "mesh_or_amp_attachment",
                      "cathode_boundary", "other_status"}


def read_pcb_thickness_cm(path):
    values = path.read_text(encoding="utf-8").split()
    if len(values) != 9:
        raise ValueError(f"{path}: expected the nine-value ANSYS geometry format")
    thickness_mm = float(values[5])
    if not math.isfinite(thickness_mm) or thickness_mm <= 0:
        raise ValueError(f"{path}: invalid PCB thickness")
    return thickness_mm / 10


def efficiency(numerator, denominator):
    """Binomial success fraction with Wilson 95% interval; 0 denominator is undefined."""
    if not 0 <= numerator <= denominator:
        raise ValueError("Invalid efficiency numerator/denominator")
    if denominator == 0:
        return {"numerator": numerator, "denominator": denominator, "estimate": None, "wilson95": None}
    probability = numerator / denominator
    # Wilson 95% interval remains well-defined for zero hits or zero misses.
    z = 1.959963984540054
    correction = 1 + z * z / denominator
    center = (probability + z * z / (2 * denominator)) / correction
    radius = z * math.sqrt(
        probability * (1 - probability) / denominator + z * z / (4 * denominator**2)
    ) / correction
    return {"numerator": numerator, "denominator": denominator, "estimate": probability,
            "wilson95": [max(0, center - radius), min(1, center + radius)]}


def collection_summary(counts, first_times, events):
    hits = len(first_times)
    collected = efficiency(hits, events)
    return {
        "events_with_collected_charge": hits,
        "single_electron_collection_probability": collected["estimate"],
        "collection_probability_wilson95": collected["wilson95"],
        "mean_collected_electrons_per_injected_electron": sum(counts.values()) / events,
        "conditional_first_arrival_mean_ns": statistics.mean(first_times) if hits else None,
        "conditional_first_arrival_sample_std_ns": statistics.stdev(first_times) if hits > 1 else None,
    }


def sample_stats(values):
    count = len(values)
    std = statistics.stdev(values) if count > 1 else None
    return {"count": count, "mean": statistics.mean(values) if count else None,
            "sample_std": std, "standard_error": std / math.sqrt(count) if std is not None else None}


def gain_statistics(values):
    """Effective gain for one injected electron, retaining zero-gain events."""
    positive = [value for value in values if value > 0]
    all_stats, pos_stats = sample_stats(values), sample_stats(positive)
    zero = efficiency(len(values) - len(positive), len(values))
    def relative(stats):
        return (stats["sample_std"] / stats["mean"] if stats["sample_std"] is not None
                and stats["mean"] else None)
    return {**all_stats, "relative_std": relative(all_stats),
            "positive_count": pos_stats["count"], "positive_mean": pos_stats["mean"],
            "positive_sample_std": pos_stats["sample_std"], "positive_standard_error": pos_stats["standard_error"],
            "positive_relative_std": relative(pos_stats),
            "positive_gain_frequency": {str(g): n for g, n in sorted(Counter(positive).items())},
            "zero_count": zero["numerator"], "zero_probability": zero["estimate"],
            "zero_wilson95": zero["wilson95"]}


def close_time(a, b):
    return (math.isnan(a) and math.isnan(b)) or math.isclose(a, b, rel_tol=1e-10, abs_tol=1e-9)


def check_phase1_row(row, where):
    """Check primary timing/identity records without inventing missing values."""
    if (int(row["initial_electron_id"]) != 0 or row["primary_loss_type"] not in PRIMARY_LOSS_TYPES
            or any(int(row[k]) < 0 for k in ("n_ionizations_upstream_post", "descendants_crossed_post",
                                             "descendants_born_downstream_post"))):
        raise ValueError(f"{where}: invalid primary or lineage count")
    for key in ("creation_time_ns", "initial_energy_eV", "initial_kx", "initial_ky", "initial_kz",
                "pre_mesh_z_cm", "post_mesh_z_cm"):
        if not math.isfinite(float(row[key])):
            raise ValueError(f"{where}: non-finite {key}")
    if float(row["initial_energy_eV"]) <= 0:
        raise ValueError(f"{where}: initial electron energy must be positive")
    if not close_time(float(row["effective_gain"]), float(row["n_collected"])):
        raise ValueError(f"{where}: effective gain differs from collection per single injection")
    charge = float(row["collected_electron_charge_magnitude_fC"])
    if not math.isclose(charge, int(row["n_collected"]) * ELEMENTARY_CHARGE_FC, rel_tol=1e-12, abs_tol=1e-12):
        raise ValueError(f"{where}: electron collection charge conversion disagrees with installed constant")
    applicable, pre, post = (int(row[key]) for key in ("transmission_applicable", "primary_reached_pre", "primary_reached_post"))
    if (any(flag not in (0, 1) for flag in (applicable, pre, post)) or post > pre or pre > applicable):
        raise ValueError(f"{where}: inconsistent primary transmission flags")
    if (row["start_mode"] == "amp_entry") == bool(applicable):
        raise ValueError(f"{where}: transmission applicability disagrees with injection mode")
    creation, tpre, tpost, tion = (float(row[key]) for key in
        ("creation_time_ns", "pre_mesh_time_ns", "post_mesh_time_ns", "first_ionization_amp_ns"))
    for observed, time, bracket in ((pre, tpre, float(row["pre_cross_bracket_ns"])),
                                    (post, tpost, float(row["post_cross_bracket_ns"]))):
        if observed:
            if not math.isfinite(time) or time < creation - 1e-9 or not math.isfinite(bracket) or bracket < 0:
                raise ValueError(f"{where}: invalid first crossing or crossing bracket")
        elif not (math.isnan(time) and math.isnan(bracket)):
            raise ValueError(f"{where}: time/bracket present without primary crossing")
    if post and tpost < tpre - 1e-9:
        raise ValueError(f"{where}: post-Mesh crossing precedes pre-Mesh crossing")
    if not math.isnan(tion) and (not math.isfinite(tion) or tion < creation - 1e-9):
        raise ValueError(f"{where}: invalid first ionization time")
    tfirst = float(row["t_first_ns"])
    if math.isfinite(tfirst) and tfirst < creation - 1e-9:
        raise ValueError(f"{where}: first collected electron predates injection")
    # Differences involving a descendant's arrival/ionization versus the
    # primary crossing are signed comparisons, not necessarily transit times.
    differences = {
        "drift_time_ns": tpre - creation if pre else math.nan,
        "mesh_transit_time_ns": tpost - tpre if post else math.nan,
        "first_anode_minus_primary_post_ns": tfirst - tpost if post else math.nan,
        "first_ionization_amp_minus_primary_post_ns": tion - tpost if post else math.nan,
    }
    for key, expected in differences.items():
        if not close_time(float(row[key]), expected):
            raise ValueError(f"{where}: inconsistent {key}")
    spread = float(row["anode_time_spread_ns"])
    extent = float(row["anode_arrival_range_ns"])
    if int(row["n_collected"]) > 0:
        if (not math.isfinite(spread) or spread < 0 or not math.isfinite(extent)
                or not close_time(extent, float(row["t_last_ns"]) - tfirst)
                or spread > extent / 2 + 1e-8):
            raise ValueError(f"{where}: invalid within-avalanche time width/range")
    elif not (math.isnan(spread) and math.isnan(extent)):
        raise ValueError(f"{where}: spread/range present without collection")


def read_event_rows(path, expected):
    with path.open(newline="") as stream:
        reader = csv.DictReader(stream)
        fields = reader.fieldnames or []
        if not LEGACY_FIELDS.issubset(fields) or len(set(fields)) != len(fields):
            raise ValueError(f"{path}: missing or ambiguous event columns")
        phase1 = bool(PHASE1_FIELDS.intersection(set(fields) - LEGACY_FIELDS))
        if phase1 and not PHASE1_FIELDS.issubset(fields):
            raise ValueError(f"{path}: missing Phase 1 fields {sorted(PHASE1_FIELDS.difference(fields))}")
        rows = list(reader)
    if expected <= 0 or len(rows) != expected or {int(r["event"]) for r in rows} != set(range(expected)):
        raise ValueError(f"{path}: incomplete or duplicate events: {len(rows)} vs {expected}")
    sides = {row["side"] for row in rows}
    if sides not in ({"A"}, {"B"}):
        raise ValueError(f"{path}: expected a CSV from one side")
    for row in rows:
        where = f"{path}: event {row['event']}"
        if None in row or any(value is None for value in row.values()):
            raise ValueError(f"{where}: incomplete or excess CSV fields")
        ne, ni, nend, ncol = (int(row[key]) for key in ("ne", "ni", "n_endpoints", "n_collected"))
        if min(ne, ni, ncol) < 0 or nend <= 0 or ncol > nend or int(row["seed"]) <= 0:
            raise ValueError(f"{where}: invalid counts or seed")
        if not all(math.isfinite(float(row[key])) for key in ("x0_cm", "y0_cm", "z0_cm")):
            raise ValueError(f"{where}: non-finite injection coordinates")
        first, mean, last = (float(row[key]) for key in ("t_first_ns", "t_mean_ns", "t_last_ns"))
        if ncol > 0:
            if not all(math.isfinite(t) for t in (first, mean, last)) or not first - 1e-9 <= mean <= last + 1e-9:
                raise ValueError(f"{where}: invalid collected arrival times")
        elif not all(math.isnan(t) for t in (first, mean, last)):
            raise ValueError(f"{where}: arrival time present without collection")
        if phase1:
            check_phase1_row(row, where)
    return rows, next(iter(sides)), phase1


def phase1_summary(rows):
    applicable = [row for row in rows if int(row["transmission_applicable"])]
    n_init = len(applicable)
    n_pre = sum(int(row["primary_reached_pre"]) for row in applicable)
    n_post = sum(int(row["primary_reached_post"]) for row in applicable)
    # No sector reset: one tracked initial electron per event. Descendants
    # reaching the post plane or born there are separately reported.
    timing = {}
    for key in TIMING_FIELDS:
        values = [float(row[key]) for row in rows if math.isfinite(float(row[key]))]
        stats = sample_stats(values)
        timing[key] = {"count": stats["count"], "mean_ns": stats["mean"],
                       "sample_std_ns": stats["sample_std"], "standard_error_ns": stats["standard_error"]}
    return {
        "transport_efficiencies": {
            "initial_electrons": len(rows), "applicable_initial_electrons": n_init,
            "inapplicable_initial_electrons": len(rows) - n_init,
            "drift_survival": efficiency(n_pre, n_init),
            "conditional_mesh_transmission": efficiency(n_post, n_pre),
            "total_primary_transmission": efficiency(n_post, n_init),
            "definition": "First tracked primary crossing only; amplification-entry injections excluded from all three ratios.",
        },
        "primary_loss_type_counts": dict(Counter(row["primary_loss_type"] for row in rows)),
        "primary_terminal_status_counts": dict(Counter(row["primary_status"] for row in rows)),
        "lineage_diagnostics": {
            "events_with_upstream_ionization": sum(int(row["n_ionizations_upstream_post"]) > 0 for row in rows),
            "ionizations_upstream_post": sum(int(row["n_ionizations_upstream_post"]) for row in rows),
            "descendants_crossed_post": sum(int(row["descendants_crossed_post"]) for row in rows),
            "descendants_born_downstream_post": sum(int(row["descendants_born_downstream_post"]) for row in rows),
        },
        "timing_observables": timing,
    }


def crossing_from_debug_path(points, side_sign, plane_z_cm):
    """Independent reproduction of the discrete sign-change estimator, not exact crossing."""
    for previous, current in zip(points, points[1:]):
        z0 = side_sign * (previous[2] - plane_z_cm)
        z1 = side_sign * (current[2] - plane_z_cm)
        if z0 > 0 and z1 <= 0:
            dt = current[3] - previous[3]
            return previous[3] + z0 / (z0 - z1) * dt, dt
    return math.nan, math.nan


def check_debug_paths(path, rows, primary_endpoints):
    """Recompute first crossing and validate primary trajectory start/end for Debug."""
    by_event = {int(row["event"]): row for row in rows}
    point_keys = ("x_cm", "y_cm", "z_cm", "t_ns", "energy_eV", "kx", "ky", "kz")

    def check_event(event, points):
        row = by_event[event]
        endpoint = primary_endpoints[event]
        if not points:
            raise ValueError(f"{path}: missing Debug primary path for event {event}")
        start = (float(row[k]) for k in ("x0_cm", "y0_cm", "z0_cm", "creation_time_ns", "initial_energy_eV",
                                         "initial_kx", "initial_ky", "initial_kz"))
        end = (float(endpoint[k]) for k in ("x1_cm", "y1_cm", "z1_cm", "t1_ns", "e1_eV"))
        if (not all(close_time(a, b) for a, b in zip(points[0], start))
                or not all(close_time(a, b) for a, b in zip(points[-1], end))):
            raise ValueError(f"{path}: Debug primary path start/end mismatch at event {event}")
        if int(row["transmission_applicable"]):
            sign = 1 if row["side"] == "A" else -1
            for region in ("pre", "post"):
                time, bracket = crossing_from_debug_path(points, sign, float(row[f"{region}_mesh_z_cm"]))
                if (not close_time(time, float(row[f"{region}_mesh_time_ns"]))
                        or not close_time(bracket, float(row[f"{region}_cross_bracket_ns"]))):
                    raise ValueError(f"{path}: Debug {region}-Mesh crossing mismatch at event {event}")

    with path.open(newline="") as stream:
        reader = csv.DictReader(stream)
        if not {"event", "point", *point_keys}.issubset(reader.fieldnames or []):
            raise ValueError(f"{path}: missing Debug path fields")
        event, points, seen = None, [], set()
        for raw in reader:
            current = int(raw["event"])
            if current not in by_event:
                raise ValueError(f"{path}: unexpected Debug event {current}")
            if current != event:
                if event is not None:
                    check_event(event, points)
                    seen.add(event)
                if current in seen:
                    raise ValueError(f"{path}: disjoint Debug path for event {current}")
                event, points = current, []
            values = tuple(float(raw[key]) for key in point_keys)
            if (int(raw["point"]) != len(points) or not all(math.isfinite(v) for v in values)
                    or (points and values[3] < points[-1][3])):
                raise ValueError(f"{path}: invalid chronological Debug path at event {event}")
            points.append(values)
        if event is not None:
            check_event(event, points)
            seen.add(event)
    if seen != set(by_event):
        raise ValueError(f"{path}: Debug path does not cover every event")


def summarize(path, expected, pcb_thickness_cm=None, output_level="standard",
              collection_tolerance_um=LEGACY_ANODE_TOLERANCE_UM):
    rows, side, phase1 = read_event_rows(path, expected)
    tolerances = tuple(sorted({*BASE_TOLERANCES_UM, collection_tolerance_um}))
    if output_level not in ("summary", "standard", "debug"):
        raise ValueError("Invalid output level")
    if not math.isfinite(collection_tolerance_um) or collection_tolerance_um <= 0:
        raise ValueError("Invalid collection tolerance")
    gains = [int(row["n_collected"]) for row in rows]
    result_extra = {"collection_efficiency": efficiency(sum(g > 0 for g in gains), expected),
                    "gain_statistics": gain_statistics(gains)}
    if phase1:
        result_extra.update(phase1_summary(rows))
    else:
        result_extra["transport_efficiencies"] = None
    if output_level == "summary":
        if not phase1:
            raise ValueError(f"{path}: Summary level needs Phase 1 event schema")
        first_times = [float(row["t_first_ns"]) for row in rows if int(row["n_collected"]) > 0]
        return rows, {
            "events": expected, "side": side,
            **collection_summary(dict(enumerate(gains)), first_times, expected),
            "mean_ne": statistics.mean(int(row["ne"]) for row in rows),
            "endpoint_status_counts": None, "anode_tolerance_sensitivity": None,
            "validation": {"endpoint_recalculation": False, "output_level": output_level,
                           "note": "Endpoint table intentionally not retained; event invariants only."},
            "note": "Collection and gain include every injected electron. Arrival time is conditional on collection and describes single-electron transport.",
            **result_extra,
        }

    counts = Counter()
    endpoint_counts = Counter()
    primary_endpoints = {}
    collected_counts = Counter()
    collected_times = {}
    sensitivity_counts = {tolerance: Counter() for tolerance in tolerances}
    sensitivity_first = {tolerance: {} for tolerance in tolerances}
    # Keep collected times only when Phase 1 includes a within-avalanche RMS;
    # independently recalculate it with stable population standard deviation.
    collected_all_times = {} if phase1 else None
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
            if phase1 and endpoint == 0:
                primary_endpoints[event] = row
            counts[str(status)] += 1
            endpoint_counts[event] += 1
            if hit:
                collected_counts[event] += 1
                first, total, last = collected_times.get(event, (time, 0, time))
                collected_times[event] = (min(first, time), total + time, max(last, time))
                if phase1:
                    collected_all_times.setdefault(event, []).append(time)
            if z_anode_cm is None:
                continue
            distance_cm = abs(z_cm - z_anode_cm)
            terminal_boundary = status == BOUNDARY_ENDPOINT_STATUS
            nominal_hit = terminal_boundary and distance_cm < collection_tolerance_um * 1.0e-4
            classification_mismatches += hit != nominal_hit
            if terminal_boundary:
                for tolerance in tolerances:
                    if distance_cm < tolerance * 1.0e-4:
                        sensitivity_counts[tolerance][event] += 1
                        first_times = sensitivity_first[tolerance]
                        first_times[event] = min(first_times.get(event, time), time)

    first_times = []
    for row in rows:
        event = int(row["event"])
        if endpoint_counts[event] != int(row["n_endpoints"]) or collected_counts[event] != int(row["n_collected"]):
            raise ValueError(f"{path}: event/endpoint count mismatch at event {event}")
        if phase1:
            primary = primary_endpoints[event]
            if (int(primary["status"]) != int(row["primary_status"])
                    or bool(int(primary["collected"])) != (row["primary_loss_type"] == "anode")
                    or not all(close_time(float(primary[k]), float(row[k])) for k in ("x0_cm", "y0_cm", "z0_cm"))
                    or not close_time(float(primary["t0_ns"]), float(row["creation_time_ns"]))
                    or not close_time(float(primary["e0_eV"]), float(row["initial_energy_eV"]))):
                raise ValueError(f"{path}: primary identity/termination disagrees with endpoint 0, event {event}")
        measurements = [float(row[key]) for key in ("t_first_ns", "t_mean_ns", "t_last_ns")]
        times = collected_times.get(event)
        if times:
            first, total, last = times
            recomputed = (first, total / collected_counts[event], last)
            if not all(math.isclose(saved, actual, rel_tol=1e-10, abs_tol=1e-10)
                       for saved, actual in zip(measurements, recomputed)):
                raise ValueError(f"{path}: event/endpoint time mismatch at event {event}")
            if phase1 and not math.isclose(float(row["anode_time_spread_ns"]),
                                          statistics.pstdev(collected_all_times[event]),
                                          rel_tol=1e-8, abs_tol=1e-8):
                raise ValueError(f"{path}: event/endpoint population time RMS mismatch at event {event}")
            first_times.append(measurements[0])
        elif not all(math.isnan(t) for t in measurements):
            raise ValueError(f"{path}: arrival time present without collection at event {event}")

    if output_level == "debug":
        if not phase1:
            raise ValueError(f"{path}: Debug needs Phase 1 event/path schema")
        check_debug_paths(Path(str(path) + ".primary_path.csv"), rows, primary_endpoints)

    result = {
        "events": expected,
        "side": side,
        **collection_summary(collected_counts, first_times, expected),
        "mean_ne": statistics.mean(int(row["ne"]) for row in rows),
        "endpoint_status_counts": dict(counts),
        "note": "Collection and gain include every injected electron. Arrival time is conditional on collection and describes single-electron transport.",
        "validation": {"endpoint_recalculation": True, "debug_primary_path_recalculation": output_level == "debug",
                       "output_level": output_level},
        **result_extra,
    }
    if z_anode_cm is not None:
        if classification_mismatches:
            raise ValueError(f"{path}: {classification_mismatches} endpoints disagree with the nominal anode criterion")
        result["anode_tolerance_sensitivity"] = {
            "anode_z_cm": z_anode_cm,
            "boundary_endpoint_status": BOUNDARY_ENDPOINT_STATUS,
            "nominal_tolerance_um": collection_tolerance_um,
            "endpoints_disagreeing_with_nominal_classification": classification_mismatches,
            "by_tolerance_um": {
                str(tolerance): collection_summary(
                    sensitivity_counts[tolerance], list(sensitivity_first[tolerance].values()), expected
                )
                for tolerance in tolerances
            },
        }
    return rows, result


def read_run_metadata(csv_paths, output, explicit_path=None):
    """Prefer the source run's frozen configuration, not today's defaults.

    Legacy runs before Phase 0 did not store a config snapshot; their published
    nominal tolerance was 2 um. For hand-supplied tables without any metadata,
    use the current configured tolerance but label that provenance explicitly.
    """
    candidates = {path.resolve().parent.parent for path in csv_paths}
    inferred = [directory / "run_parameters.json" for directory in candidates
                if (directory / "run_parameters.json").is_file()]
    if len(inferred) > 1:
        raise ValueError("Input CSVs come from different saved runs; analyze them separately")
    path = explicit_path or (inferred[0] if inferred else None)
    if path is None and (output.parent / "run_parameters.json").is_file():
        path = output.parent / "run_parameters.json"
    if path is None:
        return {"run_id": None, "provenance": "No run_parameters; current configuration fallback"}, None, read_defaults()["COLLECTION_TOLERANCE_UM"]
    path = path.resolve(strict=True)
    if inferred and path != inferred[0].resolve():
        raise ValueError("Explicit metadata differs from source run metadata")
    metadata = json.loads(path.read_text(encoding="utf-8"))
    run_dir = path.parent
    metadata.setdefault("run_id", run_dir.name)
    metadata["provenance"] = str(path)
    tolerance = metadata.get("collection_tolerance_um", LEGACY_ANODE_TOLERANCE_UM)
    config = metadata.get("configuration", {})
    if "snapshot" in config:
        snapshot = run_dir / config["snapshot"]
        raw = snapshot.read_bytes()
        if hashlib.sha256(raw).hexdigest() != config["snapshot_sha256"]:
            raise ValueError(f"{snapshot}: frozen config SHA256 mismatch")
        # Configuration schemas grow between phases. Reanalysis needs only
        # the frozen collection definition, not the new runtime-only keys.
        # The complete original file is already bound by its recorded hash.
        values = []
        for line in raw.decode("utf-8").splitlines():
            key, sep, value = line.strip().partition("=")
            if sep and key == "COLLECTION_TOLERANCE_UM":
                values.append(float(value))
        if (len(values) != 1 or not math.isfinite(values[0]) or values[0] <= 0 or values[0] != tolerance):
            raise ValueError("Frozen config collection tolerance disagrees with run metadata")
    field_report_path = run_dir / "case/fieldmap_validation.json"
    field_report = (json.loads(field_report_path.read_text(encoding="utf-8"))
                    if field_report_path.is_file() else None)
    runtime_field_report = run_dir / "csv/field_runtime_validation.json"
    if runtime_field_report.is_file():
        field_report = dict(field_report or {})
        field_report["runtime_validation"] = json.loads(runtime_field_report.read_text(encoding="utf-8"))
    environment_path = run_dir / "environment.json"
    if environment_path.is_file():
        metadata["environment"] = json.loads(environment_path.read_text(encoding="utf-8"))
    return metadata, field_report, tolerance


def root_buffers(rows, ROOT):
    """Use integer IDs/counts, doubles for physical quantities, string labels."""
    buffers = {}
    for key in rows[0]:
        if key in TEXT_FIELDS:
            buffers[key] = ROOT.std.string()
        elif key in INTEGER_FIELDS:
            buffers[key] = array("q", [0])  # signed Long64_t; seeds fit uint32
        else:
            buffers[key] = array("d", [0])
    return buffers


def write_root(path, data, metadata=None, field_report=None, summary=None):
    import ROOT

    path.parent.mkdir(parents=True, exist_ok=True)
    entries_by_tree = {}
    with ROOT.TFile.Open(str(path), "RECREATE") as output:
        if not output or output.IsZombie():
            raise RuntimeError(f"Cannot create ROOT file: {path}")
        for name, rows in data.items():
            tree = ROOT.TTree(name, "Single-electron avalanche events")
            buffers = root_buffers(rows, ROOT)
            for key, value in buffers.items():
                if key in TEXT_FIELDS:
                    tree.Branch(key, value)
                else:
                    tree.Branch(key, value, key + ("/L" if key in INTEGER_FIELDS else "/D"))
            for row in rows:
                for key, value in buffers.items():
                    if key in TEXT_FIELDS:
                        value.assign(row[key])
                    else:
                        value[0] = int(row[key]) if key in INTEGER_FIELDS else float(row[key])
                if tree.Fill() <= 0:
                    raise RuntimeError(f"Cannot fill ROOT tree {name}")
            if tree.Write() <= 0:
                raise RuntimeError(f"Cannot write ROOT tree {name}")
            entries_by_tree[name] = len(rows)
        ROOT.TNamed("simulation_scope", "Single-electron microscopic transport and avalanche").Write()
        # ROOT stores the complete machine-readable metadata/report, not an
        # empty placeholder tree; the event trees already contain the per-event
        # ElectronTransport and ArrivalTimes quantities.
        objects = {"Metadata": metadata, "FieldValidation": field_report, "AvalancheSummary": summary}
        for name, content in objects.items():
            if content is not None and ROOT.TObjString(json.dumps(content, allow_nan=False)).Write(name) <= 0:
                raise RuntimeError(f"Cannot write ROOT {name}")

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
                for key, value in row.items():
                    actual = getattr(tree, key)
                    if key in TEXT_FIELDS:
                        equal = str(actual) == value
                    elif key in INTEGER_FIELDS:
                        equal = int(actual) == int(value)
                    else:
                        expected_value, actual = float(value), float(actual)
                        equal = expected_value == actual or math.isnan(expected_value) and math.isnan(actual)
                    if not equal:
                        raise RuntimeError(f"ROOT {name}/{index}/{key} failed value round-trip")
        for name, content in objects.items():
            if content is not None:
                obj = output.Get(name)
                if not obj or json.loads(str(obj.GetString())) != content:
                    raise RuntimeError(f"ROOT {name} failed metadata round-trip")
    return entries_by_tree


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("csv", nargs="+", type=resolve_existing)
    parser.add_argument("--events", required=True, type=int)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--root", type=Path)
    parser.add_argument("--geometry", type=Path, help="ANSYS geometry.txt for anode tolerance checks")
    parser.add_argument("--output-level", choices=("summary", "standard", "debug"),
                        help="Default: source run metadata, or standard for legacy CSVs")
    parser.add_argument("--run-parameters", type=resolve_existing, help="Original run metadata and frozen configuration")
    args = parser.parse_args()
    metadata, field_report, tolerance_um = read_run_metadata(args.csv, args.output, args.run_parameters)
    recorded_level = metadata.get("output_level")
    if args.output_level and recorded_level and args.output_level != recorded_level:
        raise ValueError("Analysis output level disagrees with recorded run")
    output_level = args.output_level or recorded_level or "standard"
    if "events_per_side" in metadata and metadata["events_per_side"] != args.events:
        raise ValueError("Requested event count disagrees with source run")
    geometry = metadata.get("field_settings", {}).get("geometry", {})
    metadata_pcb_cm = geometry["pcb_h_mm"] / 10 if "pcb_h_mm" in geometry else None
    pcb_thickness_cm = read_pcb_thickness_cm(args.geometry) if args.geometry else metadata_pcb_cm
    if metadata_pcb_cm is not None and pcb_thickness_cm != metadata_pcb_cm:
        raise ValueError("Geometry thickness differs from source run")

    result, data = {}, {}
    sides = set()
    for path in args.csv:
        if path.stem in data:
            raise ValueError(f"Duplicate input CSV stem: {path.stem}")
        rows, report = summarize(path, args.events, pcb_thickness_cm, output_level, tolerance_um)
        side = report["side"]
        if side in sides:
            raise ValueError(f"Multiple input tables for side {side}")
        sides.add(side)
        expected_seed = metadata.get("seeds", {}).get(side)
        if expected_seed is not None and any(int(row["seed"]) != expected_seed for row in rows):
            raise ValueError(f"CSV seed disagrees with source run for side {side}")
        result[path.stem] = report
        data[path.stem] = rows
    if "simulation_sides" in metadata and set(metadata["simulation_sides"]) != sides:
        raise ValueError("CSV sides disagree with recorded simulated sides")
    metadata["analysis"] = {"collection_tolerance_um": tolerance_um, "output_level": output_level,
                            "pcb_thickness_cm": pcb_thickness_cm, "event_count_per_side": args.events}
    if args.root:
        result["root_tree_entries"] = write_root(args.root, data, metadata, field_report, result)
        result["root_file"] = str(args.root)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    summary = json.dumps(result, indent=2, allow_nan=False)
    args.output.write_text(summary + "\n", encoding="utf-8")
    print(summary)


if __name__ == "__main__":
    main()

