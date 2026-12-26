"""Ion induced-current driver: merge ion births and call ion_sensor once.

Fast mode uses sampled library responses (same side, response_id, seed and ni)
shifted by the sampled electron shift, plus the microscopic downstream blocks.
Full mode uses the sibling micro/chunk_* blocks.  In both modes every HEED primary
electron born in the drift region (side A/B, in_drift==1) is additionally treated
as the explicit initial position/time of one positive ion; these are counted
separately from avalanche ions in ion_sources.json.
"""

import csv
import gzip
import hashlib
import json
import math
import os
import shutil
import subprocess
import tempfile
from pathlib import Path

import numpy as np

BINS = 3401
CHANNELS = ("A", "B", "AB")
T0_NS = -50.0
DT_NS = 0.25
T1_NS = 800.0
BIRTH_T_LIMIT_NS = T1_NS + 0.5 * DT_NS
SHAPE = (3, BINS)
SIDES = ("A", "B")
BIRTH_COLUMNS = ("event", "x_cm", "y_cm", "z_cm", "t_ns")
PRIMARY_REQUIRED = ("event", "side", "cluster", "electron", "x_cm", "y_cm",
                    "z_cm", "t_ns", "in_drift")
FAST_REQUIRED = ("event", "side", "cluster", "electron", "route", "shift_ns",
                 "response_id", "response_side", "response_seed", "n_collected")
TRANSPORT_REQUIRED = ("event", "side", "cluster", "electron", "transported", "ni",
                      "n_ion_drift", "n_ion_mesh", "n_ion_amp", "n_ion_outside")
LIBRARY_REQUIRED = ("response_id", "event", "side", "seed", "ni", "n_collected")
BIRTH_SOURCE_REQUIRED = ("response_id", "event", "side", "x_cm", "y_cm", "z_cm", "t_ns")


def _int_value(value, name, minimum=None):
    if isinstance(value, bool):
        raise ValueError(f"{name} must be an integer, got {value!r}")
    text = str(value).strip()
    try:
        number = int(text)
    except (TypeError, ValueError):
        raise ValueError(f"{name} must be an integer, got {value!r}") from None
    if minimum is not None and number < minimum:
        raise ValueError(f"{name} must be >= {minimum}, got {number}")
    return number


def _float_value(value, name):
    try:
        number = float(str(value).strip())
    except (TypeError, ValueError):
        raise ValueError(f"{name} must be a number, got {value!r}") from None
    if not math.isfinite(number):
        raise ValueError(f"{name} must be finite, got {value!r}")
    return number


def _load_json_dict(path):
    try:
        data = json.loads(Path(path).read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as exc:
        raise ValueError(f"Cannot read JSON {path}: {exc}") from None
    if not isinstance(data, dict):
        raise ValueError(f"JSON must be an object: {path}")
    return data


def _blank_row(row):
    if not row:
        return True
    for value in row.values():
        if isinstance(value, str) and value.strip():
            return False
        if value is not None and not isinstance(value, str):
            return False
    return True


def _require_columns(reader, required, path):
    if not reader.fieldnames:
        raise ValueError(f"Missing header in {path}")
    available = set(reader.fieldnames)
    missing = [name for name in required if name not in available]
    if missing:
        raise ValueError(f"{path}: missing columns {missing}")


def _sha256_file(path):
    digest = hashlib.sha256()
    with Path(path).open("rb") as handle:
        while True:
            chunk = handle.read(1024 * 1024)
            if not chunk:
                break
            digest.update(chunk)
    return digest.hexdigest()


def _check_accepted_file(accepted, folder, name):
    files = accepted.get("files")
    if not isinstance(files, dict) or name not in files:
        return
    entry = files[name]
    if not isinstance(entry, dict):
        raise ValueError(f"{folder}/accepted.json: invalid files entry for {name}")
    path = Path(folder) / name
    if "bytes" in entry:
        expected = _int_value(entry["bytes"], f"{folder}/accepted.json {name} bytes", 0)
        actual = path.stat().st_size
        if actual != expected:
            raise ValueError(f"{path}: size {actual} != accepted {expected}")
    if "sha256" in entry:
        expected = str(entry["sha256"]).strip().lower()
        actual = _sha256_file(path)
        if actual != expected:
            raise ValueError(f"{path}: sha256 {actual} != accepted {expected}")


def _primary_dir(primary):
    path = Path(primary)
    if path.is_file():
        if path.name != "primary_electrons.csv" or path.parent.name != "csv":
            raise ValueError("primary must be a HEED directory or its csv/primary_electrons.csv")
        return path.parent.parent.resolve()
    if not path.is_dir():
        raise FileNotFoundError(f"HEED primary directory not found: {path}")
    return path.resolve()


def _read_primary(primary_dir, n):
    path = primary_dir / "csv" / "primary_electrons.csv"
    if not path.is_file():
        raise FileNotFoundError(f"Missing HEED primary table: {path}")
    proxy = [[] for _ in range(n)]
    keys_by_event = [set() for _ in range(n)]
    accepted_by_side = {"A": 0, "B": 0}
    excluded = {"out_of_range_events": 0, "in_drift_not_1": 0}
    total_rows = 0
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        _require_columns(reader, PRIMARY_REQUIRED, path)
        for line, row in enumerate(reader, 2):
            if _blank_row(row):
                continue
            total_rows += 1
            try:
                event = _int_value(row["event"], f"{path}:{line} event")
                if event < 0:
                    raise ValueError(f"{path}:{line}: negative event {event}")
                if event >= n:
                    excluded["out_of_range_events"] += 1
                    continue
                side = str(row["side"]).strip()
                if side not in SIDES:
                    raise ValueError(f"{path}:{line}: invalid side {side!r}")
                cluster = _int_value(row["cluster"], f"{path}:{line} cluster", 0)
                electron = _int_value(row["electron"], f"{path}:{line} electron", 0)
                key = (side, cluster, electron)
                if key in keys_by_event[event]:
                    raise ValueError(f"{path}:{line}: duplicate primary electron {event}/{key}")
                keys_by_event[event].add(key)
                in_drift = _int_value(row["in_drift"], f"{path}:{line} in_drift")
                if in_drift not in (0, 1):
                    raise ValueError(f"{path}:{line}: in_drift must be 0 or 1")
                if in_drift == 0:
                    excluded["in_drift_not_1"] += 1
                    continue
                x = _float_value(row["x_cm"], f"{path}:{line} x_cm")
                y = _float_value(row["y_cm"], f"{path}:{line} y_cm")
                z = _float_value(row["z_cm"], f"{path}:{line} z_cm")
                t = _float_value(row["t_ns"], f"{path}:{line} t_ns")
                if not (0.0 <= t < BIRTH_T_LIMIT_NS):
                    raise ValueError(
                        f"{path}:{line}: t_ns {t} outside [0, {BIRTH_T_LIMIT_NS})")
            except ValueError as exc:
                if str(exc).startswith(str(path)):
                    raise
                raise ValueError(f"{path}:{line}: {exc}") from None
            proxy[event].append((x, y, z, t))
            accepted_by_side[side] += 1
    counts = [len(rows) for rows in proxy]
    return {
        "path": path,
        "proxy": proxy,
        "keys_by_event": keys_by_event,
        "accepted_by_event": counts,
        "accepted_by_side": accepted_by_side,
        "excluded": excluded,
        "total_rows": total_rows,
    }


def _library_plan(library):
    plan_path = library / "plan.json"
    if not plan_path.is_file():
        raise FileNotFoundError(f"Missing response library plan: {plan_path}")
    plan = _load_json_dict(plan_path)
    batch_size = _int_value(plan.get("batch_size"), "library plan batch_size", 1)
    per_side = _int_value(plan.get("per_side"), "library plan per_side", 1)
    return batch_size, per_side, plan_path


def _read_fast_samples(out, n, batch_size, per_side):
    path = out / "fast_samples.csv"
    if not path.is_file():
        raise FileNotFoundError(f"Missing fast samples table: {path}")
    fast_by_event = [[] for _ in range(n)]
    usages = []
    downstream_keys = set()
    sample_keys = set()
    route_counts = {"fast": 0, "downstream": 0, "in_drift0": 0}
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        _require_columns(reader, FAST_REQUIRED, path)
        for line, row in enumerate(reader, 2):
            if _blank_row(row):
                continue
            try:
                event = _int_value(row["event"], f"{path}:{line} event")
                if not 0 <= event < n:
                    raise ValueError(f"event outside [0, {n})")
                side = str(row["side"]).strip()
                if side not in SIDES:
                    raise ValueError(f"invalid side {side!r}")
                cluster = _int_value(row["cluster"], "cluster", 0)
                electron = _int_value(row["electron"], "electron", 0)
                key = (event, side, cluster, electron)
                if key in sample_keys:
                    raise ValueError(f"duplicate fast sample electron {key}")
                sample_keys.add(key)
                route = str(row["route"]).strip()
                if route not in route_counts:
                    raise ValueError(f"unknown route {route!r}")
                route_counts[route] += 1
                if route == "fast":
                    response_side = str(row["response_side"]).strip()
                    if response_side != side:
                        raise ValueError(
                            f"response_side {response_side!r} differs from side {side!r}")
                    rid = _int_value(row["response_id"], "response_id", 0)
                    if rid >= per_side:
                        raise ValueError(f"response_id {rid} outside per_side {per_side}")
                    seed = _int_value(row["response_seed"], "response_seed", 0)
                    collected = _int_value(row["n_collected"], "n_collected", 0)
                    shift = _float_value(row["shift_ns"], "shift_ns")
                    usage = {
                        "event": event, "side": side, "cluster": cluster,
                        "electron": electron, "rid": rid, "seed": seed,
                        "n_collected": collected, "shift": shift,
                    }
                    usages.append(usage)
                    fast_by_event[event].append(usage)
                elif route == "downstream":
                    downstream_keys.add(key)
            except ValueError as exc:
                if str(exc).startswith(str(path)):
                    raise
                raise ValueError(f"{path}:{line}: {exc}") from None
    return {
        "path": path,
        "fast_by_event": fast_by_event,
        "usages": usages,
        "downstream_keys": downstream_keys,
        "sample_keys": sample_keys,
        "route_counts": route_counts,
    }


def _extract_fast_births(library, batch_size, per_side, usages, temp_dir):
    batches = {}
    unique_responses = set()
    for usage in usages:
        key = (usage["side"], usage["rid"] // batch_size)
        unique_responses.add((usage["side"], usage["rid"]))
        batches.setdefault(key, {}).setdefault(usage["rid"], []).append(usage)
    stats = {
        "sampled_fast_electrons": len(usages),
        "unique_responses": len(unique_responses),
        "sampled_batches": [],
    }
    if not batches:
        return {}, None, stats
    spool_path = temp_dir / "fast_library_births.bin"
    block_index = {}
    with spool_path.open("wb") as spool:
        for side, batch_index in sorted(batches):
            folder = library / side / f"batch_{batch_index:06d}"
            if not folder.is_dir():
                raise FileNotFoundError(f"Response library batch not found: {folder}")
            accepted_path = folder / "accepted.json"
            if not accepted_path.is_file():
                raise FileNotFoundError(f"Missing library accepted receipt: {accepted_path}")
            accepted = _load_json_dict(accepted_path)
            task = accepted.get("task")
            if not isinstance(task, dict):
                raise ValueError(f"{accepted_path}: missing task")
            first = batch_index * batch_size
            expected_count = min(batch_size, per_side - first)
            task_side = task.get("side")
            if not isinstance(task_side, str) or task_side.strip() != side:
                raise ValueError(f"{accepted_path}: side mismatch with {side}")
            if _int_value(task.get("index"), f"{accepted_path} task.index") != batch_index:
                raise ValueError(f"{accepted_path}: batch index mismatch")
            if _int_value(task.get("first_response"), f"{accepted_path} task.first_response") != first:
                raise ValueError(f"{accepted_path}: first_response mismatch")
            if _int_value(task.get("count"), f"{accepted_path} task.count") != expected_count:
                raise ValueError(f"{accepted_path}: response count mismatch")
            if "ion_births" not in accepted:
                raise ValueError(f"{accepted_path}: missing ion_births count")
            accepted_births = _int_value(accepted["ion_births"], f"{accepted_path} ion_births", 0)
            events_path = folder / "events.csv"
            if not events_path.is_file():
                raise FileNotFoundError(f"Missing library events table: {events_path}")
            _check_accepted_file(accepted, folder, "events.csv")

            row_by_rid = {}
            with events_path.open(newline="", encoding="utf-8-sig") as handle:
                reader = csv.DictReader(handle)
                _require_columns(reader, LIBRARY_REQUIRED, events_path)
                for line, row in enumerate(reader, 2):
                    if _blank_row(row):
                        continue
                    try:
                        rid = _int_value(row["response_id"], "response_id", 0)
                        if rid in row_by_rid:
                            raise ValueError(f"duplicate response_id {rid}")
                        row_side = str(row["side"]).strip()
                        if row_side != side:
                            raise ValueError(f"side {row_side!r} != {side!r}")
                        event_id = _int_value(row["event"], "event", 0)
                        seed = _int_value(row["seed"], "seed", 0)
                        ni = _int_value(row["ni"], "ni", 0)
                        collected = _int_value(row["n_collected"], "n_collected", 0)
                    except ValueError as exc:
                        if str(exc).startswith(str(events_path)):
                            raise
                        raise ValueError(f"{events_path}:{line}: {exc}") from None
                    row_by_rid[rid] = {
                        "seed": seed, "ni": ni, "n_collected": collected, "event": event_id,
                    }
            expected_rids = set(range(first, first + expected_count))
            if set(row_by_rid) != expected_rids:
                missing = sorted(expected_rids - set(row_by_rid))
                extra = sorted(set(row_by_rid) - expected_rids)
                raise ValueError(
                    f"{events_path}: response ids differ from batch range; "
                    f"missing={missing[:5]} extra={extra[:5]}")

            sampled = batches[(side, batch_index)]
            for rid, rid_usages in sampled.items():
                row = row_by_rid.get(rid)
                if row is None:
                    raise ValueError(f"{folder}: sampled response_id {rid} missing from events.csv")
                for usage in rid_usages:
                    if usage["seed"] != row["seed"]:
                        raise ValueError(
                            f"{folder}: response {rid} seed {usage['seed']} != library {row['seed']}")
                    if usage["n_collected"] != row["n_collected"]:
                        raise ValueError(
                            f"{folder}: response {rid} n_collected {usage['n_collected']} "
                            f"!= library {row['n_collected']}")

            gz_path = folder / "ion_births.csv.gz"
            if not gz_path.is_file():
                raise FileNotFoundError(f"Missing library ion births: {gz_path}")
            _check_accepted_file(accepted, folder, "ion_births.csv.gz")

            actual_counts = {rid: 0 for rid in sampled}
            total_rows = 0
            current_rid = None
            buffer = []

            def flush(rid, rows):
                if not rows:
                    return
                array = np.asarray(rows, dtype="<f8")
                offset = spool.tell()
                spool.write(array.tobytes(order="C"))
                block_index.setdefault((side, rid), []).append((offset, len(rows)))

            with gzip.open(gz_path, "rt", newline="", encoding="utf-8") as handle:
                reader = csv.reader(handle)
                header = next(reader, None)
                if header is None:
                    raise ValueError(f"Empty library ion births table: {gz_path}")
                names = [str(name).strip() for name in header]
                columns = {name: index for index, name in enumerate(names)}
                missing = [name for name in BIRTH_SOURCE_REQUIRED if name not in columns]
                if missing:
                    raise ValueError(f"{gz_path}: missing columns {missing}")
                width = len(names)
                for line, row in enumerate(reader, 2):
                    if not row:
                        continue
                    if len(row) != width:
                        raise ValueError(
                            f"{gz_path}:{line}: expected {width} fields, got {len(row)}")
                    try:
                        rid = _int_value(row[columns["response_id"]], "response_id", 0)
                    except ValueError as exc:
                        raise ValueError(f"{gz_path}:{line}: {exc}") from None
                    total_rows += 1
                    if rid not in row_by_rid:
                        raise ValueError(f"{gz_path}:{line}: unknown response_id {rid}")
                    if rid not in sampled:
                        continue
                    if current_rid != rid:
                        flush(current_rid, buffer)
                        buffer = []
                        current_rid = rid
                    try:
                        row_side = row[columns["side"]].strip()
                        if row_side != side:
                            raise ValueError(f"side {row_side!r} != {side!r}")
                        row_event = _int_value(row[columns["event"]], "event", 0)
                        if row_event != row_by_rid[rid]["event"]:
                            raise ValueError(
                                f"event {row_event} != library event {row_by_rid[rid]['event']}")
                        x = _float_value(row[columns["x_cm"]], "x_cm")
                        y = _float_value(row[columns["y_cm"]], "y_cm")
                        z = _float_value(row[columns["z_cm"]], "z_cm")
                        t = _float_value(row[columns["t_ns"]], "t_ns")
                    except ValueError as exc:
                        raise ValueError(f"{gz_path}:{line}: {exc}") from None
                    buffer.append((x, y, z, t))
                    actual_counts[rid] += 1
            flush(current_rid, buffer)

            if total_rows != accepted_births:
                raise ValueError(
                    f"{gz_path}: {total_rows} rows != accepted ion_births {accepted_births}")
            for rid in sampled:
                expected_ni = row_by_rid[rid]["ni"]
                if actual_counts[rid] != expected_ni:
                    raise ValueError(
                        f"{gz_path}: response {rid} has {actual_counts[rid]} ion births "
                        f"!= events.csv ni {expected_ni}")
                block_index.setdefault((side, rid), [])

            stats["sampled_batches"].append({
                "side": side,
                "batch_index": batch_index,
                "folder": str(folder),
                "sampled_response_ids": sorted(sampled),
                "ion_births_rows": total_rows,
                "accepted_ion_births": accepted_births,
            })
    return block_index, spool_path, stats


def _block_dirs(out, mode):
    if mode == "full":
        micro = out.parent / "micro"
        if not micro.is_dir():
            raise FileNotFoundError(f"Missing microscopic chunk directory: {micro}")
        dirs = sorted(
            (path for path in micro.iterdir() if path.is_dir() and path.name.startswith("chunk_")),
            key=lambda path: path.name)
        if not dirs:
            raise FileNotFoundError(f"No chunk_* directories found in {micro}")
        return dirs
    downstream = out / "downstream"
    if not downstream.is_dir():
        return []
    return sorted(
        (path for path in downstream.iterdir()
         if path.is_dir() and path.name.startswith("events_")),
        key=lambda path: path.name)


def _load_block(folder, seen_keys):
    settings_path = folder / "response_settings.json"
    if not settings_path.is_file():
        raise FileNotFoundError(f"Missing response settings: {settings_path}")
    settings = _load_json_dict(settings_path)
    if "start_event" not in settings or "events" not in settings:
        raise ValueError(f"{settings_path}: missing start_event/events")
    start = _int_value(settings["start_event"], f"{settings_path} start_event", 0)
    events = _int_value(settings["events"], f"{settings_path} events", 1)
    path = folder / "csv" / "electron_transport.csv"
    if not path.is_file():
        raise FileNotFoundError(f"Missing electron transport table: {path}")
    expected = {}
    row_keys = []
    transported_sum = 0
    with path.open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        _require_columns(reader, TRANSPORT_REQUIRED, path)
        for line, row in enumerate(reader, 2):
            if _blank_row(row):
                continue
            try:
                event = _int_value(row["event"], "event", 0)
                if not start <= event < start + events:
                    raise ValueError(f"event {event} outside block [{start}, {start + events})")
                side = str(row["side"]).strip()
                if side not in SIDES:
                    raise ValueError(f"invalid side {side!r}")
                cluster = _int_value(row["cluster"], "cluster", 0)
                electron = _int_value(row["electron"], "electron", 0)
                transported = _int_value(row["transported"], "transported")
                if transported not in (0, 1):
                    raise ValueError(f"transported must be 0 or 1, got {transported}")
                ni = _int_value(row["ni"], "ni", 0)
                region_sum = sum(
                    _int_value(row[name], name, 0)
                    for name in ("n_ion_drift", "n_ion_mesh", "n_ion_amp", "n_ion_outside"))
                if region_sum != ni:
                    raise ValueError(f"ni {ni} != sum of n_ion_* regions {region_sum}")
                key = (event, side, cluster, electron)
                if key in seen_keys:
                    raise ValueError(f"duplicate electron transport key {key}")
                seen_keys.add(key)
                row_keys.append(key)
                transported_sum += transported
                expected[event] = expected.get(event, 0) + ni
            except ValueError as exc:
                if str(exc).startswith(str(path)):
                    raise
                raise ValueError(f"{path}:{line}: {exc}") from None
    if "source_electrons" in settings:
        source = _int_value(settings["source_electrons"], f"{settings_path} source_electrons", 0)
        if source != len(row_keys):
            raise ValueError(f"{path}: {len(row_keys)} rows != source_electrons {source}")
    if "transported_electrons" in settings:
        transported = _int_value(
            settings["transported_electrons"], f"{settings_path} transported_electrons", 0)
        if transported != transported_sum:
            raise ValueError(
                f"{path}: transported sum {transported_sum} != settings {transported}")
    avalanche_path = folder / "csv" / "avalanche_ions.csv"
    if not avalanche_path.is_file():
        raise FileNotFoundError(f"Missing avalanche ion table: {avalanche_path}")
    return {
        "folder": str(folder),
        "start_event": start,
        "events": events,
        "electron_rows": len(row_keys),
        "keys": row_keys,
        "counts": expected,
        "ni_total": sum(expected.values()),
        "transported_electrons": transported_sum,
        "source_electrons": len(row_keys),
        "response_settings": settings,
        "avalanche_path": avalanche_path,
    }


def _validate_blocks(block_dirs, mode, n, downstream_keys, primary_keys_by_event):
    blocks = []
    seen_keys = set()
    for folder in block_dirs:
        block = _load_block(folder, seen_keys)
        if block["start_event"] + block["events"] > n:
            raise ValueError(
                f"{folder}: event range [{block['start_event']}, "
                f"{block['start_event'] + block['events']}) exceeds n={n}")
        blocks.append(block)
    blocks.sort(key=lambda block: (block["start_event"], block["folder"]))
    for previous, current in zip(blocks, blocks[1:]):
        previous_end = previous["start_event"] + previous["events"]
        if current["start_event"] < previous_end:
            raise ValueError(
                f"Overlapping microscopic block ranges: {previous['folder']} and {current['folder']}")
    if mode == "full":
        if not blocks:
            raise ValueError("No microscopic chunks available for full mode")
        position = 0
        for block in blocks:
            if block["start_event"] != position:
                raise ValueError(
                    f"Microscopic chunks do not cover events contiguously: expected {position}, "
                    f"got {block['start_event']} in {block['folder']}")
            position += block["events"]
        if position != n:
            raise ValueError(f"Microscopic chunks cover {position} events, expected {n}")
        for block in blocks:
            expected_keys = set()
            for event in range(block["start_event"], block["start_event"] + block["events"]):
                for side, cluster, electron in primary_keys_by_event[event]:
                    expected_keys.add((event, side, cluster, electron))
            actual_keys = set(block["keys"])
            if actual_keys != expected_keys:
                missing = sorted(expected_keys - actual_keys)
                extra = sorted(actual_keys - expected_keys)
                raise ValueError(
                    f"{block['folder']}: electron_transport keys differ from primary electrons; "
                    f"missing={missing[:3]} extra={extra[:3]}")
    else:
        all_keys = set(seen_keys)
        if downstream_keys:
            if not blocks:
                raise ValueError("Downstream electrons exist but no downstream blocks were found")
            if all_keys != downstream_keys:
                missing = sorted(downstream_keys - all_keys)
                extra = sorted(all_keys - downstream_keys)
                raise ValueError(
                    "downstream electron_transport keys differ from fast_samples downstream rows; "
                    f"missing={missing[:3]} extra={extra[:3]}")
            for block in blocks:
                if not block["keys"]:
                    raise ValueError(f"{block['folder']}: empty downstream block")
        elif blocks:
            raise ValueError("Found downstream microscopic blocks without downstream sample rows")
    return blocks


def _iter_block_births(blocks):
    for block in blocks:
        path = block["avalanche_path"]
        counts = {}
        last_event = -1
        with path.open(newline="", encoding="utf-8-sig") as handle:
            reader = csv.reader(handle)
            header = next(reader, None)
            if header is None:
                raise ValueError(f"Empty avalanche ion table: {path}")
            if tuple(str(name).strip() for name in header) != BIRTH_COLUMNS:
                raise ValueError(f"{path}: unexpected header {header!r}")
            for line, row in enumerate(reader, 2):
                if not row:
                    continue
                if len(row) != len(BIRTH_COLUMNS):
                    raise ValueError(
                        f"{path}:{line}: expected {len(BIRTH_COLUMNS)} fields, got {len(row)}")
                try:
                    event = _int_value(row[0], "event", 0)
                    if not block["start_event"] <= event < block["start_event"] + block["events"]:
                        raise ValueError(
                            f"event {event} outside block [{block['start_event']}, "
                            f"{block['start_event'] + block['events']})")
                    if event < last_event:
                        raise ValueError(
                            f"avalanche ion events decrease from {last_event} to {event}")
                    x = _float_value(row[1], "x_cm")
                    y = _float_value(row[2], "y_cm")
                    z = _float_value(row[3], "z_cm")
                    t = _float_value(row[4], "t_ns")
                    if not (0.0 <= t < BIRTH_T_LIMIT_NS):
                        raise ValueError(f"t_ns {t} outside [0, {BIRTH_T_LIMIT_NS})")
                except ValueError as exc:
                    raise ValueError(f"{path}:{line}: {exc}") from None
                last_event = event
                counts[event] = counts.get(event, 0) + 1
                yield event, x, y, z, t
        expected = block["counts"]
        for event in sorted(set(expected) | set(counts)):
            want = expected.get(event, 0)
            got = counts.get(event, 0)
            if want != got:
                raise ValueError(
                    f"{path}: event {event} has {got} avalanche ions != "
                    f"electron_transport sum(ni) {want}")
        block["avalanche_rows"] = sum(counts.values())
        block["avalanche_events"] = len(counts)


def _read_audit(path, n):
    with Path(path).open(newline="", encoding="utf-8-sig") as handle:
        reader = csv.DictReader(handle)
        if not reader.fieldnames:
            raise ValueError(f"Missing audit header: {path}")
        columns = {str(name).strip(): name for name in reader.fieldnames}
        if "event" not in columns or "ions" not in columns:
            raise ValueError(f"{path}: missing event/ions columns in {reader.fieldnames!r}")
        values = {}
        for line, row in enumerate(reader, 2):
            if _blank_row(row):
                continue
            try:
                event = _int_value(row[columns["event"]], f"{path}:{line} event", 0)
                if event >= n:
                    raise ValueError(f"event {event} outside [0, {n})")
                if event in values:
                    raise ValueError(f"duplicate event {event}")
                ions = _int_value(row[columns["ions"]], f"{path}:{line} ions", 0)
            except ValueError as exc:
                if str(exc).startswith(str(path)):
                    raise
                raise ValueError(f"{path}:{line}: {exc}") from None
            values[event] = ions
    if len(values) != n or set(values) != set(range(n)):
        missing = sorted(set(range(n)) - set(values))
        raise ValueError(f"{path}: audit missing events {missing[:5]}")
    return [values[event] for event in range(n)]


def _atomic_write_json(path, data):
    text = json.dumps(data, indent=2, allow_nan=False) + "\n"
    temporary = path.with_name(path.name + ".tmp")
    temporary.write_text(text, encoding="utf-8")
    temporary.replace(path)


def ion_current(repo, bin_dir, primary, library, out, n, mode):
    """Return ion current [n, 3, 3401] in fC/ns on the fixed -50..800 ns grid."""
    if isinstance(n, (bool, np.bool_)) or not isinstance(n, (int, np.integer)):
        raise ValueError("n must be a positive integer")
    n = int(n)
    if n <= 0:
        raise ValueError("n must be positive")
    mode = str(mode).strip().lower()
    if mode not in ("fast", "full"):
        raise ValueError("mode must be 'fast' or 'full'")
    repo = Path(repo)
    if not repo.is_dir():
        raise FileNotFoundError(f"Repository not found: {repo}")
    repo = repo.resolve()
    bin_dir = Path(bin_dir)
    if not bin_dir.is_dir():
        raise FileNotFoundError(f"Binary directory not found: {bin_dir}")
    bin_dir = bin_dir.resolve()
    sensor = bin_dir / "ion_sensor"
    if not sensor.is_file():
        raise FileNotFoundError(f"ion_sensor executable not found: {sensor}")
    if os.name != "nt" and not os.access(str(sensor), os.X_OK):
        raise PermissionError(f"ion_sensor is not executable: {sensor}")
    primary_dir = _primary_dir(primary)
    out = Path(out)
    if not out.is_dir():
        raise FileNotFoundError(f"Analysis output directory not found: {out}")
    out = out.resolve()

    primary_info = _read_primary(primary_dir, n)
    fast_info = None
    block_dirs = []
    library_plan_path = None
    library_resolved = None
    if mode == "fast":
        if library is None:
            raise ValueError("library is required in fast mode")
        library_dir = Path(library)
        if not library_dir.is_dir():
            raise FileNotFoundError(f"Response library not found: {library_dir}")
        library_resolved = library_dir.resolve()
        batch_size, per_side, library_plan_path = _library_plan(library_resolved)
        fast_info = _read_fast_samples(out, n, batch_size, per_side)
        block_dirs = _block_dirs(out, mode)
    else:
        if library is not None:
            library_resolved = Path(library).resolve()
        block_dirs = _block_dirs(out, mode)

    if mode == "fast":
        primary_keys = {
            (event, side, cluster, electron)
            for event, keys in enumerate(primary_info["keys_by_event"])
            for side, cluster, electron in keys
        }
        if fast_info["sample_keys"] != primary_keys:
            missing = sorted(primary_keys - fast_info["sample_keys"])
            extra = sorted(fast_info["sample_keys"] - primary_keys)
            raise ValueError(
                "fast_samples keys differ from primary electrons; "
                f"missing={missing[:3]} extra={extra[:3]}")

    blocks = _validate_blocks(
        block_dirs, mode, n,
        fast_info["downstream_keys"] if fast_info else set(),
        primary_info["keys_by_event"])

    submitted = [0] * n
    avalanche_submitted = [0] * n
    primary_submitted = [0] * n
    fast_block_index = {}
    spool_path = None
    fast_stats = None
    with tempfile.TemporaryDirectory(prefix=".ion_tmp_", dir=str(out)) as tmp_name:
        tmp = Path(tmp_name)
        if mode == "fast":
            fast_block_index, spool_path, fast_stats = _extract_fast_births(
                library_resolved, batch_size, per_side,
                fast_info["usages"], tmp)
        births_path = tmp / "births.csv"
        stream = _iter_block_births(blocks)
        pending = next(stream, None)
        spool_handle = spool_path.open("rb") if spool_path is not None else None
        try:
            with births_path.open("w", newline="", encoding="utf-8", buffering=1 << 20) as handle:
                handle.write(",".join(BIRTH_COLUMNS) + "\n")
                lines = []

                def flush_lines():
                    if lines:
                        handle.write("".join(lines))
                        lines.clear()

                for event in range(n):
                    if mode == "fast":
                        for usage in fast_info["fast_by_event"][event]:
                            key = (usage["side"], usage["rid"])
                            if key not in fast_block_index:
                                raise ValueError(f"Missing extracted library response {key}")
                            shift = usage["shift"]
                            for offset, count in fast_block_index[key]:
                                spool_handle.seek(offset)
                                raw = spool_handle.read(count * 32)
                                if len(raw) != count * 32:
                                    raise ValueError(f"Truncated temporary library block for {key}")
                                array = np.frombuffer(raw, dtype="<f8").reshape(count, 4)
                                for row_index in range(count):
                                    x, y, z = (float(array[row_index, index]) for index in range(3))
                                    t = float(array[row_index, 3]) + shift
                                    if not (0.0 <= t < BIRTH_T_LIMIT_NS):
                                        raise ValueError(
                                            f"{key}: shifted birth time {t} outside "
                                            f"[0, {BIRTH_T_LIMIT_NS})")
                                    lines.append(
                                        f"{event},{x:.17g},{y:.17g},{z:.17g},{t:.17g}\n")
                                submitted[event] += count
                                avalanche_submitted[event] += count
                                if len(lines) >= 8192:
                                    flush_lines()
                    while pending is not None and pending[0] == event:
                        _, x, y, z, t = pending
                        lines.append(f"{event},{x:.17g},{y:.17g},{z:.17g},{t:.17g}\n")
                        submitted[event] += 1
                        avalanche_submitted[event] += 1
                        if len(lines) >= 8192:
                            flush_lines()
                        pending = next(stream, None)
                    if pending is not None and pending[0] < event:
                        raise ValueError(
                            f"Microscopic ion birth event {pending[0]} is not sorted before {event}")
                    for x, y, z, t in primary_info["proxy"][event]:
                        lines.append(f"{event},{x:.17g},{y:.17g},{z:.17g},{t:.17g}\n")
                        submitted[event] += 1
                        primary_submitted[event] += 1
                        if len(lines) >= 8192:
                            flush_lines()
                flush_lines()
            if pending is not None:
                raise ValueError(f"Microscopic ion birth event {pending[0]} outside [0, {n})")
            for _ in stream:
                raise ValueError("Unexpected microscopic ion births after event loop")
        finally:
            stream.close()
            if spool_handle is not None:
                spool_handle.close()

        if primary_submitted != primary_info["accepted_by_event"]:
            raise RuntimeError("Internal primary ion source count mismatch")

        output_bin = tmp / "ion_current.bin"
        audit_temp = tmp / "ion_audit.csv"
        command = [os.fspath(sensor), os.fspath(repo), str(n), os.fspath(births_path),
                   os.fspath(output_bin), os.fspath(audit_temp)]
        try:
            completed = subprocess.run(
                command, cwd=os.fspath(repo), env=os.environ.copy(),
                capture_output=True, text=True, encoding="utf-8", errors="replace")
        except OSError as exc:
            raise RuntimeError(f"Cannot launch ion_sensor: {exc}") from exc
        if completed.returncode != 0:
            detail = (completed.stderr or completed.stdout).strip()[-4000:]
            raise RuntimeError(
                f"ion_sensor exited with {completed.returncode}: {detail}")
        if not output_bin.is_file():
            raise FileNotFoundError(f"ion_sensor did not write {output_bin}")
        if not audit_temp.is_file():
            raise FileNotFoundError(f"ion_sensor did not write {audit_temp}")
        drifted = _read_audit(audit_temp, n)
        for event in range(n):
            if drifted[event] != submitted[event]:
                raise RuntimeError(
                    f"ion_sensor audit count mismatch at event {event}: "
                    f"{drifted[event]} drifted != {submitted[event]} submitted")
        expected_bytes = n * len(CHANNELS) * BINS * 8
        actual_bytes = output_bin.stat().st_size
        if actual_bytes != expected_bytes:
            raise ValueError(
                f"Ion current binary has {actual_bytes} bytes, expected {expected_bytes}")
        values = np.fromfile(output_bin, dtype="<f8")
        if values.size != n * len(CHANNELS) * BINS:
            raise ValueError("Incomplete ion current binary payload")
        current = values.reshape((n, len(CHANNELS), BINS)).astype(np.float64, copy=False)
        if not np.all(np.isfinite(current)):
            raise ValueError("Ion current contains non-finite values")

        shutil.copyfile(audit_temp, out / "ion_audit.csv")
        sources = {
            "schema": 1,
            "mode": mode,
            "parameters": {
                "repo": str(repo),
                "bin_dir": str(bin_dir),
                "ion_sensor": str(sensor),
                "ion_sensor_sha256": _sha256_file(sensor),
                "primary": str(primary_dir),
                "library": str(library_resolved) if library_resolved is not None else None,
                "library_plan": str(library_plan_path) if library_plan_path is not None else None,
                "out": str(out),
                "events": n,
                "mode": mode,
            },
            "births": {
                "header": list(BIRTH_COLUMNS),
                "event_order": "non-decreasing 0..N-1",
                "units": {"x_cm": "cm", "y_cm": "cm", "z_cm": "cm", "t_ns": "ns"},
                "time_convention": "absolute time; fast library births shifted by shift_ns",
                "sensor_calls": 1,
            },
            "output": {
                "dtype": "little-endian float64",
                "shape": [n, len(CHANNELS), BINS],
                "channels": list(CHANNELS),
                "quantity": "I_ion_fC_per_ns",
                "units": "fC/ns",
                "start_center_ns": T0_NS,
                "stop_center_ns": T1_NS,
                "dt_ns": DT_NS,
                "bins": BINS,
                "temporary_files_removed_on_return": True,
            },
            "sources": {
                "avalanche_ions": {
                    "description": "Positive ions created in electron avalanches, read only "
                                   "from sampled fast-library batches or microscopic blocks.",
                    "fast_library": (
                        {
                            "library": str(library_resolved),
                            "plan": str(library_plan_path),
                            "batch_size": batch_size,
                            "per_side": per_side,
                            "sampled_fast_electrons": fast_stats["sampled_fast_electrons"],
                            "unique_responses": fast_stats["unique_responses"],
                            "sampled_batches": fast_stats["sampled_batches"],
                        } if fast_info is not None else None),
                    "micro_blocks": [
                        {
                            "folder": block["folder"],
                            "start_event": block["start_event"],
                            "events": block["events"],
                            "electron_rows": block["electron_rows"],
                            "source_electrons": block["source_electrons"],
                            "transported_electrons": block["transported_electrons"],
                            "ni_total": block["ni_total"],
                            "avalanche_rows": block.get("avalanche_rows"),
                            "avalanche_events": block.get("avalanche_events"),
                        }
                        for block in blocks
                    ],
                    "route_counts": fast_info["route_counts"] if fast_info else None,
                    "per_event": avalanche_submitted,
                    "total_submitted": sum(avalanche_submitted),
                },
                "heed_primary_proxy": {
                    "description": "Explicit approximation: each primary HEED electron in "
                                   "primary/csv/primary_electrons.csv is used as the initial "
                                   "position and birth time of one positive ion. Only side A/B "
                                   "electrons with in_drift==1 (inside the active drift gas) are "
                                   "included. Each electron is used once (duplicate keys are "
                                   "rejected); this source is separately counted and does not "
                                   "replace or fill any missing avalanche ion record.",
                    "file": str(primary_info["path"]),
                    "selection": {"sides": list(SIDES), "in_drift": 1},
                    "per_event": primary_submitted,
                    "total_accepted_electrons": sum(primary_submitted),
                    "accepted_by_side": primary_info["accepted_by_side"],
                    "excluded": primary_info["excluded"],
                    "primary_rows_seen": primary_info["total_rows"],
                    "duplicate_keys": 0,
                },
                "total_per_event": submitted,
                "total_submitted": sum(submitted),
            },
            "audit": {
                "file": "ion_audit.csv",
                "drifted_per_event": drifted,
                "total_drifted": sum(drifted),
                "matches_submitted": True,
                "columns_checked": ["event", "ions"],
            },
        }
        _atomic_write_json(out / "ion_sources.json", sources)
    return current
