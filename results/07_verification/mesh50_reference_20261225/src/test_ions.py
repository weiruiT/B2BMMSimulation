"""Microscopic contract tests for ions.py using a fake ion_sensor executable."""
import csv
import gzip
import hashlib
import json
import math
import os
import stat
import sys
import tempfile
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import ions

PRIMARY_HEADER = (
    "event", "side", "cluster", "electron", "x_cm", "y_cm", "z_cm", "t_ns",
    "mesh_distance_cm", "in_drift", "heed_energy_placeholder_eV",
    "heed_dx_placeholder", "heed_dy_placeholder", "heed_dz_placeholder",
)
FAST_HEADER = (
    "event", "side", "cluster", "electron", "x_cm", "y_cm", "z_cm", "t_ns",
    "in_drift", "L_cm", "route", "mean_ns", "std_ns", "drift_ns",
    "negative_drift", "shift_ns", "response_id", "response_side",
    "response_seed", "n_collected", "lib_first_ns", "arrival_ns",
)
TRANSPORT_HEADER = (
    "event", "side", "cluster", "electron", "seed", "x_cm", "y_cm", "z_cm",
    "creation_t_ns", "transported", "primary_status", "primary_loss_type",
    "ne", "ni", "n_endpoints", "n_collected", "first_amp_ns", "first_anode_ns",
    "charge_magnitude_fC", "n_ion_drift", "n_ion_mesh", "n_ion_amp",
    "n_ion_outside",
)
FAST_SENSOR = r'''#!/usr/bin/env python3
import csv
import math
import os
import sys
from pathlib import Path
import numpy as np


def main():
    if len(sys.argv) != 6:
        sys.stderr.write("usage: ion_sensor REPO N BIRTHS_CSV OUTPUT_BIN AUDIT_CSV\n")
        return 2
    repo = Path(sys.argv[1])
    n = int(sys.argv[2])
    births = Path(sys.argv[3])
    output = Path(sys.argv[4])
    audit = Path(sys.argv[5])
    if os.environ.get("FAKE_IONS_FAIL"):
        sys.stderr.write("fake sensor failure\n")
        return 3
    rows = []
    counts = [0] * n
    sums = [[0.0] * 4 for _ in range(n)]
    with births.open(newline="", encoding="utf-8") as handle:
        reader = csv.reader(handle)
        header = next(reader, None)
        if header != ["event", "x_cm", "y_cm", "z_cm", "t_ns"]:
            sys.stderr.write("bad births header\n")
            return 4
        last = -1
        for line, row in enumerate(reader, 2):
            if not row:
                continue
            if len(row) != 5:
                sys.stderr.write("bad row %d\n" % line)
                return 4
            event = int(row[0])
            values = [float(value) for value in row[1:]]
            if not all(math.isfinite(value) for value in values):
                sys.stderr.write("nonfinite row %d\n" % line)
                return 4
            if event < last or not 0 <= event < n:
                sys.stderr.write("bad event %d at line %d\n" % (event, line))
                return 4
            last = event
            counts[event] += 1
            for index in range(4):
                sums[event][index] += values[index]
            rows.append([event, *row[1:]])
    with (repo / "received_births.csv").open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(["event", "x_cm", "y_cm", "z_cm", "t_ns"])
        writer.writerows(rows)
    with (repo / "sensor_calls.txt").open("a", encoding="utf-8") as handle:
        handle.write("call\n")
    audit_counts = list(counts)
    if os.environ.get("FAKE_IONS_DROP"):
        audit_counts = [max(0, count - 1) for count in audit_counts]
    with audit.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(["event", "ions", "note"])
        for event in range(n):
            if os.environ.get("FAKE_IONS_SKIP_EVENT") and event == n - 1:
                continue
            writer.writerow([event, audit_counts[event], "fake"])
        if os.environ.get("FAKE_IONS_EXTRA_EVENT"):
            writer.writerow([n, 0, "fake"])
    arr = np.zeros((n, 3, 3401), dtype="<f8")
    for event in range(n):
        arr[event, 0, 0] = -float(counts[event])
        arr[event, 0, 1] = -float(sums[event][0])
        arr[event, 1, 0] = float(sums[event][1])
        arr[event, 1, 1] = float(sums[event][2])
        arr[event, 2, 0] = float(sums[event][3])
        arr[event, 2, 1] = 2.0 * float(counts[event])
    if os.environ.get("FAKE_IONS_NAN"):
        arr[0, 0, 0] = np.nan
    raw = arr.tobytes(order="C")
    if os.environ.get("FAKE_IONS_TRUNCATE"):
        raw = raw[:-8]
    output.write_bytes(raw)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
'''


def _write_csv(path, header, rows):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="", encoding="utf-8") as handle:
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def _sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def _rewrite_accepted(folder):
    accepted_path = folder / "accepted.json"
    accepted = json.loads(accepted_path.read_text())
    files = {}
    for name in ("events.csv", "ion_births.csv.gz"):
        path = folder / name
        files[name] = {"bytes": path.stat().st_size, "sha256": _sha256(path)}
    total = 0
    with gzip.open(folder / "ion_births.csv.gz", "rt", newline="", encoding="utf-8") as handle:
        total = sum(1 for row in csv.reader(handle) if row) - 1
    accepted["files"] = files
    accepted["ion_births"] = total
    accepted_path.write_text(json.dumps(accepted, indent=2) + "\n")


def _write_library_batch(library, side, batch_index, batch_size, per_side, responses):
    first = batch_index * batch_size
    count = min(batch_size, per_side - first)
    folder = library / side / f"batch_{batch_index:06d}"
    folder.mkdir(parents=True, exist_ok=True)
    event_rows = []
    ion_rows = []
    for rid in range(first, first + count):
        response = responses[rid]
        event_rows.append([
            rid, response["event"], side, response["seed"], response["ni"],
            response["n_collected"],
        ])
        for index, (x, y, z, t) in enumerate(response["ions"]):
            ion_rows.append([
                rid, response["event"], side, index, "amplification", x, y, z, t,
                50000.0, 0,
            ])
    event_header = ("response_id", "event", "side", "seed", "ni", "n_collected")
    _write_csv(folder / "events.csv", event_header, event_rows)
    birth_header = (
        "response_id", "event", "side", "ionisation", "region", "x_cm", "y_cm",
        "z_cm", "t_ns", "field_magnitude_Vcm", "field_status",
    )
    _write_csv(folder / "ion_births.csv.gz", birth_header, ion_rows)
    # gzip is required for the library payload.
    import gzip as gzip_module
    plain = folder / "ion_births.csv.gz"
    raw = plain.read_bytes()
    with gzip_module.open(plain, "wb") as handle:
        handle.write(raw)
    accepted = {
        "task": {
            "side": side, "index": batch_index, "first_response": first,
            "count": count, "seed": 2100000000 + 2 * batch_index,
        },
        "zero_collected": 0,
        "ion_births": len(ion_rows),
        "elapsed_s": 1.0,
        "files": {
            "events.csv": {"bytes": (folder / "events.csv").stat().st_size,
                           "sha256": _sha256(folder / "events.csv")},
            "ion_births.csv.gz": {"bytes": plain.stat().st_size,
                                  "sha256": _sha256(plain)},
        },
    }
    (folder / "accepted.json").write_text(json.dumps(accepted, indent=2) + "\n")
    return folder


def _primary_row(event, side, cluster, electron, x, y, z, t, in_drift=1):
    return [event, side, cluster, electron, x, y, z, t, 0.1, in_drift, 0, 0, 0, 0]


def _fast_row(event, side, cluster, electron, x, y, z, t, in_drift, route,
              shift="nan", rid="", response_side="", seed="", collected="",
              lib_first="nan", arrival="nan"):
    return [
        event, side, cluster, electron, x, y, z, t, in_drift, "nan", route,
        "nan", "nan", "nan", 0, shift, rid, response_side, seed, collected,
        lib_first, arrival,
    ]


def _transport_row(event, side, cluster, electron, ni, n_drift=0, n_mesh=0,
                   n_amp=0, n_outside=0, transported=1):
    return [
        event, side, cluster, electron, 12345, 0.0, 0.0, 0.0, 0.0, transported,
        -5, "anode", 10, ni, 10, 5, 1.0, 2.0, 0.01, n_drift, n_mesh, n_amp,
        n_outside,
    ]


def _write_block(folder, start, events, rows, ion_rows, source=None,
                 transported=None):
    folder.mkdir(parents=True, exist_ok=True)
    settings = {"start_event": start, "events": events, "active_sides": "AB"}
    if source is None:
        source = len(rows)
    if transported is None:
        transported = sum(int(row[9]) for row in rows)
    settings["source_electrons"] = source
    settings["transported_electrons"] = transported
    (folder / "response_settings.json").write_text(json.dumps(settings) + "\n")
    _write_csv(folder / "csv" / "electron_transport.csv", TRANSPORT_HEADER, rows)
    _write_csv(folder / "csv" / "avalanche_ions.csv", ions.BIRTH_COLUMNS, ion_rows)


def _make_fast_case(root):
    primary = root / "primary"
    _write_csv(
        primary / "csv" / "primary_electrons.csv", PRIMARY_HEADER,
        [
            _primary_row(0, "A", 0, 0, 0.10, 0.20, 0.30, 0.50, 1),
            _primary_row(0, "B", 1, 0, 0.11, 0.21, 0.31, 0.70, 1),
            _primary_row(0, "A", 0, 1, 0.12, 0.22, 0.32, 0.80, 0),
            _primary_row(1, "B", 0, 0, 0.60, 0.70, -0.20, 1.00, 1),
            _primary_row(2, "A", 0, 0, 0.90, 0.10, 0.40, 2.00, 1),
            _primary_row(2, "B", 0, 0, 0.95, 0.15, 0.45, 2.10, 1),
            _primary_row(3, "A", 0, 0, 0.99, 0.19, 0.49, 3.00, 1),
        ])
    library = root / "library"
    library.mkdir(parents=True)
    (library / "plan.json").write_text(json.dumps({
        "schema": 1, "per_side": 4, "batch_size": 2, "seed": 2100000000,
    }) + "\n")
    _write_library_batch(library, "A", 0, 2, 4, {
        0: {"seed": 101, "event": 0, "ni": 2, "n_collected": 5,
            "ions": [(0.01, 0.02, 0.03, 1.0), (0.04, 0.05, 0.06, 1.5)]},
        1: {"seed": 102, "event": 1, "ni": 0, "n_collected": 0, "ions": []},
    })
    _write_library_batch(library, "B", 1, 2, 4, {
        2: {"seed": 201, "event": 2, "ni": 3, "n_collected": 4,
            "ions": [(0.20, 0.30, 0.40, 0.5), (0.21, 0.31, 0.41, 0.7),
                     (0.22, 0.32, 0.42, 0.9)]},
        3: {"seed": 202, "event": 3, "ni": 0, "n_collected": 0, "ions": []},
    })
    out = root / "out" / "fast"
    _write_csv(out / "fast_samples.csv", FAST_HEADER, [
        _fast_row(0, "A", 0, 0, 0.10, 0.20, 0.30, 0.50, 1, "fast",
                  10.0, 0, "A", 101, 5, 0.5, 11.0),
        _fast_row(0, "B", 1, 0, 0.11, 0.21, 0.31, 0.70, 1, "downstream"),
        _fast_row(0, "A", 0, 1, 0.12, 0.22, 0.32, 0.80, 0, "in_drift0"),
        _fast_row(1, "B", 0, 0, 0.60, 0.70, -0.20, 1.00, 1, "fast",
                  20.0, 2, "B", 201, 4, 0.4, 20.4),
        _fast_row(2, "A", 0, 0, 0.90, 0.10, 0.40, 2.00, 1, "fast",
                  30.0, 1, "A", 102, 0, "nan", "nan"),
        _fast_row(2, "B", 0, 0, 0.95, 0.15, 0.45, 2.10, 1, "fast",
                  25.0, 2, "B", 201, 4, 0.4, 25.4),
    ])
    _write_block(
        out / "downstream" / "events_0_0", 0, 1,
        [_transport_row(0, "B", 1, 0, 1, n_amp=1, transported=1)],
        [[0, 0.11, 0.22, 0.33, 5.0]],
        source=1, transported=1)
    bin_dir = root / "bin"
    bin_dir.mkdir()
    sensor = bin_dir / "ion_sensor"
    sensor.write_text(FAST_SENSOR, encoding="utf-8")
    sensor.chmod(sensor.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    return {"repo": root, "bin": bin_dir, "primary": primary,
            "library": library, "out": out, "n": 3}


def _make_full_case(root):
    primary = root / "primary"
    _write_csv(
        primary / "csv" / "primary_electrons.csv", PRIMARY_HEADER,
        [
            _primary_row(0, "A", 0, 0, 0.10, 0.20, 0.30, 0.50, 1),
            _primary_row(0, "B", 0, 0, 0.11, 0.21, 0.31, 0.70, 1),
            _primary_row(1, "A", 0, 0, 0.60, 0.70, -0.20, 1.00, 1),
            _primary_row(1, "B", 1, 0, 0.61, 0.71, -0.21, 1.10, 0),
        ])
    out = root / "out" / "full"
    out.mkdir(parents=True)
    micro = root / "out" / "micro"
    _write_block(
        micro / "chunk_000", 0, 1,
        [
            _transport_row(0, "A", 0, 0, 2, n_amp=2, transported=1),
            _transport_row(0, "B", 0, 0, 0, n_amp=0, transported=1),
        ],
        [[0, 0.10, 0.20, 0.30, 4.0], [0, 0.40, 0.50, 0.60, 4.5]],
        source=2, transported=2)
    _write_block(
        micro / "chunk_001", 1, 1,
        [
            _transport_row(1, "A", 0, 0, 1, n_drift=1, transported=1),
            _transport_row(1, "B", 1, 0, 0, transported=0),
        ],
        [[1, 0.70, 0.80, 0.90, 5.0]],
        source=2, transported=1)
    bin_dir = root / "bin"
    bin_dir.mkdir()
    sensor = bin_dir / "ion_sensor"
    sensor.write_text(FAST_SENSOR, encoding="utf-8")
    sensor.chmod(sensor.stat().st_mode | stat.S_IXUSR | stat.S_IXGRP | stat.S_IXOTH)
    return {"repo": root, "bin": bin_dir, "primary": primary,
            "library": root / "library", "out": out, "n": 2}


class IonTests(unittest.TestCase):
    def setUp(self):
        self._tmp = tempfile.TemporaryDirectory(prefix="test_ions_")
        self.root = Path(self._tmp.name)

    def tearDown(self):
        self._tmp.cleanup()

    def _read_births(self, repo):
        path = repo / "received_births.csv"
        if not path.is_file():
            return []
        rows = []
        with path.open(newline="", encoding="utf-8") as handle:
            for row in csv.DictReader(handle):
                rows.append(tuple([int(row["event"])] +
                                  [float(row[k]) for k in ("x_cm", "y_cm", "z_cm", "t_ns")]))
        return rows

    def _assert_births(self, actual, expected):
        self.assertEqual(len(actual), len(expected))
        actual_sorted = sorted(actual)
        expected_sorted = sorted(expected)
        for got, want in zip(actual_sorted, expected_sorted):
            self.assertEqual(got[0], want[0])
            for a, b in zip(got[1:], want[1:]):
                self.assertAlmostEqual(a, b, places=12)

    def _assert_fake_output(self, current, births, n):
        self.assertEqual(current.shape, (n, 3, 3401))
        counts = [0] * n
        sums = [[0.0] * 4 for _ in range(n)]
        for event, *values in births:
            counts[event] += 1
            for index in range(4):
                sums[event][index] += values[index]
        expected = np.zeros((n, 3, 3401), dtype=np.float64)
        for event in range(n):
            expected[event, 0, 0] = -float(counts[event])
            expected[event, 0, 1] = -float(sums[event][0])
            expected[event, 1, 0] = float(sums[event][1])
            expected[event, 1, 1] = float(sums[event][2])
            expected[event, 2, 0] = float(sums[event][3])
            expected[event, 2, 1] = 2.0 * float(counts[event])
        np.testing.assert_allclose(current, expected, rtol=0.0, atol=1e-12)

    def test_fast_mode_merges_library_downstream_and_primary(self):
        case = _make_fast_case(self.root)
        before = {p.name for p in case["out"].iterdir()}
        current = ions.ion_current(
            case["repo"], case["bin"], case["primary"], case["library"],
            case["out"], case["n"], "fast")
        expected = [
            (0, 0.01, 0.02, 0.03, 11.0), (0, 0.04, 0.05, 0.06, 11.5),
            (0, 0.11, 0.22, 0.33, 5.0),
            (0, 0.10, 0.20, 0.30, 0.50), (0, 0.11, 0.21, 0.31, 0.70),
            (1, 0.20, 0.30, 0.40, 20.5), (1, 0.21, 0.31, 0.41, 20.7),
            (1, 0.22, 0.32, 0.42, 20.9),
            (1, 0.60, 0.70, -0.20, 1.00),
            (2, 0.20, 0.30, 0.40, 25.5), (2, 0.21, 0.31, 0.41, 25.7),
            (2, 0.22, 0.32, 0.42, 25.9),
            (2, 0.90, 0.10, 0.40, 2.00), (2, 0.95, 0.15, 0.45, 2.10),
        ]
        self._assert_births(self._read_births(case["repo"]), expected)
        self._assert_fake_output(current, expected, 3)
        self.assertEqual((case["repo"] / "sensor_calls.txt").read_text().splitlines(), ["call"])
        self.assertEqual(list(case["out"].glob(".ion_tmp_*")), [])
        after = {p.name for p in case["out"].iterdir()}
        self.assertEqual(after - before, {"ion_audit.csv", "ion_sources.json"})
        sources = json.loads((case["out"] / "ion_sources.json").read_text())
        self.assertEqual(sources["mode"], "fast")
        self.assertEqual(sources["sources"]["avalanche_ions"]["per_event"], [3, 3, 3])
        self.assertEqual(sources["sources"]["avalanche_ions"]["total_submitted"], 9)
        self.assertEqual(sources["sources"]["heed_primary_proxy"]["per_event"], [2, 1, 2])
        self.assertEqual(
            sources["sources"]["heed_primary_proxy"]["total_accepted_electrons"], 5)
        self.assertEqual(
            sources["sources"]["heed_primary_proxy"]["accepted_by_side"], {"A": 2, "B": 3})
        self.assertEqual(
            sources["sources"]["heed_primary_proxy"]["excluded"],
            {"out_of_range_events": 1, "in_drift_not_1": 1})
        self.assertEqual(sources["sources"]["total_per_event"], [5, 4, 5])
        self.assertEqual(sources["sources"]["total_submitted"], 14)
        self.assertEqual(sources["audit"]["drifted_per_event"], [5, 4, 5])
        self.assertTrue(sources["audit"]["matches_submitted"])
        self.assertEqual(len(sources["sources"]["avalanche_ions"]["micro_blocks"]), 1)
        self.assertEqual(
            sources["sources"]["avalanche_ions"]["fast_library"]["unique_responses"], 3)
        self.assertEqual(
            len(sources["sources"]["avalanche_ions"]["fast_library"]["sampled_batches"]), 2)
        with (case["out"] / "ion_audit.csv").open(newline="", encoding="utf-8") as handle:
            audit = list(csv.DictReader(handle))
        self.assertEqual([int(row["ions"]) for row in audit], [5, 4, 5])

    def test_full_mode_merges_chunks_and_primary(self):
        case = _make_full_case(self.root)
        current = ions.ion_current(
            case["repo"], case["bin"], case["primary"], None,
            case["out"], case["n"], "full")
        expected = [
            (0, 0.10, 0.20, 0.30, 4.0), (0, 0.40, 0.50, 0.60, 4.5),
            (0, 0.10, 0.20, 0.30, 0.50), (0, 0.11, 0.21, 0.31, 0.70),
            (1, 0.70, 0.80, 0.90, 5.0),
            (1, 0.60, 0.70, -0.20, 1.00),
        ]
        self._assert_births(self._read_births(case["repo"]), expected)
        self._assert_fake_output(current, expected, 2)
        self.assertEqual(list(case["out"].glob(".ion_tmp_*")), [])
        sources = json.loads((case["out"] / "ion_sources.json").read_text())
        self.assertEqual(sources["mode"], "full")
        self.assertEqual(sources["sources"]["avalanche_ions"]["per_event"], [2, 1])
        self.assertEqual(sources["sources"]["heed_primary_proxy"]["per_event"], [2, 1])
        self.assertEqual(sources["sources"]["total_per_event"], [4, 2])
        self.assertEqual(
            sources["sources"]["heed_primary_proxy"]["excluded"]["in_drift_not_1"], 1)
        self.assertEqual(
            sources["sources"]["avalanche_ions"]["micro_blocks"][0]["avalanche_rows"], 2)
        self.assertEqual(
            sources["sources"]["avalanche_ions"]["micro_blocks"][1]["avalanche_rows"], 1)
        self.assertEqual(sources["audit"]["drifted_per_event"], [4, 2])

    def test_fast_seed_mismatch_rejected(self):
        case = _make_fast_case(self.root)
        path = case["out"] / "fast_samples.csv"
        with path.open(newline="", encoding="utf-8") as handle:
            reader = csv.DictReader(handle)
            fields = reader.fieldnames
            rows = list(reader)
        rows[0]["response_seed"] = "999"
        _write_csv(path, fields, [[row[name] for name in fields] for row in rows])
        with self.assertRaisesRegex(ValueError, "seed"):
            ions.ion_current(case["repo"], case["bin"], case["primary"],
                             case["library"], case["out"], case["n"], "fast")
        self.assertFalse((case["repo"] / "sensor_calls.txt").exists())
        self.assertEqual(list(case["out"].glob(".ion_tmp_*")), [])

    def test_fast_response_side_mismatch_rejected(self):
        case = _make_fast_case(self.root)
        path = case["out"] / "fast_samples.csv"
        with path.open(newline="", encoding="utf-8") as handle:
            reader = csv.DictReader(handle)
            fields = reader.fieldnames
            rows = list(reader)
        rows[0]["response_side"] = "B"
        _write_csv(path, fields, [[row[name] for name in fields] for row in rows])
        with self.assertRaisesRegex(ValueError, "response_side"):
            ions.ion_current(case["repo"], case["bin"], case["primary"],
                             case["library"], case["out"], case["n"], "fast")
        self.assertFalse((case["repo"] / "sensor_calls.txt").exists())

    def test_fast_library_ni_record_mismatch_rejected(self):
        case = _make_fast_case(self.root)
        folder = case["library"] / "A" / "batch_000000"
        events_path = folder / "events.csv"
        with events_path.open(newline="", encoding="utf-8") as handle:
            reader = csv.DictReader(handle)
            fields = reader.fieldnames
            rows = list(reader)
        rows[0]["ni"] = "3"
        _write_csv(events_path, fields, [[row[name] for name in fields] for row in rows])
        _rewrite_accepted(folder)
        with self.assertRaisesRegex(ValueError, "ion births"):
            ions.ion_current(case["repo"], case["bin"], case["primary"],
                             case["library"], case["out"], case["n"], "fast")
        self.assertFalse((case["repo"] / "sensor_calls.txt").exists())

    def test_fast_library_missing_births_file_rejected(self):
        case = _make_fast_case(self.root)
        folder = case["library"] / "A" / "batch_000000"
        (folder / "ion_births.csv.gz").unlink()
        with self.assertRaises(FileNotFoundError):
            ions.ion_current(case["repo"], case["bin"], case["primary"],
                             case["library"], case["out"], case["n"], "fast")

    def test_fast_only_sampled_batch_read(self):
        case = _make_fast_case(self.root)
        # Unsampled A batch 1 and B batch 0 do not exist; success proves they
        # are never opened.
        self.assertFalse((case["library"] / "A" / "batch_000001").exists())
        self.assertFalse((case["library"] / "B" / "batch_000000").exists())
        ions.ion_current(case["repo"], case["bin"], case["primary"],
                         case["library"], case["out"], case["n"], "fast")

    def test_fast_downstream_ni_mismatch_rejected(self):
        case = _make_fast_case(self.root)
        block = case["out"] / "downstream" / "events_0_0"
        path = block / "csv" / "electron_transport.csv"
        with path.open(newline="", encoding="utf-8") as handle:
            reader = csv.DictReader(handle)
            fields = reader.fieldnames
            rows = list(reader)
        rows[0]["ni"] = "2"
        rows[0]["n_ion_amp"] = "2"
        _write_csv(path, fields, [[row[name] for name in fields] for row in rows])
        with self.assertRaisesRegex(ValueError, "avalanche ions"):
            ions.ion_current(case["repo"], case["bin"], case["primary"],
                             case["library"], case["out"], case["n"], "fast")
        self.assertFalse((case["repo"] / "sensor_calls.txt").exists())

    def test_fast_shift_outside_or_nan_rejected(self):
        case = _make_fast_case(self.root)
        path = case["out"] / "fast_samples.csv"
        with path.open(newline="", encoding="utf-8") as handle:
            reader = csv.DictReader(handle)
            fields = reader.fieldnames
            rows = list(reader)
        rows[0]["shift_ns"] = "nan"
        _write_csv(path, fields, [[row[name] for name in fields] for row in rows])
        with self.assertRaisesRegex(ValueError, "shift_ns"):
            ions.ion_current(case["repo"], case["bin"], case["primary"],
                             case["library"], case["out"], case["n"], "fast")

    def test_primary_duplicate_key_rejected(self):
        case = _make_full_case(self.root)
        path = case["primary"] / "csv" / "primary_electrons.csv"
        rows = []
        with path.open(newline="", encoding="utf-8") as handle:
            reader = csv.DictReader(handle)
            fields = reader.fieldnames
            rows = list(reader)
        duplicate = dict(rows[0])
        rows.append(duplicate)
        _write_csv(path, fields, [[row[name] for name in fields] for row in rows])
        with self.assertRaisesRegex(ValueError, "duplicate primary electron"):
            ions.ion_current(case["repo"], case["bin"], case["primary"], None,
                             case["out"], case["n"], "full")

    def test_full_missing_chunk_rejected(self):
        case = _make_full_case(self.root)
        import shutil
        shutil.rmtree(case["out"].parent / "micro" / "chunk_001")
        with self.assertRaisesRegex(ValueError, "cover"):
            ions.ion_current(case["repo"], case["bin"], case["primary"], None,
                             case["out"], case["n"], "full")

    def test_full_missing_avalanche_file_rejected(self):
        case = _make_full_case(self.root)
        (case["out"].parent / "micro" / "chunk_000" / "csv" / "avalanche_ions.csv").unlink()
        with self.assertRaises(FileNotFoundError):
            ions.ion_current(case["repo"], case["bin"], case["primary"], None,
                             case["out"], case["n"], "full")

    def test_full_transport_key_mismatch_rejected(self):
        case = _make_full_case(self.root)
        folder = case["out"].parent / "micro" / "chunk_001"
        path = folder / "csv" / "electron_transport.csv"
        with path.open(newline="", encoding="utf-8") as handle:
            reader = csv.DictReader(handle)
            fields = reader.fieldnames
            rows = list(reader)
        rows = rows[:1]
        _write_csv(path, fields, [[row[name] for name in fields] for row in rows])
        settings_path = folder / "response_settings.json"
        settings = json.loads(settings_path.read_text())
        settings["source_electrons"] = 1
        settings["transported_electrons"] = 1
        settings_path.write_text(json.dumps(settings) + "\n")
        with self.assertRaisesRegex(ValueError, "keys differ"):
            ions.ion_current(case["repo"], case["bin"], case["primary"], None,
                             case["out"], case["n"], "full")

    def test_audit_count_mismatch_rejected_and_temp_removed(self):
        case = _make_full_case(self.root)
        with patch.dict(os.environ, {"FAKE_IONS_DROP": "1"}):
            with self.assertRaisesRegex(RuntimeError, "audit count mismatch"):
                ions.ion_current(case["repo"], case["bin"], case["primary"], None,
                                 case["out"], case["n"], "full")
        self.assertEqual(list(case["out"].glob(".ion_tmp_*")), [])
        self.assertFalse((case["out"] / "ion_sources.json").exists())
        self.assertFalse((case["out"] / "ion_audit.csv").exists())

    def test_audit_missing_event_rejected(self):
        case = _make_full_case(self.root)
        with patch.dict(os.environ, {"FAKE_IONS_SKIP_EVENT": "1"}):
            with self.assertRaisesRegex(ValueError, "audit missing events"):
                ions.ion_current(case["repo"], case["bin"], case["primary"], None,
                                 case["out"], case["n"], "full")

    def test_audit_extra_event_rejected(self):
        case = _make_full_case(self.root)
        with patch.dict(os.environ, {"FAKE_IONS_EXTRA_EVENT": "1"}):
            with self.assertRaisesRegex(ValueError, "outside"):
                ions.ion_current(case["repo"], case["bin"], case["primary"], None,
                                 case["out"], case["n"], "full")

    def test_truncated_output_rejected(self):
        case = _make_full_case(self.root)
        with patch.dict(os.environ, {"FAKE_IONS_TRUNCATE": "1"}):
            with self.assertRaisesRegex(ValueError, "bytes"):
                ions.ion_current(case["repo"], case["bin"], case["primary"], None,
                                 case["out"], case["n"], "full")
        self.assertEqual(list(case["out"].glob(".ion_tmp_*")), [])

    def test_nonfinite_output_rejected(self):
        case = _make_full_case(self.root)
        with patch.dict(os.environ, {"FAKE_IONS_NAN": "1"}):
            with self.assertRaisesRegex(ValueError, "non-finite"):
                ions.ion_current(case["repo"], case["bin"], case["primary"], None,
                                 case["out"], case["n"], "full")

    def test_sensor_nonzero_exit_rejected(self):
        case = _make_full_case(self.root)
        with patch.dict(os.environ, {"FAKE_IONS_FAIL": "1"}):
            with self.assertRaisesRegex(RuntimeError, "exited with 3"):
                ions.ion_current(case["repo"], case["bin"], case["primary"], None,
                                 case["out"], case["n"], "full")
        self.assertEqual(list(case["out"].glob(".ion_tmp_*")), [])

    def test_full_without_library_path(self):
        case = _make_full_case(self.root)
        current = ions.ion_current(case["repo"], case["bin"], case["primary"], None,
                                   case["out"], case["n"], "full")
        self.assertEqual(current.shape, (2, 3, 3401))

    def test_fast_missing_sample_row_rejected(self):
        case = _make_fast_case(self.root)
        path = case["out"] / "fast_samples.csv"
        with path.open(newline="", encoding="utf-8") as handle:
            reader = csv.DictReader(handle)
            fields = reader.fieldnames
            rows = list(reader)
        rows = [row for row in rows if row["route"] != "in_drift0"]
        _write_csv(path, fields, [[row[name] for name in fields] for row in rows])
        with self.assertRaisesRegex(ValueError, "fast_samples keys differ"):
            ions.ion_current(case["repo"], case["bin"], case["primary"],
                             case["library"], case["out"], case["n"], "fast")

    def test_primary_birth_time_outside_window_rejected(self):
        case = _make_full_case(self.root)
        path = case["primary"] / "csv" / "primary_electrons.csv"
        with path.open(newline="", encoding="utf-8") as handle:
            reader = csv.DictReader(handle)
            fields = reader.fieldnames
            rows = list(reader)
        rows[0]["t_ns"] = "800.125"
        _write_csv(path, fields, [[row[name] for name in fields] for row in rows])
        with self.assertRaisesRegex(ValueError, r"outside \[0, 800\.125\)"):
            ions.ion_current(case["repo"], case["bin"], case["primary"], None,
                             case["out"], case["n"], "full")

    def test_block_birth_time_outside_window_rejected(self):
        case = _make_full_case(self.root)
        block = case["out"].parent / "micro" / "chunk_000"
        path = block / "csv" / "avalanche_ions.csv"
        with path.open(newline="", encoding="utf-8") as handle:
            reader = csv.reader(handle)
            header = next(reader)
            rows = list(reader)
        rows[0][4] = "-0.25"
        _write_csv(path, header, rows)
        with self.assertRaisesRegex(ValueError, r"outside \[0, 800\.125\)"):
            ions.ion_current(case["repo"], case["bin"], case["primary"], None,
                             case["out"], case["n"], "full")

    def test_invalid_mode_and_n_rejected(self):
        case = _make_full_case(self.root)
        with self.assertRaises(ValueError):
            ions.ion_current(case["repo"], case["bin"], case["primary"], None,
                             case["out"], case["n"], "other")
        with self.assertRaises(ValueError):
            ions.ion_current(case["repo"], case["bin"], case["primary"], None,
                             case["out"], 0, "full")

    def test_empty_event_births_supported(self):
        case = _make_full_case(self.root)
        # Remove all ions from event 1 and its primary row: event stays present
        # in the audit/output with zero ions.
        block = case["out"].parent / "micro" / "chunk_001"
        path = block / "csv" / "electron_transport.csv"
        with path.open(newline="", encoding="utf-8") as handle:
            reader = csv.DictReader(handle)
            fields = reader.fieldnames
            rows = list(reader)
        rows[0]["ni"] = "0"
        rows[0]["n_ion_drift"] = "0"
        rows[1]["transported"] = "1"
        _write_csv(path, fields, [[row[name] for name in fields] for row in rows])
        settings_path = block / "response_settings.json"
        settings = json.loads(settings_path.read_text())
        settings["transported_electrons"] = 2
        settings_path.write_text(json.dumps(settings) + "\n")
        _write_csv(block / "csv" / "avalanche_ions.csv", ions.BIRTH_COLUMNS, [])
        primary_path = case["primary"] / "csv" / "primary_electrons.csv"
        with primary_path.open(newline="", encoding="utf-8") as handle:
            reader = csv.DictReader(handle)
            p_fields = reader.fieldnames
            p_rows = list(reader)
        for row in p_rows:
            if int(row["event"]) == 1:
                row["in_drift"] = "0"
        _write_csv(primary_path, p_fields,
                   [[row[name] for name in p_fields] for row in p_rows])
        current = ions.ion_current(case["repo"], case["bin"], case["primary"], None,
                                   case["out"], case["n"], "full")
        self.assertEqual(current.shape, (2, 3, 3401))
        self.assertTrue(np.all(current[1] == 0.0))
        sources = json.loads((case["out"] / "ion_sources.json").read_text())
        self.assertEqual(sources["audit"]["drifted_per_event"], [4, 0])
        self.assertEqual(sources["sources"]["heed_primary_proxy"]["per_event"], [2, 0])


if __name__ == "__main__":
    unittest.main(verbosity=2)
