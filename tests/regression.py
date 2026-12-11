#!/usr/bin/env python3
"""Read-only fixed-seed regression for completed pre/post-refactor runs.

Compare every legacy CSV column, including electron endpoints, by value and
validate ROOT branch content against the CSV. New columns/trees are permitted;
physical settings, potential and input field-map bytes must remain unchanged.
This is a deterministic software regression, not a statistical physics test.
"""

import argparse
import csv
import hashlib
from itertools import zip_longest
import json
import math
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config.result_paths import resolve_existing


class RegressionError(RuntimeError):
    """An expected legacy result was missing or differed."""


TEXT_FIELDS = {"side", "region", "start_mode", "primary_loss_type"}
SINGLE_FILES = tuple(
    f"validation_{side}.csv{suffix}"
    for side in ("A", "B") for suffix in ("", ".endpoints.csv")
)
HEED_FILES = ("heed_events.csv", "heed_clusters.csv", "heed_electrons.csv")
FIELD_FILE = "field_probes.csv"


def sha256(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def load_json(path):
    with path.open(encoding="utf-8") as stream:
        return json.load(stream)


def assert_value(expected, observed, where, atol=0.0, rtol=0.0):
    if type(expected) is bool or expected is None or isinstance(expected, str):
        equal = type(expected) is type(observed) and expected == observed
    elif type(expected) is int:
        # Count/ID comparisons are exact, even with nonzero float tolerances.
        equal = type(observed) in (int, float) and expected == observed
    elif isinstance(expected, float):
        equal = type(observed) in (int, float) and (
            (math.isnan(expected) and math.isnan(observed))
            or (math.isfinite(expected) and math.isfinite(observed)
                and math.isclose(expected, observed, abs_tol=atol, rel_tol=rtol))
        )
    else:
        equal = expected == observed
    if not equal:
        raise RegressionError(f"{where}: expected {expected!r}, got {observed!r}")


def compare_subset(expected, actual, where, atol=0.0, rtol=0.0, ignore=()):
    """Preserve existing JSON values while allowing additional report fields."""
    if isinstance(expected, dict):
        if not isinstance(actual, dict):
            raise RegressionError(f"{where}: expected an object")
        for key, value in expected.items():
            if key in ignore:
                continue
            if key not in actual:
                raise RegressionError(f"{where}: missing key {key}")
            compare_subset(value, actual[key], f"{where}/{key}", atol, rtol, ignore)
    elif isinstance(expected, list):
        if not isinstance(actual, list) or len(expected) != len(actual):
            raise RegressionError(f"{where}: changed list length or type")
        for index, (old, new) in enumerate(zip(expected, actual)):
            compare_subset(old, new, f"{where}/{index}", atol, rtol, ignore)
    else:
        assert_value(expected, actual, where, atol, rtol)


def csv_fields(reader, path):
    fields = reader.fieldnames or []
    if not fields or len(set(fields)) != len(fields) or any(not f for f in fields):
        raise RegressionError(f"{path}: missing or ambiguous CSV header")
    return fields


def parse_cell(key, value):
    if value is None:
        raise ValueError("missing value")
    if key in TEXT_FIELDS:
        return value
    try:
        return int(value)
    except ValueError:
        return float(value)


def compare_csv(before, after, atol=0.0, rtol=0.0):
    with before.open(newline="", encoding="utf-8") as old_file, after.open(
        newline="", encoding="utf-8"
    ) as new_file:
        old = csv.DictReader(old_file)
        new = csv.DictReader(new_file)
        fields = csv_fields(old, before)
        missing = set(fields).difference(csv_fields(new, after))
        if missing:
            raise RegressionError(f"{after}: missing legacy columns {sorted(missing)}")
        count = 0
        for line, (left, right) in enumerate(zip_longest(old, new), start=2):
            if left is None or right is None:
                raise RegressionError(f"{after}:{line}: changed row count")
            if None in left or None in right:
                raise RegressionError(f"{after}:{line}: excess CSV fields")
            for name in fields:
                where = f"{after}:{line}:{name}"
                try:
                    v0 = parse_cell(name, left[name])
                    v1 = parse_cell(name, right[name])
                except (TypeError, ValueError) as exc:
                    raise RegressionError(f"{where}: invalid cell ({exc})") from exc
                # The baseline writer emits many integral-looking coordinates
                # (e.g. t0=0); distinguish counts by field, not spelling.
                if name not in INTEGER_FIELDS and name not in TEXT_FIELDS:
                    v0, v1 = float(v0), float(v1)
                assert_value(v0, v1, where, atol, rtol)
            count += 1
    return count, fields


INTEGER_FIELDS = {
    "event", "seed", "endpoint", "cluster", "electron", "ne", "ni", "n_endpoints",
    "n_collected", "status", "is_gas", "collected", "n_clusters", "n_electrons",
    "n_transported", "transported",
}


def check_root_tree(root_file, tree_name, rows, columns, atol, rtol):
    """Read all legacy branch values, rather than hashing ROOT container bytes."""
    tree = root_file.Get(tree_name)
    if not tree or not tree.InheritsFrom("TTree") or tree.GetEntries() != len(rows):
        raise RegressionError(f"{tree_name}: missing tree or unexpected entry count")
    missing = [name for name in columns if not tree.GetBranch(name)]
    if missing:
        raise RegressionError(f"{tree_name}: missing legacy ROOT branches {missing}")
    for index, row in enumerate(rows):
        if tree.GetEntry(index) <= 0:
            raise RegressionError(f"{tree_name}: cannot read entry {index}")
        for name in columns:
            source_key = name[2:] if name.startswith(("a_", "b_")) else name
            expected = parse_cell(source_key, row[name])
            actual = getattr(tree, name)
            if source_key not in INTEGER_FIELDS:
                expected, actual = float(expected), float(actual)
            assert_value(expected, actual, f"{tree_name}/{index}/{name}", atol, rtol)


def verify_root(run, mode, fields, atol, rtol):
    import ROOT

    path = run / "root" / ("validation.root" if mode == "single" else "heed.root")
    file = ROOT.TFile.Open(str(path), "READ")
    if not file or file.IsZombie():
        raise RegressionError(f"cannot read ROOT file {path}")
    try:
        if mode == "single":
            for side in ("A", "B"):
                name = f"validation_{side}"
                with (run / "csv" / f"{name}.csv").open(newline="", encoding="utf-8") as stream:
                    rows = list(csv.DictReader(stream))
                columns = [key for key in fields[f"{name}.csv"] if key not in TEXT_FIELDS]
                check_root_tree(file, name, rows, columns, atol, rtol)
        else:
            with (run / "csv" / "heed_events.csv").open(newline="", encoding="utf-8") as stream:
                events = {}
                for row in csv.DictReader(stream):
                    key = row["event"], row["side"]
                    if key in events:
                        raise RegressionError(f"duplicate HEED event segment: {key}")
                    events[key] = row
            event_ids = sorted({key[0] for key in events}, key=int)
            keys = [k for k in fields["heed_events.csv"] if k not in ("event", "side")]
            paired = []
            for event in event_ids:
                if (event, "A") not in events or (event, "B") not in events:
                    raise RegressionError(f"missing HEED A/B segment: {event}")
                row = {"event": event}
                row.update({f"{side.lower()}_{key}": events[event, side][key]
                            for side in ("A", "B") for key in keys})
                paired.append(row)
            if not paired:
                raise RegressionError("no HEED paired events")
            check_root_tree(file, "heed_paired", paired, list(paired[0]), atol, rtol)
    finally:
        file.Close()


def compare_run_parameters(before, after, atol, rtol):
    # A new immutable output directory has a different run ID by design.
    # Ignore only that top-level identifier, never the physical configuration.
    old = {k: v for k, v in before.items() if k != "run_id"}
    new = {k: v for k, v in after.items() if k != "run_id"}
    compare_subset(old, new, "run parameters", atol, rtol,
                   ignore=("basis_directory", "sources_sha256", "executables_sha256"))


def compare_runs(before, after, mode, atol, rtol, skip_root):
    print(f"[{mode}] {before} -> {after}")
    for run in (before, after):
        status = load_json(run / "run_status.json")
        if status.get("status") != "completed":
            raise RegressionError(f"{run}: run status is not completed")

    old_report = load_json(before / "case/fieldmap_validation.json")
    new_report = load_json(after / "case/fieldmap_validation.json")
    for key in ("geometry", "settings", "basis_weights_V", "electrode_potentials_V",
                "checks", "input_sha256", "output_sha256", "status"):
        compare_subset(old_report[key], new_report[key], f"field report/{key}", atol, rtol,
                       ignore=("basis_range_overshoot_note",))
    for run, report in ((before, old_report), (after, new_report)):
        if sha256(run / "case/PRNSOL.lis") != report["output_sha256"]:
            raise RegressionError(f"{run}: PRNSOL.lis differs from its recorded SHA-256")

    # Physical settings/seed/event count must be identical. Code and executable
    # hashes are deliberately not compared: those are expected to change.
    before_params = load_json(before / "run_parameters.json")
    after_params = load_json(after / "run_parameters.json")
    compare_run_parameters(before_params, after_params, atol, rtol)
    old_env = load_json(before / "environment.json")
    new_env = load_json(after / "environment.json")
    for key in ("selected_environment", "selected_garfield"):
        compare_subset(old_env[key], new_env[key], f"environment/{key}", atol, rtol)

    csv_files = SINGLE_FILES if mode == "single" else HEED_FILES
    fields = {}
    for name in (FIELD_FILE, *csv_files):
        count, fields[name] = compare_csv(before / "csv" / name, after / "csv" / name, atol, rtol)
        print(f"  PASS {name}: {count} rows, {len(fields[name])} legacy columns")

    summary_name = "summary.json" if mode == "single" else "heed_summary.json"
    compare_subset(load_json(before / summary_name), load_json(after / summary_name),
                   summary_name, atol, rtol, ignore=("root_file", "note"))
    if skip_root:
        print("  UNVERIFIED ROOT: explicitly skipped; full regression NOT passed")
    else:
        for run in (before, after):
            verify_root(run, mode, fields, atol, rtol)
        print("  PASS ROOT: all legacy numeric branches agree with corresponding CSV in both runs")


class SelfTest(unittest.TestCase):
    def test_csv_positive_and_failure_cases(self):
        with tempfile.TemporaryDirectory() as directory:
            old = Path(directory) / "old.csv"
            new = Path(directory) / "new.csv"
            old.write_text("event,side,t_first_ns,n_collected\n0,A,nan,0\n1,A,1.25,2\n")
            valid = "event,side,t_first_ns,n_collected,new\n0,A,NaN,0,x\n1,A,1.250,2,y\n"
            new.write_text(valid)
            self.assertEqual(compare_csv(old, new)[0], 2)
            for broken in (
                valid.replace("1.250", "1.251"),
                valid.replace("1,A,1.250,2,y", "1,A,1.250,3,y"),
                valid.replace("n_collected", "missing"),
                valid.replace("1,A,1.250,2,y\n", ""),
            ):
                new.write_text(broken)
                with self.assertRaises(RegressionError):
                    compare_csv(old, new)
            with self.assertRaises(FileNotFoundError):
                compare_csv(old, Path(directory) / "absent.csv")

    def test_distinct_run_ids_preserve_physical_regression(self):
        old = {"run_id": "before", "seed": 9, "field_settings": {"HV_V": 760}}
        new = {"run_id": "after", "seed": 9, "field_settings": {"HV_V": 760}}
        compare_run_parameters(old, new, 0., 0.)
        new["field_settings"]["HV_V"] = 761
        with self.assertRaises(RegressionError):
            compare_run_parameters(old, new, 0., 0.)

    def test_json_missing_or_mismatch(self):
        compare_subset({"a": [1, None]}, {"a": [1, None], "extra": 2}, "test")
        with self.assertRaises(RegressionError):
            compare_subset({"a": 0}, {}, "test")
        with self.assertRaises(RegressionError):
            compare_subset({"a": 0}, {"a": 1}, "test", atol=100)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for mode in ("single", "heed"):
        for when in ("before", "after"):
            parser.add_argument(f"--{mode}-{when}", type=Path)
    parser.add_argument("--atol", type=float, default=0.0)
    parser.add_argument("--rtol", type=float, default=0.0)
    parser.add_argument("--skip-root", action="store_true", help="CSV/JSON only; not full regression")
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    if args.self_test:
        suite = unittest.defaultTestLoader.loadTestsFromTestCase(SelfTest)
        if not unittest.TextTestRunner(verbosity=2).run(suite).wasSuccessful():
            return 1
        return 0
    pairs = [(mode, getattr(args, f"{mode}_before"), getattr(args, f"{mode}_after"))
             for mode in ("single", "heed")]
    if (any(bool(before) != bool(after) for _, before, after in pairs)
            or not any(before for _, before, _ in pairs)):
        parser.error("provide at least one matching --MODE-before and --MODE-after pair")
    if not all(math.isfinite(x) and x >= 0 for x in (args.atol, args.rtol)):
        parser.error("tolerances must be finite and nonnegative")
    print(f"Numeric tolerances: atol={args.atol}, rtol={args.rtol}; counts/IDs exact")
    try:
        for mode, before, after in pairs:
            if before:
                compare_runs(resolve_existing(before), resolve_existing(after), mode, args.atol, args.rtol, args.skip_root)
    except (RegressionError, OSError, ValueError, KeyError, ImportError) as exc:
        print(f"FAIL regression: {exc}", file=sys.stderr)
        return 1
    if args.skip_root:
        print("PARTIAL: CSV/JSON regression passed; ROOT not tested")
    else:
        print("VERIFIED: fixed-seed regression passed for the supplied run pair(s)")
    return 0


if __name__ == "__main__":
    sys.exit(main())
