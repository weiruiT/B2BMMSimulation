#!/usr/bin/env python3
"""Compare actual Phase 0/2 legacy data with new fixed-seed verification runs."""
import csv
import json
from pathlib import Path
import sys

PROJECT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT))
from regression import assert_value


def cell(text):
    try: return int(text)
    except ValueError:
        try: return float(text)
        except ValueError: return text


def compare_table(before, after, event_limit=None):
    with before.open(newline="") as a, after.open(newline="") as b:
        ar, br = csv.DictReader(a), csv.DictReader(b)
        keys = ar.fieldnames
        assert keys and set(keys) <= set(br.fieldnames or []), (before, after)
        rows = [r for r in ar if event_limit is None or int(r["event"]) < event_limit]
        n = 0
        for n, r in enumerate(br, 1):
            assert n <= len(rows), (after, n)
            for k in keys:
                assert_value(cell(rows[n - 1][k]), cell(r[k]), f"{after}:{n}:{k}")
        assert n == len(rows), (before, after, n, len(rows))
    return {"before": str(before), "after": str(after), "rows": n, "legacy_columns": len(keys), "event_prefix": event_limit}


def main():
    output = Path(sys.argv[1])
    root = PROJECT / "results"
    old_single = root / "07_verification/phase0/phase0_before_20261203_1796289731_single"
    new_single = root / "03_single_electron/phase02_precheck_single_20261205"
    mu_dir = root / "04_primary_ionisation"
    old_primary = mu_dir / "phase2_primary_ab3_1796377612"
    pre = mu_dir / "phase02_precheck_primary_muon_20261205"
    post = mu_dir / "phase02_postcheck_primary_muon_20261205"
    old_response = root / "05_muon_response/smoke_8857/phase2_muon_smoke_B_8857"
    new_response = root / "05_muon_response/phase02_postcheck_muon_B_8857_20261205"
    tables = []
    for side in "AB":
        for suffix in ("", ".endpoints.csv"):
            name = f"validation_{side}.csv{suffix}"
            tables.append(compare_table(old_single/"csv"/name, new_single/"csv"/name, 2))
    for name in ("primary_events.csv", "primary_clusters.csv", "primary_electrons.csv"):
        tables.append(compare_table(old_primary/"csv"/name, pre/"csv"/name, 128))
        tables.append(compare_table(pre/"csv"/name, post/"csv"/name))
    for name in ("electron_transport.csv", "collected_arrivals.csv", "muon_events.csv", "muon_paired.csv"):
        tables.append(compare_table(old_response/"csv"/name, new_response/"csv"/name))
    with output.open("x") as f:
        json.dump({"status":"VERIFIED", "comparison":"All legacy CSV fields exactly (numeric zero tolerance); new fields intentionally excluded.", "tables":tables},f,indent=2)
    for t in tables: print("PASS", Path(t["after"]).name, t["rows"], "rows", t["legacy_columns"], "legacy fields")


if __name__ == "__main__": main()
