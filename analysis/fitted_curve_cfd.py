#!/usr/bin/env python3
"""Apply rising-edge CFD to fixed-tau CR-RC fits from saved Iteration 1 rows."""

import argparse
from collections import defaultdict
import csv
import math
from pathlib import Path

from campaign_statistics import detailed_stats
from electronics_response import CRRC, CRRC_MODEL
from phase2_common import read_json, rows, sha, wilson, write_json


def rising_fraction_delay(fraction):
    """Solve x*exp(1-x) = fraction on the rising branch 0 < x < 1."""
    if not 0 < fraction < 1:
        raise ValueError("CFD fraction must be strictly between zero and one")
    response = CRRC(1.0)
    lower, upper = 0.0, 1.0
    for _ in range(54):
        middle = (lower + upper) / 2
        if response(middle) < fraction:
            lower = middle
        else:
            upper = middle
    return (lower + upper) / 2


def analyze(input_dir, output_dir, fractions):
    metadata = read_json(input_dir / "metadata.json")
    if metadata["electronics_model"] != CRRC_MODEL:
        raise ValueError("Expected fixed-tau CR-RC template fits")
    timing_path = input_dir / "timing.csv"
    polarity = metadata["polarity"]
    delays = {fraction: rising_fraction_delay(fraction) for fraction in fractions}
    columns = ("event", "scope", "tau_ns", "phase_index", "phase_ns", "common_complete",
               "n_collected", "fit_status", "fit_t0_ns", "fit_amplitude_norm", "fit_pedestal_norm", "cfd_ns")
    timing = []
    groups = defaultdict(list)
    identities = set()
    for source in rows(timing_path):
        row = {key: source[key] for key in columns}
        key = row["event"], row["scope"], row["tau_ns"], row["phase_index"]
        if key in identities:
            raise ValueError(f"Duplicate source record {key}")
        identities.add(key)
        tau = float(row["tau_ns"])
        fit_t0 = float(row["fit_t0_ns"])
        peak = float(row["fit_amplitude_norm"])
        pedestal = float(row["fit_pedestal_norm"])
        valid = row["fit_status"] == "ok"
        if valid and (not all(map(math.isfinite, (fit_t0, peak, pedestal))) or peak <= 0):
            raise ValueError(f"Invalid successful fit parameters {key}")
        response = CRRC(tau)
        for fraction, delay in delays.items():
            shift = tau * delay
            crossing_ns = fit_t0 + shift if valid else math.nan
            threshold = pedestal + polarity * fraction * peak if valid else math.nan
            if valid and not math.isclose(float(response(crossing_ns - fit_t0)), fraction, abs_tol=1e-12):
                raise ValueError(f"Fitted pulse does not reach the requested height {key}/{fraction}")
            record = dict(row, fraction=fraction, fit_cfd_ns=crossing_ns, fit_cfd_threshold_norm=threshold)
            timing.append(record)
            groups[row["scope"], tau, int(row["phase_index"]), fraction].append(record)

    if not timing:
        raise ValueError("No rows found")
    reps, seed = metadata["bootstrap_reps"], metadata["bootstrap_seed"]
    summary = []
    for (scope, tau, phase, fraction), records in sorted(groups.items()):
        common = [r for r in records if r["common_complete"] == "1"]
        valid = [r for r in common if math.isfinite(r["fit_cfd_ns"])]
        paired = [r for r in valid if math.isfinite(float(r["cfd_ns"]))]
        summary.append({
            "scope": scope, "tau_ns": tau, "phase_index": phase, "fraction": fraction,
            "constant_delay_from_fit_t0_ns": tau * delays[fraction],
            "native_efficiency": wilson(sum(math.isfinite(r["fit_cfd_ns"]) for r in records), len(records)),
            "common_efficiency": wilson(len(valid), len(common)),
            "common_event_ids": [int(r["event"]) for r in valid],
            "native_fit_cfd_ns": detailed_stats((r["fit_cfd_ns"] for r in records), reps, seed),
            "common_fit_cfd_ns": detailed_stats((r["fit_cfd_ns"] for r in valid), reps, seed),
            "paired_direct_waveform_cfd_ns": detailed_stats((r["cfd_ns"] for r in paired), reps, seed),
            "paired_fit_cfd_minus_direct_ns": detailed_stats(
                (r["fit_cfd_ns"] - float(r["cfd_ns"]) for r in paired), reps, seed),
        })
    output_dir.mkdir(parents=True, exist_ok=False)
    with (output_dir / "fitted_curve_times.csv").open("x", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=timing[0])
        writer.writeheader()
        writer.writerows(timing)
    write_json(output_dir / "fitted_curve_summary.json", {
        "source_timing_csv": str(timing_path.resolve()), "source_sha256": sha(timing_path),
        "model": metadata["electronics_model"], "collection_model": metadata["collection_model"],
        "sampling": metadata["sampling"], "phase_mode": metadata["phase_mode"],
        "direct_waveform_cfd_fraction": metadata["cfd_fraction"], "bootstrap_reps": reps,
        "threshold_definition": "fitted pedestal + polarity * fraction * fitted peak amplitude",
        "time_rows": len(timing), "groups": summary,
    })
    print(f"Saved {len(timing)} fitted-curve crossing rows to {output_dir}")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--input", type=Path, required=True, help="Completed Iteration 1 output directory")
    parser.add_argument("--output", type=Path, required=True, help="New output directory")
    parser.add_argument("--fractions", nargs="+", type=float, default=(0.2, 0.3))
    args = parser.parse_args()
    analyze(args.input, args.output, args.fractions)
