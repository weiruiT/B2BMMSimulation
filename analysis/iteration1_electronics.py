#!/usr/bin/env python3
"""Analyze ideal electronics from accepted Phase 2 ROOT collection endpoints."""

import argparse
from array import array
from collections import Counter
import csv
from dataclasses import asdict
from functools import lru_cache
import hashlib
from itertools import combinations
import json
import math
from pathlib import Path
import sys

import numpy as np

from campaign_statistics import detailed_stats, paired_association
from electronics_campaign_input import SCOPES, campaign_runs, load_charge_events
from electronics_response import COLLECTION_MODEL, CRRC_MODEL, ELECTRON_FC
from electronics_response import CRRC, Sampling, TabulatedResponse, TemplateFit, TimeGrid
from electronics_response import cfd, joint_waveform, phase_schedule, proxy_charge, shape_charge
from phase2_common import sha, wilson, write_json


BASE_TIMES = ("first_anode_ns", "charge_centroid_ns", "cfd_ns", "fit_t0_ns")
PAIR_TIMES = ("first_anode_min_ns", "first_anode_avg_ns", "mean_anode_min_ns", "mean_anode_avg_ns")
INTEGERS = {"event", "phase_index", "common_complete", "n_primary", "n_collected",
            "cfd_valid", "fit_valid", "all_times_valid", "common_valid_all_scopes", "common_valid_scan"}
STRINGS = {"scope", "source_run", "cfd_status", "fit_status"}
VECTOR_COLUMNS = ("charge_fC", "response_norm", "sample_time_ns", "sample_norm")


def finite(row, fields):
    return all(math.isfinite(row[key]) for key in fields)


def summarize_timing(rows, reps, seed):
    """Finite samples, matched subsets, and failures on the complete denominator."""
    scope = rows[0]["scope"]
    fields = BASE_TIMES + (PAIR_TIMES if scope == "AB_joint" else ())
    common = [r for r in rows if r["common_complete"]]
    matched = [r for r in common if r["all_times_valid"]]
    all_scopes = [r for r in common if r["common_valid_all_scopes"]]
    full_scan = [r for r in common if r["common_valid_scan"]]

    def timing(subset):
        return {key: {**detailed_stats((r[key] for r in subset), reps, seed),
                      "event_ids": [r["event"] for r in subset if math.isfinite(r[key])]} for key in fields}

    def efficiency(subset):
        cuts = {
            "collection": lambda r: r["n_collected"] > 0,
            "cfd": lambda r: r["cfd_valid"], "template_fit": lambda r: r["fit_valid"],
        }
        return {name: wilson(sum(cut(r) for r in subset), len(subset)) for name, cut in cuts.items()}

    correlations = {}
    for a, b in combinations(fields, 2):
        if not (a in ("cfd_ns", "fit_t0_ns") or b in ("cfd_ns", "fit_t0_ns")):
            continue
        pairs = [r for r in common if finite(r, (a, b))]
        correlations[f"{a}__{b}"] = {
            **paired_association([r[a] for r in pairs], [r[b] for r in pairs], reps, seed),
            "event_ids": [r["event"] for r in pairs],
            "b_minus_a_ns": detailed_stats((r[b] - r[a] for r in pairs), reps, seed),
        }
    return {
        "scope_complete_events": len(rows), "common_complete_events": len(common),
        "scope_efficiency": efficiency(rows), "common_efficiency": efficiency(common),
        "failure_status_on_common": {key: dict(Counter(r[key] for r in common))
                                     for key in ("cfd_status", "fit_status")},
        "scope_native": timing(rows), "common_native": timing(common),
        "common_all_times_valid_in_scope": timing(matched),
        "common_all_times_valid_all_scopes": timing(all_scopes),
        "common_all_times_valid_all_scopes_and_tau": timing(full_scan),
        "correlations_on_common_pairwise_valid": correlations,
    }


def branch_buffers(ROOT, tree, keys):
    buffers = {}
    for key in keys:
        if key in STRINGS:
            value = ROOT.std.string()
            tree.Branch(key, value)
        elif key in INTEGERS:
            value = array("q", [0])
            tree.Branch(key, value, key + "/L")
        elif key in VECTOR_COLUMNS:
            value = ROOT.std.vector("double")()
            tree.Branch(key, value)
        else:
            value = array("d", [0.0])
            tree.Branch(key, value, key + "/D")
        buffers[key] = value
    return buffers


def fill(ROOT, tree, buffers, record):
    for key, buf in buffers.items():
        value = record[key]
        if key in STRINGS:
            buf.assign(value)
        elif key in VECTOR_COLUMNS:
            buf.swap(ROOT.std.vector("double")(value))
        else:
            buf[0] = value
    if tree.Fill() <= 0:
        raise RuntimeError(f"Fill failed for {tree.GetName()}")


def hash_waveform(digest, record):
    digest.update(f"{record['event']}:{record['scope']}:{record['tau_ns'].hex()}:{record['phase_index']}\n".encode())
    for key in VECTOR_COLUMNS:
        values = np.asarray(record[key], dtype="<f8")
        digest.update(len(values).to_bytes(8, "little"))
        digest.update(values.tobytes())


def root_readback(ROOT, path, metadata, records, wave_keys, expected_digest):
    f = ROOT.TFile.Open(str(path), "READ")
    if not f or f.IsZombie() or f.TestBit(ROOT.TFile.kRecovered):
        raise RuntimeError("Electronics ROOT file could not be reopened")
    try:
        if json.loads(str(f.Get("Metadata").GetString())) != metadata:
            raise RuntimeError("Electronics ROOT metadata changed on readback")
        timing, wave = (f.Get(name) for name in ("TimingReconstruction", "ElectronicsWaveforms"))
        if timing.GetEntries() != len(records) or wave.GetEntries() != len(records):
            raise RuntimeError("Electronics ROOT row counts differ")
        digest = hashlib.sha256()
        for i, expected in enumerate(records):
            if timing.GetEntry(i) <= 0 or wave.GetEntry(i) <= 0:
                raise RuntimeError(f"Electronics ROOT row {i} is unreadable")
            for key, value in expected.items():
                actual = getattr(timing, key)
                if key in STRINGS:
                    actual = str(actual)
                if actual != value and not (key not in STRINGS and math.isnan(actual) and math.isnan(value)):
                    raise RuntimeError(f"TimingReconstruction readback mismatch row {i}/{key}")
            # Read and hash in this entry's lifetime, before the TTree reuses its buffers.
            record = {key: getattr(wave, key) for key in wave_keys}
            record["scope"] = str(record["scope"])
            for key in set(wave_keys) - set(VECTOR_COLUMNS) - {"scope"}:
                if record[key] != expected[key]:
                    raise RuntimeError(f"ElectronicsWaveforms readback mismatch row {i}/{key}")
            hash_waveform(digest, record)
        if digest.hexdigest() != expected_digest:
            raise RuntimeError("Charge/waveform/sample arrays changed on ROOT readback")
    finally:
        f.Close()
    return {"timing_rows": len(records), "waveform_rows": len(records),
            "all_waveform_arrays_sha256": expected_digest, "metadata_verified": True}


def reconstruct(args, grid, sampling, responses, data, metadata, representative):
    import ROOT

    time = grid.time_ns
    kernel = {tau: response(time - time[0]) for tau, response in responses.items()}
    phase_args = (args.phase_mode, sampling.period_ns, args.phase_ns, args.phase_points, args.phase_seed)
    common = set(metadata["common_complete_event_ids"])
    records = []
    examples = {}
    digest = hashlib.sha256()
    wave_keys = ("event", "scope", "tau_ns", "phase_index", "phase_ns") + VECTOR_COLUMNS
    path = args.output / "electronics.root"
    f = ROOT.TFile.Open(str(path), "CREATE")
    if not f or f.IsZombie():
        raise RuntimeError(f"Cannot create ROOT file {path}")

    @lru_cache(maxsize=64)
    def template(tau, phase):
        return TemplateFit(sampling.times(phase), responses[tau], grid.start_ns)

    events = sorted(set.union(*(set(d) for d in data.values())))
    try:
        wave_tree = ROOT.TTree("ElectronicsWaveforms", "Signed charge per bin, shaped and sampled response")
        wave_buffers = branch_buffers(ROOT, wave_tree, wave_keys)
        for event in events:
            present = {scope: data[scope][event] for scope in SCOPES if event in data[scope]}
            charges = {scope: proxy_charge(record["counts"]) for scope, record in present.items()}
            for scope, charge in charges.items():
                if not math.isclose(charge.sum(), -ELECTRON_FC * present[scope]["n_collected"],
                                    rel_tol=1e-13, abs_tol=1e-15):
                    raise RuntimeError(f"Input charge is not conserved in {event}/{scope}")
            phases = phase_schedule(*phase_args, event)
            for tau in responses:
                waves = {scope: shape_charge(q, kernel[tau], args.polarity)
                         for scope, q in charges.items() if scope != "AB_joint"}
                if "AB_joint" in present:
                    joined_q, joined_v = joint_waveform(
                        charges["AB_A"], charges["AB_B"], waves["AB_A"], waves["AB_B"])
                    direct = shape_charge(charges["AB_joint"], kernel[tau], args.polarity)
                    if (not np.allclose(joined_q, charges["AB_joint"], rtol=1e-14, atol=1e-15)
                            or not np.allclose(joined_v, direct, rtol=1e-12, atol=1e-13)):
                        raise RuntimeError(f"AB superposition does not close in event {event}")
                    waves["AB_joint"] = joined_v
                continuous = {scope: cfd(time, wave, args.cfd_fraction, args.polarity)
                              for scope, wave in waves.items()}
                for phase_index, phase_value in enumerate(phases):
                    phase = float(phase_value)
                    ticks = sampling.times(phase)
                    group = []
                    for scope, source in present.items():
                        wave = waves[scope]
                        samples = np.interp(ticks, time, wave)
                        fit = template(tau, phase).fit(samples, args.polarity)
                        cf = continuous[scope]
                        timing = {
                            "event": event, "scope": scope, "tau_ns": tau, "phase_index": phase_index,
                            "phase_ns": phase, "common_complete": int(event in common),
                            "source_run": source["source_run"], "n_primary": source["n_primary"],
                            "n_collected": source["n_collected"], "total_charge_fC": float(charges[scope].sum()),
                            "first_anode_ns": source["first_anode_ns"],
                            "charge_centroid_ns": source["mean_anode_ns"],
                            **{key: source.get(key, math.nan) for key in PAIR_TIMES},
                            "cfd_ns": cf.time_ns, "cfd_status": cf.status, "cfd_valid": int(cf.status == "ok"),
                            "peak_time_ns": cf.peak_ns, "peak_amplitude_norm": cf.peak_norm,
                            "fit_t0_ns": fit.t0_ns, "fit_status": fit.status, "fit_valid": int(fit.status == "ok"),
                            "fit_amplitude_norm": fit.amplitude_norm, "fit_pedestal_norm": fit.pedestal_norm,
                            "fit_residual_rms_over_span": fit.residual_rms_over_span,
                        }
                        timing["all_times_valid"] = int(finite(timing, BASE_TIMES + (
                            PAIR_TIMES if scope == "AB_joint" else ())))
                        group.append(timing)
                        record = {key: timing[key] for key in wave_keys if key not in VECTOR_COLUMNS}
                        record.update(charge_fC=charges[scope], response_norm=wave,
                                      sample_time_ns=ticks, sample_norm=samples)
                        fill(ROOT, wave_tree, wave_buffers, record)
                        hash_waveform(digest, record)
                        if event == representative and tau == metadata["display_tau_ns"] and phase_index == 0:
                            examples[scope] = record
                    shared_valid = int(event in common and all(r["all_times_valid"] for r in group))
                    for timing in group:
                        timing["common_valid_all_scopes"] = shared_valid
                    records.extend(group)
        scan_valid = Counter((r["event"], r["phase_index"]) for r in records
                             if r["common_valid_all_scopes"])
        for record in records:
            key = record["event"], record["phase_index"]
            record["common_valid_scan"] = int(scan_valid[key] == len(SCOPES) * len(responses))
        wave_tree.Write()
        timing_tree = ROOT.TTree("TimingReconstruction", "Event-level intrinsic and ideal electronics timing")
        timing_buffers = branch_buffers(ROOT, timing_tree, records[0])
        for record in records:
            fill(ROOT, timing_tree, timing_buffers, record)
        timing_tree.Write()
        ROOT.TObjString(json.dumps(metadata, allow_nan=False)).Write("Metadata")
    finally:
        f.Close()
    checks = root_readback(ROOT, path, metadata, records, wave_keys, digest.hexdigest())
    with (args.output / "timing.csv").open("x", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=records[0])
        writer.writeheader()
        writer.writerows(records)
    return records, examples, checks


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--campaign", required=True, type=Path)
    parser.add_argument("--runs", type=Path, nargs="*", default=[], help="Additional complete compatible runs")
    parser.add_argument("--output", required=True, type=Path, help="New output directory")
    parser.add_argument("--start-event", type=int)
    parser.add_argument("--through-event", type=int)
    parser.add_argument("--event-id", type=int, help="Complete event for the two illustrative waveform plots")
    parser.add_argument("--window", type=float, nargs=2, default=(-50.0, 800.0), metavar=("START_NS", "STOP_NS"))
    parser.add_argument("--dt-ns", type=float, default=0.25)
    parser.add_argument("--tau-ns", type=float, nargs="+", default=(10.0, 25.0, 50.0, 100.0))
    parser.add_argument("--response", choices=("crrc", "tabulated"), default="crrc")
    parser.add_argument("--response-csv", type=Path, help="Table with named delay_ns,response columns")
    parser.add_argument("--polarity", type=int, choices=(-1, 1), default=1)
    parser.add_argument("--cfd-fraction", type=float, default=0.2)
    parser.add_argument("--period-ns", type=float, default=25.0)
    parser.add_argument("--sample-points", type=int, default=16)
    parser.add_argument("--trigger-ns", type=float, default=0.0)
    parser.add_argument("--trigger-delay-ns", type=float, default=-50.0)
    parser.add_argument("--phase-mode", choices=("fixed", "random", "scan"), default="fixed")
    parser.add_argument("--phase-ns", type=float, default=0.0)
    parser.add_argument("--phase-points", type=int, default=5)
    parser.add_argument("--phase-seed", type=int, default=20261210)
    parser.add_argument("--bootstrap-reps", type=int, default=400)
    args = parser.parse_args(argv)

    grid = TimeGrid(*args.window, args.dt_ns)
    sampling = Sampling(args.period_ns, args.sample_points, args.trigger_delay_ns, args.trigger_ns)
    if (not 0 < args.cfd_fraction < 1 or args.phase_seed < 0 or args.phase_points < 1
            or args.bootstrap_reps < 0 or args.response == "tabulated" and not args.response_csv
            or args.response == "crrc" and args.response_csv):
        parser.error("Invalid CFD, phase, bootstrap or response-table settings")
    if args.phase_mode == "random":
        phase_limits = [0.0, np.nextafter(sampling.period_ns, 0.0)]
    else:
        phase_limits = phase_schedule(args.phase_mode, sampling.period_ns, args.phase_ns,
                                      args.phase_points, args.phase_seed, 0)
    if sampling.times(min(phase_limits))[0] < grid.start_ns or sampling.times(max(phase_limits))[-1] > grid.stop_ns:
        parser.error("Sampling times exceed the waveform window")
    if args.response == "tabulated":
        table = np.genfromtxt(args.response_csv, delimiter=",", names=True)
        response = TabulatedResponse(table["delay_ns"], table["response"])
        # tau_ns stores the tabulated positive peak delay for consistent file keys.
        responses = {float(response.delay_ns[np.argmax(response.response)]): response}
        label = "TABULATED_PEAK_NORMALIZED"
    else:
        responses = {tau: CRRC(tau) for tau in sorted(set(args.tau_ns))}
        label = CRRC_MODEL
    if args.output.exists():
        raise FileExistsError(f"Output already exists: {args.output}")
    plan, frozen, work, metadata = campaign_runs(args.campaign, args.runs, args.start_event, args.through_event)
    common = metadata["common_complete_event_ids"]
    if args.event_id is not None and args.event_id not in common:
        parser.error("--event-id must have complete A, B and AB accepted inputs")
    args.output.mkdir(parents=True, exist_ok=False)
    data = load_charge_events(plan, frozen, work, metadata, grid)
    ranked = sorted(common, key=lambda i: data["AB_joint"][i]["n_collected"])
    representative = ranked[len(ranked) // 2] if args.event_id is None else args.event_id
    display_tau = min(responses, key=lambda tau: abs(tau - 50.0))
    sources = ("electronics_response.py", "electronics_campaign_input.py",
               "iteration1_electronics.py", "electronics_figures.py")
    metadata.update(
        run_id=args.output.name, collection_model=COLLECTION_MODEL, electronics_model=label,
        electron_charge_magnitude_fC=ELECTRON_FC, normalized_peak_gain_per_fC=1.0,
        units={"time": "ns", "charge": "fC", "current": "fC/ns", "response": "normalized units"},
        time_grid=asdict(grid), sampling=asdict(sampling), sample_configuration="ideal, noiseless",
        phase_mode=args.phase_mode, fixed_phase_ns=args.phase_ns, phase_points=args.phase_points,
        phase_seed=args.phase_seed, polarity=args.polarity, cfd_fraction=args.cfd_fraction,
        tau_values_ns=list(responses), display_tau_ns=display_tau, representative_event=representative,
        response_table=(str(args.response_csv.resolve()) if args.response_csv else None),
        response_table_sha256=(sha(args.response_csv) if args.response_csv else None),
        bootstrap_reps=args.bootstrap_reps, bootstrap_seed=20261210,
        source_sha256={name: sha(Path(__file__).with_name(name)) for name in sources},
        same_clock="HEED absolute event clock; trigger_ns identifies the ideal reference",
        input_bin_convention="grid centers, half-open bins with ties going right; I=Q/dt",
        fit_definition="single impulse template with free constant pedestal and positive oriented amplitude",
        pair_definition="AB side min/arithmetic mean require both sides; joint centroid weights by collection count",
    )
    write_json(args.output / "metadata.json", metadata)
    records, examples, checks = reconstruct(args, grid, sampling, responses, data, metadata, representative)
    print(f"ROOT readback verified {len(records)} waveform and timing rows", flush=True)
    subsets = {}
    for row in records:
        key = (row["tau_ns"], row["phase_index"], row["scope"])
        subsets.setdefault(key, []).append(row)
    summary = {}
    for (tau, phase, scope), subset in subsets.items():
        summary.setdefault(str(tau), {}).setdefault(str(phase), {})[scope] = summarize_timing(
            subset, args.bootstrap_reps, metadata["bootstrap_seed"])
    write_json(args.output / "timing_summary.json", summary)
    write_json(args.output / "root_readback.json", checks)
    from electronics_figures import make_figures

    make_figures(args.output / "figures", grid.time_ns, responses, metadata, records, examples, summary)
    print(f"Completed {len(common)} common complete events into {args.output}", flush=True)


if __name__ == "__main__":
    sys.exit(main())
