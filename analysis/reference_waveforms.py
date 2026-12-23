"""Paired Reference electron-Ramo waveforms. Never substitute collected endpoints.

The empirical distribution is conditional on the stored particle and detector.
A draw is one entire AB event. New clock phases are not new particle histories.
"""
import argparse
import csv
import json
from pathlib import Path

import numpy as np

from electronics_response import CRRC, Sampling, shape_charge

ELECTRON = "IDEAL_ANODE_ELECTRON_SIGNAL"


def build_library(runs, weighting, output):
    """Validate native runs and retain I(t) so tau and sampling can be changed."""
    from iteration3_signal import raw_events
    from phase2_common import read_json, rows, sha
    weights = {name: sha(weighting / name) for name in
               ("weighting_validation.json", "weighting_runtime.json")}
    if (read_json(weighting / "weighting_validation.json")["status"] != "node_validation_passed"
            or read_json(weighting / "weighting_runtime.json")["status"] != "passed"):
        raise ValueError("Missing successful weighting validation")
    events, receipts = {}, []
    identity = None
    for path in runs:
        p = read_json(path / "run_parameters.json")
        proof = read_json(path / "signal_provenance.json")
        status = read_json(path / "run_status.json")
        if (status["status"] != "completed" or status["events"] != p["events"]
                or status["active_sides"] != "AB"
                or read_json(path / "csv/field_runtime_validation.json")["status"] != "passed"
                or proof["mesh_profile"] != "reference" or p["active_sides"] != "AB"
                or proof["weighting_receipts"] != weights):
            raise ValueError(f"Require complete AB reference signals with validated weights: {path}")
        cfg, t, traces = raw_events(path)
        if cfg["ions_enabled"] or cfg["dt_ns"] <= 0 or cfg["sensor_events_per_particle"] != 1:
            raise ValueError("Use single-event electron-only Ramo currents")
        key = {k: p[k] for k in ("incident_particle", "field_settings", "gas", "primary_input_sha256",
                                "gas_table_sha256", "seed")}
        key["grid"] = {k: cfg[k] for k in ("start_center_ns", "bins", "dt_ns")}
        if identity is not None and identity != key:
            raise ValueError("Mixed source, operating conditions or time grids")
        identity = key
        expected = set(range(p["start_event"], p["start_event"] + p["events"]))
        if not expected or set(traces) != expected or expected.intersection(events):
            raise ValueError("Missing or duplicate particle histories")
        counts = list(rows(path / "csv/muon_events.csv"))
        by_side = {(int(r["event"]), r["side"]): r for r in counts}
        if len(counts) != 2 * len(expected) or len(by_side) != len(counts):
            raise ValueError("Need exactly two side records per particle")
        for event, pair in traces.items():
            sides = [by_side[event, s] for s in "AB"]
            n = [int(r["n_collected"]) for r in sides]
            if any(int(r["active"]) != 1 or int(r["n_inside"]) != int(r["n_transported"])
                   for r in sides):
                raise ValueError("Incomplete electron transport")
            if any(int(pair[s]["counts"].sum()) != n[i] for i, s in enumerate("AB")):
                raise ValueError("Collected counts disagree with avalanche results")
            events[event] = (np.stack([pair[s]["e"] for s in "AB"]),
                             [int(r["n_primary"]) for r in sides], n)
        receipts.append(dict(run=path.name, events=sorted(expected), executable=p["executable_sha256"],
                             engine=cfg.get("electron_engine", "legacy_unspecified"),
                             hashes={f: sha(path / f) for f in ("run_parameters.json", "signal_settings.json",
                                     "csv/raw_signal.csv", "csv/signal_checks.csv", "csv/muon_events.csv")}))
    if not events:
        raise ValueError("Empty library")
    meta = dict(version=1, model=ELECTRON, conditions=identity, weights=weights, sources=receipts,
                sides=["A", "B"], current_unit="fC/ns", time_unit="ns",
                method="empirical paired events with replacement, pilot only")
    ids = sorted(events)
    currents, primary, collected = [np.stack(x) for x in zip(*(events[i] for i in ids))]
    with output.open("xb") as f:
        np.savez_compressed(f, metadata=json.dumps(meta, allow_nan=False), event=ids, time_ns=t,
                            current=currents, n_primary=primary, n_collected=collected)


class ReferenceLibrary:
    def __init__(self, path):
        with np.load(path, allow_pickle=False) as file:
            self.meta = json.loads(str(file["metadata"]))
            self.events = file["event"]
            self.time = file["time_ns"]
            self.current = file["current"]
            self.primary = file["n_primary"]
            self.collected = file["n_collected"]
        grid = self.meta["conditions"]["grid"]
        self.dt = grid["dt_ns"]
        n = len(self.events)
        if (self.meta["model"] != ELECTRON or self.meta["version"] != 1 or not n
                or self.meta["sides"] != ["A", "B"] or self.meta["current_unit"] != "fC/ns"
                or self.meta["time_unit"] != "ns" or self.dt <= 0 or len(set(self.events)) != n
                or self.current.shape != (n, 2, grid["bins"]) or not np.isfinite(self.current).all()
                or not np.array_equal(self.time, grid["start_center_ns"] + self.dt*np.arange(grid["bins"]))
                or any(a.shape != (n, 2) or np.any(a < 0) for a in (self.primary, self.collected))):
            raise ValueError("Invalid waveform library")

    def draw(self, particle, momentum_MeV_c, theta_deg, phi_deg, size, seed, tau_ns=50., phase_ns=None):
        """Return (source event IDs, sample times [ns], A/B/AB amplitudes [norm])."""
        beam = self.meta["conditions"]["incident_particle"]
        if (particle, momentum_MeV_c, theta_deg, phi_deg) != (
                beam["particle"], beam["momentum_eV_c"]/1e6, beam["theta_deg"], beam["phi_deg"]):
            raise ValueError("No validated interpolation between beam points")
        if size < 1:
            raise ValueError("Positive draw count required")
        rng = np.random.default_rng(seed)
        index = rng.integers(len(self.events), size=size)
        sampling = Sampling()
        phases = rng.uniform(0, sampling.period_ns, size) if phase_ns is None else np.full(size, phase_ns)
        times = np.stack([sampling.times(p) for p in phases])
        if times.min() < self.time[0] or times.max() > self.time[-1]:
            raise ValueError("Sample outside waveform")
        kernel = CRRC(tau_ns)(self.time-self.time[0])
        amplitudes = np.empty((size, 3, sampling.points))
        # Integrate I dt once. The common clock is shared by both sides.
        order = np.argsort(index)
        for selected in np.split(order, np.flatnonzero(np.diff(index[order]))+1):
            i = index[selected[0]]
            for side in range(2):
                wave = shape_charge(self.current[i, side]*self.dt, kernel)
                amplitudes[selected, side] = np.interp(times[selected], self.time, wave)
        amplitudes[:, 2] = amplitudes[:, 0] + amplitudes[:, 1]
        return self.events[index], times, amplitudes


def export_draws(path, output, args):
    from phase2_common import sha, write_json, save_root
    bank = ReferenceLibrary(path)
    ids, times, waves = bank.draw(args.particle, args.momentum, args.theta, args.phi,
                                  args.draws, args.seed, args.tau, args.phase)
    output.mkdir(parents=True, exist_ok=False)
    data = output / "samples.csv"
    with data.open("x", newline="") as f:
        writer = csv.writer(f)
        writer.writerow(["draw", "source_event", "sample", "t_ns", "A_norm", "B_norm", "AB_norm"])
        for j, event in enumerate(ids):
            writer.writerows((j, event, k, t, *waves[j, :, k]) for k, t in enumerate(times[j]))
    meta = dict(bank.meta, library_sha256=sha(path), source_count=len(bank.events),
                distinct_events_drawn=len(set(ids)), draws=args.draws, seed=args.seed, tau_ns=args.tau,
                phase_ns=args.phase, random_uniform_phase=args.phase is None,
                sampling=vars(Sampling()), response="ideal CR-RC, 1 norm/fC, no noise")
    checks = save_root(output/"samples.root", [("Samples", data, {"draw","source_event","sample"}, set())],
                       {"Metadata": meta})
    write_json(output/"summary.json", dict(meta, readback=checks))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    cmd = parser.add_subparsers(dest="mode", required=True)
    build = cmd.add_parser("build")
    build.add_argument("--runs", type=Path, nargs="+", required=True)
    build.add_argument("--weighting", type=Path, required=True)
    build.add_argument("--output", type=Path, required=True)
    draw = cmd.add_parser("draw")
    draw.add_argument("library", type=Path)
    draw.add_argument("--output", type=Path, required=True)
    draw.add_argument("--particle", required=True)
    for name in ("momentum", "theta", "phi"):
        draw.add_argument("--"+name, type=float, required=True, help="MeV/c for momentum, degrees for angles")
    draw.add_argument("--tau", type=float, default=50., help="CR-RC shaping time in ns")
    draw.add_argument("--phase", type=float, help="ns in [0,25), omitted for random phase")
    draw.add_argument("--draws", type=int, required=True)
    draw.add_argument("--seed", type=int, required=True)
    args = parser.parse_args()
    if args.mode == "build":
        build_library(args.runs, args.weighting, args.output)
    else:
        export_draws(args.library, args.output, args)


if __name__ == "__main__":
    main()
