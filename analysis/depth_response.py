"""Discrete-depth electron response, Reference geometry only.

One independent draw per initial electron. The stored trace includes all
avalanche descendants, even if the initial electron itself was lost.
"""
from collections import defaultdict

import numpy as np

from electronics_response import CRRC, Sampling, shape_charge
from iteration3_signal import raw_events
from phase2_common import read_json, rows, sha


def accumulate(dest, current, shift_bins):
    """Transfer charge between equal-width bins by overlap, without wraparound."""
    if not np.isfinite(shift_bins):
        raise ValueError("Non-finite creation time")
    offset = int(np.floor(shift_bins))
    frac = shift_bins - offset
    occupied = np.flatnonzero(current)
    if not len(occupied):
        return
    lo, hi = occupied[0], occupied[-1]+1
    start, stop = lo+offset, hi+offset
    if start < 0 or stop + int(frac > 0) > len(dest):
        raise ValueError("Shift would discard induced charge")
    dest[start:stop] += (1-frac)*current[lo:hi]
    if frac:
        dest[start+1:stop+1] += frac*current[lo:hi]


class DepthResponse:
    def __init__(self, runs, weighting):
        weights = {k: sha(weighting/k) for k in ("weighting_validation.json","weighting_runtime.json")}
        if (read_json(weighting/"weighting_validation.json")["status"] != "node_validation_passed"
                or read_json(weighting/"weighting_runtime.json")["status"] != "passed"):
            raise ValueError("Unverified weighting field")
        self.conditions = None
        self.kernels = defaultdict(list)
        seen = set()
        for run in runs:
            meta = read_json(run/"run_parameters.json")
            proof = read_json(run/"signal_provenance.json")
            if (read_json(run/"run_status.json")["status"] != "completed"
                    or read_json(run/"csv/field_runtime_validation.json")["status"] != "passed"
                    or meta["active_sides"] != "AB" or proof["mesh_profile"] != "reference"
                    or proof["weighting_receipts"] != weights
                    or meta["start_mode"] not in ("depth","mid_drift","drift")):
                raise ValueError("Need completed AB-field Reference drift injections")
            geometry = meta["field_settings"]["geometry"]
            for side in "AB":
                cfg, time, events = raw_events(run/f"signal_{side}")
                key = {k: meta[k] for k in ("gas","field_settings","initial_electron_energy_eV",
                                            "initial_electron_direction")}
                key.update(weights=weights, grid=cfg)
                if cfg["ions_enabled"] or cfg["dt_ns"] <= 0 or (self.conditions and self.conditions != key):
                    raise ValueError("Mixed fields, gas, injection conditions or signal grids")
                self.conditions, self.time, self.dt = key, time, cfg["dt_ns"]
                # Local distance from the outer wire envelope. Reference H = d.
                outer = .1*(geometry["pcb_h_mm"]/2 + geometry[f"gap_{side.lower()}_mm"]
                            + geometry["wire_d_mm"])
                sign = 1 if side == "A" else -1
                records = list(rows(run/f"csv/validation_{side}.csv"))
                if len(records) != meta["events_per_side"] or len(records) != len(events):
                    raise ValueError("Missing single-electron records")
                for event, row in enumerate(records):
                    trace = events[event][side]
                    if (int(row["event"]) != event or row["side"] != side
                            or int(trace["audit"]["seeds"]) != 1
                            or int(row["n_collected"]) != trace["counts"].sum()):
                        raise ValueError("Inconsistent injection identity or collection count")
                    depth = round(sign*float(row["z0_cm"])-outer, 12)
                    identity = (side, depth, int(row["seed"]), event)
                    if identity in seen:
                        raise ValueError("Duplicate injection")
                    seen.add(identity)
                    self.kernels[side,depth].append((run.name, row, trace["e"]))
        if not self.kernels:
            raise ValueError("Empty depth response")

    def synthesize(self, electrons, seed, tau_ns=50., phase_ns=0.):
        """One paired event from (side, mesh_distance_cm, creation_time_ns) tuples.

        No extrapolation. At present the lateral injection phase is marginalized.
        The caller supplies only drift electrons for a single incident particle.
        """
        rng = np.random.default_rng(seed)
        current = np.zeros((2,len(self.time)))
        selected = []
        for side, depth, creation in electrons:
            options = self.kernels.get((side,round(depth,12)))
            if not options:
                raise ValueError(f"Uncovered drift depth {depth} cm on {side}")
            run, row, pulse = options[rng.integers(len(options))]
            shift = (creation-float(row["creation_time_ns"]))/self.dt
            accumulate(current[("A","B").index(side)], pulse, shift)
            selected.append((run, side, int(row["event"]), int(row["n_collected"])))
        times = Sampling().times(phase_ns)
        if times[0] < self.time[0] or times[-1] > self.time[-1]:
            raise ValueError("Insufficient signal window")
        kernel = CRRC(tau_ns)(self.time-self.time[0])
        wave = shape_charge(current.sum(axis=0)*self.dt, kernel)
        return dict(selected=selected, current_fC_per_ns=current, wave_AB_norm=wave,
                    t_ns=times, samples_AB_norm=np.interp(times,self.time,wave))
