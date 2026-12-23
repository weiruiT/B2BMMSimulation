#!/usr/bin/env python3
"""Level 1: paired HEED draws, uniform drift, empirical gain, ideal CR-RC."""
import argparse
import csv
import math
from pathlib import Path
import sys
import time
from typing import NamedTuple

import numpy as np

from electronics_response import CRRC, ELECTRON_FC, Sampling, TimeGrid, cfd
from level1_inputs import BEAMS, load_reference, load_tracks
from phase2_common import save_root, sha, stats, wilson, write_json

class Draw(NamedTuple):
    event: int
    source_event: int
    side: str
    cluster: int
    electron: int
    x_cm: float
    y_cm: float
    z_cm: float
    creation_ns: float
    depth_cm: float
    drift_ns: float
    proxy_ns: float
    gain_run: str
    gain_event: int
    n_collected: int


EVENT = ("event source_event side phase_ns n_clusters n_primary n_inside n_positive n_collected "
         "charge_fC first_ns equal_ns positive_ns centroid_ns loss_shift_ns gain_shift_ns "
         "peak_norm cfd20_ns cfd_status").split()
SAMPLE = "event source_event sample t_ns A_norm B_norm AB_norm".split()
INTS = set("event source_event cluster electron gain_event n_collected n_clusters n_primary "
           "n_inside n_positive sample".split())
STRINGS = {"side", "gain_run", "cfd_status"}


def schedule(seed, count, population, fixed_source=None, fixed_phase=None):
    """Independent RNG streams keep the gains identical in a clock-phase scan."""
    if not 0 <= seed < 2**64 or count < 1 or population < 1:
        raise ValueError("Use a non-negative uint64 seed and positive counts")
    if fixed_source is not None and not 0 <= fixed_source < population:
        raise ValueError("HEED event outside the selected library")
    if fixed_phase is not None:
        Sampling().times(fixed_phase)
    source_rng, phase_rng, a, b = map(np.random.default_rng, np.random.SeedSequence(seed).spawn(4))
    ids = (source_rng.integers(population, size=count) if fixed_source is None
           else np.full(count, fixed_source))
    phases = (phase_rng.uniform(0, Sampling().period_ns, count) if fixed_phase is None
              else np.full(count, fixed_phase))
    return ids, phases, {"A": a, "B": b}


def draw_side(event, source, side, electrons, speed, bank, rng):
    # Each stored electron is a final HEED conduction electron. The arrival
    # at the outer mesh envelope is the proxy impulse, with zero extra delay.
    draws = []
    for e, index in zip(electrons, rng.integers(len(bank), size=len(electrons))):
        drift = e[-1] / speed
        draws.append(Draw(event, source, side, *e, drift, e[-2] + drift, *bank[index]))
    return draws


def pulse(times, arrivals, gains, kernel):
    """Analytic evaluation at exact times. A charge impulse has units fC.
    No dt factor and no rounding of the individual arrivals to grid centres.
    """
    waveform = np.zeros(len(times))
    for start in range(0, len(gains), 128):
        block = slice(start, start + 128)
        waveform += (gains[block] * ELECTRON_FC) @ kernel(times[None, :] - arrivals[block, None])
    return waveform


def observables(draws, times, wave):
    # Compare the same track with equal weights before/after zero draws.
    # Both shifts are defined only when at least one seed gives a signal.
    arrival = np.array([r.proxy_ns for r in draws], dtype=float)
    gains = np.array([r.n_collected for r in draws], dtype=np.int64)
    kept = arrival[gains > 0]
    total = int(gains.sum())
    equal = float(arrival.mean()) if len(draws) else math.nan
    positive = float(kept.mean()) if total else math.nan
    centroid = float(np.average(arrival, weights=gains)) if total else math.nan
    timing = cfd(times, wave)
    return (len(draws), len(kept), total, total * ELECTRON_FC,
            float(kept.min()) if total else math.nan, equal, positive, centroid,
            positive - equal, centroid - positive, float(wave.max()), timing.time_ns, timing.status)


def simulate(event, source, phase, counts, tracks, speed, bank, rng, kernel, grid, ion_model=None):
    sample_times = Sampling().times(phase)
    times = np.concatenate((grid, sample_times))
    draws, waves = {}, {}
    for s in "AB":
        draws[s] = draw_side(event, source, s, tracks[source, s], speed, bank[s], rng[s])
        arrivals = np.array([d.proxy_ns for d in draws[s]])
        gains = np.array([d.n_collected for d in draws[s]])
        if ion_model is None:
            waves[s] = pulse(times, arrivals, gains, kernel)
        else:
            ni, prompt = ion_model.charges(draws[s])
            waves[s] = (pulse(times, arrivals, prompt/ELECTRON_FC, kernel)
                        + pulse(times, arrivals, ni*ion_model.ion_scale/ELECTRON_FC, ion_model.response))
    draws["AB"] = draws["A"] + draws["B"]
    waves["AB"] = waves["A"] + waves["B"]
    records = []
    for s in ("A", "B", "AB"):
        clusters, primary = (sum(counts[source, k][i] for k in s) for i in (0, 1))
        obs = observables(draws[s], grid, waves[s][:len(grid)])
        records.append(dict(zip(EVENT, (event, source, s, phase, clusters, primary, *obs), strict=True)))
    samples = [(event, source, i, t, *(waves[s][len(grid)+i] for s in ("A","B","AB")))
               for i,t in enumerate(sample_times)]
    return draws["AB"], records, samples, waves


def summary(records):
    out = {}
    for side in ("A", "B", "AB"):
        subset = [r for r in records if r["side"] == side]
        out[side] = {k: stats(r[k] for r in subset) for k in EVENT[4:-1]}
        out[side]["nonzero_collection"] = wilson(sum(r["n_collected"] > 0 for r in subset), len(subset))
        # Paired variance identity for fluctuations, using the common valid set.
        valid = [r for r in subset if r["n_collected"]]
        if len(valid) > 1:
            x = np.array([[r[k] for k in ("equal_ns", "loss_shift_ns", "gain_shift_ns")]
                          for r in valid])
            cov = np.cov(x.T)
            if not np.isclose(cov.sum(), np.var(x.sum(axis=1), ddof=1)):
                raise ArithmeticError("centroid variance decomposition failed")
            out[side]["centroid_decomposition"] = dict(n=len(valid),
                columns=["equal_ns","loss_shift_ns","gain_shift_ns"], covariance_ns2=cov.tolist())
    return out


def run(args):
    started = time.monotonic()
    out = args.output
    if out.exists():
        raise FileExistsError(f"Choose a new output directory: {out}")
    kernel, grid = CRRC(args.tau_ns), TimeGrid().time_ns
    library = None
    if getattr(args,"library",None):
        from response_library import ResponseLibrary
        library = ResponseLibrary(args.library)
        point = library.point(args.particle,args.momentum_mev_c,args.theta_deg,args.phi_deg)
        info = dict(point["source"])
        info.update(library_path=str(library.path.resolve()),library_status=library.meta["status"],
                    library_manifest_sha256=sha(library.path/"manifest.json"))
        bank=library.bank
    else:
        info, bank, events, electrons = load_reference(args.beam)
    settings = info["primary_settings"]
    ids, phases, rng = schedule(args.seed, args.events, settings["events"],
                                args.source_event, args.phase_ns)
    if library is not None:
        counts, tracks = library.tracks(point,set(ids.tolist()))
    else:
        counts, tracks = load_tracks(events, electrons, settings, set(ids.tolist()))
    ion_model = None
    if library is not None:
        ion_model=library.ion_model(args.tau_ns)
    elif getattr(args,"ion_template",None):
        from level1_ion import IonTemplate
        ion_model = IonTemplate(args.ion_template,info,args.tau_ns)
    info.update(model="LEVEL1_COLLECTION_ONLY_PROXY", run_id=out.name,
                seed=args.seed, events=args.events, distinct_sources=len(set(ids)),
                source_event=args.source_event, fixed_phase_ns=args.phase_ns,
                rng="SeedSequence.spawn(4): HEED, clock, A, B / PCG64",
                tau_ns=args.tau_ns, sampling=vars(Sampling()), grid=vars(TimeGrid()),
                electron_fC=ELECTRON_FC, gain="per-side mid-drift n_collected incl zero",
                time_origin="HEED clock + depth / nominal speed; no extra delay",
                python=sys.version, numpy=np.__version__, argv=sys.argv,
                code_sha256={f:sha(Path(__file__).with_name(f)) for f in
                             ("level1.py","level1_inputs.py","electronics_response.py","phase2_common.py")})
    if ion_model is not None:
        info.update(model="LEVEL1_AR_ION_TEMPLATE_EXPLORATORY",ion_template=ion_model.provenance,
                    time_origin="HEED clock + depth / speed approximates first ion birth; electron prompt at same time",
                    charge_definition="Events.charge_fC is collected electron charge magnitude; template_charge.csv gives induced proxy components")
        info["code_sha256"]["level1_ion.py"]=sha(Path(__file__).with_name("level1_ion.py"))
    if library is not None:
        info["code_sha256"]["response_library.py"]=sha(Path(__file__).with_name("response_library.py"))
    out.mkdir(parents=True, exist_ok=False)
    write_json(out / "metadata.json", info)
    records = []
    component_rows = []
    with (out/"electrons.csv").open("x", newline="") as ef, (out/"samples.csv").open("x", newline="") as sf:
        ew, sw = csv.writer(ef), csv.writer(sf)
        ew.writerow(Draw._fields)
        sw.writerow(SAMPLE)
        for i, (source, phase) in enumerate(zip(ids.tolist(), phases.tolist())):
            draws, rec, samples, waves = simulate(i, source, phase, counts, tracks,
                info["speed_cm_per_ns"], bank, rng, kernel, grid, ion_model)
            ew.writerows(draws)
            sw.writerows(samples)
            records.extend(rec)
            if ion_model is not None:
                for s in ("A","B","AB"):
                    ni,prompt=ion_model.charges([d for d in draws if d.side in s])
                    q_i=float(ni.sum()*ion_model.ion_scale)
                    q_e=float(prompt.sum())
                    lo,hi=ion_model.meta["ion_count_range"]
                    outside=int(np.count_nonzero((ni>0)&((ni<lo)|(ni>hi))))
                    component_rows.append((i,source,s,int(ni.sum()),q_e,q_i,q_e+q_i,outside))
            if i == 0:
                with (out/"example.csv").open("x", newline="") as f:
                    writer = csv.writer(f)
                    writer.writerow(["t_ns","A_norm","B_norm","AB_norm"])
                    writer.writerows(zip(grid, waves["A"], waves["B"], waves["AB"]))
    with (out/"events.csv").open("x", newline="") as f:
        writer = csv.DictWriter(f, fieldnames=EVENT)
        writer.writeheader()
        writer.writerows(records)
    report = summary(records)
    write_json(out/"summary.json", report)
    tables = [(name, out/file, INTS, STRINGS) for name,file in
              (("Events","events.csv"), ("ElectronDraws","electrons.csv"),
               ("Samples","samples.csv"), ("ExampleWaveform","example.csv"))]
    if ion_model is not None:
        with (out/"template_charge.csv").open("x",newline="") as f:
            w=csv.writer(f)
            w.writerow("event source_event side ni prompt_fC ion_fC total_fC outside_training_seeds".split())
            w.writerows(component_rows)
        tables.append(("TemplateCharge",out/"template_charge.csv",INTS|{"ni","outside_training_seeds"},STRINGS))
    checks = save_root(out/"level1.root", tables, {"Metadata":info, "Summary":report})
    write_json(out/"readback.json", checks)
    elapsed = time.monotonic() - started
    write_json(out/"status.json", dict(status="completed", elapsed_s=elapsed))
    print(f"{out}: {len(ids)} draws, {info['distinct_sources']} HEED IDs, {elapsed:.2f} s")
    for side, result in report.items():
        print(side, "nonzero", result["nonzero_collection"]["numerator"], "/", len(ids),
              "mean |Q| [fC]", result["charge_fC"]["mean"],
              "centroid SD [ns]", result["centroid_ns"]["sample_std"])


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--output", type=Path, required=True)
    p.add_argument("--beam", choices=BEAMS, default="pi0", help="pi=350, mu=1000 MeV/c; suffix is theta in degrees")
    p.add_argument("--events", type=int, default=1000)
    p.add_argument("--seed", type=int, default=20261215)
    p.add_argument("--tau-ns", type=float, default=50.)
    p.add_argument("--phase-ns", type=float, help="Fixed common phase [0,25) ns; default uniform")
    p.add_argument("--source-event", type=int, help="Repeat one HEED track with fresh gain draws")
    p.add_argument("--ion-template",type=Path,help="Explicit exploratory Ar ion template JSON")
    run(p.parse_args())
