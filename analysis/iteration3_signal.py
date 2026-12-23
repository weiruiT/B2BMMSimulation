#!/usr/bin/env python3
"""Compare matched collection and induced-current events with Iteration 1 shaping."""

import argparse
from collections import defaultdict
import csv
import math
from pathlib import Path

import numpy as np

from campaign_statistics import detailed_stats
from electronics_response import COLLECTION_MODEL, CRRC, Sampling, TemplateFit, cfd, proxy_charge, shape_charge
from fitted_curve_cfd import rising_fraction_delay
from phase2_common import read_json, rows, save_root, sha, wilson, write_json


ELECTRON = "IDEAL_ANODE_ELECTRON_SIGNAL"
TOTAL = "IDEAL_ANODE_ELECTRON_ION_SIGNAL"
MODELS = (COLLECTION_MODEL, ELECTRON, TOTAL)
FIELDS = ("Q_fC", "peak_abs_current_fC_per_ns", "current_width10_90_ns",
          "shaped_peak_norm", "cfd_ns", "fit_t0_ns", "fit_t20_ns", "fit_t30_ns")
FIT_FRACTIONS = (rising_fraction_delay(.2), rising_fraction_delay(.3))


def raw_events(folder):
    cfg = read_json(folder/"signal_settings.json")
    dt = cfg["dt_ns"]
    time = cfg["start_center_ns"] + dt * np.arange(cfg["bins"])
    checks = {(int(r["event"]), r["electrode"]): r for r in rows(folder/"csv/signal_checks.csv")}
    groups = defaultdict(list)
    for r in rows(folder/"csv/raw_signal.csv"):
        groups[int(r["event"]), r["electrode"]].append(r)
    if set(checks) != set(groups):
        raise ValueError("Mismatch between raw signal and event checks")
    events = defaultdict(dict)
    for (event, label), group in groups.items():
        audit = checks[event, label]
        if len(group) != len(time) or any(int(r["bin"]) != i for i, r in enumerate(group)):
            raise ValueError(f"Invalid bins for {event}/{label}")
        times = np.array([float(r["t_ns"]) for r in group])
        if not np.allclose(times, time, atol=1e-10, rtol=0):
            raise ValueError(f"Invalid bin centres for {event}/{label}")
        trace = {"counts": np.array([int(r["n_collected_bin"]) for r in group]), "audit": audit}
        for name in ("e", "ion", "total"):
            trace[name] = np.array([float(r[f"I_{name}_fC_per_ns"]) for r in group])
        valid = cfg["ions_enabled"]
        if (np.any(trace["counts"] < 0) or trace["counts"].sum() != int(audit["n_collected"])
                or not np.all(np.isfinite(trace["e"]))
                or not math.isclose(trace["e"].sum()*dt, float(audit["Q_e_ramo_fC"]), rel_tol=2e-9, abs_tol=1e-8)):
            raise ValueError(f"Signal/proxy charge check failed at {event}/{label}")
        if not valid and (not np.isnan(trace["ion"]).all() or not np.isnan(trace["total"]).all()):
            raise ValueError("Disabled ions must be unavailable")
        if valid and (not np.allclose(trace["e"] + trace["ion"], trace["total"], atol=1e-8, rtol=1e-9)
                      or not math.isclose(trace["ion"].sum()*dt, float(audit["Q_ion_ramo_fC"]),
                                          rel_tol=2e-9, abs_tol=1e-8)):
            raise ValueError(f"Total or ion integral check failed at {event}/{label}")
        events[event][label] = trace
    for event, t in events.items():
        if (set(t) != {"A", "B", "AB"} or not np.array_equal(t["A"]["counts"] + t["B"]["counts"], t["AB"]["counts"])
                or any(not np.allclose(t["A"][key]+t["B"][key],t["AB"][key],rtol=2e-8,atol=1e-8)
                       for key in (("e", "ion", "total") if cfg["ions_enabled"] else ("e",)))):
            raise ValueError(f"AB weighing electrode does not agree with sum at event {event}")
    return cfg, time, events


def charge_width(time, charge, dt):
    """10–90% duration of cumulative absolute charge, including bipolar signals."""
    weights = np.abs(charge)
    indices = np.flatnonzero(weights)
    if not len(indices):
        return math.nan
    accumulated = np.cumsum(weights[indices])
    targets = accumulated[-1]*np.array([.1,.9])
    positions = np.searchsorted(accumulated,targets)
    previous = np.r_[0.,accumulated][positions]
    crossings = time[indices[positions]]-dt/2 + dt*(targets-previous)/weights[indices[positions]]
    return float(crossings[1]-crossings[0])


def analyze_models(time, trace, cfg, response, sample_time):
    dt = cfg["dt_ns"]
    template = TemplateFit(sample_time,response,time[0])
    kernel = response(time-time[0])
    charge = {COLLECTION_MODEL: proxy_charge(trace["counts"]), ELECTRON: trace["e"]*dt}
    if cfg["ions_enabled"]:
        charge[TOTAL] = trace["total"]*dt
    out = {}
    for name, q in charge.items():
        wave = shape_charge(q,kernel,1)
        samples = np.interp(sample_time,time,wave)
        first, fit = cfd(time,wave,.2,1), template.fit(samples,1)
        out[name] = {
            "row": {"Q_fC": float(q.sum()), "peak_abs_current_fC_per_ns": float(np.abs(q).max()/dt),
                    "current_width10_90_ns": charge_width(time,q,dt), "shaped_peak_norm": first.peak_norm,
                    "cfd_ns": first.time_ns, "fit_t0_ns": fit.t0_ns, "cfd_status": first.status,
                    "fit_t20_ns": fit.t0_ns+response.tau_ns*FIT_FRACTIONS[0],
                    "fit_t30_ns": fit.t0_ns+response.tau_ns*FIT_FRACTIONS[1],
                    "fit_status": fit.status, "fit_residual_rms_over_span": fit.residual_rms_over_span},
            "q":q,"wave":wave,"samples":samples,
        }
    return out


def summaries(entries):
    result = {}
    for cohort, records in entries.items():
        by_model = defaultdict(dict)
        for event, models in records.items():
            for name, model in models.items():
                by_model[name][event] = model["row"]
        shared = set.intersection(*(set(v) for v in by_model.values()))
        result[cohort] = group = {"complete_events": len(records), "models": {}, "paired": {}}
        for name in MODELS:
            if name not in by_model:
                group["models"][name] = {"status":"BLOCKED"}
                continue
            model = by_model[name]
            own = group["models"][name] = {"status":"VERIFIED","event_ids":sorted(model)}
            own["native"] = {k:detailed_stats((r[k] for r in model.values()),400,20261210) for k in FIELDS}
            own["efficiency"] = {k:wilson(own["native"][k]["n"],len(records)) for k in ("cfd_ns","fit_t20_ns","fit_t30_ns")}
        for k in FIELDS:
            good=sorted(e for e in shared if all(math.isfinite(m[e][k]) for m in by_model.values()))
            pairs=group["paired"][k] = {"event_ids":good}
            for name, model in by_model.items():
                pairs[name] = detailed_stats((model[e][k] for e in good),400,20261210)
            pairs["electron_minus_proxy"] = detailed_stats(
                (by_model[ELECTRON][e][k]-by_model[COLLECTION_MODEL][e][k] for e in good),400,20261210)
    return result


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--single", type=Path, nargs="*", default=[])
    parser.add_argument("--particle", type=Path, nargs="*", default=[])
    parser.add_argument("--weighting", type=Path, required=True)
    parser.add_argument("--plate", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    parser.add_argument("--tau-ns", type=float, default=50.)
    parser.add_argument("--event-id", type=int, help="Representative single-electron event, or particle event for particle-only input")
    args=parser.parse_args()
    if not args.single and not args.particle:
        parser.error("Provide a completed native signal run")
    sample_time = Sampling().times(0.)
    response = CRRC(args.tau_ns)
    entries = defaultdict(dict)
    data = {}
    receipts = []
    particle_identity = None
    for mode, runs in (("single",args.single),("particle",args.particle)):
        for run in runs:
            if read_json(run/"run_status.json")["status"] != "completed":
                raise ValueError(f"Native response is incomplete: {run}")
            provenance = read_json(run/"signal_provenance.json")
            if any(sha(args.weighting/k)!=v for k,v in provenance["weighting_receipts"].items()):
                raise ValueError("Native response used different weighting files")
            params = read_json(run/"run_parameters.json")
            if mode == "particle":
                identity = {k:params[k] for k in ("primary_input_sha256","gas_table_sha256","seed",
                                                  "field_settings","active_sides")}
                if particle_identity is not None and identity != particle_identity:
                    raise ValueError("Particle results use different source, seeds or supply conditions")
                particle_identity = identity
                native_counts = {(int(r["event"]),r["side"]): int(r["n_collected"])
                                 for r in rows(run/"csv/muon_events.csv")}
                native_counts.update(((int(r["event"]),"AB"),int(r["joint_n_collected"]))
                                     for r in rows(run/"csv/muon_paired.csv"))
            receipt={"path":str(run.resolve()),"mode":mode,"run_parameters_sha256":sha(run/"run_parameters.json"),
                     "provenance":provenance}
            receipts.append(receipt)
            inputs = [(s,run/f"signal_{s}") for s in "AB" if (run/f"signal_{s}").exists()] if mode == "single" else [("",run)]
            for side, folder in inputs:
                cfg,time,events=raw_events(folder)
                if sample_time[0]<time[0] or sample_time[-1]>time[-1]:
                    raise ValueError("Fixed 16-point sampling extends beyond the raw grid")
                if mode=="single":
                    native_counts = {(int(r["event"]),side): int(r["n_collected"])
                                     for r in rows(run/"csv"/f"validation_{side}.csv")}
                expected=range(params["events_per_side"]) if mode=="single" else range(params["start_event"],params["start_event"]+params["events"])
                if set(events)!=set(expected):
                    raise ValueError("Native signal does not preserve the complete population")
                for event, traces in events.items():
                    for label, trace in traces.items():
                        if side and label!=side:
                            continue
                        if trace["counts"].sum() != native_counts[event,label]:
                            raise ValueError(f"Collection proxy differs from native event {event}/{label}")
                        cohort=mode+"_"+label
                        if event in entries[cohort]:
                            raise ValueError(f"Duplicate {cohort} event {event}; analyze different batches independently")
                        entries[cohort][event] = analyze_models(time,trace,cfg,response,sample_time)
                        data[cohort,event] = (time,trace,cfg,run.name)
    metadata={"models":list(MODELS),"electron_ion_status":"AVAILABLE" if any(
        d[2]["ions_enabled"] for d in data.values()) else "BLOCKED",
        "sources":receipts,"particle_identity":particle_identity,
        "tau_ns":args.tau_ns,"sample_period_ns":25.,"sample_time_ns":sample_time.tolist(),
        "sample_phase_ns":0.,"cfd_fraction":.2,"fitted_cfd_fractions":[.2,.3],
        "noise":False,"sign":"negative electron collection and Ramo q*dphi",
        "raw_width":"10–90% absolute integrated charge including any opposite polarity",
        "dimensions":{"I":"fC/ns","Q":"fC","t":"ns","shaped":"normalized amplitude","Ew":"1/cm"}}
    args.output.mkdir(parents=True,exist_ok=False)
    paths={key:args.output/(key+".csv") for key in ("raw_currents","waveforms","sampled","timing")}
    columns={key:("cohort","event","run",*cols) for key,cols in {
        "raw_currents":("bin","t_ns","n_collected_bin","I_e","I_ion","I_total"),
        "waveforms":("model","bin","t_ns","charge_fC","response_norm"),
        "sampled":("model","bin","t_ns","response_norm"),
        "timing":("model",*FIELDS,"cfd_status","fit_status","fit_residual_rms_over_span")}.items()}
    from contextlib import ExitStack
    with ExitStack() as stack:
        writers={}
        for key, path in paths.items():
            writers[key]=csv.writer(stack.enter_context(path.open("x",newline="",encoding="utf-8")))
            writers[key].writerow(columns[key])
        for cohort, events in entries.items():
            for event, models in events.items():
                time,trace,cfg,run=data[cohort,event]
                ident=(cohort,event,run)
                writers["raw_currents"].writerows((*ident,i,*values) for i,values in enumerate(
                    zip(time,trace["counts"],trace["e"],trace["ion"],trace["total"])))
                for name, d in models.items():
                    key=(*ident,name)
                    writers["waveforms"].writerows((*key,i,*values) for i,values in enumerate(zip(time,d["q"],d["wave"])))
                    writers["sampled"].writerows((*key,i,*values) for i,values in enumerate(zip(sample_time,d["samples"])))
                    writers["timing"].writerow((*key,*(d["row"][k] for k in columns["timing"][4:])))
    summary=summaries(entries)
    write_json(args.output/"timing_summary.json",summary)
    tree_names={"raw_currents":"RawSignals","waveforms":"ElectronicsWaveforms","sampled":"ElectronicsSamples","timing":"Timing"}
    ints={"event","bin","n_collected_bin"}
    strings={"cohort","run","model","cfd_status","fit_status"}
    tables=[(tree_names[k],path,ints,strings) for k,path in paths.items()]
    checks=save_root(args.output/"signals.root",tables,{"Metadata":metadata,"TimingSummary":summary})
    write_json(args.output/"root_readback.json",checks)
    from induced_signal_figures import make_figures
    make_figures(args.output/"figures",args.weighting,args.plate,entries,data,summary,sample_time,metadata,args.event_id)
    print("Analysis and ROOT verified for", {k:len(v) for k,v in entries.items()})


if __name__=="__main__":
    main()
