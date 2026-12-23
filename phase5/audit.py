"""Read historical sources only. No ion or electron transport."""
from collections import Counter, defaultdict
import argparse
from common import (Path, np, math, S, GAS, OLD, PILOT, LARGE, PRIMARY, WEIGHTS, PITCH,
                    DEFAULTS, SOLUTION, E, write_json, read_json, sha, rows, wilson,
                    verify, require, root, write_csv, gas_point)
from iteration3_signal import raw_events


def check_run(path):
    cfg=read_json(path/"run_parameters.json")
    fv=read_json(path/"case/fieldmap_validation.json")
    require(read_json(path/"run_status.json")["status"]=="completed" and
            cfg["configuration"]["snapshot_sha256"]==DEFAULTS and cfg["active_sides"]=="AB"
            and cfg["initial_electron_energy_eV"]==.1 and
            sha(path/"case/PRNSOL.lis")==fv["output_sha256"]==SOLUTION and
            fv["input_sha256"]==read_json(PILOT/"case/fieldmap_validation.json")["input_sha256"],
            path)
    gas=read_json(GAS/"run_parameters.json")["gas"]
    require(all(cfg["gas"][k]==v for k,v in gas.items()),"different gas")
    return cfg


def classify(side,z):
    d=(z if side=="A" else -z)-.1
    if d<0 or d>.3123:
        return "outside"
    return "amplification" if d<.01 else "mesh" if d<=.0123 else "drift"


def audit(out):
    out.mkdir()
    meta=dict(inputs=verify(),schema="p5.1",weight_e=1,source="avalanche_only",
              tables={},pairing={},summary={},primary={},gas=read_json(GAS/"run_parameters.json")["gas"])
    def track(p):
        meta["inputs"][str(p)]=sha(p)
        return p
    cohort=track(S/"phase02_reference_combined_20261205/reference_events.csv")
    index={}
    raw={}
    for r in rows(cohort):
        run=r["run_id"]
        side=r["side"]
        key=(run,side,r["event"])
        require(key not in index and abs(abs(float(r["z0_cm"]))-.2623)<1e-10,"duplicate/depth")
        if run not in raw:
            check_run(S/run)
            track(S/run/"run_parameters.json")
            raw[run]={}
        if side not in raw[run]:
            raw[run][side]=list(rows(track(S/run/f"csv/validation_{side}.csv")))
        require(dict(run_id=run,**raw[run][side][int(r["event"])])==r,"combined differs from original")
        index[key]=r
    check_run(OLD)
    require(len(index)==480,"unexpected reference count")
    for side in "AB":
        rr=[r for r in index.values() if r["side"]==side]
        require(len(rr)==240 and len({(r["seed"],r["event"]) for r in rr})==240,"duplicate stream")
        meta["summary"][side]=dict(collection=wilson(sum(int(r["n_collected"])>0 for r in rr),len(rr)),
                                     reached_5um=wilson(sum(int(r["primary_reached_pre"]) for r in rr),len(rr)))
    meta["shared_seeds"]=sorted({r["seed"] for r in index.values() if r["side"]=="A"} &
                                {r["seed"] for r in index.values() if r["side"]=="B"})
    tables={"Reference":cohort}
    event_index=[]
    for src in [PILOT,LARGE]:
        for side in "AB":
            table="Births"+side+("16" if src==PILOT else "64")
            csv=track(src/f"csv/validation_{side}.csv.ionisations.csv")
            tables[table]=csv
            counts=defaultdict(Counter)
            starts=Counter()
            n=bad=0
            ranges=[math.inf,-math.inf,math.inf,-math.inf]
            for b in rows(csv):
                ev=b["event"]
                c=counts[ev]
                x,y,z,t=(float(b[k]) for k in ("x_cm","y_cm","z_cm","t_ns"))
                require(b["side"]==side and (src.name,side,ev) in index and
                        int(b["ionisation"])==c["total"] and all(map(math.isfinite,(x,y,z,t))) and t>=0,
                        "birth key or clock")
                require(classify(side,z)==b["region"],"birth region")
                bad+=int(b["field_status"])!=0 or not math.isfinite(float(b["field_magnitude_Vcm"]))
                if ev=="0" and src==PILOT:
                    starts[x,y,z,t]+=1
                c["total"]+=1
                c[b["region"]]+=1
                n+=1
                ranges=[min(ranges[0],abs(z)-.1),max(ranges[1],abs(z)-.1),min(ranges[2],t),max(ranges[3],t)]
            rr=raw[src.name][side]
            for r in rr:
                c=counts[r["event"]]
                event_index.append(dict(run_id=src.name,side=side,event=r["event"],seed=r["seed"],
                    initial_electron_id=0,weight_e=1,ni=r["ni"],n_collected=r["n_collected"],
                    **{k:c[k] for k in ["total","drift","mesh","amplification","outside"]}))
                require(c["total"]==int(r["ni"]), "ni mismatch")
            meta["tables"][table]=dict(run_id=src.name,side=side,n=n,injections=len(rr),
                zero_ions=sum(int(r["ni"])==0 for r in rr),zero_collected=sum(int(r["n_collected"])==0 for r in rr),
                regions=dict(sum(counts.values(),Counter())),field_invalid=bad,d_cm_t_ns_range=ranges)
            if src==PILOT:
                v=track(OLD/f"csv/validation_{side}.csv")
                end=track(Path(str(v)+".endpoints.csv"))
                children=Counter(tuple(float(r[k]) for k in ["x0_cm","y0_cm","z0_cm","t0_ns"])
                                 for r in rows(end) if int(r["endpoint"])!=0)
                signal=OLD/f"signal_{side}"
                for p in [signal/"csv/raw_signal.csv",signal/"csv/signal_checks.csv",signal/"signal_settings.json"]:
                    track(p)
                _,_,traces=raw_events(signal)
                proof=read_json(track(OLD/"signal_provenance.json"))
                match=(list(rows(v))==[rr[0]] and starts==children and
                       int(traces[0]["AB"]["audit"]["ionisation_births"])==sum(starts.values()) and
                       all(sha(WEIGHTS/k)==h for k,h in proof["weighting_receipts"].items()))
                meta["pairing"][side]=dict(event=0,all_fields_and_child_xyzt_match=match,children=sum(children.values()))
    write_csv(out/"index.csv",event_index)
    tables["BirthIndex"]=out/"index.csv"
    settings=read_json(track(PRIMARY/"primary_settings.json"))
    require(settings["particle"]=="pi-" and settings["momentum_eV_c"]==350000000 and
            settings["theta_deg"]==0,"frozen input")
    # Histograms retain the actual joint phase of the primary electrons.
    hist=Counter()
    event_near=set()
    events=set()
    for r in rows(track(PRIMARY/"csv/primary_electrons.csv")):
        events.add(r["event"])
        if int(r["in_drift"])==0:
            hist[r["side"],-1,-1,-1]+=1
            continue
        u=float(r["mesh_distance_cm"])
        if u<.02:
            event_near.add(r["event"])
        i=sum(u>=v for v in (.001,.003,.0075,.015,.02,.05,.15,.29,.299))
        x,y=(int((float(r[k])/PITCH%1)*8) for k in ["x_cm","y_cm"])
        hist[r["side"],i,x,y]+=1
    write_csv(out/"phases.csv",(dict(side=s,depth_bin=i,ix=x,iy=y,n=n) for (s,i,x,y),n in sorted(hist.items())))
    tables["PrimaryPhase"]=out/"phases.csv"
    meta["primary"]=dict(events_with_rows=len(events),event_near=wilson(len(event_near),settings["events"]),
                         depth_counts={s:[sum(n for (a,j,_,_),n in hist.items() if a==s and j==i)
                                          for i in range(-1,10)] for s in "AB"})
    write_json(out/"audit.json",meta)
    root(out,tables,meta)


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out",type=Path)
    audit(parser.parse_args().out)
