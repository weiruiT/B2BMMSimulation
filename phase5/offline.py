"""Read audited births. Never invoke an electron executable."""
import argparse
import hashlib
import os
from common import (Path, np, math, PILOT, OLD, WEIGHTS, BASIS, FIELD, E, GAS, sha,
                    require, write_csv, read_json, write_json, verify, root, engine, rows, run, gas_point, PITCH)
from iteration3_signal import raw_events, analyze_models, CRRC, Sampling, ELECTRON, TOTAL


AR_SHA = "f8611465d0a7157c698851c13bd9e5a1aad9366ffd0b3b7f780e53251a526cbe"


def argon_config(fine):
    """Pure-Ar mobility approximation for avalanche ions only, never a mixture fit."""
    path = Path(os.environ["GARFIELD_INSTALL"])/"share/Garfield/Data/IonMobility_Ar+_Ar.txt"
    require(sha(path)==AR_SHA, "Review changed Ar+ in Ar mobility table before use")
    scale = 2 if fine else 1
    return dict(model="AR_ION_PROXY", table=str(path.resolve()), table_sha256=AR_SHA,
                species="Ar+ in pure Ar, measured at 300 K", calibrated_mixture=False,
                interpolation="linear K0 [cm2/(V s)] vs E/N [Td], no extrapolation",
                diffusion=False, step_cm=5e-5/scale, physical_stop_ns=120000,
                long_dt_ns=2.5/scale, long_bins=48040*scale)


def validate_mobility(path, cfg):
    """Cross-check the C++ conversion independently, including trajectory extrema."""
    table = Path(cfg["table"])
    require(sha(table)==cfg["table_sha256"],"mobility table changed")
    td,k0 = np.loadtxt(table).T
    probes = np.genfromtxt(path, names=True, delimiter=",")
    gas = read_json(GAS/"run_parameters.json")["gas"]
    T, p = gas["temperature_K"], gas["pressure_Torr"]
    require(np.all(probes["T_K"]==T) and np.all(probes["p_Torr"]==p), "wrong gas state")
    ratio = (p/760.)*(273.15/T)
    field = probes["E_Vcm"]
    reduced = field*1.e17/(2.6867774e19*ratio)
    require(np.all((reduced>=td[0]) & (reduced<=td[-1])), "Ar table range")
    mu = np.interp(reduced,td,k0)*1.e-9/ratio
    for key,expected in (("EN_Td",reduced),("mu_cm2_V_ns",mu),("speed_cm_ns",mu*field)):
        np.testing.assert_allclose(probes[key],expected,rtol=1e-12,atol=0)
    return dict(gas=gas,table_range_Td=[float(td[0]),float(td[-1])],
                path_range_Td=reduced[3:].tolist(),nominal_mu_cm2_V_s=(mu[1:3]*1.e9).tolist())


def fields(out):
    a=np.genfromtxt(out/"fields.csv",names=True,delimiter=",")
    records=[]
    for s in [1,-1]:
        for u in np.unique(a["u_mm"]):
            block=a[(a["sign"]==s)&(a["u_mm"]==u)]
            valid=(block["status"]==0)&(block["is_gas"]==1)
            for k in block.dtype.names[6:]:
                valid &= np.isfinite(block[k])
            b=block[valid]
            r=dict(sign=s,u_mm=u,n=len(b),invalid=len(block)-len(b),reverse=int(sum(b["sEz_Vcm"]<=0)))
            for k in block.dtype.names[6:]:
                v=b[k]
                r[k]=dict(mean=float(v.mean()),std=float(v.std()),
                          q0_05_50_95_100=np.quantile(v,[0,.05,.5,.95,1]).tolist())
            records.append(r)
    bulk=a[(a["u_mm"]>=.2)&(a["status"]==0)&(a["is_gas"]==1)]
    avg=float(bulk["E_Vcm"].mean())
    g=list(rows(GAS/"csv/gas_transport.csv"))
    table=np.array([[float(x) for x in r.values()] for r in g])
    require(table[0,0]<=avg<=table[-1,0],"no gas extrapolation")
    return dict(grid=records,bulk_Vcm=avg,nominal=gas_point(),
                linear_sensitivity={k:float(np.interp(avg,table[:,0],table[:,i]))
                                    for i,k in enumerate(g[0]) if 1<=i<=5},
                sampled_net_fC_one_e=float(E*np.ptp(bulk["phi_AB"])))


def stream(key):
    return int.from_bytes(hashlib.sha256(key.encode()).digest()[:4],"big") or 1


def joint(out,signal,trace,ion,argon=False):
    cfg,t,events=raw_events(signal)
    require(cfg["dt_ns"]==.25 and not cfg["ions_enabled"] and
            np.array_equal(t,ion["t_ns"]) and cfg["sensor_events_per_particle"]==1,"grid or scaling")
    require(set(events)=={0},"expected one single-electron history")
    evt=events[0]
    times=Sampling().times(0.)
    summary=[]
    samples=[]
    wave=[]
    currents=[]
    combined={}
    for k in ("A","B","AB"):
        item=evt[k]
        require(int(item["audit"]["ionisation_births"])==len(trace),"incomplete history")
        ii=ion[k+"_fC_ns"]
        full=dict(item,total=item["e"]+ii)
        combined[k]=full["total"]
        currents.extend(dict(side=k,t_ns=u,I_e_fC_ns=e,I_ion_fC_ns=i,I_total_fC_ns=v)
                        for u,e,i,v in zip(t,item["e"],ii,full["total"]))
        models=analyze_models(t,full,dict(cfg,ions_enabled=True),CRRC(50.),times)
        models["ion"]=analyze_models(t,dict(full,total=ii),dict(cfg,ions_enabled=True),CRRC(50.),times)[TOTAL]
        for key in ("wave","samples"):
            np.testing.assert_allclose(models[TOTAL][key],models[ELECTRON][key]+models["ion"][key],
                                       atol=1.e-12,rtol=1.e-10)
        for model,data in models.items():
            if argon and model in ("ion",TOTAL):
                model="AR_ION_PROXY" if model=="ion" else "IDEAL_ANODE_ELECTRON_PLUS_AR_ION_PROXY"
            y=data["wave"]
            summary.append(dict(side=k,model=model,**data["row"],
                                peak_ns=t[np.argmax(y)] if np.max(y)>0 else math.nan))
            samples.extend(dict(side=k,model=model,t_ns=a,value_norm=b) for a,b in zip(times,data["samples"]))
            wave.extend(dict(side=k,model=model,t_ns=a,value_norm=b,I_fC_ns=c/.25)
                        for a,b,c in zip(t,y,data["q"]))
    np.testing.assert_allclose(combined["A"]+combined["B"],combined["AB"],atol=2e-8,rtol=2e-8)
    write_csv(out/"currents.csv",currents)
    write_csv(out/"timing.csv",summary)
    write_csv(out/"samples.csv",samples)
    write_csv(out/"shaped.csv",wave)


def source(a):
    if a.attempt:
        from plan import accepted
        folder=a.attempt
        require(accepted(folder.parent)==folder,"unaccepted input")
        plan=read_json(folder.parents[1]/"plan.json")
        task,=[t for t in plan["tasks"] if t["task"]==folder.parent.name]
        require(task["side"]==a.side and plan["inputs"]==verify(),"incompatible run")
    else:
        folder=PILOT
        proof=read_json(a.audit/"audit.json")
        require(proof["pairing"][a.side]["all_fields_and_child_xyzt_match"] and
                all(sha(k)==v for k,v in proof["inputs"].items()),"unmatched history")
    signal=(folder if a.attempt else OLD)/("signal_"+a.side)
    v=folder/f"csv/validation_{a.side}.csv"
    data=next(rows(v))
    p=Path(str(v)+".ionisations.csv")
    births=[b for b in rows(p) if b["event"]=="0"]
    require(len(births)==int(data["ni"]) and all(int(b["ionisation"])==i and b["side"]==a.side
            for i,b in enumerate(births)),"ni or id")
    return signal,births,dict(source=str(folder.resolve()),side=a.side,event=0,seed=data["seed"],
                              initial_electron_id=0,ni=len(births),birth_sha=sha(p),signal_sha=sha(signal/"csv/raw_signal.csv"))


def replay(a,cmd,meta):
    if a.argon:
        cfg=argon_config(a.fine)
        mobility=cfg["table"]
        meta.update(source_scope="avalanche ions only",weighting="ideal full anodes",
                    shaping_tau_ns=50.,sample_period_ns=25.,phase_ns=0.)
    else:
        cfg=read_json(a.test)
        require(cfg["model"]=="TEST_ONLY" and cfg["diffusion"] is False and "TEST_ONLY" in str(a.out),
                "only isolated TEST_ONLY enabled")
        mobility=cfg["actual_mu_cm2_V_ns"]
    signal,births,info=source(a)
    n=len(births)
    ids=list(range(n)) if a.all_births else sorted({0,n//2,n-1}) if n else []
    if a.center and n:
        require(not a.all_births,"choose one selection")
        ids=[min(range(n),key=lambda i:sum(math.remainder(float(births[i][k]),PITCH)**2
                                          for k in ("x_cm","y_cm")))]
    if a.reverse:
        ids.reverse()
    meta.update(info,model=cfg["model"],config=cfg,selected=ids,weight_e=1,full_history=len(ids)==n)
    out=a.out
    with (out/"input.txt").open("x") as f:
        seeds=set()
        for i in ids:
            b=births[i]
            seed=stream(f"{info['birth_sha']}/{a.side}/0/{i}")
            require(seed not in seeds,"ion seed collision")
            seeds.add(seed)
            print(i,seed,1 if a.side=="A" else -1,*(b[k] for k in ["x_cm","y_cm","z_cm","t_ns"]),file=f)
    write_json(out/"selection.json",meta)
    run(cmd+[cfg["model"],mobility,cfg["step_cm"],cfg["physical_stop_ns"],
             cfg["long_dt_ns"],cfg["long_bins"]],out,a.timeout)
    tracks=list(rows(out/"tracks.csv"))
    require([int(x["id"]) for x in tracks]==ids,"missing ion")
    complete=all(int(x["complete"]) for x in tracks)
    meta.update(complete=complete,eligible=sum(int(x["eligible"]) for x in tracks),
                returned=sum(int(x["eligible"])*int(x["backflow"]) for x in tracks),
                truncated=sum(float(x["t_ns"])>800.125 for x in tracks))
    if not complete:
        # Preserve the raw partial integrator log but do not publish a waveform
        # or finite window charge when a trajectory is missing or interrupted.
        meta.update(Q_window_fC=None,Q_after_window_fC=None,usable_current=False)
        write_json(out/"incomplete.json",meta)
        raise ValueError("incomplete trajectory: raw segments only, no signal release")
    short,long=[np.genfromtxt(out/(k+".csv"),delimiter=",",names=True) for k in ["short","long"]]
    tables={k:out/(k+".csv") for k in ["tracks","short","long","plate"]}
    if a.argon:
        tables["mobility"]=out/"mobility.csv"
        meta["mobility"]=validate_mobility(tables["mobility"],cfg)
    for k in ["A","B","AB"]:
        q=long[k+"_fC_ns"]*cfg["long_dt_ns"]
        native=long["native_"+k]*cfg["long_dt_ns"]
        q0=float(short[k+"_fC_ns"].sum()*.25)
        end=sum(float(x["Q_"+k+"_fC"]) for x in tracks)
        meta[k]=dict(Q_window_fC=q0,Q_tracked_fC=float(q.sum()),Q_endpoint_fC=end if complete else None,
                     Q_after_window_fC=end-q0 if complete else None,native_fC=float(native.sum()),
                     max_bin_dQ_fC=float(np.max(abs(q-native))))
        if complete:
            require(max(abs(q.sum()-end),abs(native.sum()-end))<=1e-8+2e-9*abs(end),"native closure")
    if complete and len(ids)==n:
        joint(out,signal,tracks,short,a.argon)
        tables.update({k:out/(k+".csv") for k in ["currents","timing","samples","shaped"]})
    return tables


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("engine",type=Path)
    p.add_argument("out",type=Path)
    mode=p.add_mutually_exclusive_group()
    mode.add_argument("--test",type=Path,help="explicit TEST_ONLY.json")
    mode.add_argument("--argon",action="store_true",help="approximate K0(E/N) with pure Ar data")
    p.add_argument("--fine",action="store_true",help="halve Ar step and long-window bin")
    p.add_argument("--audit",type=Path)
    p.add_argument("--attempt",type=Path)
    p.add_argument("--side",choices=["A","B"])
    p.add_argument("--all-births",action="store_true",help="explicit full single-injection test")
    p.add_argument("--reverse",action="store_true")
    p.add_argument("--center",action="store_true",help="biased diagnostic nearest aperture axis")
    p.add_argument("--timeout",type=int,default=180)
    a=p.parse_args()
    if a.fine and not a.argon:
        p.error("--fine requires --argon")
    if a.argon:
        require(sha(a.engine/"src/offline.cc")==sha(Path(__file__).with_suffix(".cc")),
                "Rebuild the independent engine for AR_ION_PROXY")
    exe=engine(a.engine,"offline")
    meta=dict(inputs=verify(),schema="p5.2",binary=sha(exe),driver=sha(__file__))
    cmd=[exe,BASIS,FIELD,WEIGHTS,a.out]
    a.out.mkdir()
    if a.test or a.argon:
        require(a.side and bool(a.audit)!=bool(a.attempt),"select one history")
        tables=replay(a,cmd,meta)
    else:
        run(cmd+["probe"],a.out,a.timeout)
        meta.update(fields(a.out))
        tables={"Field":a.out/"fields.csv"}
    root(a.out,tables,meta,meta.get("model","fields"))
    write_json(a.out/"results.json",meta)


if __name__=="__main__":
    main()
