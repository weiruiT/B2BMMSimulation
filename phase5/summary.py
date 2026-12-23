"""Injection-level statistics and matched-phase downstream comparisons."""
from collections import defaultdict
import sys
from common import (Path, np, math, read_json, write_json, rows, sha, wilson, require,
                    root, write_csv, PITCH)
from plan import accepted
from iteration3_signal import raw_events, CRRC, Sampling, analyze_models, ELECTRON
from library import Swarm, Kernel


def kernels(folder,task):
    side=task["side"]
    v=folder/f"csv/validation_{side}.csv"
    r,=rows(v)
    _,t,signals=raw_events(folder/("signal_"+side))
    current=np.array([signals[0][k]["e"] for k in ("A","B","AB")])
    require(len(t)==3401 and t[0]==-50 and t[-1]==800,"grid mismatch")
    births=str(v)+".ionisations.csv"
    yield Kernel(task["task"],side,task["depth_um"]*1e-4,"direct",
                 tuple(float(r[k])/PITCH%1 for k in ("x0_cm","y0_cm")),
                 int(r["n_collected"]),0.,current,births)
    ref=list(rows(str(v)+".ref.csv"))[1]
    if int(ref["kernel"]):
        a=np.loadtxt(str(v)+".kernel.csv",delimiter=",",skiprows=1).T
        require(np.array_equal(t,a[0]) and np.allclose(a[1]+a[2],a[3],atol=1e-8,rtol=2e-8),
                "invalid timed kernel")
        if int(ref["direct"]):
            np.testing.assert_allclose(current,a[1:],rtol=2e-8,atol=1e-8)
        else:
            yield Kernel(task["task"],side,.02,"crossing",tuple(float(ref[k]) for k in ("phase_x","phase_y")),
                         int(r["n_collected"]),float(ref["t_ns"]),a[1:],births)


def measure(x):
    n=len(x)
    if not n:
        return dict(n=0)
    q=np.quantile(x,[.16,.5,.84])
    return dict(n=n,mean=float(x.mean()),std=float(x.std(ddof=1)) if n>1 else None,
                q16=float(q[0]),median=float(q[1]),q84=float(q[2]))


def interval(x,y=None):
    """Resample entire independent injections. Shared indices retain correlations."""
    x=np.asarray(x,float)
    mask=np.isfinite(x)
    if y is not None:
        y=np.asarray(y,float)
        mask &= np.isfinite(y)
        y=y[mask]
    x=x[mask]
    n=len(x)
    def calc(i):
        if y is None:
            return measure(x[i])
        a,b=x[i],y[i]
        return dict(n=len(a),rho=float(np.corrcoef(a,b)[0,1]) if len(a)>1 and
                    np.ptp(a)>0 and np.ptp(b)>0 else None)
    result=calc(np.arange(n))
    result["bootstrap95"]=None
    if n>=4:
        rng=np.random.default_rng(20261213)
        boot=[calc(rng.integers(n,size=n)) for _ in range(500)]
        result["bootstrap95"]={}
        for k in set(boot[0])-{"n"}:
            values=[r[k] for r in boot if r[k] is not None]
            result["bootstrap95"][k]=np.quantile(values,[.025,.975]).tolist() if len(values)>=450 else None
    return result


def compare(a,b):
    # Same phase stratum, independent histories. No pooling across sides or folds.
    out={}
    for key in ("n_collected","first_rel_ns","mean_rel_ns","Q_rel_fC","cfd_ns","fit_t20_ns",
                "E_left_eV","E_right_eV","kz_left","kz_right","zero"):
        x,y=[np.array([float(r[key]) for r in group]) for group in (a,b)]
        x,y=x[np.isfinite(x)],y[np.isfinite(y)]
        if not len(x) or not len(y):
            continue
        rng=np.random.default_rng(124)
        delta=lambda a,b:float(a.mean()-b.mean())
        ci=None
        if min(len(x),len(y))>=4:
            ci=np.quantile([delta(rng.choice(x,len(x)),rng.choice(y,len(y))) for _ in range(500)],
                           [.025,.975]).tolist()
        out[key]=dict(n_cross=len(x),n_direct=len(y),delta_mean=delta(x,y),bootstrap95=ci)
    return out


def describe(group):
    n=len(group)
    initial=[r for r in group if int(r["eligible"])]
    reached=[r for r in initial if int(r["forward_count"])]
    hits=[r for r in group if int(r["n_collected"])>0]
    usable=[r for r in group if int(r["kernel"])]
    def columns(rr,keys):
        return {k:interval([float(r[k]) for r in rr]) for k in keys.split()}
    at=sum(r["primary_status"]=="-7" and not int(r["forward_count"]) for r in initial)
    return dict(n=n,collection=wilson(len(hits),n),gain=interval([r["n_collected"] for r in group]),
        survival=wilson(len(reached),len(initial)),attached_before=wilson(at,len(initial)),
        other_loss=len(initial)-len(reached)-at,
        upstream_birth=wilson(sum(int(r["upstream_births"])>0 for r in initial),len(initial)),
        repeat=wilson(sum(int(r["forward_count"])>1 for r in reached),len(reached)),
        propagation=columns(reached,"t_ns dt_res_ns dx_cm dy_cm pull_t pull_x pull_y bracket_ns"),
        state=columns([r for r in group if int(r["direct"]) or int(r["forward_count"])],
                      "phase_x phase_y E_left_eV E_right_eV kx_left ky_left kz_left kx_right ky_right kz_right"),
        conditional_zero=wilson(sum(r["zero"] for r in usable),len(usable)),
        downstream=columns(usable,"n_collected first_rel_ns mean_rel_ns Q_rel_fC cfd_ns fit_t20_ns peak_norm"),
        gain_correlations={k:interval([r["n_collected"] for r in usable],[r[k] for r in usable])
                           for k in ("first_rel_ns","mean_rel_ns","Q_rel_fC","cfd_ns")})


def summarize(plan,out):
    manifest=read_json(plan/"plan.json")
    swarm=Swarm.nominal()
    out.mkdir()
    groups=defaultdict(list)
    bins=defaultdict(list)
    pairs=defaultdict(list)
    allrows=[]
    missing=[]
    receipts={}
    t=np.arange(3401)*.25-50
    with (out/"currents.csv").open("x") as currents:
        currents.write("task,kind,t_rel_ns,A_fC_ns,B_fC_ns,AB_fC_ns\n")
        for task in manifest["tasks"]:
            name=task["task"]
            folder=accepted(plan/name)
            if folder is None:
                missing.append(name)
                continue
            receipts[name]=dict(folder=str(folder),sha=sha(folder/"accepted.json"),
                                seconds=read_json(folder/"cost.json")["seconds"],
                                bytes=sum(p.stat().st_size for p in folder.rglob("*") if p.is_file()))
            side=task["side"]
            path=folder/f"csv/validation_{side}.csv"
            data,=rows(path)
            bank=list(kernels(folder,task))
            for k in bank:
                for ti,vals in zip(t,k.current.T):
                    currents.write(f"{name},{k.kind},{ti},{vals[0]},{vals[1]},{vals[2]}\n")
            arr=bank[-1].current[2]
            row=analyze_models(t,dict(e=arr,counts=np.zeros(len(t),int)),dict(dt_ns=.25,ions_enabled=False),
                               CRRC(50.),Sampling().times(0.))[ELECTRON]["row"]
            prior={}
            for h in rows(str(path)+".ref.csv"):
                u=float(h["ref_cm"])
                L=task["depth_um"]*1e-4-u
                t0=float(h["t_ns"])
                valid=int(h["kernel"])
                mean,sd,width,survival=swarm.predict(L) if int(h["eligible"]) else (math.nan,)*4
                r=dict(data,**h,task=name,fold=task["fold"],depth_um=task["depth_um"],
                       zero=int(int(data["n_collected"])==0),predicted_ns=mean,sd_ns=sd,
                       sigma_xy_cm=width,survival=survival,dt_res_ns=t0-mean,pull_t=(t0-mean)/sd,
                       pull_x=float(h["dx_cm"])/width,pull_y=float(h["dy_cm"])/width,
                       first_rel_ns=float(data["t_first_ns"])-t0 if valid else math.nan,
                       mean_rel_ns=float(data["t_mean_ns"])-t0 if valid else math.nan,
                       Q_full_fC=bank[0].current[2].sum()*.25,Q_rel_fC=row["Q_fC"] if valid else math.nan,
                       peak_norm=row["shaped_peak_norm"] if valid else math.nan,
                       cfd_ns=row["cfd_ns"] if valid else math.nan,fit_t20_ns=row["fit_t20_ns"] if valid else math.nan)
                allrows.append(r)
                group=f"{side}/{task['fold']}/{task['depth_um']}"
                groups[group+f"/{u}"].append(r)
                if int(h["eligible"]) and np.isfinite(t0):
                    for ref,prev in prior.items():
                        pairs[group+f"/{ref}-{u}"].append(prev-t0)
                    prior[u]=t0
                if valid:
                    cell=tuple(int(4*float(h[k])) for k in ("phase_x","phase_y"))
                    bins[side,task["fold"],task["depth_um"],cell].append(r)
    report=dict(plan_sha=sha(plan/"plan.json"),missing=missing,accepted=receipts,
                completed=len(receipts),planned=len(manifest["tasks"]),paired_dt_ns={k:interval(v) for k,v in pairs.items()},
                groups={k:describe(v) for k,v in groups.items()},phase_4x4={})
    for (side,fold,u,cell),v in list(bins.items()):
        if u<=200:
            continue
        direct=bins.get((side,fold,200,cell),[])
        report["phase_4x4"][str((side,fold,u,cell))]=dict(n_cross=len(v),n_direct=len(direct),
            differences=compare(v,direct) if direct else None)
    write_json(out/"summary.json",report)
    if allrows:
        write_csv(out/"observations.csv",allrows)
        root(out,{"Surface":out/"observations.csv","Current":out/"currents.csv"},report)


if __name__=="__main__":
    summarize(*map(Path,sys.argv[1:]))
