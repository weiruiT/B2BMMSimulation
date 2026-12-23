"""Replay complete historical ion births, then compare charge-normalised waveforms."""
import argparse
import sys
import subprocess
import fcntl
from collections import defaultdict
from common import (Path, np, rows, sha, require, read_json, write_json, write_csv,
                    engine, verify, run, root, S, V, BASIS, FIELD, WEIGHTS)
from offline import argon_config, validate_mobility, stream
from electronics_response import CRRC, shape_charge, cfd

AUDIT = V/"phase5_v1/audit"
DT = .25
DURATION = 750.
LEFT = -50.125
B0 = "phase2_refpilot_1796377938_B_0"
PILOT_KEYS = [B0]+[f"phase2_ref64_1796378447_{s}_{i}"
                    for s,i in (("A",30),("A",50),("A",20),("B",41),("B",21))]


def key(r):
    return f"{r['run_id']}_{r['side']}_{r['event']}"


def catalog():
    proof = read_json(AUDIT/"audit.json")
    require(all(sha(p)==v for p,v in proof["inputs"].items()),"audit input changed")
    return {key(r):r for r in rows(AUDIT/"index.csv")}


def make_plan(out, pilot):
    data = catalog()
    rng = np.random.default_rng(20261215)
    tasks = []
    for s in "AB":
        positive = sorted((r for r in data.values() if r["side"]==s and int(r["ni"])>0
                           and key(r) not in PILOT_KEYS),key=lambda r:int(r["ni"]))
        groups = np.array_split(positive,4)
        for j,group in enumerate(groups):
            for fold,r in zip(("train","train","holdout","holdout"),
                              rng.choice(group,4,replace=False)):
                tasks.append(dict(id=key(r),fold=fold,quartile=j,**r))
    if pilot:
        tasks = [dict(id=k,fold="pilot",quartile=-1,**data[k]) for k in PILOT_KEYS]
    out.mkdir(parents=True)
    write_json(out/"plan.json",dict(schema=1,pilot=pilot,audit_sha=sha(AUDIT/"audit.json"),
                                  tasks=tasks))
    print(f"{len(tasks)} histories, {sum(int(r['ni']) for r in tasks)} ions; plan only")


def execute(folder, eng, limit, timeout):
    # A single writer can continue the immutable plan. Failed attempts retain
    # their files and are retried in a new directory.
    with (folder/"execute.lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        execute_locked(folder,eng,limit,timeout)


def execute_locked(folder, eng, limit, timeout):
    plan = read_json(folder/"plan.json")
    require(plan["audit_sha"]==sha(AUDIT/"audit.json"),"audit changed")
    data = catalog()
    cfg = argon_config(False)
    exe = engine(eng,"offline")
    require(sha(eng/"src/offline.cc")==sha(Path(__file__).with_name("offline.cc")),"old engine")
    inputs = verify()
    require(limit>0 and timeout>0,"positive limit and timeout")
    selected = 0
    groups = defaultdict(list)
    for task in plan["tasks"]:
        require(all(task[k]==v for k,v in data[task["id"]].items()),"plan input changed")
        groups[task["run_id"],task["side"]].append(task)
    for (runid,side),tasks in groups.items():
        pending = [r for r in tasks if r["id"]!=B0 and not (folder/r["id"]/"receipt.json").exists()]
        if not pending:
            continue
        path = S/runid/f"csv/validation_{side}.csv.ionisations.csv"
        wanted = {r["event"]:[] for r in pending}
        for r in rows(path):
            if r["event"] in wanted:
                wanted[r["event"]].append(r)
        for task in pending:
            if selected>=limit:
                return
            births = wanted[task["event"]]
            n = int(task["ni"])
            require(n>0 and len(births)==n and all(r["side"]==side and int(r["ionisation"])==i
                    for i,r in enumerate(births)),"birth count or ID")
            dest = folder/task["id"]
            dest.mkdir(exist_ok=True)
            if (dest/"receipt.json").exists():
                continue
            attempt = dest/f"try{len(list(dest.glob('try*')))+1:03d}"
            attempt.mkdir()
            selected+=1
            digest = sha(path)
            with (attempt/"input.txt").open("x") as f:
                seeds = set()
                for i,r in enumerate(births):
                    seed=stream(f"{digest}/{side}/{task['event']}/{i}")
                    require(seed not in seeds,"seed collision")
                    seeds.add(seed)
                    print(i,seed,1 if side=="A" else -1,*(r[k] for k in ("x_cm","y_cm","z_cm","t_ns")),file=f)
            print(f"{task['id']}: {n} ions",flush=True)
            try:
                run([exe,BASIS,FIELD,WEIGHTS,attempt,"AR_ION_PROXY",cfg["table"],
                     cfg["step_cm"],cfg["physical_stop_ns"],cfg["long_dt_ns"],cfg["long_bins"]],
                    attempt,timeout)
                tracks = list(rows(attempt/"tracks.csv"))
                require(len(tracks)==n and all(int(r["id"])==i and int(r["complete"])==1
                        for i,r in enumerate(tracks)),"incomplete trajectories")
                validate_mobility(attempt/"mobility.csv",cfg)
                current = np.genfromtxt(attempt/"long.csv",names=True,delimiter=",")
                q = float(current["AB_fC_ns"].sum()*cfg["long_dt_ns"])
                endpoint = sum(float(r["Q_AB_fC"]) for r in tracks)
                require(abs(q-endpoint)<1e-8+2e-9*abs(endpoint),"integral mismatch")
                receipt = dict(task=task,attempt=attempt.name,config=cfg,inputs=inputs,birth_sha=digest,
                    binary=sha(exe),first_birth_ns=min(float(r["t_ns"]) for r in births),Q_long_fC=q,
                    files={f:sha(attempt/f) for f in ("input.txt","tracks.csv","short.csv","long.csv","mobility.csv")})
                write_json(dest/"receipt.json",receipt)
            except (ValueError,RuntimeError,OSError,subprocess.SubprocessError) as exc:
                print(f"FAILED {task['id']}: {exc}",file=sys.stderr,flush=True)


def load_history(folder,task):
    # The existing, fully replayed B0 is a distinct history; fine replay is
    # excluded from the cohort because it contains exactly the same births.
    if task["id"]==B0:
        p=V/"ar_ion_proxy_v1/B"
        m=read_json(p/"results.json")
        require(m["model"]=="AR_ION_PROXY" and m["complete"] and m["full_history"]
                and m["inputs"]==verify() and m["ni"]==int(task["ni"]),"B0 provenance")
        source=S/task["run_id"]/f"csv/validation_{task['side']}.csv.ionisations.csv"
        require(sha(source)==m["birth_sha"],"B0 births changed")
        first=min(float(line.split()[-1]) for line in (p/"input.txt").read_text().splitlines())
        return p,first,m["AB"]["Q_tracked_fC"],dict(config=m["config"],inputs=m["inputs"],
                 files={f:sha(p/f) for f in ("input.txt","short.csv","tracks.csv")})
    r=read_json(folder/task["id"]/"receipt.json")
    p=folder/task["id"]/r["attempt"]
    require(r["task"]==task and all(sha(p/f)==v for f,v in r["files"].items()),"changed receipt")
    return p,r["first_birth_ns"],r["Q_long_fC"],r


def normalize(time,current,first_birth):
    # Align all histories to the left edge of the first ion birth bin.
    # No peak/centroid alignment or time stretching is used.
    origin=LEFT+np.floor((first_birth-LEFT)/DT)*DT
    start=int(round((origin-LEFT)/DT))
    count=int(round(DURATION/DT))
    require(start>=0 and start+count<=len(time) and np.allclose(time,LEFT+(np.arange(len(time))+.5)*DT),
            "invalid short window")
    require(np.max(np.abs(current[:start]),initial=0)<1e-12,"current before birth")
    signed=current[start:start+count]
    q=-float(signed.sum()*DT)
    require(q>0 and np.isfinite(signed).all(),"nonpositive net ion charge")
    return -signed/q,q,origin


def metrics(actual,model):
    t=(np.arange(len(actual))+.5)*DT
    a=np.cumsum(actual)*DT
    m=np.cumsum(model)*DT
    # Convolution on the same bin centres; time reference remains fixed.
    response=CRRC(50.)(np.arange(len(actual))*DT)
    w1=shape_charge(-actual*DT,response,1)
    w2=shape_charge(-model*DT,response,1)
    return dict(l1=float(np.sum(abs(actual-model))*DT),cdf_max=float(np.max(abs(a-m))),
                centroid_delta_ns=float(np.sum(t*(model-actual))*DT),
                peak_rel=float(w2.max()/w1.max()-1),
                cfd_delta_ns=float(cfd(t,w2).time_ns-cfd(t,w1).time_ns))


def analyze(folder,out):
    plan=read_json(folder/"plan.json")
    require(plan["audit_sha"]==sha(AUDIT/"audit.json"),"audit changed")
    samples=[]
    for task in plan["tasks"]:
        if task["id"]!=B0 and not (folder/task["id"]/"receipt.json").exists():
            continue
        p,first,longq,r=load_history(folder,task)
        a=np.genfromtxt(p/"short.csv",names=True,delimiter=",")
        f,q,origin=normalize(a["t_ns"],a["AB_fC_ns"],first)
        require(r["inputs"]==verify() and r["config"]["model"]=="AR_ION_PROXY"
                and r["config"]["table_sha256"]==argon_config(False)["table_sha256"],
                "incompatible mobility")
        samples.append((task,f,q,origin,longq,r))
    require(len(samples)>=2,"need independent histories")
    train=[s for s in samples if s[0]["fold"]!="holdout"]
    require(len(train)>=2,"need training histories")
    shape=np.mean([s[1] for s in train],axis=0)
    per_ion=float(np.mean([s[2]/int(s[0]["ni"]) for s in train]))
    record=[]
    for task,f,q,origin,longq,_ in samples:
        group=[s for s in train if s[0]["id"]!=task["id"]]
        model=np.mean([s[1] for s in group],axis=0)
        scale=np.mean([s[2]/int(s[0]["ni"]) for s in group])
        record.append(dict(id=task["id"],side=task["side"],fold=task["fold"],ni=int(task["ni"]),
            n_collected=int(task["n_collected"]),origin_ns=origin,Q_window_fC=q,Q_long_fC=longq,
            charge_per_ion_fC=q/int(task["ni"]),charge_prediction_rel=scale*int(task["ni"])/q-1,
            **metrics(f,model)))
    # Prompt component is independently anchored to the only small matched
    # electronic history (B0). Use it as a provisional amplitude calibration.
    p=V/"ar_ion_proxy_v1/B"
    timing=next(r for r in rows(p/"timing.csv") if r["side"]=="AB" and r["model"]=="IDEAL_ANODE_ELECTRON_SIGNAL")
    calibration=read_json(p/"results.json")
    gain=next(r for r in rows(S/"phase02_reference_combined_20261205/reference_events.csv")
              if key(r)==B0)
    require(calibration["full_history"] and calibration["complete"]
            and calibration["ni"]==int(gain["ni"]) and int(gain["n_collected"])>0,
            "prompt calibration history")
    prompt=-float(timing["Q_fC"])/int(gain["n_collected"])
    out.mkdir(parents=True)
    template=dict(schema=1,model="AR_ION_TEMPLATE_EXPLORATORY",dt_ns=DT,duration_ns=DURATION,
        field_sha256=verify()[str(FIELD)],gas=calibration["mobility"]["gas"],mesh_V=-760,drift_V_per_cm=3500,
        shape_per_ns=shape.tolist(),ion_charge_per_birth_fC=per_ion,prompt_charge_per_collected_fC=prompt,
        prompt_source=dict(path=str(p),results_sha=sha(p/"results.json"),timing_sha=sha(p/"timing.csv")),
        training=[s[0]["id"] for s in train],planned=len(plan["tasks"]),complete=len(samples),
        ion_count_range=[min(int(s[0]["ni"]) for s in train),max(int(s[0]["ni"]) for s in train)],
        sources=[dict(id=s[0]["id"],files=s[5]["files"]) for s in samples],
        origin="first ion birth bin left edge; Level 1 substitutes nominal mesh arrival",
        metrics="leave-one-out train / independent holdout",pilot=plan["pilot"])
    write_json(out/"template.json",template)
    write_csv(out/"metrics.csv",record)
    write_csv(out/"shapes.csv",(dict(t_ns=(i+.5)*DT,template=float(shape[i]),
              **{s[0]["id"]:float(s[1][i]) for s in samples}) for i in range(len(shape))))
    print(f"{len(samples)}/{len(plan['tasks'])} histories, ion charge per birth {per_ion:.8g} fC")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest="mode",required=True)
    q=sub.add_parser("plan")
    q.add_argument("folder",type=Path); q.add_argument("--pilot",action="store_true")
    q=sub.add_parser("execute")
    q.add_argument("folder",type=Path); q.add_argument("engine",type=Path)
    q.add_argument("--limit",type=int,required=True); q.add_argument("--timeout",type=int,default=3600)
    q=sub.add_parser("analyze")
    q.add_argument("folder",type=Path); q.add_argument("output",type=Path)
    a=p.parse_args()
    if a.mode=="plan": make_plan(a.folder,a.pilot)
    elif a.mode=="execute": execute(a.folder,a.engine,a.limit,a.timeout)
    else: analyze(a.folder,a.output)
