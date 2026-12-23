"""Plan by default. One independent injection per immutable attempt."""
import argparse
import os
import fcntl
from common import (Path, ROOT, OLD, PILOT, FIELD, WEIGHTS, BASIS, read_json, rows,
                    write_json, require, sha, verify, run, engine)
from iteration3_signal import raw_events


def tasks(n, smoke=False, near=False):
    require(0<n<=100000, "invalid n per fold")
    depths = [10,30,75,150] if near else [200,500,1500,2900,2990]
    if smoke:
        for side, seed in zip("AB",[20261202,20261203]):
            yield dict(task=side+"_legacy",side=side,seed=seed,depth_um=1500,fold="smoke")
            yield dict(task=side+"_direct",side=side,seed=seed+100000,depth_um=200,fold="smoke")
        return
    for j in range(n):
        for group,fold in enumerate(["trial","holdout"]):
            for i,u in enumerate(depths):
                for k,side in enumerate("AB"):
                    seed=500000000+int(near)*10000000+(i*4+k*2+group)*100000+j
                    yield dict(task=f"{side}_{u}_{fold}_{j}",side=side,seed=seed,depth_um=u,fold=fold)


def check(r, task):
    side=task["side"]
    v=r/f"csv/validation_{side}.csv"
    data,=rows(v)
    require(int(data["seed"])==task["seed"] and data["side"]==side and
            abs(abs(float(data["z0_cm"]))-.1123-task["depth_um"]*1e-4)<1e-12,"seed/depth")
    refs=list(rows(str(v)+".ref.csv"))
    require([float(x["ref_cm"]) for x in refs]==[.015,.02,.03],"reference set")
    cfg,_,traces=raw_events(r/("signal_"+side))
    require(not cfg["ions_enabled"] and len(traces)==1 and cfg["dt_ns"]==.25,"signal")
    births=0
    for i,b in enumerate(rows(str(v)+".ionisations.csv")):
        require(int(b["ionisation"])==i and b["event"]=="0" and b["side"]==side,"birth order")
        births+=1
    require(births==int(data["ni"])==int(traces[0]["AB"]["audit"]["ionisation_births"]),"ni")
    if task["task"].endswith("legacy"):
        for f in (v,Path(str(v)+".endpoints.csv"),r/("signal_"+side)/"csv/raw_signal.csv"):
            require(sha(f)==sha(OLD/f.relative_to(r)),"legacy mismatch "+str(f))
        for ext in (".mesh_planes.csv",".ionisations.csv"):
            hist=PILOT/v.relative_to(r)
            require(list(rows(str(v)+ext))==[b for b in rows(str(hist)+ext) if b["event"]=="0"],ext)


def attempt(binary, folder, task, timeout, control=False):
    (folder/"csv").mkdir(parents=True)
    env={k:v for k,v in os.environ.items() if not k.startswith(("P5_","B2B_"))}
    env.update(B2B_SIGNAL_WEIGHTING=str(WEIGHTS),B2B_SIGNAL_ENGINE="binned",P5_RNG_CHECK="1")
    if not control:
        env.update(B2B_PHASE2_DIAGNOSTICS="1",P5_OBSERVE="1")
    side=task["side"]
    mode="mid_drift" if task["task"].endswith("legacy") else "depth"
    run([binary,BASIS,FIELD,side,1,folder/f"csv/validation_{side}.csv",task["seed"],
         mode,"standard",task["depth_um"]/3000],folder,timeout,env)
    if not control:
        check(folder,task)


def receipt(folder):
    return {str(p.relative_to(folder)):sha(p) for p in folder.rglob("*")
            if p.is_file() and p.name!="accepted.json"}


def accepted(job):
    attempts=list(job.glob("try*/accepted.json"))
    require(len(attempts)<=1,"duplicate success")
    if attempts:
        path=attempts[0]
        require(read_json(path)==receipt(path.parent),"changed accepted data")
        return path.parent


def main():
    a=argparse.ArgumentParser(description=__doc__)
    a.add_argument("engine",type=Path)
    a.add_argument("folder",type=Path)
    a.add_argument("--n",type=int,default=1,help="per side, depth and fold")
    a.add_argument("--timeout",type=int,default=300)
    mode=a.add_mutually_exclusive_group()
    mode.add_argument("--smoke",action="store_true")
    mode.add_argument("--near",action="store_true")
    a.add_argument("--execute",action="store_true")
    a.add_argument("--limit",type=int)
    a.add_argument("--retry",action="store_true",help="explicitly select unfinished attempts")
    a.add_argument("--resume",action="store_true")
    args=a.parse_args()
    require(args.timeout>0 and (not args.execute or (args.limit or 0)>0),"execution needs positive --limit")
    binary=engine(args.engine,"single_electron")
    manifest=dict(schema="p5.1",inputs=verify(),engine=sha(args.engine/"engine.sha256"),
                  driver=sha(__file__),tasks=list(tasks(args.n,args.smoke,args.near)),
                  supply="AB",mode="electron_only",birth_export="B2B_PHASE2_DIAGNOSTICS=1",
                  observation="P5_OBSERVE=1",signal="binned",initial_electron_id=0)
    dest=args.folder
    if args.resume:
        require(read_json(dest/"plan.json")==manifest,"different plan or provenance")
    else:
        dest.mkdir()
        write_json(dest/"plan.json",manifest)
    count=0
    with (dest/"lock").open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        for t in manifest["tasks"]:
            job=dest/t["task"]
            if accepted(job) or (job.exists() and not args.retry):
                continue
            count+=1
            if not args.execute:
                continue
            job.mkdir(exist_ok=True)
            folder=job/f"try{len(list(job.glob('try*'))):04d}"
            folder.mkdir()
            print(t,folder,flush=True)
            attempt(binary,folder,t,args.timeout)
            write_json(folder/"accepted.json",receipt(folder))
            if count>=args.limit:
                break
    print("executed" if args.execute else "planned only",count,"of",len(manifest["tasks"]))


if __name__=="__main__":
    main()
