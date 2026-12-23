"""V1 portable empirical response library for the validated Reference work point."""
import argparse
import math
from pathlib import Path
import shutil

import numpy as np

from level1_inputs import BEAMS, REFERENCE, RESULTS, load_reference, load_tracks
from phase2_common import read_json, rows, sha, write_json
from electronics_response import CRRC, TimeGrid
from level1_ion import IonTemplate

SCHEMA = 1
CONDITIONS = ("field_sha256","gas","mesh_V","drift_V_per_cm","speed_cm_per_ns")


def beam_key(particle, momentum_MeV_c, theta_deg, phi_deg):
    p,t,f = map(float,(momentum_MeV_c,theta_deg,phi_deg))
    if (particle not in ("pi-","pi+","mu-","mu+") or not all(map(math.isfinite,(p,t,f)))
            or p<=0 or not 0<=t<90 or not 0<=f<360):
        raise ValueError("Use PID, positive momentum in MeV/c, 0<=theta<90, 0<=phi<360")
    # The azimuth of a normal track is undefined.
    return particle,p,t,0. if t==0 else f


def pack(source, counts, tracks, n):
    """Order by event then side, retaining empty gas slabs and original IDs."""
    counter = np.empty((n,2,3),dtype=np.int64)
    offsets = [0]
    records = []
    for event in range(n):
        for j,s in enumerate("AB"):
            k=event,s
            counter[event,j]=counts[k]
            block=tracks[k]
            records.extend(block)
            offsets.append(offsets[-1]+len(block))
    np.savez_compressed(source, counts=counter, offsets=np.array(offsets,dtype=np.int64),
                        electrons=np.asarray(records,dtype=np.float64).reshape(-1,7))


def build(output, template, extra_runs, allow_pilot=False, include_defaults=True):
    meta = read_json(template)
    if meta["pilot"] and not allow_pilot:
        raise ValueError("Use --allow-pilot explicitly for the exploratory template")
    if meta["complete"]!=meta["planned"]:
        raise ValueError("Template analysis requires all planned histories")
    metrics_path=template.parent/"metrics.csv"
    metrics=list(rows(metrics_path))
    if len(metrics)!=meta["complete"] or len({r["id"] for r in metrics})!=len(metrics):
        raise ValueError("Incomplete/duplicate template metrics")
    if not meta["pilot"]:
        if (not any(r["fold"]=="holdout" for r in metrics)
                or {r["id"] for r in metrics if r["fold"]=="train"}!=set(meta["training"])):
            raise ValueError("Expected independent holdout and matching training IDs")
    output.mkdir(parents=True,exist_ok=False)
    gain=output/"gain.csv"
    shutil.copyfile(REFERENCE/"reference_events.csv",gain)
    shutil.copyfile(template,output/"ion_template.json")
    shutil.copyfile(metrics_path,output/"ion_metrics.csv")
    files={p.name:sha(p) for p in (gain,output/"ion_template.json",output/"ion_metrics.csv")}
    points=[]
    work_point=None
    seen=set()
    candidates=([v[0] for v in BEAMS.values()] if include_defaults else [])+list(extra_runs)
    if not candidates:
        raise ValueError("No primary inputs")
    for index,name in enumerate(dict.fromkeys(candidates)):
        info,bank,events,electrons=load_reference(primary_run=name)
        gain_key=str((REFERENCE/"reference_events.csv").relative_to(RESULTS))
        if files["gain.csv"]!=info["input_sha256"][gain_key]:
            raise ValueError("Copied gain bank differs from the verified input")
        settings=info["primary_settings"]
        point=beam_key(info["particle"],settings["momentum_eV_c"]/1e6,
                       settings["theta_deg"],settings["phi_deg"])
        if point in seen:
            raise ValueError(f"Duplicate beam point {point}; choose one source per beam point")
        seen.add(point)
        current={k:info[k] for k in CONDITIONS}
        if work_point is None:
            work_point=current
            IonTemplate(output/"ion_template.json",work_point,50.,gain)
        if work_point!=current:
            raise ValueError("Reference conditions differ between primary inputs")
        n=settings["events"]
        counts,tracks=load_tracks(events,electrons,settings,set(range(n)))
        name_file=f"primary_{index:03d}.npz"
        pack(output/name_file,counts,tracks,n)
        files[name_file]=sha(output/name_file)
        points.append(dict(particle=point[0],momentum_MeV_c=point[1],theta_deg=point[2],
                           phi_deg=point[3],events=n,file=name_file,source=info))
        print(f"{point}: {n} paired HEED tracks",flush=True)
        del counts,tracks
    # Manifest is the completion marker; a failed build can never be opened.
    manifest=dict(schema=SCHEMA,model="REFERENCE_RESPONSE_LIBRARY_V1",
                  status="PILOT" if meta["pilot"] else "HOLDOUT_ANALYZED",
                  physics_validation="PARTIAL",work_point=work_point,points=points,
                  ion_training=meta["training"],files=files,
                  code_sha256={f:sha(Path(__file__).with_name(f)) for f in
                   ("response_library.py","level1.py","level1_inputs.py","level1_ion.py","electronics_response.py")})
    write_json(output/"manifest.json",manifest)


class ResponseLibrary:
    """Load once; select exact beam conditions; reuse the packed tracks."""
    def __init__(self, path):
        self.path=Path(path)
        self.meta=read_json(self.path/"manifest.json")
        if self.meta["schema"]!=SCHEMA or self.meta["model"]!="REFERENCE_RESPONSE_LIBRARY_V1":
            raise ValueError("Unsupported library schema")
        for name,digest in self.meta["files"].items():
            if Path(name).name!=name or sha(self.path/name)!=digest:
                raise ValueError(f"Library file changed: {name}")
        self.points={}
        for r in self.meta["points"]:
            k=beam_key(*(r[f] for f in ("particle","momentum_MeV_c","theta_deg","phi_deg")))
            if k in self.points:
                raise ValueError("Duplicate beam point")
            self.points[k]=r
        self.bank={"A":[],"B":[]}
        for r in rows(self.path/"gain.csv"):
            self.bank[r["side"]].append((r["run_id"],int(r["event"]),int(r["n_collected"])))
        self.cache={}
        self.ion_cache={}

    def point(self, particle, momentum_MeV_c, theta_deg, phi_deg):
        k=beam_key(particle,momentum_MeV_c,theta_deg,phi_deg)
        if k not in self.points:
            raise ValueError(f"Beam point {k} is absent. Available: {list(self.points)}")
        return self.points[k]

    def tracks(self, point, selected):
        f=point["file"]
        if f not in self.cache:
            with np.load(self.path/f,allow_pickle=False) as data:
                self.cache[f]={k:data[k] for k in ("counts","offsets","electrons")}
        data=self.cache[f]
        n=point["events"]
        c,o,e=(data[k] for k in ("counts","offsets","electrons"))
        if c.shape!=(n,2,3) or o.shape!=(2*n+1,) or o[0]!=0 or o[-1]!=len(e) or np.any(np.diff(o)<0):
            raise ValueError("Invalid packed offsets")
        counts,tracks={},{}
        for i in selected:
            if not 0<=i<n:
                raise ValueError("Source event outside library")
            for j,s in enumerate("AB"):
                counts[i,s]=tuple(map(int,c[i,j]))
                block=e[o[2*i+j]:o[2*i+j+1]]
                if len(block)!=counts[i,s][2]:
                    raise ValueError("Packed count mismatch")
                tracks[i,s]=[(int(r[0]),int(r[1]),*map(float,r[2:])) for r in block]
        return counts,tracks

    def ion_model(self,tau_ns):
        if tau_ns not in self.ion_cache:
            self.ion_cache[tau_ns]=IonTemplate(self.path/"ion_template.json",self.meta["work_point"],
                                             tau_ns,self.path/"gain.csv")
        return self.ion_cache[tau_ns]

    def draw(self, particle, momentum_MeV_c, theta_deg, phi_deg, *, size=1,
             seed=20261215, tau_ns=50., phase_ns=None, source_event=None):
        """Return paired 16-point samples, times, and original HEED IDs.
        Every call uses the given seed. Use a unique seed per independent batch.
        """
        from level1 import schedule, simulate
        point=self.point(particle,momentum_MeV_c,theta_deg,phi_deg)
        ids,phases,rng=schedule(seed,size,point["events"],source_event,phase_ns)
        counts,tracks=self.tracks(point,set(ids.tolist()))
        kernel,grid=CRRC(tau_ns),TimeGrid().time_ns
        ion=self.ion_model(tau_ns)
        amplitude=np.empty((size,3,16))
        times=np.empty((size,16))
        collected=np.empty((size,3),dtype=np.int64)
        ion_count=np.empty_like(collected)
        outside=np.empty_like(collected)
        for i,(source,phase) in enumerate(zip(ids.tolist(),phases.tolist())):
            draws,records,samples,_=simulate(i,source,phase,counts,tracks,
                self.meta["work_point"]["speed_cm_per_ns"],self.bank,rng,kernel,grid,ion)
            data=np.array(samples)
            times[i]=data[:,3]
            amplitude[i]=data[:,4:].T
            collected[i]=[r["n_collected"] for r in records]
            lo,hi=ion.meta["ion_count_range"]
            for j,s in enumerate(("A","B","AB")):
                ni,_=ion.charges([d for d in draws if d.side in s])
                ion_count[i,j]=ni.sum()
                outside[i,j]=np.count_nonzero((ni>0)&((ni<lo)|(ni>hi)))
        return dict(source_event=ids,phase_ns=phases,t_ns=times,amplitude_norm=amplitude,
                    n_collected=collected,ni=ion_count,outside_training_seeds=outside,
                    source_run=point["source"]["primary_run"],library_status=self.meta["status"],
                    channels=("A","B","AB"))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest="command",required=True)
    b=sub.add_parser("build")
    b.add_argument("--output",type=Path,required=True)
    b.add_argument("--ion-template",type=Path,required=True)
    b.add_argument("--primary-run",action="append",default=[],help="Additional completed HEED run ID")
    b.add_argument("--primary-plan",type=Path,help="Include all completed runs in a V1 HEED grid plan")
    b.add_argument("--only-primary",action="store_true",help="Use only explicitly supplied primary runs")
    b.add_argument("--allow-pilot",action="store_true")
    l=sub.add_parser("list")
    l.add_argument("library",type=Path)
    a=sub.add_parser("sample",help="Write standard Level 1 CSV/ROOT output")
    a.add_argument("library",type=Path)
    a.add_argument("--particle",required=True,choices=("pi-","pi+","mu-","mu+"))
    a.add_argument("--momentum-mev-c",type=float,required=True)
    a.add_argument("--theta-deg",type=float,required=True)
    a.add_argument("--phi-deg",type=float,default=0.)
    a.add_argument("--events",type=int,default=1000)
    a.add_argument("--seed",type=int,default=20261215)
    a.add_argument("--tau-ns",type=float,default=50.)
    a.add_argument("--phase-ns",type=float)
    a.add_argument("--source-event",type=int)
    a.add_argument("--output",type=Path,required=True)
    args=p.parse_args()
    if args.command=="build":
        if args.primary_plan:
            tasks=read_json(args.primary_plan)["tasks"]
            for task in tasks:
                info,_,_,_=load_reference(primary_run=task["run_id"])
                settings=info["primary_settings"]
                if (beam_key(info["particle"],settings["momentum_eV_c"]/1e6,
                             settings["theta_deg"],settings["phi_deg"]) !=
                        beam_key(*(task[k] for k in ("particle","momentum_MeV_c","theta_deg","phi_deg")))
                        or settings["events"]!=task["events"] or settings["seed"]!=task["seed"]):
                    raise ValueError(f"HEED plan mismatch: {task['run_id']}")
                args.primary_run.append(task["run_id"])
        build(args.output,args.ion_template,args.primary_run,args.allow_pilot,not args.only_primary)
    elif args.command=="list":
        lib=ResponseLibrary(args.library)
        print(lib.meta["status"],lib.meta["physics_validation"])
        for k,r in lib.points.items():
            print(k,r["events"],r["source"]["primary_run"])
    else:
        from level1 import run
        run(args)


if __name__=="__main__":
    main()
