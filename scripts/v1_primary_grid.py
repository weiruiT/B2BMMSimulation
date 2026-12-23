"""Plan or manually run additional independent HEED beam points for V1."""
import argparse
import os
from pathlib import Path
import re
import subprocess
import sys
import math
import json

PROJECT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(PROJECT/"analysis"))
from level1_inputs import BEAMS, load_reference
from response_library import beam_key
from phase2_common import read_json, write_json


def create(args):
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*",args.prefix):
        raise ValueError("Unsafe run prefix")
    if not 0<args.events<2**31 or not 0<args.seed<2**32:
        raise ValueError("Invalid event count or seed")
    old={beam_key(*v[1:]) for v in BEAMS.values()}
    tasks=[]
    seen=set()
    for particle,momentum in (("pi-",args.pion_mev_c),("mu-",args.muon_mev_c)):
        for theta in args.theta_deg:
            for phi in args.phi_deg:
                k=beam_key(particle,momentum,theta,phi)
                if k in old or k in seen:
                    continue
                seen.add(k)
                i=len(tasks)
                tasks.append(dict(run_id=f"{args.prefix}_{i:03d}",particle=k[0],momentum_MeV_c=k[1],
                                  theta_deg=k[2],phi_deg=k[3],events=args.events,seed=args.seed+i))
    if not tasks or tasks[-1]["seed"]>=2**32:
        raise ValueError("Empty plan or seed overflow")
    args.output.parent.mkdir(parents=True,exist_ok=True)
    with args.output.open("x",encoding="utf-8") as f:
        json.dump(dict(schema=1,tasks=tasks),f,indent=2)
    for t in tasks:
        print(t)
    print(f"{len(tasks)} new beam points, {len(tasks)*args.events} HEED tracks; plan only")


def execute(args):
    plan=read_json(args.plan)
    count=0
    if args.limit<=0 or args.timeout<=0:
        raise ValueError("Positive limit and timeout required")
    for t in plan["tasks"]:
        dest=PROJECT/"results/04_primary_ionisation"/t["run_id"]
        if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*",t["run_id"]):
            raise ValueError("Unsafe run ID")
        if not dest.exists():
            if count>=args.limit:
                break
            env=dict(os.environ)
            for x in ("B2B_PRIMARY_X_CM","B2B_PRIMARY_Y_CM"):
                env.pop(x,None)
            env.update(B2B_RUN_ID=t["run_id"],B2B_EVENTS=str(t["events"]),
                B2B_HEED_SEED=str(t["seed"]),B2B_PRIMARY_PARTICLE=t["particle"],
                B2B_MOMENTUM_EV=str(t["momentum_MeV_c"]*1e6),
                B2B_THETA_DEG=str(t["theta_deg"]),B2B_PHI_DEG=str(t["phi_deg"]),
                B2B_PRIMARY_GAP_A_MM="3",B2B_PRIMARY_GAP_B_MM="3",
                B2B_PRIMARY_SIDES="AB",B2B_CONDA_ENV="hep_env",B2B_TIMEOUT=str(args.timeout))
            basis=PROJECT/"field/maps/B2B_3mm"
            if not basis.is_dir():
                basis=Path("/mnt/f/ANSYScleanWork/B2B_MM/fieldmaps/B2B_3mm")
            env["B2B_BASIS"]=str(basis)
            count+=1
            subprocess.run(["bash","scripts/run_primary_heed.sh"],cwd=PROJECT,env=env,check=True)
        info,_,_,_=load_reference(primary_run=t["run_id"])
        s=info["primary_settings"]
        if (beam_key(info["particle"],s["momentum_eV_c"]/1e6,s["theta_deg"],s["phi_deg"])!=
                beam_key(*(t[k] for k in ("particle","momentum_MeV_c","theta_deg","phi_deg")))
                or s["events"]!=t["events"] or s["seed"]!=t["seed"]):
            raise ValueError(f"Existing run does not match plan: {dest}")
        print(f"Accepted {t['run_id']}",flush=True)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest="command",required=True)
    a=sub.add_parser("plan")
    a.add_argument("--output",type=Path,required=True)
    a.add_argument("--prefix",required=True)
    a.add_argument("--theta-deg",nargs="+",type=float,default=[15,30,45,60])
    a.add_argument("--phi-deg",nargs="+",type=float,default=[0,45])
    a.add_argument("--pion-mev-c",type=float,default=350)
    a.add_argument("--muon-mev-c",type=float,default=1000)
    a.add_argument("--events",type=int,default=10000)
    a.add_argument("--seed",type=int,default=2026121601)
    a=sub.add_parser("execute")
    a.add_argument("plan",type=Path)
    a.add_argument("--limit",type=int,default=1)
    a.add_argument("--timeout",type=int,default=1800)
    args=p.parse_args()
    if args.command=="plan": create(args)
    else: execute(args)
