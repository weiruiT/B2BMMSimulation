#!/usr/bin/env python3
"""Plan/resume contiguous frozen-source particle response batches without overwriting attempts."""
import argparse
from concurrent.futures import ThreadPoolExecutor, FIRST_COMPLETED, wait
from contextlib import contextmanager
from datetime import datetime, timezone
import fcntl
import json
import os
from pathlib import Path
import re
import subprocess
import sys
import threading
import time

PROJECT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(PROJECT))
from config.result_paths import resolve_existing,MUON,run_id_exists
from scripts.campaign_validation import (inputs, read, source_counts, check_manifest,
    inspect_run, reference_provenance, check_current_reference, CASES)
from scripts.campaign_progress import ProgressLedger, ProgressDisplay, VerificationDisplay

def write(p,d):
    q=p.with_suffix(".tmp")
    with q.open("w",encoding="utf-8") as f:
        f.write(json.dumps(d,indent=2,allow_nan=False)+"\n");f.flush();os.fsync(f.fileno())
    q.replace(p)

@contextmanager
def manifest_lock(path):
    """Persistent lock inode; OS releases flock when controller exits."""
    path=path.resolve()
    path.parent.mkdir(parents=True,exist_ok=True)
    with path.with_name(path.name+".lock").open("a+") as f:
        try:fcntl.flock(f.fileno(),fcntl.LOCK_EX|fcntl.LOCK_NB)
        except BlockingIOError:raise RuntimeError(f"Another producer holds {path.name}.lock") from None
        f.seek(0);f.truncate();f.write(f"controller_pid={os.getpid()}\n");f.flush()
        try:yield
        finally:fcntl.flock(f.fileno(),fcntl.LOCK_UN)

def now():return datetime.now(timezone.utc).isoformat()
def run_path(rid):return PROJECT/"results"/MUON/rid

def live_attempts(ids):
    """Match actual child identity, not a recycled PID from old manifests.

    Shell descendants inherit B2B_RUN_ID, including timeout and the native
    avalanche. A killed controller can leave either of these running.
    """
    wanted=set(ids);found={}
    if not wanted:return found
    for p in Path("/proc").iterdir():
        if not p.name.isdigit():continue
        try:
            entries=(p/"environ").read_bytes().split(b"\0")
            for e in entries:
                if e.startswith(b"B2B_RUN_ID="):
                    rid=e.split(b"=",1)[1].decode(errors="replace")
                    if rid in wanted:found.setdefault(rid,[]).append(int(p.name))
        except (OSError,ProcessLookupError):pass
    return found

def diagnose_attempt(attempt,run):
    try:st=read(run/"run_status.json")
    except (OSError,ValueError):st={}
    code=attempt.get("exit_code")
    if code is None:code=st.get("exit_code")
    stage=st.get("stage",attempt.get("stage"))
    if attempt.get("status")=="completed":reason=None
    elif stage=="environment":reason="environment_initialization"
    elif stage=="transport" and code==124:reason="transport_timeout"
    elif code in (130,143,-2,-15) or attempt.get("status")=="interrupted":reason="interrupted"
    elif stage=="transport":reason="transport_error"
    elif attempt.get("failure_reason"):reason=attempt["failure_reason"]
    elif stage:reason=stage+"_failure"
    else:reason="unknown_or_launch_failure"
    return {"stage":stage,"exit_code":code,"failure_reason":reason}

def observed_timeout(run):
    try:return read(run/"run_parameters.json").get("timeout_s")
    except (OSError,ValueError):return None

def validate_controller_environment():
    # Fail before scheduling hundreds of tasks if PyROOT cannot be imported
    # from the active environment. The runner separately probes Garfield.
    import ROOT
    if not ROOT.gROOT.GetVersion():raise RuntimeError("PyROOT initialization failed")

def parse_task(value):
    match=re.fullmatch(r"(\d+):(A|B|AB)",value.upper())
    if not match:raise argparse.ArgumentTypeError("Use EVENT:A, EVENT:B or EVENT:AB")
    return int(match[1]),match[2]

def select_pending(plan,through_event=None,exact=None,max_new=0):
    if through_event is not None and through_event<0:raise ValueError("Last event must be nonnegative")
    if max_new<0:raise ValueError("Max new must be nonnegative")
    exact=set(exact or [])
    pending=[];matched=set()
    for t in plan["tasks"]:
        ids={(i,t["case"]) for i in range(t["start_event"],t["start_event"]+t["events"])}
        if exact:
            hits=ids & exact
            if not hits:continue
            if hits!=ids:raise ValueError("Cannot split an existing multi-event task; select its entire range")
            matched.update(hits)
        if through_event is not None and t["start_event"]+t["events"]-1>through_event:
            if exact:raise ValueError("Exact task conflicts with --through-event")
            continue
        if not t["accepted_run"]:pending.append(t)
    if exact-matched:raise ValueError(f"Unplanned exact task(s): {sorted(exact-matched)}")
    return pending[:max_new] if max_new else pending

def make_plan(primary,gas,ident,start,count,batch,seed,hv,ed,timeout,raw_terminals):
    if not re.fullmatch(r"[A-Za-z0-9][A-Za-z0-9_.-]*",ident) or min(count,batch,seed,timeout)<1 or start<0 or seed>2**32-1 or hv<=0 or ed<=0:
        raise ValueError("Invalid plan")
    if read(primary/"run_status.json")["status"]!="completed" or read(gas/"run_status.json")["status"]!="completed":
        raise ValueError("Incomplete source")
    cfg=read(primary/"primary_settings.json")
    if cfg["sides"]!="AB" or start+count>cfg["events"]:raise ValueError("Invalid common frozen event range")
    tasks=[{"start_event":i,"events":min(batch,start+count-i),"case":s,"attempts":[],"accepted_run":None}
           for i in range(start,start+count,batch) for s in ("A","B","AB")]
    return {"campaign":ident,"primary":str(primary),"gas":str(gas),"incident_particle":cfg.get("particle","mu-"),
            "momentum_eV_c":cfg["momentum_eV_c"],"start_event":start,"events":count,"batch_size":batch,"seed":seed,
            "HV_V":hv,"Ed_Vcm":ed,"timeout_s":timeout,"raw_arrivals":True,"raw_terminals":raw_terminals,
            **inputs(primary,gas),"tasks":tasks,"note":"Unfiltered contiguous event IDs; retry an incomplete range using a fresh run ID; only accepted completed attempts count."}

def valid_run(run,task,manifest,source=None,ref=None,root_check=True,on_error=None):
    try:
        inspect_run(run,task,manifest,source,ref,root_check)
        return True
    except (OSError,ValueError,KeyError,RuntimeError) as e:
        message=f"Acceptance failed: {run}: {e}"
        if on_error is None:print(message,file=sys.stderr)
        else:on_error(message)
        return False

def run_tasks(path,d,workers,max_new,attempt_timeout=None,through_event=None,exact=None,locked=False,
              progress_mode="auto",progress_detail=False):
    if not locked:
        with manifest_lock(path):
            if path.exists() and read(path)!=d:raise RuntimeError("Manifest changed before acquiring lock; reload")
            return run_tasks(path,d,workers,max_new,attempt_timeout,through_event,exact,True,progress_mode,progress_detail)
    primary=resolve_existing(d["primary"]);gas=resolve_existing(d["gas"])
    if any(d[k]!=v for k,v in inputs(primary,gas).items()):raise ValueError("Frozen inputs changed")
    check_manifest(d);source=source_counts(primary);validate_controller_environment()
    if not 1<=workers<=12 or max_new<0:raise ValueError("Choose 1..12 workers and nonnegative task cap")
    if attempt_timeout is not None and attempt_timeout<1:raise ValueError("Attempt timeout must be positive")
    if through_event is not None and through_event<0:raise ValueError("Last event must be nonnegative")
    timeout_s=d["timeout_s"] if attempt_timeout is None else attempt_timeout
    accepted=[t for t in d["tasks"] if t["accepted_run"]]
    ref=d.get("reference_provenance")
    if ref is None and accepted:ref=reference_provenance(resolve_existing(accepted[0]["accepted_run"]))
    basis=check_current_reference(ref) if ref else None
    live=live_attempts(a["run_id"] for task in d["tasks"] for a in task["attempts"])
    if live:raise RuntimeError(f"Existing worker(s) for this campaign: {live}; wait for them to exit")
    print(f"Verifying {len(accepted)} previously accepted runs (ROOT/CSV/JSON)",flush=True)
    checked=0
    with VerificationDisplay(len(accepted),progress_mode) as verification:
        for task in d["tasks"]:
            if task["accepted_run"]:
                if not valid_run(resolve_existing(task["accepted_run"]),task,d,source,ref):
                    raise ValueError("Accepted batch no longer matches manifest; do not silently recompute")
                checked+=1;verification.update(checked)
                continue
            # Recover a finished orphan even if its controller stopped before
            # publishing acceptance. Retain every earlier failed attempt.
            for attempt in reversed(task["attempts"]):
                r=run_path(attempt["run_id"])
                try:st=read(r/"run_status.json")
                except (OSError,ValueError):st={}
                if st.get("status")=="completed":
                    actual_timeout=observed_timeout(r)
                    if (attempt.get("timeout_s") is None or actual_timeout==attempt["timeout_s"]) and valid_run(r,task,d,source,ref):
                        attempt.update(status="completed",exit_code=0,recovered=True,observed_timeout_s=actual_timeout,
                                       timeout_confirmed=(actual_timeout==attempt["timeout_s"]) if attempt.get("timeout_s") is not None else None)
                        task["accepted_run"]=str(r);break
                if attempt["status"]=="running":
                    attempt["status"]="failed" if st.get("status") in ("failed","completed") else "interrupted"
                    attempt.update(diagnose_attempt(attempt,r))
    if ref:d["reference_provenance"]=ref
    pending=select_pending(d,through_event,exact,max_new)
    write(path,d)
    print(f"Selected {len(pending)} new attempts, transport timeout {timeout_s}s",flush=True)
    lock=threading.Lock()
    stop_launching=threading.Event()
    ledger=ProgressLedger(d,pending,through_event)
    def work(task):
        with lock:
            if stop_launching.is_set():
                ledger.skipped(task)
                return None
            attempt_no=len(task["attempts"])+1
            rid=f"{d['campaign']}_{task['case']}_e{task['start_event']}_n{task['events']}_a{attempt_no}"
            while run_id_exists(rid) or (path.parent/f"{rid}.log").exists():
                attempt_no+=1
                rid=f"{d['campaign']}_{task['case']}_e{task['start_event']}_n{task['events']}_a{attempt_no}"
            attempt={"run_id":rid,"status":"running","pid":None,"timeout_s":timeout_s,"started_at_utc":now(),"exit_code":None,"wall_s":None}
            task["attempts"].append(attempt);write(path,d)
            ledger.started(task,attempt)
        env=dict(os.environ,B2B_PRIMARY_RUN=str(primary),B2B_GAS_RUN=str(gas),B2B_RUN_ID=rid,
                 B2B_MUON_START_EVENT=str(task["start_event"]),B2B_EVENTS=str(task["events"]),B2B_ACTIVE_SIDES=task["case"],
                 B2B_MUON_SEED=str(d["seed"]),B2B_HV_A=str(d["HV_V"]),B2B_HV_B=str(d["HV_V"]),B2B_ED_A=str(d["Ed_Vcm"]),B2B_ED_B=str(d["Ed_Vcm"]),
                 B2B_OFF_HV="0",B2B_OFF_ED="0",B2B_TIMEOUT=str(timeout_s),B2B_MUON_ARRIVALS="1" if d["raw_arrivals"] else "0",B2B_PARTICLE_ENDPOINTS="1" if d["raw_terminals"] else "0")
        if basis:
            env["B2B_BASIS"]=str(basis);env["B2B_DEFAULTS_FILE"]=str(PROJECT/"config/defaults.env")
        start=time.monotonic()
        code=None;launch_error=None
        try:
            with (path.parent/f"{rid}.log").open("x") as log:
                try:proc=subprocess.Popen(["bash","scripts/run_muon_response.sh"],cwd=PROJECT,env=env,stdout=log,stderr=subprocess.STDOUT)
                except OSError as e:
                    launch_error=str(e);log.write(launch_error+"\n")
                else:
                    with lock:attempt["pid"]=proc.pid;write(path,d)
                    code=proc.wait()
        except OSError as e:launch_error=str(e)
        run=run_path(rid)
        with lock:
            # ROOT checks are serialized (ROOT's global state is not a
            # worker-thread-safe API). The native transport remains parallel.
            attempt.update(exit_code=code,wall_s=time.monotonic()-start,finished_at_utc=now())
            actual_timeout=observed_timeout(run)
            attempt["observed_timeout_s"]=actual_timeout
            attempt["timeout_confirmed"]=actual_timeout==timeout_s if actual_timeout is not None else None
            acceptance_errors=[]
            ok=code==0 and actual_timeout==timeout_s and valid_run(
                run,task,d,source,d.get("reference_provenance",ref),on_error=acceptance_errors.append)
            if acceptance_errors:
                # Keep independent acceptance diagnostics with the subprocess log.
                try:
                    with (path.parent/f"{rid}.log").open("a",encoding="utf-8") as log:
                        for message in acceptance_errors:log.write(message+"\n")
                except OSError:pass
            attempt["status"]="completed" if ok else "interrupted" if code in (130,143,-2,-15) else "failed"
            if launch_error:attempt.update(failure_reason="launch_failure",launch_error=launch_error)
            elif code==0 and actual_timeout!=timeout_s:attempt["failure_reason"]="timeout_metadata_mismatch"
            elif code==0 and not ok:attempt["failure_reason"]="acceptance_failure"
            attempt.update(diagnose_attempt(attempt,run))
            if ok:
                task["accepted_run"]=str(run)
                if d.get("reference_provenance") is None:
                    d["reference_provenance"]=reference_provenance(run)
            elif attempt["failure_reason"] in ("environment_initialization","launch_failure","acceptance_failure","timeout_metadata_mismatch"):
                stop_launching.set()
            write(path,d)
            ledger.finished(task,attempt["status"])
        return attempt["status"]=="completed"

    # Worker threads never draw the terminal. Timed waits keep the display
    # live during long native avalanches even when no future has finished.
    ok=[]
    interrupted=False
    with ProgressDisplay(ledger,progress_mode,progress_detail,source,run_path,workers) as display:
        with ThreadPoolExecutor(max_workers=workers) as executor:
            remaining={executor.submit(work,t):t for t in pending}
            try:
                while remaining:
                    try:
                        done,_=wait(remaining,timeout=1.,return_when=FIRST_COMPLETED)
                        for future in done:
                            task=remaining.pop(future)
                            result=future.result()
                            ok.append(result)
                            if result is False:
                                attempt=task["attempts"][-1]
                                display.message(f"{attempt['run_id']} {attempt['status']}: "
                                                f"{attempt.get('failure_reason')}; log={path.parent/ (attempt['run_id']+'.log')}")
                        display.update()
                    except KeyboardInterrupt:
                        # No queued task may launch after the first interrupt.
                        # Keep the manifest lock until current workers finish.
                        if not interrupted:
                            interrupted=True
                            stop_launching.set()
                            display.message("Controller interrupted; waiting for active workers to record status.")
                        for future,task in list(remaining.items()):
                            if future.cancel():
                                ledger.skipped(task)
                                remaining.pop(future)
                                ok.append(None)
            except BaseException:
                stop_launching.set()
                for future,task in remaining.items():
                    if future.cancel():ledger.skipped(task)
                raise
        if interrupted:raise KeyboardInterrupt
    final=ledger.snapshot()
    print("New tasks accepted",final["succeeded"],"failed",final["failed"],
          "interrupted",final["interrupted"],"not launched",final["skipped"],flush=True)
    return all(v is True for v in ok)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--manifest",required=True,type=Path);p.add_argument("--resume",action="store_true")
    p.add_argument("--primary",type=resolve_existing);p.add_argument("--gas",type=resolve_existing);p.add_argument("--campaign")
    p.add_argument("--start",type=int,default=0);p.add_argument("--events",type=int,default=1)
    p.add_argument("--batch-size",type=int,default=1);p.add_argument("--seed",type=int,default=2026120521)
    p.add_argument("--hv",type=float,default=760);p.add_argument("--ed",type=float,default=3500);p.add_argument("--timeout",type=int,default=7200)
    p.add_argument("--raw-terminals",action="store_true");p.add_argument("--workers",type=int,default=3)
    p.add_argument("--max-new",type=int,default=3,help="Limit new attempts (0=all); plan remains complete")
    p.add_argument("--attempt-timeout",type=int,help="Transport timeout in seconds for newly launched attempts only; record it per attempt")
    p.add_argument("--through-event",type=int,help="Execute only batches ending at or before this inclusive source event ID")
    p.add_argument("--task",type=parse_task,action="append",help="Exact planned EVENT:CASE; repeat for several missing tasks")
    p.add_argument("--progress",choices=("auto","bar","plain"),default="auto",
                   help="Terminal progress: detect TTY, force tqdm, or periodic plain text")
    p.add_argument("--progress-detail",action="store_true",
                   help="Show each active event range, supply mode, pipeline stage, elapsed time, transport timeout and processed seed rows")
    p.add_argument("--execute",action="store_true");a=p.parse_args()
    if a.resume:
        if a.primary or a.gas or a.campaign:p.error("Resume uses immutable manifest parameters")
        if a.execute:
            with manifest_lock(a.manifest):
                d=read(a.manifest)
                return 0 if run_tasks(a.manifest,d,a.workers,a.max_new,a.attempt_timeout,a.through_event,a.task,True,a.progress,a.progress_detail) else 1
        d=read(a.manifest);check_manifest(d)
        chosen=select_pending(d,a.through_event,a.task,a.max_new)
        print("Preview (no production, manifest unchanged):",len(chosen),"new tasks")
        for t in chosen[:50]:print(t["start_event"],t["events"],t["case"])
        return 0
    else:
        if not a.primary or not a.gas or not a.campaign:p.error("New plan needs primary, gas, campaign")
        if a.manifest.exists():raise FileExistsError(a.manifest)
        d=make_plan(a.primary,a.gas,a.campaign,a.start,a.events,a.batch_size,a.seed,a.hv,a.ed,a.timeout,a.raw_terminals)
        with manifest_lock(a.manifest):
            if a.manifest.exists():raise FileExistsError(a.manifest)
            write(a.manifest,d)
            if a.execute:return 0 if run_tasks(a.manifest,d,a.workers,a.max_new,a.attempt_timeout,a.through_event,a.task,True,a.progress,a.progress_detail) else 1
    print("Planned",len(d["tasks"]),"case/range tasks; no simulation started")
    return 0
if __name__=="__main__":sys.exit(main())
