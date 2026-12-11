#!/usr/bin/env python3
"""Read-only production status and actual ROOT/CSV/JSON acceptance audit."""
import argparse
from collections import Counter
import csv
from datetime import datetime, timezone
import json
from pathlib import Path
import shutil
import sys

PROJECT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(PROJECT))
from scripts.campaign_validation import (CASES, read, inputs, source_counts, check_manifest,
    reference_provenance, inspect_run)
from scripts.run_particle_batches import diagnose_attempt, live_attempts, run_path
from config.result_paths import resolve_existing

def ranges(values):
    out=[]
    for i in sorted(set(values)):
        if out and i==out[-1][1]+1:out[-1][1]=i
        else:out.append([i,i])
    return out

def run_bytes(run,seen):
    logical=allocated=0
    if run.is_dir():
        for f in run.rglob("*"):
            if f.is_symlink() or not f.is_file():continue
            try:s=f.stat()
            except FileNotFoundError:continue # live worker may replace a status file
            logical+=s.st_size
            key=(s.st_dev,s.st_ino)
            if key not in seen:allocated+=s.st_blocks*512;seen.add(key)
    return logical,allocated

def report(manifest, pilots=(), through=None, deep=False, metadata_only=False, measure_disk=True):
    plan=read(manifest);check_manifest(plan)
    primary=resolve_existing(plan["primary"]);gas=resolve_existing(plan["gas"])
    if any(plan[k]!=v for k,v in inputs(primary,gas).items()):raise ValueError("Frozen source hashes differ")
    source=source_counts(primary)
    tasks=plan["tasks"]
    live=live_attempts(a["run_id"] for t in tasks for a in t["attempts"])
    accepted=[(resolve_existing(t["accepted_run"]),t,False) for t in tasks if t["accepted_run"]]
    ref=plan.get("reference_provenance") or (reference_provenance(accepted[0][0]) if accepted else None)
    for run in pilots:
        m=read(run/"run_parameters.json")
        accepted.append((run,{"start_event":m["start_event"],"events":m["events"],"case":m["active_sides"]},True))
    done={s:set() for s in CASES};errors=[];checks=[];disk_seen=set();total_logical=total_allocated=0
    known_completed=sum(not pilot for _,_,pilot in accepted)
    accepted_transport=accepted_seed_count=accepted_bytes=0
    accepted_run_bytes=0
    for i,(run,t,pilot) in enumerate(accepted,1):
        try:
            result=inspect_run(run,t,plan,source,ref,not metadata_only,deep)
            ids=set(range(t["start_event"],t["start_event"]+t["events"]))
            if done[t["case"]]&ids:raise ValueError("Duplicate accepted event range, including independent pilots")
            done[t["case"]].update(ids)
            result.update(run=str(run),case=t["case"],start_event=t["start_event"],pilot=pilot)
            checks.append(result)
            accepted_transport+=result["elapsed_s"] or 0;accepted_seed_count+=result["transported"]
            if measure_disk:
                logical,allocated=run_bytes(run,disk_seen);total_logical+=logical;total_allocated+=allocated
                accepted_run_bytes+=logical
                accepted_bytes+=sum(x.stat().st_size for x in (run/"csv").glob("*.csv"))+(run/"root/muon_response.root").stat().st_size
        except (OSError,ValueError,KeyError,RuntimeError) as e:
            errors.append({"run":str(run),"case":t["case"],"start_event":t["start_event"],"error":str(e)})
        if i%100==0:print(f"Checked {i}/{len(accepted)} accepted/pilot runs",file=sys.stderr,flush=True)
    common=set.intersection(*(v for v in done.values()))
    full_lo=min([plan["start_event"],*(t["start_event"] for _,t,p in accepted if p)])
    full_hi=plan["start_event"]+plan["events"]-1
    hi=full_hi if through is None else min(full_hi,through)
    if hi<full_lo:raise ValueError("Selected event range is empty")
    selected=set(range(full_lo,hi+1));selected_common=sorted(common & selected)
    attempted_wall_s=0;unknown_wall=0;live_wall_s=0;records=[];failures=Counter();counts=Counter()
    for t in tasks:
        for a in t["attempts"]:
            rid=a["run_id"];run=run_path(rid)
            diag=diagnose_attempt(a,run);state=a["status"]
            if rid in live:state="running"
            elif state=="running":
                try:actual=read(run/"run_status.json")["status"]
                except (OSError,ValueError,KeyError):actual=None
                state="completed_unaccepted" if actual=="completed" else "failed" if actual=="failed" else "interrupted"
            counts[state]+=1
            if state in ("failed","interrupted"):failures[diag["failure_reason"] or state]+=1
            wall=a.get("wall_s")
            if wall is not None:attempted_wall_s+=wall
            else:unknown_wall+=1
            active_seconds=None
            if state=="running" and a.get("started_at_utc"):
                active_seconds=max(0.,(datetime.now(timezone.utc)-datetime.fromisoformat(a["started_at_utc"])).total_seconds())
                live_wall_s+=active_seconds
            timeout=a.get("timeout_s");timeout_source="attempt" if timeout is not None else None
            if timeout is None and (run/"run_parameters.json").is_file():
                timeout=read(run/"run_parameters.json").get("timeout_s");timeout_source="run_parameters" if timeout is not None else None
            if measure_disk and not (t["accepted_run"] and Path(t["accepted_run"]).name==rid):
                logical,allocated=run_bytes(run,disk_seen);total_logical+=logical;total_allocated+=allocated
            records.append({"event":t["start_event"],"events":t["events"],"case":t["case"],"run_id":rid,
                            "manifest_status":a["status"],"observed_status":state,**diag,
                            "timeout_s":timeout,"timeout_source":timeout_source,"observed_timeout_s":a.get("observed_timeout_s"),
                            "timeout_confirmed":a.get("timeout_confirmed"),"wall_s":wall,"active_wall_s":active_seconds,
                            "pids":live.get(rid,[]),"accepted":bool(t["accepted_run"] and Path(t["accepted_run"]).name==rid)})
    if measure_disk:
        logical,allocated=run_bytes(manifest.parent,disk_seen);total_logical+=logical;total_allocated+=allocated
    missing={s:sorted(selected-done[s]) for s in CASES}
    full_missing={s:sorted(set(range(full_lo,full_hi+1))-done[s]) for s in CASES}
    tasks_by_key={(i,t["case"]):t for t in tasks for i in range(t["start_event"],t["start_event"]+t["events"])}
    incomplete=[]
    latest={(r["event"],r["case"]):r for r in records}
    for i in sorted(selected-set(selected_common)):
        cases=[s for s in CASES if i not in done[s]]
        incomplete.append({"event":i,"missing_cases":cases,
                           "A_primary":source[i,"A"]["n_electrons"],"B_primary":source[i,"B"]["n_electrons"],
                           "attempt_counts":{s:len(tasks_by_key.get((i,s),{}).get("attempts",[])) for s in cases},
                           "last_attempt":{s:({k:latest[i,s][k] for k in ("run_id","observed_status","failure_reason","stage","exit_code","timeout_s","wall_s")} if (i,s) in latest else {"observed_status":"not_started"}) for s in cases}})
    def remaining(m):
        n=sum(source[i,side]["n_inside"] for case,ids in m.items() for i in ids for side in case)
        return {"remaining_case_events":sum(len(v) for v in m.values()),"expected_initial_transports":n,
                "estimated_process_hours":accepted_transport/accepted_seed_count*n/3600 if accepted_seed_count else None,
                "estimated_csv_root_bytes":accepted_bytes/accepted_seed_count*n if accepted_seed_count and measure_disk else None}
    disk=shutil.disk_usage(PROJECT)
    accepted_totals={s:{k:sum(r[k] for r in checks if r["case"]==s) for k in ("events","source_electrons","source_electrons_active","transported","endpoints","collected")} for s in CASES}
    return {"manifest":str(manifest),"manifest_accepted_tasks":known_completed,
            "manifest_planned_tasks":len(tasks),"verified_case_events_including_pilots":{s:len(v) for s,v in done.items()},
            "verified_common_events_including_pilots":len(common),"common_event_ids":sorted(common),
            "complete_ranges":ranges(common),"selected_range":[full_lo,hi],"selection_common_event_ids":selected_common,
            "selected_case_counts":{s:len(v & selected) for s,v in done.items()},
            "selected_complete_ranges":ranges(selected_common),"selected_missing_ranges_by_case":{s:ranges(v) for s,v in missing.items()},
            "selected_incomplete_events":incomplete,"full_missing_ranges_by_case":{s:ranges(v) for s,v in full_missing.items()},
            "attempt_state_counts":dict(counts),"attempt_failure_reasons":dict(failures),
            "retry_attempts":sum(max(0,len(t["attempts"])-1) for t in tasks),
            "not_started_tasks":sum(not t["attempts"] for t in tasks),
            "attempts":records,"live_workers":live,"accepted_checks":checks,"accepted_totals_by_case":accepted_totals,"errors":errors,
            "validation_level":"metadata_and_csv_no_root" if metadata_only else "ROOT_counts_and_terminal_flag_scan" if deep else "ROOT_counts_and_seed_event_readback",
            "cost":{"known_attempt_wall_s_sum":attempted_wall_s,"attempts_without_wall_s":unknown_wall,"live_attempt_wall_s_sum_known":live_wall_s,
                    "accepted_transport_process_wall_s_sum":accepted_transport,"accepted_transported_electrons":accepted_seed_count,
                    "observed_seconds_per_transport_seed":accepted_transport/accepted_seed_count if accepted_seed_count else None,
                    "disk_run_logical_bytes":total_logical if measure_disk else None,"disk_allocated_bytes_deduplicated":total_allocated if measure_disk else None,
                    "accepted_run_logical_bytes":accepted_run_bytes if measure_disk else None,"accepted_csv_root_bytes":accepted_bytes if measure_disk else None,
                    "filesystem_free_bytes":disk.free,"selected_remaining":remaining(missing),"full_remaining":remaining(full_missing),
                    "note":"Sum of concurrent process wall times, not elapsed campaign clock or measured CPU hours; cost extrapolation from observed accepted seed throughput, no guarantee for heavy tails or retries. Allocated bytes exclude symlink targets."}}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--manifest",required=True,type=Path);p.add_argument("--pilot-runs",nargs="*",type=resolve_existing,default=[])
    p.add_argument("--through-event",type=int);p.add_argument("--deep-root",action="store_true")
    p.add_argument("--metadata-only",action="store_true",help="Skip actual ROOT readback (not full acceptance)")
    p.add_argument("--no-disk-walk",action="store_true");p.add_argument("--output",type=Path)
    a=p.parse_args()
    if a.deep_root and a.metadata_only:p.error("Choose actual ROOT or metadata-only")
    out=report(a.manifest,a.pilot_runs,a.through_event,a.deep_root,a.metadata_only,not a.no_disk_walk)
    print("Manifest tasks accepted/planned:",out["manifest_accepted_tasks"],"/",out["manifest_planned_tasks"])
    print("Verified case-event counts (incl. pilots):",out["verified_case_events_including_pilots"])
    print("Verified common events:",out["verified_common_events_including_pilots"],"ranges:",out["complete_ranges"])
    print("Selected through range",out["selected_range"],"common",len(out["selection_common_event_ids"]))
    print("Selected missing ranges A/B/AB:",out["selected_missing_ranges_by_case"])
    print("Attempt status",out["attempt_state_counts"],"failure reasons",out["attempt_failure_reasons"])
    print("Retries",out["retry_attempts"],"not started tasks",out["not_started_tasks"],"live",out["live_workers"])
    print("Cost:",json.dumps(out["cost"],ensure_ascii=False,indent=2))
    if a.output:
        a.output.mkdir(parents=True,exist_ok=False)
        (a.output/"campaign_status.json").write_text(json.dumps(out,allow_nan=False,indent=2)+"\n",encoding="utf-8")
        with (a.output/"attempts.csv").open("w",newline="") as f:
            w=csv.DictWriter(f,fieldnames=list(out["attempts"][0]) if out["attempts"] else ["run_id"]);w.writeheader();w.writerows(out["attempts"])
        with (a.output/"incomplete_events.csv").open("w",newline="") as f:
            w=csv.DictWriter(f,fieldnames=["event","missing_cases","A_primary","B_primary","attempt_counts","last_attempt"]);w.writeheader();w.writerows(out["selected_incomplete_events"])
    print("Errors:",out["errors"])
    return bool(out["errors"])

if __name__=="__main__":sys.exit(main())
