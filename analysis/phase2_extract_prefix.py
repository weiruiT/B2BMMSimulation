#!/usr/bin/env python3
"""Analyze a fully written prefix of a cost-limited response run.

Never regards incomplete events as zero responses. Parent raw files remain
untouched; only verified complete CSV rows enter a separate derived run.
"""
import argparse
import csv
import time
from collections import Counter
from pathlib import Path
from phase2_common import rows,read_json,write_json,sha,resolve_existing
from phase2_muon import analyze

def complete_rows(path,start,count):
    # An active ofstream may end on a partial line. A complete prefix may be
    # extracted only after all expected seed rows and all endpoint counts exist.
    with path.open("r",encoding="utf-8",newline="") as f:
        def lines():
            for line in f:
                if not line.endswith("\n"):break
                yield line
        r=csv.DictReader(lines()); selected=[]
        if r.fieldnames is None:raise ValueError(f"Missing complete header: {path}")
        for row in r:
            if None in row or None in row.values():raise ValueError(f"Invalid complete row in {path}")
            event=int(row["event"])
            if start<=event<start+count:selected.append(row)
            if event>=start+count:break
        return r.fieldnames,selected

def extract(parent,out,count):
    meta=read_json(parent/"run_parameters.json")
    start=meta["start_event"];src=resolve_existing(meta["primary_run"])
    if count<1 or count>meta["events"]:raise ValueError("Invalid prefix length")
    key=lambda r:(int(r["event"]),r["side"],int(r["cluster"]),int(r["electron"]))
    expected={key(r) for r in rows(src/"csv/primary_electrons.csv") if start<=int(r["event"])<start+count}
    fields,rs=complete_rows(parent/"csv/electron_transport.csv",start,count)
    if {key(r) for r in rs}!=expected or len(rs)!=len(expected):
        raise ValueError("Prefix electron rows are not all present; no output written")
    tables=[("electron_transport.csv",fields,rs)]
    arrivals=[];raw=meta.get("raw_arrivals_requested",True);raw_end=meta.get("raw_endpoints_requested",False)
    # An incomplete prefix needs independently verifiable endpoint evidence,
    # not only a source-row count. Terminal table can replace arrival table.
    if not raw and not raw_end:raise ValueError("Cannot certify prefix without raw arrivals or terminals")
    if raw:
        af,arrivals=complete_rows(parent/"csv/collected_arrivals.csv",start,count)
        endpoints={(key(r),int(r["endpoint"])) for r in arrivals}
        tally=Counter(key(r) for r in arrivals)
        if len(endpoints)!=len(arrivals) or any(k not in expected for k in tally) or any(tally[key(r)]!=int(r["n_collected"]) for r in rs):
            raise ValueError("Incomplete/duplicate prefix arrival rows; no output written")
        tables.append(("collected_arrivals.csv",af,arrivals))
    if raw_end:
        ef,ends=complete_rows(parent/"csv/electron_endpoints.csv",start,count)
        tally=Counter(key(r) for r in ends);hits=Counter(key(r) for r in ends if int(r["collected"]))
        if len({(key(r),int(r["endpoint"])) for r in ends})!=len(ends) or any(k not in expected for k in tally) or any(tally[key(r)]!=int(r["n_endpoints"]) or hits[key(r)]!=int(r["n_collected"]) for r in rs):
            raise ValueError("Incomplete/duplicate prefix terminal rows; no output written")
        tables.append(("electron_endpoints.csv",ef,ends))
    out.mkdir(parents=True,exist_ok=False);(out/"csv").mkdir();(out/"root").mkdir()
    for fname,header,data in tables:
        with (out/"csv"/fname).open("w",newline="") as f:
            writer=csv.DictWriter(f,fieldnames=header);writer.writeheader();writer.writerows(data)
    original=meta.copy()
    meta.update({"run_id":out.name,"events":count,"parent_run":str(parent.resolve()),"parent_requested_events":original["events"],
                 "parent_run_parameters_sha256":sha(parent/"run_parameters.json"),"prefix_scope":"Fully written matching prefix; not a new simulation. Parent may be incomplete. Runtime of prefix unavailable; observed upper bound includes transport after prefix.",
                 "elapsed_wall_upper_bound_s":time.time()-(parent/"run_parameters.json").stat().st_mtime,
                 "derived_csv_sha256":{f:sha(out/"csv"/f) for f,_,_ in tables}})
    write_json(out/"run_parameters.json",meta)
    write_json(out/"response_settings.json",{"start_event":start,"events":count,"active_sides":meta["active_sides"],"seed":meta["seed"],"source_electrons":len(rs),"transported_electrons":sum(int(r["transported"]) for r in rs),"elapsed_s":None,"raw_arrivals":raw,"raw_endpoints":raw_end,"derived_prefix":True})
    write_json(out/"run_status.json",{"status":"running","stage":"prefix_analysis"})
    try:
        analyze(out)
    except Exception:
        write_json(out/"run_status.json",{"status":"failed","stage":"prefix_analysis"});raise
    write_json(out/"run_status.json",{"status":"completed","scope":"verified_complete_event_prefix","events":count,"parent_run":parent.name})
    print(f"Analyzed {count} complete event(s) from {parent.name}, {len(rs)} initial electron rows and {len(arrivals)} collected endpoint rows.")

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--parent",required=True,type=resolve_existing);p.add_argument("--output",required=True,type=Path);p.add_argument("--count",type=int,default=1);a=p.parse_args()
    extract(a.parent,a.output,a.count)
