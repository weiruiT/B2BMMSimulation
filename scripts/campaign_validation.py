"""Read-only checks of frozen-source response runs, shared by scheduling and status.

Raw endpoint CSVs were fully checked by phase2_muon when written. Here the
small event/seed CSVs are independently summed and matched to the actual
ROOT trees, including raw endpoint entry counts. Optional deep ROOT mode
also scans the terminal collection flag (without reading huge CSVs again).
"""
import csv
import hashlib
import json
from collections import defaultdict
from pathlib import Path
import math
import re
import sys

PROJECT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT))
from config.result_paths import resolve_existing

CASES = ("A", "B", "AB")
INPUTS = ("primary_settings.json", "csv/primary_events.csv", "csv/primary_clusters.csv", "csv/primary_electrons.csv")
PHYSICS_SOURCES = ("src/muon_response.cc", "src/ElectronTransport.hh", "src/TransportObservables.hh", "src/Simulation.hh")

def read(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))

def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        while b := f.read(1024 * 1024):
            h.update(b)
    return h.hexdigest()

def rows(path):
    with Path(path).open(newline="", encoding="utf-8") as f:
        yield from csv.DictReader(f)

def inputs(primary, gas):
    return {"primary_input_sha256": {k: sha(primary/k) for k in INPUTS},
            "gas_table_sha256": sha(gas/"csv/gas_transport.csv")}

def source_counts(primary):
    """Every source event/side including zero electron events."""
    result = {}
    for row in rows(primary/"csv/primary_events.csv"):
        key = (int(row["event"]), row["side"])
        if key in result: raise ValueError("Duplicate frozen HEED event/side")
        result[key] = {k: int(row[k]) for k in ("n_clusters", "n_electrons", "n_inside")}
    return result

def check_manifest(plan):
    """No duplicate or overlapping event/case tasks, complete planned range."""
    start, stop = plan["start_event"], plan["start_event"] + plan["events"]
    keys = set()
    ids = set()
    for task in plan["tasks"]:
        case = task["case"]
        if case not in CASES or task["events"] < 1:
            raise ValueError("Invalid planned task")
        for i in range(task["start_event"], task["start_event"]+task["events"]):
            if not start <= i < stop or (i, case) in keys:
                raise ValueError("Overlapping or outside planned event/case")
            keys.add((i,case))
        for a in task["attempts"]:
            prefix=f"{plan['campaign']}_{case}_e{task['start_event']}_n{task['events']}_a"
            if not re.fullmatch(re.escape(prefix)+r"[1-9]\d*",a["run_id"]):
                raise ValueError("Attempt ID does not belong to planned task")
            if a["run_id"] in ids: raise ValueError("Duplicate attempt run ID")
            ids.add(a["run_id"])
        if task["accepted_run"] and Path(task["accepted_run"]).name not in {a["run_id"] for a in task["attempts"]}:
            raise ValueError("Accepted run is not a recorded attempt")
    if keys != {(i,s) for i in range(start,stop) for s in CASES}:
        raise ValueError("Incomplete planned event/case grid")

def reference_provenance(run):
    m = read(run/"run_parameters.json")
    f = read(run/"case/fieldmap_validation.json")
    if f["status"] != "fieldmap_checks_passed":
        raise ValueError("Reference field validation not passed")
    return {"basis_directory": m["field_settings"]["basis_directory"],
            "geometry": m["field_settings"]["geometry"],
            "input_sha256": f["input_sha256"],
            "gas": m["gas"], "defaults_sha256": m["configuration"]["snapshot_sha256"],
            "physics_sources_sha256": {k:m["source_sha256"][k] for k in PHYSICS_SOURCES}}

def check_current_reference(ref):
    basis = resolve_existing(ref["basis_directory"])
    if any(sha(basis/k)!=v for k,v in ref["input_sha256"].items()):
        raise ValueError("Original ANSYS inputs changed since accepted reference")
    if any(sha(PROJECT/k)!=v for k,v in ref["physics_sources_sha256"].items()):
        raise ValueError("Microscopic physics sources changed since accepted reference")
    if sha(PROJECT/"config/defaults.env")!=ref["defaults_sha256"]:
        raise ValueError("Physics defaults changed since accepted reference")
    return basis

def check_root(run, expected, m, summary, seed_rows, event_rows, paired_rows, collected_count, deep=False):
    import ROOT
    ROOT.gROOT.SetBatch(True)
    f=ROOT.TFile.Open(str(run/"root/muon_response.root"),"READ")
    if not f or f.IsZombie() or f.TestBit(ROOT.TFile.kRecovered):
        if f: f.Close()
        raise ValueError("ROOT absent, zombie, or recovered")
    try:
        for name,n in expected.items():
            t=f.Get(name)
            if not t or not t.InheritsFrom("TTree") or t.GetEntries()!=n:
                raise ValueError(f"ROOT {name} entry count != {n}")
        for name in ("Metadata","TimingSummary","AvalancheSummary"):
            o=f.Get(name)
            if not o or not o.InheritsFrom("TObjString"):
                raise ValueError(f"ROOT object {name} missing")
        if json.loads(str(f.Get("Metadata").GetString()))!=m:
            raise ValueError("ROOT Metadata differs from run parameters")
        if json.loads(str(f.Get("TimingSummary").GetString()))!=summary["scopes"]:
            raise ValueError("ROOT TimingSummary differs from JSON")
        avalanche=json.loads(str(f.Get("AvalancheSummary").GetString()))
        if any(summary.get(k)!=v for k,v in avalanche.items()):
            raise ValueError("ROOT AvalancheSummary differs from JSON")
        for name,data,columns in (
            ("ElectronTransport", seed_rows, ("event","side","cluster","electron","seed","transported","ne","n_endpoints","n_collected")),
            ("MuonEvents", event_rows, ("event","side","active","n_primary","n_transported","ne","n_endpoints","n_collected")),
            ("MuonPaired", paired_rows, ("event","A_n_primary","B_n_primary","A_n_collected","B_n_collected","joint_n_primary","joint_n_collected"))):
            t=f.Get(name)
            # These trees are small: independently verify all identity/count fields.
            for i,row in enumerate(data):
                if t.GetEntry(i)<=0: raise ValueError(f"ROOT unreadable {name} row {i}")
                for k in columns:
                    value=getattr(t,k)
                    if (str(value)!=row[k] if k=="side" else int(value)!=int(row[k])):
                        raise ValueError(f"ROOT {name}/{i}/{k} differs from CSV")
        if deep and "ElectronEndpoints" in expected:
            if f.Get("ElectronEndpoints").GetEntries("collected==1")!=collected_count:
                raise ValueError("ROOT terminal collection flags disagree")
    finally:
        f.Close()

def inspect_run(run,task,plan,source=None,ref=None,root_check=True,deep=False):
    """Return independently checked cardinalities; raise with precise reason."""
    st=read(run/"run_status.json");m=read(run/"run_parameters.json")
    start,n,case=task["start_event"],task["events"],task["case"]
    if st["status"]!="completed": raise ValueError("run_status not completed")
    if (m["start_event"],m["events"],m["active_sides"],m["seed"])!=(start,n,case,plan["seed"]):
        raise ValueError("Event range/physical mode/seed mismatch")
    if any(m[k]!=plan[k] for k in ("primary_input_sha256","gas_table_sha256")):
        raise ValueError("Frozen input hash mismatch")
    if ref is not None and reference_provenance(run)!=ref:
        raise ValueError("Field/gas/config/physics source provenance mismatch")
    for s in "AB":
        f=m["field_settings"][f"side_{s.lower()}"]; active=s in case
        hv=plan["HV_V"] if active else 0; ed=plan["Ed_Vcm"] if active else 0
        if (f["hv_V"],f["edrift_V_cm"],f["v_anode_V"],f["v_mesh_V"])!=(hv,ed,0,-hv):
            raise ValueError("Active or grounded electrode voltage mismatch")
        gap=m["field_settings"]["geometry"][f"drift_{s.lower()}_mm"]*.1
        if not math.isclose(f["v_cathode_V"],-hv-ed*gap,abs_tol=1e-8):
            raise ValueError("Cathode potential mismatch")
    cfg=read(run/"response_settings.json");summary=read(run/"muon_summary.json")
    if any(cfg[k]!=m[k] for k in ("start_event","events","active_sides","seed")):
        raise ValueError("Response settings mismatch")
    if plan["raw_arrivals"]!=cfg["raw_arrivals"] or plan["raw_terminals"]!=cfg.get("raw_endpoints",False):
        raise ValueError("Raw output settings mismatch")
    if cfg["raw_arrivals"] and not summary["raw_endpoint_time_verification"]:
        raise ValueError("Unverified raw arrival output")
    if cfg.get("raw_endpoints") and not summary["raw_terminal_verification"]:
        raise ValueError("Unverified terminal output")
    want={(i,s) for i in range(start,start+n) for s in "AB"}
    seed_rows=list(rows(run/"csv/electron_transport.csv"));event_rows=list(rows(run/"csv/muon_events.csv"))
    seeds=set(); totals=defaultdict(lambda: defaultdict(int))
    for r in seed_rows:
        k=(int(r["event"]),r["side"]);key=(*k,int(r["cluster"]),int(r["electron"]))
        if k not in want or key in seeds: raise ValueError("Unexpected or duplicate seed")
        seeds.add(key); t=totals[k]; t["n_primary"]+=1
        for a,b in (("n_transported","transported"),("ne","ne"),("n_endpoints","n_endpoints"),("n_collected","n_collected")):
            t[a]+=int(r[b])
        if int(r["n_collected"])>int(r["n_endpoints"]) or (k[1] not in case and (int(r["transported"]) or int(r["n_collected"]))):
            raise ValueError("Invalid collection count or inactive side")
    observed={}
    for r in event_rows:
        k=(int(r["event"]),r["side"])
        if k not in want or k in observed or int(r["active"])!=int(k[1] in case):
            raise ValueError("Duplicate/missing/unexpected event-side or activation")
        for col in ("n_primary","n_transported","ne","n_endpoints","n_collected"):
            if int(r[col])!=totals[k][col]:
                raise ValueError(f"Event-side {k} {col} differs from seed counts")
        if source is not None:
            for a,b in (("n_primary","n_electrons"),("n_clusters","n_clusters"),("n_inside","n_inside")):
                if int(r[a])!=source[k][b]: raise ValueError(f"Frozen HEED count mismatch {k}/{a}")
        observed[k]=r
    if set(observed)!=want: raise ValueError("Incomplete event-side table")
    if len(seed_rows)!=cfg["source_electrons"] or sum(t["n_transported"] for t in totals.values())!=cfg["transported_electrons"]:
        raise ValueError("Source/transported electron count mismatch")
    ncol=sum(t["n_collected"] for t in totals.values());nend=sum(t["n_endpoints"] for t in totals.values())
    for s in "AB":
        for col in ("n_primary","n_transported","ne","n_endpoints","n_collected"):
            if sum(t[col] for k,t in totals.items() if k[1]==s)!=summary["scopes"][s]["totals"][col]:
                raise ValueError(f"JSON event total mismatch {s}/{col}")
    paired=list(rows(run/"csv/muon_paired.csv"))
    if sorted(int(r["event"]) for r in paired)!=list(range(start,start+n)):
        raise ValueError("Paired event IDs missing or duplicate")
    for r in paired:
        i=int(r["event"])
        for col in ("n_primary","n_collected"):
            if int(r["joint_"+col])!=sum(int(observed[i,s][col]) for s in case):
                raise ValueError("Joint response count mismatch")
    expected={"MuonEvents":2*n,"MuonPaired":n,"ElectronTransport":len(seed_rows),"ParticlePairTiming":n}
    if cfg["raw_arrivals"]: expected["CollectedArrivals"]=ncol
    if cfg.get("raw_endpoints"):expected["ElectronEndpoints"]=nend
    for name,count in expected.items():
        if summary["root_checks"][name]["entries"]!=count:
            raise ValueError(f"Published ROOT check count mismatch {name}")
    if root_check:
        check_root(run,expected,m,summary,seed_rows,event_rows,paired,ncol,deep)
        # check_root checks raw arrival/terminal tree entries; deeper flag scan
        # is optional. CollectedArrivals is itself the collection-count tree.
    return {"events":n,"source_electrons":len(seed_rows),"source_electrons_active":sum(t["n_primary"] for k,t in totals.items() if k[1] in case),"transported":cfg["transported_electrons"],
            "endpoints":nend,"collected":ncol,"elapsed_s":cfg.get("elapsed_s"),"root_entries":expected,
            "root_checked":root_check,"deep_root_checked":bool(root_check and deep)}
