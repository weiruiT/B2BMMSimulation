#!/usr/bin/env python3
"""Merge only verified complete, nonoverlapping response ranges on one frozen source."""
import argparse
import csv
import math
from pathlib import Path
import sys
from collections import defaultdict
from phase2_common import rows,read_json,write_json,stats,wilson,save_root,resolve_existing,covariances
from phase2_muon import pair_timing,TIMES
from campaign_statistics import detailed_stats,paired_association,common_selection,scope_stats
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from scripts.campaign_validation import check_manifest,inputs,source_counts,inspect_run,reference_provenance

CASES=("actual_A","actual_B","AB_A","AB_B","AB_joint")

def suppress_tiny_sample_rms_error(report):
    """The plug-in fourth-moment RMS error degenerates at n=2."""
    if isinstance(report,dict):
        if "rms_se_delta_method" in report and report["n"]<4:
            report["rms_se_delta_method"]=None
        for v in report.values():suppress_tiny_sample_rms_error(v)
    elif isinstance(report,list):
        for v in report:suppress_tiny_sample_rms_error(v)

def analyze(runs,campaign,out,start_event=None,through_event=None,first_contiguous=None,
            require_contiguous=False,compare_to=None,bootstrap_reps=1000,bootstrap_seed=20261208):
    if bootstrap_reps<0 or bootstrap_seed<0:raise ValueError("Invalid analysis bootstrap settings")
    plan=read_json(campaign) if campaign else None
    if plan:
        check_manifest(plan)
        if any(plan[k]!=v for k,v in inputs(resolve_existing(plan["primary"]),resolve_existing(plan["gas"])).items()):
            raise ValueError("Frozen source changed")
        runs=[*runs,*(resolve_existing(t["accepted_run"]) for t in plan["tasks"] if t["accepted_run"])]
    if not runs:raise ValueError("No completed runs supplied")
    # Select whole run files whose range intersects the requested cohort; only
    # rows within the event range enter the statistics.
    run_list=[(run,read_json(run/"run_parameters.json")) for run in runs]
    lo=min(m["start_event"] for _,m in run_list) if start_event is None else start_event
    hi=max(m["start_event"]+m["events"]-1 for _,m in run_list) if through_event is None else through_event
    if first_contiguous is not None:
        if first_contiguous<1 or through_event is not None:raise ValueError("Use --first-contiguous N instead of --through-event")
        hi=lo+first_contiguous-1;require_contiguous=True
    if lo<0 or hi<lo:raise ValueError("Invalid selected event range")
    run_list=[(r,m) for r,m in run_list if m["start_event"]<=hi and m["start_event"]+m["events"]-1>=lo]
    if not run_list:raise ValueError("No accepted run overlaps selected event range")
    if require_contiguous:
        # Fast fail on missing planned coverage before opening hundreds of
        # ROOT files. Actual completed data and identities are still audited.
        coverage={s:set() for s in ("A","B","AB")}
        for _,m in run_list:coverage[m["active_sides"]].update(range(m["start_event"],m["start_event"]+m["events"]))
        common_selection(coverage,lo,hi,True)
    runs=[r for r,_ in run_list]
    if plan:
        primary=resolve_existing(plan["primary"]);frozen=source_counts(primary)
        ref=plan.get("reference_provenance") or reference_provenance(runs[0])
    else:frozen=None;ref=None
    scopes={s:{} for s in CASES};seeds=defaultdict(dict);config={};source=None;metrics=[]
    for index,(run,m) in enumerate(run_list,1):
        status=read_json(run/"run_status.json");cfg=read_json(run/"response_settings.json")
        if status["status"]!="completed":raise ValueError("Cannot accept incomplete run")
        if plan:
            inspect_run(run,{"start_event":m["start_event"],"events":m["events"],"case":m["active_sides"]},plan,frozen,ref,root_check=True)
        if index%100==0:print(f"Analysis verified {index}/{len(runs)} ROOT runs",flush=True)
        key={k:m[k] for k in ("primary_input_sha256","gas_table_sha256","seed","gas")}
        if source is None:source=key;particle=m.get("incident_particle",{});primary=resolve_existing(m["primary_run"])
        elif source!=key:raise ValueError("Common source/seed/gas differs")
        mode=m["active_sides"]
        for s in "AB":
            f=m["field_settings"][f"side_{s.lower()}"]
            if s in mode:
                if s in config and config[s]!=f:raise ValueError("Active side voltage differs")
                config[s]=f
            elif any(f[k]!=0 for k in ("hv_V","edrift_V_cm","v_mesh_V","v_cathode_V")):raise ValueError("Inactive side was not grounded")
        seeds_this=defaultdict(dict)
        for r in rows(run/"csv/electron_transport.csv"):
            i=int(r["event"]);k=(r["side"],int(r["cluster"]),int(r["electron"]))
            if k in seeds_this[i]:raise ValueError("Duplicate primary")
            seeds_this[i][k]=int(r["seed"])
        for i in range(m["start_event"],m["start_event"]+m["events"]):
            if mode in seeds[i]:raise ValueError("Overlapping accepted event ranges")
            seeds[i][mode]=seeds_this[i]
        def add(name,r):
            i=int(r["event"])
            if not lo<=i<=hi:return
            if i in scopes[name]:raise ValueError("Duplicate event in analysis scope")
            r["event"]=i;r["source_run"]=run.name;r["case"]=name
            scopes[name][i]=r
        for r in rows(run/"csv/muon_events.csv"):
            if mode=="AB":add("AB_"+r["side"],r)
            elif r["side"]==mode:add("actual_"+mode,r)
        if mode=="AB":
            for r in rows(run/"csv/muon_paired.csv"):
                add("AB_joint",{"event":r["event"],**{k[6:]:v for k,v in r.items() if k.startswith("joint_")}})
        er=list(rows(run/"csv/electron_transport.csv"))
        metrics.append({"run":run.name,"mode":mode,"events":m["events"],"start_event":m["start_event"],"transported":cfg["transported_electrons"],
                        "source_electrons":cfg["source_electrons"],"elapsed_s":cfg["elapsed_s"],"wall_seed_sum_s":sum(float(r.get("seed_elapsed_s",0)) for r in er),
                        "largest_single_collected":max((int(r["n_collected"]) for r in er),default=0),
                        "csv_bytes":{p.name:p.stat().st_size for p in (run/"csv").glob("*.csv")},
                        "root_bytes":(run/"root/muon_response.root").stat().st_size,
                        "directory_bytes":sum(p.stat().st_size for p in run.rglob("*") if p.is_file() and not p.is_symlink())})
    common,missing=common_selection(scopes,lo,hi,require_contiguous)
    if not common:raise ValueError("No complete common events in requested range")
    if frozen is None:frozen=source_counts(primary)
    if any((i,s) not in frozen for i in range(lo,hi+1) for s in "AB"):
        raise ValueError("Selected range extends beyond frozen HEED source")
    for i in common:
        d=seeds[i]
        if set(d)!={"A","B","AB"} or d["A"]!=d["B"] or d["A"]!=d["AB"]:raise ValueError("Primary seed identity differs between physical cases")
    summaries={};native_summaries={}
    for k,d in scopes.items():
        common_rows=[d[i] for i in common]
        summaries[k]=scope_stats(common_rows,TIMES,bootstrap_reps,bootstrap_seed)
        summaries[k]["common_timing"]=summaries[k]["native_timing"] # compatibility: now explicitly common
        native_summaries[k]=scope_stats(list(d.values()),TIMES,0,bootstrap_seed)
    common_valid={}
    for field in TIMES:
        valid=[i for i in common if all(math.isfinite(float(d[i][field])) for d in scopes.values())]
        common_valid[field]={"event_ids":valid,"cases":{name:stats(float(d[i][field]) for i in valid) for name,d in scopes.items()}}
    def pair(side_a,side_b,field):
        a=[{"event":i,"n_collected":int(scopes[side_a][i]["n_collected"]),field:float(scopes[side_a][i][field])} for i in common]
        b=[{"event":i,"n_collected":int(scopes[side_b][i]["n_collected"]),field:float(scopes[side_b][i][field])} for i in common]
        p=pair_timing(a,b,field)
        ids=p["event_ids"];ta=[float(scopes[side_a][i][field]) for i in ids];tb=[float(scopes[side_b][i][field]) for i in ids]
        for key,v in (("A",ta),("B",tb),("t_min_ns",[min(x,y) for x,y in zip(ta,tb)]),("t_avg_ns",[(x+y)/2 for x,y in zip(ta,tb)])):
            p[key]=detailed_stats(v,bootstrap_reps,bootstrap_seed)
        p["association"]=paired_association(ta,tb,bootstrap_reps,bootstrap_seed)
        return p
    timing={name:{f:pair(a,b,f) for f in ("first_anode_ns","charge_centroid_ns")} for name,a,b in (("AB_working","AB_A","AB_B"),("separately_powered","actual_A","actual_B"))}
    qa=[float(scopes["AB_A"][i]["charge_magnitude_fC"]) for i in common];qb=[float(scopes["AB_B"][i]["charge_magnitude_fC"]) for i in common]
    tc=math.fsum(r["elapsed_s"] or 0 for r in metrics);nt=sum(r["transported"] for r in metrics)
    ps=read_json(primary/"primary_summary.json");expected=sum(ps["sides"][s]["statistics"]["n_electrons"]["mean"] for s in "AB")
    cost={"actual_transport_process_wall_s_sum":tc,"actual_transported_seeds":nt,"seconds_per_transported_seed_observed":tc/nt if nt else None,
          "source_mean_electrons_per_pion_both_sides":expected,"total_actual_csv_and_root_bytes":sum(sum(r["csv_bytes"].values())+r["root_bytes"] for r in metrics),
          "total_actual_run_directory_bytes":sum(r["directory_bytes"] for r in metrics),
          "estimate_note":"Extrapolation of current small-sample process wall time/seed, not a guarantee or CPU profiler; heavy gain and ionisation tails matter."}
    if nt:
        seconds=2000*2*expected*tc/nt
        cost.update(projected_2000_three_cases_process_hours=seconds/3600,ideal_12_worker_wall_hours=seconds/3600/12,
                    projected_2000_csv_root_bytes_scaled_by_source_electrons=cost["total_actual_csv_and_root_bytes"]/nt*2000*2*expected)
    if common and all(set(range(r["start_event"],r["start_event"]+r["events"]))<=set(common) for r in metrics):
        cost["observed_bytes_per_three_case_event"]=cost["total_actual_csv_and_root_bytes"]/len(common)
        cost["projected_2000_bytes_at_observed_size"]=cost["observed_bytes_per_three_case_event"]*2000
        cost["projected_2000_full_run_dirs_at_observed_event_size"]=cost["total_actual_run_directory_bytes"]/len(common)*2000
    def count_source(ids):
        return {s:detailed_stats((sum(frozen[i,ss]["n_electrons"] for ss in s) for i in ids),bootstrap_reps,bootstrap_seed) for s in ("A","B","AB")}
    missing_detail=[{"event":i,"missing_cases":[s for s,name in (("A","actual_A"),("B","actual_B"),("AB","AB_joint")) if i not in scopes[name]],
                     "A_primary":frozen[i,"A"]["n_electrons"],"B_primary":frozen[i,"B"]["n_electrons"]} for i in missing]
    selection={"requested_range_inclusive":[lo,hi],"requested_events":hi-lo+1,"complete_common_events":len(common),
               "missing_event_ids":missing,"missing_detail":missing_detail,"continuous":not missing,
               "definition":"All three physical supply conditions complete. Event range is inclusive. Missing responses are NOT zero and are not imputed."}
    bias={"all_requested_source":count_source(range(lo,hi+1)),"accepted_common_source":count_source(common),
          "missing_source":count_source(missing),"note":"HEED source counts only; no response is imputed for incomplete events. Long-tail timeout can cause informative missingness."}
    supply_comparisons={}
    for side in "AB":
        x=scopes["actual_"+side];y=scopes["AB_"+side];supply_comparisons[side]={}
        for key in ("charge_magnitude_fC","first_anode_ns","charge_centroid_ns","arrival_rms_ns"):
            values=[(float(x[i][key]),float(y[i][key])) for i in common if math.isfinite(float(x[i][key])) and math.isfinite(float(y[i][key]))]
            supply_comparisons[side][key]={"exact_equal":sum(a==b for a,b in values),
                "difference_actual_minus_AB":detailed_stats((a-b for a,b in values),bootstrap_reps,bootstrap_seed)}
    report={"incident_particle":particle,"input_runs":[str(r) for r in runs],"source_identity":source,"common_event_ids":common,
            "selection":selection,"selection_bias":bias,"cases":summaries,"native_cases":native_summaries,
            "common_valid_by_observable":common_valid,"paired_timing":timing,"supply_comparisons":supply_comparisons,
            "AB_charge_covariance":covariances({"A":qa,"B":qb}),"AB_charge_association":paired_association(qa,qb,bootstrap_reps,bootstrap_seed),
            "active_field_settings":config,"cost":cost,"run_metrics":metrics,
            "bootstrap":{"reps":bootstrap_reps,"seed":bootstrap_seed,"unit":"whole event ID; aligned A/B pair resampled jointly for association","interval":"nonparametric percentile 95%"},
            "single_MM":"BLOCKED: no independent Single MM FEM","common_note":"Both-valid A/B t_min and t_avg for complete common IDs only; separately calculated joint first arrival can exist with one side. No electronics.",
            "small_sample_note":"n<4: plug-in RMS error suppressed; two-point covariance/correlation and empirical width are bookkeeping, not performance estimates."}
    suppress_tiny_sample_rms_error(report)
    # Comparisons require a previously saved complete-case report on the same
    # frozen source; do not create a fictitious post-timeout response.
    if compare_to:
        old=read_json(compare_to/"particle_comparison.json")
        if old.get("source_identity")!=source or not set(old["common_event_ids"])<=set(common):
            raise ValueError("Before/after comparison must use the same source with old common event IDs contained in new")
        report["before_after"]={"previous_report":str(compare_to),"old_ids":old["common_event_ids"],"new_ids":common,
            "added_ids":sorted(set(common)-set(old["common_event_ids"])),"old_cases":old["cases"],"new_cases":summaries,
            "old_paired_timing":old["paired_timing"],"new_paired_timing":timing}
    out.mkdir(parents=True,exist_ok=False);tab=out/"particle_case_events.csv"
    fields=["event","case","source_run","n_primary","n_collected","charge_magnitude_fC",*TIMES,"nearest_cluster_distance_cm","seed_elapsed_s"]
    with tab.open("w",newline="") as f:
        w=csv.writer(f);w.writerow(fields)
        for d in scopes.values():
            for i,r in sorted(d.items()):w.writerow([r.get(k,math.nan) for k in fields])
    pairtab=out/"particle_common_pairs.csv"
    with pairtab.open("w",newline="") as f:
        w=csv.writer(f);w.writerow(["event","both_collected","A_charge_fC","B_charge_fC","A_first_ns","B_first_ns","first_min_ns","first_avg_ns","A_centroid_ns","B_centroid_ns","centroid_min_ns","centroid_avg_ns"])
        for i in common:
            a=scopes["AB_A"][i];b=scopes["AB_B"][i];valid=int(a["n_collected"])>0 and int(b["n_collected"])>0
            vals=[]
            for k in ("first_anode_ns","charge_centroid_ns"):
                x,y=float(a[k]),float(b[k]);vals.extend([x,y,min(x,y) if valid else math.nan,(x+y)/2 if valid else math.nan])
            w.writerow([i,int(valid),a["charge_magnitude_fC"],b["charge_magnitude_fC"],*vals])
    selection_tab=out/"source_selection.csv"
    with selection_tab.open("w",newline="") as f:
        w=csv.writer(f);w.writerow(["event","n_primary_A","n_primary_B","n_primary_AB","complete_common","complete_A","complete_B","complete_AB"])
        for i in range(lo,hi+1):
            a,b=(frozen[i,s]["n_electrons"] for s in "AB")
            w.writerow([i,a,b,a+b,int(i in common),int(i in scopes["actual_A"]),int(i in scopes["actual_B"]),int(i in scopes["AB_joint"])])
    stability=out/"stability.csv"
    fields_st=["cumulative_n","last_event_id","scope","observable","valid_n","mean","mean_sem","sample_std","std_ci_low","std_ci_high","median","q16","q84"]
    checkpoints=sorted(set(min(len(common),n) for n in (10,20,50,75,100,150,200,300,500,750,1000,1250,1500,1750,2000))|{len(common)})
    with stability.open("w",newline="") as f:
        w=csv.writer(f);w.writerow(fields_st)
        for n in checkpoints:
            ids=common[:n];series={}
            for scope in ("actual_A","actual_B","AB_joint"):
                for key in ("charge_magnitude_fC","first_anode_ns","charge_centroid_ns","arrival_rms_ns"):
                    series[scope,key]=[float(scopes[scope][i][key]) for i in ids]
            for field in ("first_anode_ns","charge_centroid_ns"):
                v=[(float(scopes["AB_A"][i][field]),float(scopes["AB_B"][i][field])) for i in ids if int(scopes["AB_A"][i]["n_collected"])>0 and int(scopes["AB_B"][i]["n_collected"])>0]
                series["AB_min",field]=[min(a,b) for a,b in v];series["AB_avg",field]=[(a+b)/2 for a,b in v]
            for (scope,key),v in series.items():
                s=detailed_stats(v,min(bootstrap_reps,400),bootstrap_seed);ci=(s["bootstrap95"] or {}).get("sample_std",[math.nan,math.nan])
                w.writerow([n,ids[-1],scope,key,s["n"],*(s[k] if s[k] is not None else math.nan for k in ("mean","mean_sem","sample_std")),*ci,*(s[k] if s[k] is not None else math.nan for k in ("median","q16","q84"))])
    report["stability"]={"checkpoints":checkpoints,"selection":"Cumulative complete common IDs in increasing source event order (may skip incomplete IDs); not a continuous prefix unless selection.continuous is true.","bootstrap_reps":min(bootstrap_reps,400)}
    report["root_checks"]=save_root(out/"particle_comparison.root",[("ParticleCaseEvents",tab,{"event","n_primary","n_collected"},{"case","source_run"}),
      ("ParticleCommonPairs",pairtab,{"event","both_collected"},set()),("SourceSelection",selection_tab,{"event","n_primary_A","n_primary_B","n_primary_AB","complete_common","complete_A","complete_B","complete_AB"},set()),
      ("Stability",stability,{"cumulative_n","last_event_id","valid_n"},{"scope","observable"})],{"Metadata":report})
    write_json(out/"particle_comparison.json",report);print("Common complete pion event IDs",common,"cases",{k:len(v) for k,v in scopes.items()})
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--runs",nargs="+",default=[],type=resolve_existing);p.add_argument("--campaign",type=resolve_existing)
    p.add_argument("--output",required=True,type=Path);p.add_argument("--start-event",type=int)
    p.add_argument("--through-event",type=int);p.add_argument("--first-contiguous",type=int,help="Require N complete consecutive IDs from selected start (default earliest supplied)")
    p.add_argument("--require-contiguous",action="store_true");p.add_argument("--compare-to",type=resolve_existing)
    p.add_argument("--bootstrap-reps",type=int,default=1000);p.add_argument("--bootstrap-seed",type=int,default=20261208)
    a=p.parse_args();analyze(a.runs,a.campaign,a.output,a.start_event,a.through_event,a.first_contiguous,a.require_contiguous,a.compare_to,a.bootstrap_reps,a.bootstrap_seed)
