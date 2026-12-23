#!/usr/bin/env python3
"""Independent-seed and mirrored-position reference statistics; no old output edits."""
import argparse
import csv
import math
from pathlib import Path
from collections import Counter,defaultdict
from phase2_common import rows,read_json,write_json,stats,wilson,save_root,resolve_existing

def side_summary(records,speed):
    n=len(records);eligible=[r for r in records if int(r["transmission_applicable"])]
    pre=[r for r in eligible if int(r["primary_reached_pre"])]
    post=[r for r in eligible if int(r["primary_reached_post"])]
    if any(int(r["primary_reached_post"]) and not int(r["primary_reached_pre"]) for r in eligible):
        raise ValueError("Noncausal initial crossings")
    gain=[int(r["n_collected"]) for r in records]
    times=[float(r["pre_mesh_time_ns"]) for r in pre]
    nominal=[abs(float(r["z0_cm"])-float(r["pre_mesh_z_cm"]))/speed for r in pre]
    return {"n":n,"pre_survival":wilson(len(pre),len(eligible)),"conditional_primary_mesh":wilson(len(post),len(pre)),
            "primary_post":wilson(len(post),len(eligible)),
            "any_lineage_post":wilson(sum(int(r["primary_reached_post"])+int(r["descendants_crossed_post"])>0 for r in eligible),len(eligible)),
            "lineage_yield":stats(int(r["primary_reached_post"])+int(r["descendants_crossed_post"]) for r in eligible),
            "nonzero_collection":wilson(sum(g>0 for g in gain),n),"effective_gain":stats(gain),"native_ne":stats(int(r["ne"]) for r in records),
            "primary_losses":dict(Counter(r["primary_loss_type"] for r in records)),
            "pre_measured_ns":stats(times),"pre_nominal_ns":stats(nominal),"pre_minus_nominal_ns":stats(a-b for a,b in zip(times,nominal)),
            "post_time_ns":stats(float(r["post_mesh_time_ns"]) for r in post),
            "first_anode_ns":stats(float(r["t_first_ns"]) for r in records),"mesh_transit_ns":stats(float(r["mesh_transit_time_ns"]) for r in records),
            "anode_arrival_rms_ns":stats(float(r["anode_time_spread_ns"]) for r in records),
            "largest_collected":max(gain,default=0)}

def independent_difference(a,b):
    x=stats(a);y=stats(b);delta=x["mean"]-y["mean"]
    se=math.hypot(x["mean_sem"],y["mean_sem"]) if x["mean_sem"] is not None and y["mean_sem"] is not None else None
    return {"A":x,"B":y,"A_minus_B_ns":delta,"independent_SE_ns":se,
            "difference_over_SE":delta/se if se else None,"normal95_ns":[delta-1.96*se,delta+1.96*se] if se else None}

def analyze(runs,gas,out):
    speed=next(float(r["drift_velocity_cm_per_ns"]) for r in rows(gas/"csv/gas_transport.csv") if float(r["electric_field_V_per_cm"])==3500)
    all_rows={s:[] for s in "AB"};unique={s:set() for s in "AB"};old={s:[] for s in "AB"}
    independent={s:[] for s in "AB"};pairs=[];pair_count=0;groups=[];physical=None
    for run in runs:
        status=read_json(run/"run_status.json");m=read_json(run/"run_parameters.json")
        if status["status"]!="completed":raise ValueError(f"Incomplete reference {run}")
        if m["start_mode"]!="mid_drift" or m["active_sides"]!="AB":raise ValueError("Reference injection mismatch")
        if any(m["field_settings"][f"side_{s.lower()}"][k]!=v for s in "AB" for k,v in (("hv_V",760),("edrift_V_cm",3500))):raise ValueError("Reference working point mismatch")
        identity=(m["gas"],m["field_settings"]["geometry"],m["mesh_plane_offset_um"],m["initial_electron_energy_eV"],
                  read_json(run/"case/fieldmap_validation.json")["input_sha256"])
        if physical is None:physical=identity
        elif physical!=identity:raise ValueError("Reference gas, geometry, seed energy or field source differs")
        if any(m["seeds"][s] in unique[s] for s in "AB"):raise ValueError("Duplicate random stream")
        r={}
        for s in "AB":
            unique[s].add(m["seeds"][s]);r[s]=list(rows(run/f"csv/validation_{s}.csv"))
            if len(r[s])!=m["events_per_side"]:raise ValueError("Event count mismatch")
            for row in r[s]:all_rows[s].append({"run_id":run.name,**row})
        mirrored=m["seeds"]["A"]==m["seeds"]["B"]
        g={"run":run.name,"n_per_side":m["events_per_side"],"seeds":m["seeds"],"paired_positions":mirrored}
        groups.append(g)
        if mirrored:
            pair_count+=len(r["A"]);current=[]
            for aa,bb in zip(r["A"],r["B"]):
                if aa["event"]!=bb["event"] or float(aa["x0_cm"])!=float(bb["x0_cm"]) or float(aa["y0_cm"])!=float(bb["y0_cm"]) or not math.isclose(float(aa["z0_cm"]),-float(bb["z0_cm"]),abs_tol=1e-12):
                    raise ValueError("Mirrored-position claim contradicted by rows")
                if int(aa["primary_reached_pre"]) and int(bb["primary_reached_pre"]):
                    current.append(float(aa["pre_mesh_time_ns"])-float(bb["pre_mesh_time_ns"]))
            pairs.extend(current);g["paired_pre_difference_ns"]=stats(current)
        else:
            target=old if run.name.startswith("phase2_ref") else independent
            for s in "AB":target[s].extend(float(k["pre_mesh_time_ns"]) for k in r[s] if int(k["primary_reached_pre"]))
    out.mkdir(parents=True,exist_ok=False)
    table=out/"reference_events.csv"
    with table.open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=list(all_rows["A"][0]));w.writeheader();w.writerows(all_rows["A"]+all_rows["B"])
    ints={"event","seed","ne","ni","n_endpoints","n_collected","initial_electron_id","transmission_applicable","primary_reached_pre","primary_reached_post","primary_status","n_ionizations_upstream_post","descendants_crossed_post","descendants_born_downstream_post"}
    report={"scope":"matched reference working point, all injections including zero","gas_table":str(gas),"groups":groups,
            "sides":{s:side_summary(all_rows[s],speed) for s in "AB"},"old_independent":independent_difference(old["A"],old["B"]) if old["A"] and old["B"] else None,
            "new_independent":independent_difference(independent["A"],independent["B"]) if independent["A"] and independent["B"] else None,
            "mirrored_positions":{"total_pairs":pair_count,"both_pre_difference_ns":stats(pairs),
              "note":"Same seed gives identical x,y and reflected z; collision random streams also paired, native direction not forced to mirror. Analyze paired differences, not as independent A/B samples."}}
    report["root_checks"]=save_root(out/"reference.root",[("ReferenceEvents",table,ints,{"run_id","side","start_mode","primary_loss_type"})],{"Metadata":report})
    write_json(out/"reference_summary.json",report)
    print("Reference total per side:",len(all_rows["A"]),len(all_rows["B"]))
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--runs",nargs="+",required=True,type=resolve_existing);p.add_argument("--gas",required=True,type=resolve_existing);p.add_argument("--output",required=True,type=Path);a=p.parse_args();analyze(a.runs,a.gas,a.output)
