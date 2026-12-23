#!/usr/bin/env python3
"""Recompute single-electron scan observables with explicit denominators."""
import argparse
import csv
import math
from pathlib import Path
from phase2_common import rows,read_json,write_json,stats,wilson,save_root,resolve_existing

def analyze(scans,gas,out):
    speeds={float(r["electric_field_V_per_cm"]):float(r["drift_velocity_cm_per_ns"]) for r in rows(gas/"csv/gas_transport.csv")}
    summaries=[];uncompleted=[]
    for scan in scans:
        manifest=read_json(scan/"scan_manifest.json")
        for p in manifest["runs"]:
            if p["status"]!="completed":
                uncompleted.append({"scan":scan.name,"run_id":p["run_id"],"status":p["status"]});continue
            run=scan/"points"/p["run_id"]
            m=read_json(run/"run_parameters.json");status=read_json(run/"run_status.json")
            if status["status"]!="completed":raise ValueError("Scan point status inconsistent")
            for side in m["simulation_sides"]:
                s=m["field_settings"][f"side_{side.lower()}"];g=m["field_settings"]["geometry"]
                hv=s["hv_V"];ed=s["edrift_V_cm"];amp=hv/(g[f"gap_{side.lower()}_mm"]*.1)
                data=list(rows(run/f"csv/validation_{side}.csv"));gain=[int(r["n_collected"]) for r in data];n=len(data)
                if n!=m["events_per_side"]:raise ValueError("Point event count mismatch")
                eligible=[r for r in data if int(r["transmission_applicable"])]
                pre=[r for r in eligible if int(r["primary_reached_pre"])];post=[r for r in eligible if int(r["primary_reached_post"])]
                if any(int(r["primary_reached_post"]) and not int(r["primary_reached_pre"]) for r in eligible):raise ValueError("Primary chronology")
                dist=[abs(float(r["z0_cm"])-float(r["pre_mesh_z_cm"])) for r in pre]
                t=[float(r["pre_mesh_time_ns"]) for r in pre];nominal=[d/speeds[ed] for d in dist] if ed in speeds else []
                mode=m["start_mode"]
                rec={"scan_id":scan.name,"axis":manifest["axis"],"axis_value":p["axis_value"],"run_id":run.name,
                     "side":side,"active_sides":m["active_sides"],"mode":mode,"n":n,"HV_V":hv,"Ed_Vcm":ed,"Eamp_Vcm":amp,"Eamp_over_Ed":amp/ed if ed else None,
                     "drift_fraction":m["drift_fraction"],"effective_or_amp_entry_gain":stats(gain),"native_ne":stats(int(r["ne"]) for r in data),
                     "collection":wilson(sum(v>0 for v in gain),n),"drift_survival":wilson(len(pre),len(eligible)),
                     "initial_mesh_conditional":wilson(len(post),len(pre)),"initial_post":wilson(len(post),len(eligible)),
                     "any_lineage_post":wilson(sum(int(r["primary_reached_post"])+int(r["descendants_crossed_post"])>0 for r in eligible),len(eligible)),
                     "lineage_yield":stats(int(r["primary_reached_post"])+int(r["descendants_crossed_post"]) for r in eligible),
                     "pre_distance_cm":stats(dist),"pre_measured_ns":stats(t),"pre_nominal_ns":stats(nominal),
                     "pre_minus_nominal_ns":stats(a-b for a,b in zip(t,nominal)),"first_anode_ns":stats(float(r["t_first_ns"]) for r in data),
                     "seed":m["seeds"][side],"run_path":str(run),"elapsed_transport_plus_analysis_s":status_time(run)}
                published=read_json(run/"summary.json")[f"validation_{side}"]
                if published["events"]!=n or published["events_with_collected_charge"]!=sum(v>0 for v in gain) or not math.isclose(published["mean_collected_electrons_per_injected_electron"],rec["effective_or_amp_entry_gain"]["mean"],abs_tol=1e-12):
                    raise ValueError("Point summary mismatch")
                summaries.append(rec)
    out.mkdir(parents=True,exist_ok=False)
    report={"gain_definition":"All-injection mean collected electrons. Full drift injection = effective; amp_entry = operational intrinsic/amp-entry collection gain, not pure Townsend production nor transmitted energy spectrum.",
            "scan_sampling":"Fixed seeds within each scan; work-point samples not necessarily independent. SEM shown per point, ratio is HV / amp gap / Ed.","points":summaries,"uncompleted":uncompleted}
    flat=out/"scan_physics.csv"
    columns=["scan_id","axis","run_id","side","active_sides","mode","axis_value","n","HV_V","Ed_Vcm","Eamp_Vcm","Eamp_over_Ed",
             "gain_mean","gain_sem","ne_mean","collection_n","collection_d","collection_p","post_n","post_d","post_p","pre_mean_ns","pre_rms_ns","pre_nominal_ns","pre_distance_cm"]
    def value(v):return math.nan if v is None else v
    with flat.open("w",newline="") as f:
        w=csv.writer(f);w.writerow(columns)
        for p in summaries:
            w.writerow([*(p[k] for k in columns[:12]),p["effective_or_amp_entry_gain"]["mean"],value(p["effective_or_amp_entry_gain"]["mean_sem"]),p["native_ne"]["mean"],
                        p["collection"]["numerator"],p["collection"]["denominator"],value(p["collection"]["estimate"]),
                        p["initial_post"]["numerator"],p["initial_post"]["denominator"],value(p["initial_post"]["estimate"]),
                        value(p["pre_measured_ns"]["mean"]),value(p["pre_measured_ns"]["rms"]),value(p["pre_nominal_ns"]["mean"]),value(p["pre_distance_cm"]["mean"])])
    report["root_checks"]=save_root(out/"scan_physics.root",[("ScanPhysics",flat,{"n","collection_n","collection_d","post_n","post_d"},set(columns[:6]))],{"Metadata":report})
    write_json(out/"scan_physics.json",report);print("Verified",len(summaries),"points")

def status_time(run):
    return (run/"run_status.json").stat().st_mtime-(run/"run_parameters.json").stat().st_mtime
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--scans",required=True,nargs="+",type=resolve_existing);p.add_argument("--gas",required=True,type=resolve_existing);p.add_argument("--output",required=True,type=Path);a=p.parse_args();analyze(a.scans,a.gas,a.output)
