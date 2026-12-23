#!/usr/bin/env python3
"""Additional observables from the SAME microscopic histories at four planes."""
import argparse
import csv
import math
from pathlib import Path
from collections import defaultdict, Counter
from array import array
from phase2_common import rows,read_json,write_json,stats,wilson,save_root,plot_distributions,resolve_existing


def summarize(run):
    meta=read_json(run/"run_parameters.json"); sides=meta["simulation_sides"]
    report={"plane_offsets_um":[2,5,10,20],"sides":{},"scope":"same microscopic events at all diagnostic planes"}
    tables=[]; plots={}; start_count=meta["events_per_side"]
    for side in sides:
        path=run/f"csv/validation_{side}.csv"; original={int(r["event"]):r for r in rows(path)}
        if len(original)!=start_count: raise ValueError("Missing injection event")
        mesh=Path(str(path)+".mesh_planes.csv"); ion=Path(str(path)+".ionisations.csv")
        planes=defaultdict(dict)
        for r in rows(mesh):
            event=int(r["event"]); offset=int(float(r["offset_um"]))
            if event not in original or event in planes[offset] or r["side"]!=side: raise ValueError("Bad same-event mesh key")
            for k in ("pre_eligible","post_eligible","primary_pre","primary_post","any_post"):
                if int(r[k]) not in (0,1): raise ValueError("Invalid crossing flag")
            if int(r["post_yield"])!=int(r["primary_post"])+int(r["descendants_post"]) or int(r["any_post"])!=int(int(r["post_yield"])>0):
                raise ValueError("Lineage yield mismatch")
            if int(r["pre_eligible"]) and int(r["primary_post"])>int(r["primary_pre"]): raise ValueError("Primary crossing chronology mismatch")
            if offset==meta.get("mesh_plane_offset_um",5) and int(original[event]["transmission_applicable"]):
                for k,j in (("primary_pre","primary_reached_pre"),("primary_post","primary_reached_post"),("descendants_post","descendants_crossed_post")):
                    if int(r[k])!=int(original[event][j]): raise ValueError("5 um plane differs from legacy observation")
            planes[offset][event]=r
        if set(planes)!={2,5,10,20} or any(len(v)!=start_count for v in planes.values()): raise ValueError("Incomplete same-event plane scan")
        summary={}
        for offset,events in sorted(planes.items()):
            all_rows=list(events.values()); eligible=[r for r in all_rows if int(r["post_eligible"])]
            pre=[r for r in all_rows if int(r["pre_eligible"])]
            reached=[r for r in pre if int(r["primary_pre"])]
            summary[str(offset)]={"pre_survival":wilson(len(reached),len(pre)),"primary_conditional_transmission":wilson(sum(int(r["primary_post"]) for r in reached),len(reached)),
                                  "primary_post":wilson(sum(int(r["primary_post"]) for r in eligible),len(eligible)),
                                  "any_lineage_post":wilson(sum(int(r["any_post"]) for r in eligible),len(eligible)),
                                  "lineage_crossing_yield_per_eligible_initial":stats(int(r["post_yield"]) for r in eligible),
                                  "paired_primary_flag_changes_from_5um":sum(r["primary_post"]!=planes[5][i]["primary_post"] for i,r in events.items()),
                                  "paired_lineage_flag_changes_from_5um":sum(r["any_post"]!=planes[5][i]["any_post"] for i,r in events.items())}
        ion_by_event=defaultdict(list); values=defaultdict(lambda:array("d")); regions=Counter(); unknown_field=0
        for r in rows(ion):
            e=int(r["event"]); region=r["region"]
            if e not in original or int(r["ionisation"])!=len(ion_by_event[e]) or r["side"]!=side: raise ValueError("Ionisation identity/order mismatch")
            z=float(r["z_cm"]); t=float(r["t_ns"]); field=float(r["field_magnitude_Vcm"])
            if not math.isfinite(field): unknown_field+=1
            ion_by_event[e].append((t,z,field,region)); regions[region]+=1
            values["ionisation_z_cm"].append(z); values["local_field_Vcm"].append(field)
        event_ion=run/f"csv/ionisation_summary_{side}.csv"
        with event_ion.open("w",newline="") as f:
            w=csv.writer(f); w.writerow(["event","side","n_drift","n_mesh","n_amplification","n_outside","first_ionisation_ns","first_ionisation_z_cm","first_field_Vcm","first_amp_ns","last_ionisation_ns","ionisation_span_ns","amp_to_last_ionisation_ns"])
            for e,r in original.items():
                seq=sorted(ion_by_event[e]); counts=Counter(v[3] for v in seq)
                start=seq[0] if seq else (math.nan,math.nan,math.nan,"none"); last=seq[-1][0] if seq else math.nan
                amp=min((v[0] for v in seq if v[3]=="amplification"),default=math.nan)
                legacy=float(r["first_ionization_amp_ns"])
                if not (math.isnan(amp) and math.isnan(legacy) or math.isclose(amp,legacy,abs_tol=1e-12)):
                    raise ValueError("First amp ionisation disagrees with legacy callback")
                w.writerow([e,side,*(counts[x] for x in ("drift","mesh","amplification","outside")),start[0],start[1],start[2],amp,last,last-start[0],last-amp])
                for key,v in (("first_ionisation_ns",start[0]),("first_ionisation_z_cm",start[1]),("first_field_Vcm",start[2]),("span_ns",last-start[0]),("amp_development_ns",last-amp)):
                    values[key].append(v)
                for key in ("drift","mesh","amplification"): values[f"n_{key}"].append(counts[key])
        report["sides"][side]={"planes":summary,"ionisation_counts_by_region":dict(regions),"unavailable_local_field_queries":unknown_field,"ionisation_statistics":{k:stats(v) for k,v in values.items()}}
        plots[side]=values
        tables.extend([(f"MeshPlanes{side}",mesh,{"event","pre_eligible","post_eligible","primary_pre","primary_post","descendants_post","descendants_born_downstream","any_post","post_yield"},{"side"}),
                      (f"Ionisations{side}",ion,{"event","ionisation","field_status"},{"side","region"}),
                      (f"IonisationSummary{side}",event_ion,{"event","n_drift","n_mesh","n_amplification","n_outside"},{"side"})])
    report["root_checks"]=save_root(run/"root/phase2_single.root",tables,{"Metadata":meta,"Phase2Summary":report})
    labels=[("Ionisation z","cm","ionisation_z_cm"),("Local field at ionisation","V/cm","local_field_Vcm"),("First ionisation time","ns","first_ionisation_ns"),("First ionisation z","cm","first_ionisation_z_cm"),("First ionisation field","V/cm","first_field_Vcm"),("Ionisation development duration","ns","span_ns"),("Drift ionisations per initial","count","n_drift"),("Mesh-envelope ionisations per initial","count","n_mesh"),("Amplification ionisations per initial","count","n_amplification")]
    plot_distributions(run/"phase2_ionisation_distributions.png",[(a,b,{s:plots[s][k] for s in sides}) for a,b,k in labels],"Continuous single-electron study")
    write_json(run/"phase2_single_summary.json",report)
    print("Verified matched-plane and regional ionisation tables")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__); p.add_argument("run",type=resolve_existing); summarize(p.parse_args().run)
