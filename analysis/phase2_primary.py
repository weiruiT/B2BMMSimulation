#!/usr/bin/env python3
"""Validate gas-only HEED event/cluster/electron tables, write ROOT and plots."""
import argparse
import csv
import math
from pathlib import Path
from collections import Counter, defaultdict
from array import array
from phase2_common import rows, read_json, write_json, wilson, stats, save_root, plot_distributions, sha,resolve_existing


def analyze(run):
    cfg=read_json(run/"primary_settings.json"); metadata=read_json(run/"run_parameters.json")
    sides=cfg["sides"]; count=cfg["events"]; events={}
    data={s:defaultdict(lambda:array("d")) for s in sides}
    ccounts=Counter(); ecounts=Counter(); inside=Counter(); cluster_e={}; electron_per_cluster=Counter()
    per_event_clusters=defaultdict(list); energy=Counter(); nearest_c={}; nearest_e={}
    for row in rows(run/"csv/primary_events.csv"):
        key=(int(row["event"]),row["side"])
        if key in events or key[1] not in sides or not 0<=key[0]<count: raise ValueError("Bad HEED event key")
        events[key]=row
        s=key[1]; ev=data[s]
        for field in ("n_clusters","n_electrons","path_length_cm","energy_transfer_eV","nearest_cluster_cm","nearest_electron_cm"):
            ev[field].append(float(row[field]))
        ev["cluster_density_per_cm"].append(int(row["n_clusters"])/float(row["path_length_cm"]))
        expected_path=(cfg[f"gap_{s.lower()}_cm"]-min(1e-6,.01*cfg[f"gap_{s.lower()}_cm"]))/abs(float(row["dz"]))
        if not math.isclose(float(row["path_length_cm"]),expected_path,rel_tol=1e-10): raise ValueError("Gas path mismatch")
    if len(events)!=count*len(sides): raise ValueError("Missing zero or nonzero event row")
    if sides=="AB":
        for e in range(count):
            a,b=events[e,"A"],events[e,"B"]
            flight=(float(b["entry_z_cm"])-float(a["entry_z_cm"]))/float(a["dz"])
            for k,d in (("entry_x_cm","dx"),("entry_y_cm","dy")):
                if not math.isclose(float(b[k])-float(a[k]),flight*float(a[d]),abs_tol=1e-9): raise ValueError("A/B anchor mismatch")
            if not math.isclose(float(b["entry_t_ns"])-float(a["entry_t_ns"]),flight/(cfg["beta"]*29.9792458),abs_tol=1e-9):
                raise ValueError("A/B time origin mismatch")
    for row in rows(run/"csv/primary_clusters.csv"):
        key=(int(row["event"]),row["side"]); ck=(*key,int(row["cluster"]))
        if key not in events or ck in cluster_e: raise ValueError("Bad cluster identity")
        cluster_e[ck]=int(row["n_electrons"]); ccounts[key]+=1
        z=float(row["z_cm"]); d=float(row["mesh_distance_cm"]); t=float(row["t_ns"]); sign=1 if key[1]=="A" else -1
        if not math.isclose(d,sign*(z-cfg[f"mesh_{key[1].lower()}_z_cm"]),abs_tol=1e-10) or t<float(events[key]["entry_t_ns"])-1e-8:
            raise ValueError("Invalid cluster position/time")
        energy[key]+=float(row["energy_transfer_eV"]); nearest_c[key]=min(nearest_c.get(key,math.inf),d)
        per_event_clusters[key].append((float(row["track_s_cm"]),ck[2]))
        data[key[1]]["cluster_z_cm"].append(z); data[key[1]]["electrons_per_cluster"].append(cluster_e[ck])
    for row in rows(run/"csv/primary_electrons.csv"):
        key=(int(row["event"]),row["side"]); ck=(*key,int(row["cluster"]))
        if ck not in cluster_e or int(row["electron"])!=electron_per_cluster[ck]: raise ValueError("Bad electron identity/order")
        electron_per_cluster[ck]+=1; ecounts[key]+=1; in_drift=int(row["in_drift"])
        if in_drift not in (0,1): raise ValueError("Invalid drift flag")
        inside[key]+=in_drift
        if in_drift:
            d=float(row["mesh_distance_cm"]); nearest_e[key]=min(nearest_e.get(key,math.inf),d)
        data[key[1]]["electron_z_cm"].append(float(row["z_cm"]))
    if any(cluster_e[ck]!=electron_per_cluster[ck] for ck in cluster_e): raise ValueError("Cluster/electron count mismatch")
    spacing=run/"csv/intercluster.csv"
    with spacing.open("w",newline="") as f:
        writer=csv.writer(f); writer.writerow(["event","side","cluster","next_cluster","spacing_cm"])
        for key,event in events.items():
            if (ccounts[key],ecounts[key],inside[key])!=tuple(int(event[k]) for k in ("n_clusters","n_electrons","n_inside")):
                raise ValueError("Event/child counts disagree")
            if not math.isclose(energy[key],float(event["energy_transfer_eV"]),rel_tol=1e-12,abs_tol=1e-8): raise ValueError("Energy transfer mismatch")
            for field,mapping in (("nearest_cluster_cm",nearest_c),("nearest_electron_cm",nearest_e)):
                v=float(event[field]); expected=mapping.get(key,math.nan)
                if not (math.isnan(v) and math.isnan(expected) or math.isclose(v,expected,abs_tol=1e-10)): raise ValueError("Nearest distance mismatch")
            seq=sorted(per_event_clusters[key])
            for (a,i),(b,j) in zip(seq,seq[1:]):
                writer.writerow([*key,i,j,b-a]); data[key[1]]["intercluster_cm"].append(b-a)
    report={"settings":cfg,"sides":{},"paired_common_particle":sides=="AB","paired_common_muon":sides=="AB" and cfg.get("particle","mu-").startswith("mu"),
            "energy_definition":"HEED cluster.energy from virtual-photon transfer; escaped delta/photon energy may differ from local retained deposition.",
            "electron_definition":"delta transport enabled; conduction coordinates/time physical, native energy/direction placeholders not used."}
    for s in sides:
        r=[v for (i,t),v in events.items() if t==s]; density=float(r[0]["heed_density_per_cm"]); path=float(r[0]["path_length_cm"])
        k=density/abs(float(r[0]["dz"])); gap=cfg[f"gap_{s.lower()}_cm"]-min(1.e-6,.01*cfg[f"gap_{s.lower()}_cm"])
        report["sides"][s]={"statistics":{field:stats(values) for field,values in data[s].items()},
          "cluster_density_total_per_cm":sum(int(v["n_clusters"]) for v in r)/sum(float(v["path_length_cm"]) for v in r),
          "heed_api_density_per_cm":density,"heed_api_stopping_eV_per_cm":float(r[0]["heed_stopping_eV_per_cm"]),
          "zero_cluster":wilson(sum(int(v["n_clusters"])==0 for v in r),len(r)),"zero_electron":wilson(sum(int(v["n_electrons"])==0 for v in r),len(r)),
          "poisson_reference":{"mean_clusters":density*path,"zero_cluster_probability":math.exp(-density*path),"mean_untruncated_spacing_cm":1/density,
                               "nearest_cluster_conditional_mean_cm":1/k-gap/math.expm1(k*gap)}}
    joints=run/"csv/primary_paired.csv"
    tables=[("PrimaryEvents",run/"csv/primary_events.csv",{"event","side_seed","n_clusters","n_electrons","n_inside"},{"side"}),
            ("PrimaryClusters",run/"csv/primary_clusters.csv",{"event","cluster","n_electrons"},{"side"}),
            ("PrimaryElectrons",run/"csv/primary_electrons.csv",{"event","cluster","electron","in_drift"},{"side"}),
            ("Intercluster",spacing,{"event","cluster","next_cluster"},{"side"})]
    if sides=="AB":
        with joints.open("w",newline="") as f:
            w=csv.writer(f); w.writerow(["event","A_clusters","B_clusters","A_electrons","B_electrons"])
            for i in range(count):
                a,b=events[i,"A"],events[i,"B"]
                w.writerow([i,a["n_clusters"],b["n_clusters"],a["n_electrons"],b["n_electrons"]])
        tables.append(("PrimaryPaired",joints,{"event","A_clusters","B_clusters","A_electrons","B_electrons"},set()))
    report["root_checks"]=save_root(run/"root/primary.root",tables,{"Metadata":metadata,"PrimarySettings":cfg,"PrimarySummary":report})
    labels=[("Clusters per track","Count","n_clusters"),("Conduction electrons per track","Count","n_electrons"),("Electrons per cluster","Count","electrons_per_cluster"),("Cluster density per path","1/cm","cluster_density_per_cm"),("Cluster z","cm","cluster_z_cm"),("Conduction electron z","cm","electron_z_cm"),("Inter-cluster spacing","cm","intercluster_cm"),("Nearest cluster to mesh","cm","nearest_cluster_cm"),("Nearest electron to mesh (in drift)","cm","nearest_electron_cm"),("HEED transfer energy per track","eV","energy_transfer_eV")]
    plot_distributions(run/"primary_distributions.png",[(label,unit,{s:data[s][field] for s in sides}) for label,unit,field in labels],"HEED primary ionisation")
    if sides=="AB":
        import ROOT
        f=ROOT.TFile.Open(str(run/"root/primary.root")); tree=f.Get("PrimaryPaired")
        c=ROOT.TCanvas("joint","A/B common incident particle",1100,500); c.Divide(2,1)
        c.cd(1); tree.Draw("B_clusters:A_clusters>>joint_c(50,0,50,50,0,50)","","COLZ")
        c.cd(2); tree.Draw("B_electrons:A_electrons>>joint_e(100,0,200,100,0,200)","","COLZ")
        c.SaveAs(str(run/"primary_joint.png")); c.Close(); f.Close()
    write_json(run/"primary_summary.json",report)
    print("Verified independent primary tables, paired tracks and ROOT")
    return report


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__); p.add_argument("run",type=resolve_existing); analyze(p.parse_args().run)
