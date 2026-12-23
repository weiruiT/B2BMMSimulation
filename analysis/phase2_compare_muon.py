#!/usr/bin/env python3
"""Compare actual field-off runs and analysis-only projections of AB runs."""
import argparse
import csv
import math
from pathlib import Path
from array import array
from phase2_common import rows,read_json,write_json,stats,wilson,save_root,resolve_existing
from phase2_muon import TIMES


def seed_metrics(records):
    """Separate source, geometric eligibility, lineage, gain and collection."""
    pre=[r for r in records if int(r["pre_eligible"])]
    reached=[r for r in pre if int(r["primary_pre"])]
    post=[r for r in records if int(r["post_eligible"])]
    gains=[int(r["n_collected"]) for r in records]
    return {"source_initial_electrons":len(records),
            "transported":sum(int(r["transported"]) for r in records),
            "initial_drift_survival":wilson(len(reached),len(pre)),
            "conditional_primary_mesh_transmission":wilson(sum(int(r["primary_post"]) for r in reached),len(reached)),
            "primary_post_probability":wilson(sum(int(r["primary_post"]) for r in post),len(post)),
            "any_lineage_post_probability":wilson(sum(int(r["any_post"]) for r in post),len(post)),
            "lineage_crossing_yield":stats(int(r["post_yield"]) for r in post),
            "seed_collection_probability":wilson(sum(g>0 for g in gains),len(gains)),
            "zero_seed_gain_probability":wilson(sum(g==0 for g in gains),len(gains)),
            "gain_per_source_seed":stats(gains),
            "library_ne":sum(int(r["ne"]) for r in records),
            "n_collected":sum(gains),
            "ionisations":{region:sum(int(r["n_ion_"+region]) for r in records) for region in ("drift","mesh","amp","outside")},
            "note":"Seed Wilson intervals and SEM describe the selected seed population; correlated or selected muon cohorts are not unbiased detector statistics."}


def compare(a_run,b_run,ab_run,out):
    runs={"A":a_run,"B":b_run,"AB":ab_run}; metadata={}; event_rows={}; keys={}; seed_rows={}
    for mode,run in runs.items():
        if read_json(run/"run_status.json")["status"]!="completed":raise ValueError(f"Incomplete response {run}")
        m=read_json(run/"run_parameters.json");metadata[mode]=m
        if m["active_sides"]!=mode:raise ValueError("Physical active side mismatch")
        event_rows[mode]={(int(r["event"]),r["side"]):r for r in rows(run/"csv/muon_events.csv")}
        seed_rows[mode]=list(rows(run/"csv/electron_transport.csv"));keys[mode]={(int(r["event"]),r["side"],int(r["cluster"]),int(r["electron"])):int(r["seed"]) for r in seed_rows[mode]}
    reference=metadata["AB"]
    for mode,m in metadata.items():
        for k in ("primary_input_sha256","gas_table_sha256","start_event","events","seed","gas"):
            if m[k]!=reference[k]:raise ValueError(f"Common source or random seed differs: {k}")
        if keys[mode]!=keys["AB"]:raise ValueError("Initial electron identity/seed mismatch across cases")
        for side in "AB":
            s=m["field_settings"][f"side_{side.lower()}"]
            if side in mode:
                if s!=reference["field_settings"][f"side_{side.lower()}"]:raise ValueError("Active voltage settings differ")
            elif any(s[k]!=0 for k in ("hv_V","edrift_V_cm","v_mesh_V","v_cathode_V")):
                raise ValueError("Field-off comparison requires explicitly zeroed mesh and cathode")
    ids=list(range(reference["start_event"],reference["start_event"]+reference["events"]))
    paired={int(r["event"]):r for r in rows(ab_run/"csv/muon_paired.csv")}
    selected={"physical_A_only":{},"physical_B_only":{},"AB_analyze_A":{},"AB_analyze_B":{},"AB_joint":{}}
    for i in ids:
        for name,mode,side in (("physical_A_only","A","A"),("physical_B_only","B","B"),("AB_analyze_A","AB","A"),("AB_analyze_B","AB","B")):
            selected[name][i]=event_rows[mode][i,side]
        selected["AB_joint"][i]={k.removeprefix("joint_"):v for k,v in paired[i].items() if k.startswith("joint_")}
    report={"events":len(ids),"cases":{},"common_by_observable":{},"input_run_ids":{m:r.name for m,r in runs.items()},"interpretation":"Actual voltage-off, projection of both-active data and joint intrinsic carrier arrival are distinct. All cases share frozen initial ionisation and identity-derived seeds."}
    for name,d in selected.items():
        report["cases"][name]={"collection_efficiency":wilson(sum(int(r["n_collected"])>0 for r in d.values()),len(ids)),"total_charge_fC":stats(float(r["charge_magnitude_fC"]) for r in d.values()),"native_timing":{k:stats(float(r[k]) for r in d.values()) for k in TIMES}}
    for name,mode,side in (("physical_A_only","A","A"),("physical_B_only","B","B"),("AB_analyze_A","AB","A"),("AB_analyze_B","AB","B"),("AB_joint","AB","AB")):
        report["cases"][name]["seed_metrics"]=seed_metrics([r for r in seed_rows[mode] if r["side"] in side])
    for t in TIMES:
        common=[i for i in ids if all(math.isfinite(float(v[i][t])) for v in selected.values())]
        report["common_by_observable"][t]={"event_ids":common,"cases":{name:stats(float(v[i][t]) for i in common) for name,v in selected.items()}}
    report["paired_actual_minus_projection"]={}
    for s in "AB":
        a=selected[f"physical_{s}_only"];b=selected[f"AB_analyze_{s}"]
        report["paired_actual_minus_projection"][s]={k:stats(float(a[i][k])-float(b[i][k]) for i in ids if math.isfinite(float(a[i][k])) and math.isfinite(float(b[i][k]))) for k in ("first_anode_ns","charge_centroid_ns","charge_magnitude_fC")}
    out.mkdir(parents=True,exist_ok=False);p=out/"muon_comparison.csv"
    with p.open("w",newline="") as f:
        w=csv.writer(f);fields=["n_collected","charge_magnitude_fC",*TIMES];w.writerow(["event","case",*fields])
        for name,d in selected.items():
            for i in ids:w.writerow([i,name,*(d[i][k] for k in fields)])
    report["root_checks"]=save_root(out/"muon_comparison.root",[("MuonComparison",p,{"event","n_collected"},{"case"})],{"Metadata":metadata,"TimingSummary":report})
    write_json(out/"muon_comparison.json",report)
    import ROOT
    ROOT.gROOT.SetBatch(True);c=ROOT.TCanvas("intrinsic_comparison","Five intrinsic response cases",1450,450);c.Divide(3,1);keep=[]
    for pad,(field,label) in enumerate((("first_anode_ns","First arrival"),("charge_centroid_ns","Charge centroid"),("arrival_rms_ns","Within-event spread")),1):
        c.cd(pad);ROOT.gPad.SetBottomMargin(.18);ROOT.gPad.SetLeftMargin(.16);ROOT.gPad.SetTopMargin(.14);h=ROOT.TH1D(f"mean_{pad}",f";Scope;Mean (ns)",len(selected),0,len(selected));h.SetStats(0);h.GetYaxis().SetTitleOffset(1.25)
        x=[];y=[];ey=[]
        for i,name in enumerate(selected,1):
            s=report["common_by_observable"][field]["cases"][name];h.GetXaxis().SetBinLabel(i,{"physical_A_only":"actual A","physical_B_only":"actual B","AB_analyze_A":"AB: A","AB_analyze_B":"AB: B","AB_joint":"AB joint"}[name])
            if s["n"]:x.append(i-.5);y.append(s["mean"]);ey.append(s["mean_sem"] or 0.)
        h.GetXaxis().SetLabelSize(.041);h.SetMinimum(min(0.,min((v-e for v,e in zip(y,ey)),default=0.)));h.SetMaximum(max(1.,max((v+e for v,e in zip(y,ey)),default=0.)*1.15));h.Draw("axis");keep.append(h)
        common_n=len(report["common_by_observable"][field]["event_ids"])
        title=ROOT.TLatex(.15,.92,f"{label} (common n={common_n})");title.SetNDC(True);title.SetTextSize(.049);title.Draw();keep.append(title)
        if x:
            g=ROOT.TGraphErrors(len(x),array("d",x),array("d",y),array("d",[0.]*len(x)),array("d",ey));g.SetMarkerStyle(20);g.Draw("P SAME");keep.append(g)
        else:
            note=ROOT.TLatex(.18,.58,"No common valid events");note.SetNDC(True);note.SetTextSize(.045);note.Draw();keep.append(note)
    c.SaveAs(str(out/"muon_comparison.png"));c.Close()
    print("Verified common HEED event identity, actual voltages and five intrinsic scopes")


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--a-only",required=True,type=resolve_existing);p.add_argument("--b-only",required=True,type=resolve_existing);p.add_argument("--ab",required=True,type=resolve_existing);p.add_argument("--output",required=True,type=Path);a=p.parse_args();compare(a.a_only,a.b_only,a.ab,a.output)

