#!/usr/bin/env python3
"""Aggregate completed independent single-electron runs and compare reference sides."""
import argparse
import math
from pathlib import Path
from array import array
from collections import Counter
from phase2_common import rows,read_json,write_json,stats,wilson,resolve_existing

def group(runs,gas):
    speeds={float(r["electric_field_V_per_cm"]):float(r["drift_velocity_cm_per_ns"]) for r in rows(gas/"csv/gas_transport.csv")}
    sides={}
    for run in runs:
        status=read_json(run/"run_status.json")
        if status["status"]!="completed":raise ValueError(f"Incomplete {run}")
        meta=read_json(run/"run_parameters.json")
        diag=read_json(run/"phase2_single_summary.json")
        for s in meta["simulation_sides"]:
            settings=meta["field_settings"]["side_"+s.lower()]
            d=sides.setdefault(s,{"settings":settings,"runs":[],"seeds":set(),"events":[],"planes":{o:[] for o in (2,5,10,20)},"regions":Counter(),"first_ionisation":[]})
            if d["settings"]!=settings or meta["seeds"][s] in d["seeds"]:raise ValueError("Cannot combine settings or duplicate RNG streams")
            d["runs"].append(run.name);d["seeds"].add(meta["seeds"][s])
            path=run/f"csv/validation_{s}.csv"
            d["events"].extend(rows(path));d["regions"].update(diag["sides"][s]["ionisation_counts_by_region"])
            for r in rows(str(path)+".mesh_planes.csv"):d["planes"][int(float(r["offset_um"]))].append(r)
            d["first_ionisation"].extend(rows(run/f"csv/ionisation_summary_{s}.csv"))
    out={}
    for s,d in sides.items():
        rs=d["events"];n=len(rs);cs=[int(r["n_collected"]) for r in rs];vp=speeds[float(d["settings"]["edrift_V_cm"])]
        predicted=[abs(float(r["z0_cm"])-float(r["pre_mesh_z_cm"]))/vp for r in rs if int(r["primary_reached_pre"])]
        pre=[float(r["pre_mesh_time_ns"]) for r in rs if int(r["primary_reached_pre"])]
        rec={"settings":d["settings"],"runs":d["runs"],"seeds":sorted(d["seeds"]),"events":n,"gain":stats(cs),"ne":stats(int(r["ne"]) for r in rs),"max_seed_collected":max(cs),"collection":wilson(sum(x>0 for x in cs),n),"zero_gain":wilson(sum(x==0 for x in cs),n),"loss_counts":dict(Counter(r["primary_loss_type"] for r in rs)),"pre_nominal_ns":stats(predicted),"pre_measured_ns":stats(pre),"pre_minus_nominal_ns":stats(a-b for a,b in zip(pre,predicted)),"first_anode_ns":stats(float(r["t_first_ns"]) for r in rs),"ionisations":dict(d["regions"]),"first_ionisation_ns":stats(float(r["first_ionisation_ns"]) for r in d["first_ionisation"]),"first_ionisation_z_cm":stats(float(r["first_ionisation_z_cm"]) for r in d["first_ionisation"]),"first_ionisation_field_Vcm":stats(float(r["first_field_Vcm"]) for r in d["first_ionisation"]),"growth_ns":stats(float(r["amp_to_last_ionisation_ns"]) for r in d["first_ionisation"]),"planes":{}}
        for offset,plane in d["planes"].items():
            el=[r for r in plane if int(r["post_eligible"])];p=[r for r in plane if int(r["pre_eligible"])];pre=[r for r in p if int(r["primary_pre"])]
            rec["planes"][str(offset)]={"pre":wilson(len(pre),len(p)),"conditional_primary_post":wilson(sum(int(r["primary_post"]) for r in pre),len(pre)),"primary_post":wilson(sum(int(r["primary_post"]) for r in el),len(el)),"any_lineage_post":wilson(sum(int(r["any_post"]) for r in el),len(el)),"yield":stats(int(r["post_yield"]) for r in el),"descendant_crossings":sum(int(r["descendants_post"]) for r in el),"descendants_born_downstream":sum(int(r["descendants_born_downstream"]) for r in el)}
        out[s]=rec
    return out

def compare(a):
    ref=group(a.reference,a.gas);scan={r.name:group([r],a.gas) for r in a.scans}
    symmetry={}
    if set(ref)=={"A","B"}:
        aa,bb=ref["A"],ref["B"]
        for field in ("gain","pre_measured_ns","first_anode_ns"):
            x,y=aa[field],bb[field];se=math.hypot(x["mean_sem"] or 0.,y["mean_sem"] or 0.)
            symmetry[field]={"A_minus_B":x["mean"]-y["mean"],"standard_error_independent":se,"z_screen":(x["mean"]-y["mean"])/se if se else None}
        x,y=(p["planes"]["5"]["primary_post"] for p in (aa,bb))
        p=(x["numerator"]+y["numerator"])/(x["denominator"]+y["denominator"]);se=math.sqrt(p*(1-p)*(1/x["denominator"]+1/y["denominator"]))
        symmetry["primary_post_5um"]={"A_minus_B":x["estimate"]-y["estimate"],"pooled_binomial_se":se,"z_screen":(x["estimate"]-y["estimate"])/se if se else None}
    a.output.mkdir(parents=True,exist_ok=False);write_json(a.output/"single_comparison.json",{"reference":ref,"scan_points":scan,"AB_symmetry_screen":symmetry,"note":"Independent seed screening; no assumed trends, no geometry/grid convergence proof."})
    import ROOT
    ROOT.gROOT.SetBatch(True);ROOT.gStyle.SetOptStat(0)
    c=ROOT.TCanvas("diagnostic_planes","Same-event virtual plane dependence",1100,540);c.Divide(2,1);keep=[]
    for i,(field,lab) in enumerate((("primary_post","Initial electron post-plane probability"),("yield","Crossings per injected seed")),1):
        c.cd(i);ROOT.gPad.SetLeftMargin(.16);ROOT.gPad.SetBottomMargin(.14);ROOT.gPad.SetGrid();mg=ROOT.TMultiGraph();leg=ROOT.TLegend(.23,.19,.40,.32) if field=="primary_post" else ROOT.TLegend(.23,.74,.40,.88)
        for s,rec in ref.items():
            xx=sorted(map(int,rec["planes"]));yy=[];low=[];high=[]
            for o in xx:
                p=rec["planes"][str(o)][field]
                y=p["estimate"] if field=="primary_post" else p["mean"];yy.append(y)
                low.append(y-p["wilson95"][0] if field=="primary_post" else (p["mean_sem"] or 0.));high.append(p["wilson95"][1]-y if field=="primary_post" else (p["mean_sem"] or 0.))
            g=ROOT.TGraphAsymmErrors(len(xx),array("d",xx),array("d",yy),array("d",[0.]*len(xx)),array("d",[0.]*len(xx)),array("d",low),array("d",high));g.SetMarkerStyle(20 if s=="A" else 24);g.SetLineColor(ROOT.kBlue+1 if s=="A" else ROOT.kRed+1);g.SetMarkerColor(g.GetLineColor());mg.Add(g,"LP");leg.AddEntry(g,s,"lp");keep.append(g)
        mg.SetTitle(f"{lab};Offset from mesh envelope (um);"+("Probability (Wilson 95% CI)" if field=="primary_post" else "Mean and SEM"));mg.Draw("A");leg.Draw();keep.extend([mg,leg])
    c.SaveAs(str(a.output/"mesh_plane_comparison.png"));c.Close()
    if scan:
        c=ROOT.TCanvas("scan","Single-electron one-dimensional scans",1200,800);c.Divide(3,2);keep=[]
        for j,axis in enumerate(("hv","ed","depth")):
            points=[]
            for r in a.scans:
                if f"phase2_{axis}_" not in r.name:continue
                rec=next(iter(scan[r.name].values()));m=read_json(r/"run_parameters.json")
                x=rec["settings"]["hv_V"] if axis=="hv" else rec["settings"]["edrift_V_cm"] if axis=="ed" else float(m["drift_fraction"])
                points.append((x,rec))
            if not points:continue
            points.sort(key=lambda p:p[0])
            for pad,key in ((j+1,"gain"),(j+4,"collection")):
                c.cd(pad);ROOT.gPad.SetLeftMargin(.19);ROOT.gPad.SetBottomMargin(.14);ROOT.gPad.SetGrid();xs=[];ys=[];low=[];high=[]
                for x,r in points:
                    v=r[key];y=v["mean"] if key=="gain" else v["estimate"];xs.append(x);ys.append(y);low.append((v["mean_sem"] or 0.) if key=="gain" else y-v["wilson95"][0]);high.append((v["mean_sem"] or 0.) if key=="gain" else v["wilson95"][1]-y)
                g=ROOT.TGraphAsymmErrors(len(xs),array("d",xs),array("d",ys),array("d",[0.]*len(xs)),array("d",[0.]*len(xs)),array("d",low),array("d",high));g.SetMarkerStyle(20);g.SetTitle(f"{axis}: {key};{ {'hv':'HV (V)','ed':'Ed (V/cm)','depth':'Local drift fraction'}[axis] };{'Mean gain (SEM)' if key=='gain' else 'Collection probability (95% CI)'}");g.Draw("AP");g.GetXaxis().SetNdivisions(505);keep.append(g)
        c.SaveAs(str(a.output/"single_scan_comparison.png"));c.Close()

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--reference",nargs="+",type=resolve_existing,required=True);p.add_argument("--scans",nargs="*",type=resolve_existing,default=[]);p.add_argument("--gas",type=resolve_existing,required=True);p.add_argument("--output",type=Path,required=True);compare(p.parse_args())

