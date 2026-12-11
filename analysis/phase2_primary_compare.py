#!/usr/bin/env python3
"""Independent HEED length/angle and finite-window Poisson reference comparison."""
import argparse
import math
import statistics
from array import array
from pathlib import Path
from phase2_common import rows,read_json,write_json,stats,resolve_existing


def finite_spacing_mean(rate,length):
    # Expected distribution of observed consecutive pairs in a finite window
    # is proportional to (L-s)*exp(-lambda*s); long intervals are censored.
    n=2048; step=length/n
    def integral(power):
        return step*math.fsum((.5 if i in (0,n) else 1.)*(i*step)**power*(length-i*step)*math.exp(-rate*i*step) for i in range(n+1))
    return integral(1)/integral(0)


def compare(runs,out):
    result={"studies":[],"scope":"HEED gas-only; finite-window homogeneous Poisson reference, not imposed model"};points=[]
    for run in runs:
        summary=read_json(run/"primary_summary.json");cfg=summary["settings"];record={"run_id":run.name,"settings":cfg,"sides":{}}
        for side,p in summary["sides"].items():
            st=p["statistics"];length=st["path_length_cm"]["mean"];rate=p["heed_api_density_per_cm"]
            record["sides"][side]={"path_cm":length,"observed_mean_clusters":st["n_clusters"],"observed_mean_electrons":st["n_electrons"],"observed_density_per_cm":p["cluster_density_total_per_cm"],"heed_density_per_cm":rate,"expected_clusters":rate*length,"observed_spacing_cm":st["intercluster_cm"],"poisson_finite_window_spacing_mean_cm":finite_spacing_mean(rate,length),"observed_nearest_cluster_cm":st["nearest_cluster_cm"],"poisson_nearest_cluster_conditional_mean_cm":p["poisson_reference"]["nearest_cluster_conditional_mean_cm"],"zero_cluster":p["zero_cluster"],"zero_electron":p["zero_electron"],"poisson_zero_cluster":p["poisson_reference"]["zero_cluster_probability"]}
            points.append((length,st["n_clusters"]["mean"],st["n_clusters"]["mean_sem"],rate*length))
        if cfg["sides"]=="AB":
            paired=list(rows(run/"csv/primary_paired.csv"));record["paired_symmetry"]={}
            for field in ("clusters","electrons"):
                a=[int(r[f"A_{field}"]) for r in paired];b=[int(r[f"B_{field}"]) for r in paired]
                d=stats(x-y for x,y in zip(a,b));record["paired_symmetry"][field]={"A_minus_B":d,"paired_mean_z_screen":d["mean"]/d["mean_sem"] if d["mean_sem"] else None,"pearson_correlation":statistics.correlation(a,b)}
        result["studies"].append(record)
    out.mkdir(parents=True,exist_ok=False);write_json(out/"primary_comparison.json",result)
    import ROOT,numpy as np
    ROOT.gROOT.SetBatch(True);ROOT.gStyle.SetOptStat(0)
    c=ROOT.TCanvas("primary_scaling","HEED path length scaling",850,650);ROOT.gPad.SetGrid()
    x,y,ey,ref=(array("d",[p[i] for p in points]) for i in range(4));zero=array("d",[0.]*len(points))
    graph=ROOT.TGraphErrors(len(x),x,y,zero,ey);graph.SetTitle("Mean clusters vs full gas path;Gas path length (cm);Mean cluster count");graph.SetMarkerStyle(20);graph.SetMarkerColor(ROOT.kBlue+1);graph.Draw("AP")
    expectation=ROOT.TGraph(len(x),x,ref);expectation.SetMarkerStyle(24);expectation.SetMarkerColor(ROOT.kRed+1);expectation.Draw("P SAME")
    legend=ROOT.TLegend(.15,.72,.40,.87);legend.AddEntry(graph,"HEED sample mean (SEM)","p");legend.AddEntry(expectation,"HEED density x path","p");legend.Draw();c.SaveAs(str(out/"primary_path_scaling.png"));c.Close()
    # Compare full-spacing and nearest-cluster distributions for the first AB study.
    base=next((r for r in runs if read_json(r/"primary_settings.json")["sides"]=="AB"),None)
    if base:
        sb=read_json(base/"primary_summary.json");cfg=sb["settings"];c=ROOT.TCanvas("poisson_compare","Finite-window Poisson references",1200,850);c.Divide(2,2);keep=[]
        for i,side in enumerate("AB"):
            st=sb["sides"][side];rate=st["heed_api_density_per_cm"];L=st["statistics"]["path_length_cm"]["mean"];gap=cfg[f"gap_{side.lower()}_cm"];k=rate/abs(math.cos(math.radians(cfg["theta_deg"])))
            for j,(field,file,length,formula) in enumerate((("spacing_cm","intercluster.csv",L,"[0]*([1]-x)*exp(-[2]*x)"),("nearest_cluster_cm","primary_events.csv",gap,"[0]*exp(-[1]*x)"))):
                c.cd(i*2+j+1);ROOT.gPad.SetLogy();values=np.array([float(r[field]) for r in rows(base/"csv"/file) if r["side"]==side],dtype=np.float64);values=values[np.isfinite(values)]
                h=ROOT.TH1D(f"poisson_h_{i}_{j}",f"{side} {field};Distance (cm);Density (1/cm)",60,0,length);h.FillN(len(values),values,np.ones(len(values),dtype=np.float64));h.Scale(1./h.Integral("width"));h.SetLineColor(ROOT.kBlue+1);h.Draw("hist")
                func=ROOT.TF1(f"poisson_f_{i}_{j}",formula,0,length)
                if j==0:func.SetParameters(1.,length,rate)
                else:func.SetParameters(1.,k)
                func.SetParameter(0,1./func.Integral(0,length));func.SetLineColor(ROOT.kRed);func.Draw("same")
                legend=ROOT.TLegend(.43,.73,.89,.88);legend.AddEntry(h,"HEED observed","l");legend.AddEntry(func,"Finite-window Poisson ref.","l");legend.Draw();keep.extend([h,func,legend])
        c.SaveAs(str(out/"primary_poisson_comparison.png"));c.Close()


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--runs",nargs="+",required=True,type=resolve_existing);p.add_argument("--output",type=Path,required=True);a=p.parse_args();compare(a.runs,a.output)
