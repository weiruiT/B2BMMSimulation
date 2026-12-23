"""Inspect the first Level 1 draws, including the actual 16-point common clock."""
import argparse
from pathlib import Path

import numpy as np
import ROOT

from level1 import CRRC, ELECTRON_FC, pulse, Draw
from phase2_common import read_json, rows, sha

ROOT.gROOT.SetBatch(True)
ROOT.gStyle.SetOptStat(0)


def plot(run, output):
    cfg = read_json(run/"metadata.json")
    if read_json(run/"status.json")["status"] != "completed":
        raise ValueError("Incomplete Level 1 run")
    output.mkdir(parents=True, exist_ok=False)
    count = min(4, cfg["events"])
    pulses = [[] for _ in range(count)]
    ion_model = None
    ion_draws = [[] for _ in range(count)]
    if "ion_template" in cfg:
        from level1_ion import IonTemplate
        template = Path(cfg["ion_template"]["path"])
        if sha(template)!=cfg["ion_template"]["sha256"]:
            raise ValueError("Changed ion template")
        gain_path=Path(cfg["library_path"])/"gain.csv" if cfg.get("library_path") else None
        ion_model=IonTemplate(template,cfg,cfg["tau_ns"],gain_path)
    for row in rows(run/"electrons.csv"):
        i = int(row["event"])
        if i >= count:
            break
        pulses[i].append((float(row["proxy_ns"]),int(row["n_collected"])))
        if ion_model:
            ion_draws[i].append(Draw(*[convert(row[k]) for k,convert in
                zip(Draw._fields, (int,int,str,int,int,float,float,float,float,float,float,float,str,int,int))]))
    data = [r for r in rows(run/"events.csv") if r["side"]=="AB"][:count]
    sample = []
    for r in rows(run/"samples.csv"):
        if int(r["event"]) >= count:
            break
        sample.append(r)
    beam = cfg["primary_settings"]
    canvas = ROOT.TCanvas("Level1", "Level 1", 1420, 680)
    canvas.Divide(2,1,0.001,0.001)
    retained = []
    colors = [ROOT.TColor.GetColor(c) for c in ("#1566b1","#e17916","#138477","#9d4393")]
    for panel in (1,2):
        pad = canvas.cd(panel)
        pad.SetLeftMargin(.14)
        pad.SetRightMargin(.045)
        pad.SetTopMargin(.17)
        pad.SetBottomMargin(.13)
        pad.SetTicks(1,1)
        pad.SetGridy()
        title = "Collected charge per seed" if panel == 1 else "Combined CR-RC response"
        unit = "|Q| per seed [fC]" if panel == 1 else "Amplitude [normalised]"
        xmax = max(32.,max((t for a in pulses for t,_ in a),default=0.)+1) if panel==1 else 355.
        ymax = max((g*ELECTRON_FC for a in pulses for _,g in a),default=0.) if panel==1 else max(float(r["peak_norm"]) for r in data)
        frame = pad.DrawFrame(-1 if panel==1 else -50,0,xmax,1.5*ymax if ymax>0 else 1)
        frame.GetXaxis().SetTitle("Time from HEED origin [ns]")
        frame.GetYaxis().SetTitle(unit)
        for axis, offset in ((frame.GetXaxis(),1.2),(frame.GetYaxis(),1.45)):
            axis.SetTitleSize(.043)
            axis.SetLabelSize(.035)
            axis.SetTitleOffset(offset)
        text = ROOT.TLatex()
        text.SetNDC()
        text.SetTextSize(.042)
        text.SetTextFont(62)
        text.DrawLatex(.14,.932,title)
        text.SetTextFont(42)
        text.SetTextSize(.029)
        desc = (f"{cfg['particle']}  {beam['momentum_eV_c']/1e6:g} MeV/c   #theta = {beam['theta_deg']:g} deg   "
                "3 mm   760 V   3500 V/cm") if panel==1 else (
                f"{'Ar ion template' if ion_model else 'Level 1 proxy'}   |   AB   |   #tau = {cfg['tau_ns']:g} ns   |   dots: 25 ns clock")
        text.DrawLatex(.14,.877,desc)
        legend = ROOT.TLegend(.16,.635,.94,.817)
        legend.SetBorderSize(0)
        legend.SetFillColor(ROOT.kWhite)
        legend.SetFillStyle(1001)
        legend.SetTextSize(.029)
        for i,(a,r) in enumerate(zip(pulses,data)):
            times = np.array([t for t,g in a])
            gains = np.array([g for t,g in a])
            color = colors[i]
            if panel==1:
                graph = ROOT.TGraph()
                for t,g in a:
                    graph.AddPoint(t,g*ELECTRON_FC)
                graph.SetMarkerStyle([20,21,22,33][i])
                graph.SetMarkerSize(1.2)
                graph.SetMarkerColor(color)
                if a:
                    graph.Draw("P same")
                label = f"Draw {i}   HEED {r['source_event']}    {r['n_positive']}/{r['n_inside']} positive    {float(r['charge_fC']):.2f} fC"
                legend.AddEntry(graph,label,"p")
            else:
                x = np.arange(-50.,355.25,.25)
                if ion_model:
                    ni,prompt=ion_model.charges(ion_draws[i])
                    y=pulse(x,times,prompt/ELECTRON_FC,CRRC(cfg["tau_ns"]))
                    y+=pulse(x,times,ni*ion_model.ion_scale/ELECTRON_FC,ion_model.response)
                else:
                    y = pulse(x,times,gains,CRRC(cfg["tau_ns"]))
                graph = ROOT.TGraph(len(x),x,y)
                graph.SetLineColor(color)
                graph.SetLineWidth(2)
                graph.Draw("L same")
                points = ROOT.TGraph()
                for point in sample[16*i:16*(i+1)]:
                    points.AddPoint(float(point["t_ns"]),float(point["AB_norm"]))
                points.SetMarkerStyle(20)
                points.SetMarkerSize(.85)
                points.SetMarkerColor(color)
                points.Draw("P same")
                retained.append(points)
                label = f"Draw {i}   centroid {float(r['centroid_ns']):.2f} ns    CFD20 {float(r['cfd20_ns']):.2f} ns"
                legend.AddEntry(graph,label,"l")
            retained.append(graph)
        legend.Draw()
        retained.extend((legend,frame,text))
    for ext in ("png","svg","root"):
        canvas.SaveAs(str(output/("level1."+ext)))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run",type=Path)
    parser.add_argument("output",type=Path)
    args = parser.parse_args()
    plot(args.run,args.output)
