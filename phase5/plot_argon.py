"""Single-injection Ar proxy: signed induced currents, integrals and CR-RC readout."""
import argparse
from pathlib import Path

import numpy as np
import ROOT

from common import read_json, rows, require
from iteration3_signal import ELECTRON

ION = "AR_ION_PROXY"
SUM = "IDEAL_ANODE_ELECTRON_PLUS_AR_ION_PROXY"


def plot(run, out):
    meta = read_json(run/"results.json")
    require(meta["model"] == ION and meta["full_history"] and meta["complete"],
            "need a complete AR_ION_PROXY single injection")
    out.mkdir(exist_ok=False)
    data = [r for r in rows(run/"currents.csv") if r["side"]=="AB"]
    t = np.array([float(r["t_ns"]) for r in data])
    current = np.array([[float(r[k]) for r in data] for k in
                        ("I_e_fC_ns","I_ion_fC_ns","I_total_fC_ns")])
    np.testing.assert_allclose(current[0]+current[1],current[2],atol=1e-14)
    names = (ELECTRON, ION, SUM)
    records = [r for r in rows(run/"shaped.csv") if r["side"]=="AB"]
    waves = np.array([[float(r["value_norm"]) for r in records if r["model"]==k] for k in names])
    samples = [r for r in rows(run/"samples.csv") if r["side"]=="AB" and r["model"]==SUM]
    integrated = np.cumsum(current,axis=1)*.25
    ref = float(t[np.argmax(np.abs(current[0]))])
    ROOT.gROOT.SetBatch(True)
    ROOT.gStyle.SetOptStat(0)
    canvas = ROOT.TCanvas("argon", "Single injection", 1490, 975)
    canvas.Divide(2,2,.002,.002)
    keep = []
    colors = [ROOT.TColor.GetColor(c) for c in ("#1265AF","#D56A0B","#007969")]
    def panel(index, title, subtitle, x, values, unit, curves, limits=None):
        pad = canvas.cd(index)
        pad.SetLeftMargin(.15)
        pad.SetRightMargin(.045)
        pad.SetBottomMargin(.14)
        pad.SetTopMargin(.245)
        pad.SetTicks(1,1)
        lo,hi = limits or (x[0],x[-1])
        mask = (x >= lo) & (x <= hi)
        visible = values[list(curves)][:,mask]
        low, high = min(0.,visible.min()),max(0.,visible.max())
        span = high-low or 1.
        frame = pad.DrawFrame(lo,low-.07*span,hi,high+.09*span)
        frame.GetYaxis().SetTitle(unit)
        frame.GetXaxis().SetTitle("Time [ns]")
        for axis,offset in ((frame.GetXaxis(),1.12),(frame.GetYaxis(),1.45)):
            axis.SetLabelSize(.039)
            axis.SetTitleSize(.044)
            axis.SetTitleOffset(offset)
        text = ROOT.TLatex()
        text.SetNDC()
        text.SetTextFont(62)
        text.SetTextSize(.05)
        text.DrawLatex(.15,.923,title)
        text.SetTextFont(42)
        text.SetTextSize(.034)
        text.DrawLatex(.15,.861,subtitle)
        for j,i in enumerate(curves):
            graph = ROOT.TGraph(len(x),np.ascontiguousarray(x),np.ascontiguousarray(values[i]))
            graph.SetLineWidth(3 if i!=2 else 2)
            graph.SetLineColor(colors[i])
            if i==2:
                graph.SetLineStyle(7 if index==1 else 1)
            graph.Draw("L SAME")
            text.SetTextColor(colors[i])
            text.DrawLatex(.15+.27*j,.792,("Electrons","Ar ion proxy","Sum")[i])
            keep.append(graph)
        keep.extend([frame,text])
    panel(1,"Prompt current   |   detail", f"Reference 3 mm, {meta['side']} injection, event 0, AB electrode",
          t,current,"I [fC/ns]",(0,1,2),(ref-1.5,ref+2.5))
    panel(2,"Positive-ion current",f"{meta['ni']} avalanche ions, pure Ar mobility, no diffusion",
          t,current*1000,"I [10^{-3} fC/ns]",(1,))
    panel(3,"Induced charge in the readout window","Signed integral from -50.125 ns, includes partial tail",
          t+.125,integrated,"Q [fC]",(0,1,2))
    panel(4,"Ideal CR-RC response","50 ns shaping, dots show the sum sampled every 25 ns",
          t,waves,"Amplitude [normalised]",(0,1,2))
    points = ROOT.TGraph()
    for r in samples:
        points.AddPoint(float(r["t_ns"]),float(r["value_norm"]))
    points.SetMarkerColor(colors[2])
    points.SetMarkerStyle(20)
    points.SetMarkerSize(1.)
    points.Draw("P SAME")
    for ext in ("png","svg","root"):
        canvas.SaveAs(str(out/("electron_ion."+ext)))


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("run",type=Path)
    p.add_argument("output",type=Path)
    args = p.parse_args()
    plot(args.run,args.output)
