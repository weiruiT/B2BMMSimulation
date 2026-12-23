"""Plot observed normalised profiles and a same-draw Level 1 comparison."""
import argparse
from pathlib import Path
import numpy as np
import ROOT
from common import rows, read_json, sha, write_json, require
from phase2_common import stats

ROOT.gROOT.SetBatch(True)
ROOT.gStyle.SetOptStat(0)


def draw_curves(pad, x, curves, title, xlabel, ylabel, xmax=None, legend_box=(.56,.59,.95,.89)):
    pad.SetLeftMargin(.17); pad.SetBottomMargin(.13)
    pad.SetRightMargin(.04); pad.SetTopMargin(.10)
    pad.SetGridy()
    max_x=x[-1] if xmax is None else xmax
    y=np.array([c[1][x<=max_x] for c in curves])
    lo=min(0.,float(y.min())); hi=max(0.,float(y.max()))
    span=hi-lo or 1.
    frame=pad.DrawFrame(float(x[0]),lo-.05*span,float(max_x),hi+.12*span)
    frame.SetTitle(title)
    frame.GetXaxis().SetTitle(xlabel); frame.GetYaxis().SetTitle(ylabel)
    frame.GetYaxis().SetTitleOffset(1.65)
    legend=ROOT.TLegend(*legend_box)
    legend.SetBorderSize(0); legend.SetFillColor(ROOT.kWhite); legend.SetTextSize(.025)
    objects=[frame,legend]
    for label,values,color,width in curves:
        graph=ROOT.TGraph(len(x),np.ascontiguousarray(x),np.ascontiguousarray(values))
        graph.SetLineColor(color); graph.SetLineWidth(width)
        graph.Draw("L SAME"); legend.AddEntry(graph,label,"l")
        objects.append(graph)
    legend.Draw()
    return objects


def plot(study,base,ion,out):
    out.mkdir(parents=True)
    cfg=read_json(study/"template.json")
    rr=list(rows(study/"shapes.csv"))
    t=np.array([float(r["t_ns"]) for r in rr])
    colors=[ROOT.TColor.GetColor(c) for c in ("#2874a6","#cc6633","#4b9872","#9064b0","#ddac28","#7996a8")]
    metrics=list(rows(study/"metrics.csv"))
    curves=[]
    # For large studies display six gain-spaced examples; all histories still
    # enter the metrics and training mean where applicable.
    displayed=sorted(metrics,key=lambda r:int(r["ni"]))
    if len(displayed)>6:
        displayed=[displayed[i] for i in np.linspace(0,len(displayed)-1,6,dtype=int)]
    for j,r in enumerate(displayed):
        k=r["id"]
        label=f"{r['side']} event {k.rsplit('_',1)[1]} (ni={r['ni']})"
        curves.append((label,np.array([float(v[k]) for v in rr]),colors[j%len(colors)],1))
    curves.append(("Mean training template",np.array(cfg["shape_per_ns"]),ROOT.kBlack,3))
    c=ROOT.TCanvas("profiles","Ion templates",1450,660); c.Divide(2,1)
    keep=draw_curves(c.cd(1),t,curves,f"Normalised ion current ({len(metrics)} histories)",
                     "Time from first ion birth bin [ns]","-I_{ion}/|Q_{ion}| [1/ns]",250)
    cumulative=[(label,np.cumsum(v)*cfg["dt_ns"],color,w) for label,v,color,w in curves]
    keep+=draw_curves(c.cd(2),t,cumulative,"Cumulative fraction (750 ns integral)",
                     "Time [ns]","Fraction of net charge",250,legend_box=(.56,.16,.95,.46))
    for ext in ("png","svg","root"): c.SaveAs(str(out/("template_profiles."+ext)))
    require(sha(base/"electrons.csv")==sha(ion/"electrons.csv"),"different gain draws")
    b=[r for r in rows(base/"events.csv") if r["side"]=="AB"]
    z=[r for r in rows(ion/"events.csv") if r["side"]=="AB"]
    require(len(b)==len(z) and all(r["event"]==s["event"] and r["source_event"]==s["source_event"] and
            r["phase_ns"]==s["phase_ns"] for r,s in zip(b,z)),"different draws or clocks")
    valid=[(float(r["cfd20_ns"]),float(s["cfd20_ns"])) for r,s in zip(b,z)
           if r["cfd_status"]==s["cfd_status"]=="ok"]
    delta=np.array([s-r for r,s in valid])
    report=dict(events=len(b),common_valid=len(valid),collection_cfd=stats(r for r,s in valid),
                ion_template_cfd=stats(s for r,s in valid),paired_delta_ns=stats(delta))
    write_json(out/"level1_comparison.json",report)
    canvas=ROOT.TCanvas("paired","Level 1 paired comparison",1450,660); canvas.Divide(2,1)
    p,q=[list(rows(r/"example.csv")) for r in (base,ion)]
    x=np.array([float(r["t_ns"]) for r in p])
    waves=[("Collection proxy",np.array([float(r["AB_norm"]) for r in p]),colors[0],2),
           ("Prompt + ion template",np.array([float(r["AB_norm"]) for r in q]),colors[1],3)]
    keep2=draw_curves(canvas.cd(1),x,waves,"Same HEED and gain draws (50 ns shaping)",
                      "Time [ns]","Shaped amplitude [normalised]",350,legend_box=(.62,.76,.95,.89))
    pad=canvas.cd(2);pad.SetLeftMargin(.13);pad.SetBottomMargin(.13);pad.SetGridy()
    low,high=float(delta.min()),float(delta.max())
    margin=max(.1,.05*(high-low))
    hist=ROOT.TH1D("delta","Paired CFD20 shift;Delta t [ns];Events / bin",40,low-margin,high+margin)
    for v in delta: hist.Fill(v)
    hist.SetLineColor(colors[1]);hist.SetLineWidth(2);hist.Draw("HIST")
    label=ROOT.TLatex();label.SetNDC();label.SetTextSize(.035)
    label.DrawLatex(.52,.83,f"N = {len(valid)} / {len(b)}")
    label.DrawLatex(.52,.78,f"Mean = {delta.mean():.2f} ns")
    keep2.extend([hist,label])
    for ext in ("png","svg","root"): canvas.SaveAs(str(out/("level1_comparison."+ext)))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    for name in ("study","base","ion","output"): parser.add_argument(name,type=Path)
    a=parser.parse_args()
    plot(a.study,a.base,a.ion,a.output)
