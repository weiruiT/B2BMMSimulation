#!/usr/bin/env python3
"""Plot the six measured macro-transport quantities with native MC errors."""
import argparse
import math
from pathlib import Path
from array import array
from phase2_common import rows,read_json,sha,write_json,resolve_existing


def plot(run):
    import ROOT
    ROOT.gROOT.SetBatch(True)
    data=list(rows(run/"csv/gas_transport.csv"))
    status=read_json(run/"run_status.json")
    if status["status"]!="completed": raise ValueError("Gas run incomplete")
    definitions=[("drift_velocity_cm_per_ns","drift_velocity_error_pct","Drift velocity","cm/ns"),
        ("longitudinal_diffusion_sqrt_cm","longitudinal_diffusion_error_pct","Longitudinal diffusion","#sqrt{cm}"),
        ("transverse_diffusion_sqrt_cm","transverse_diffusion_error_pct","Transverse diffusion","#sqrt{cm}"),
        ("townsend_per_cm","townsend_error_pct","Townsend coefficient","cm^{-1}"),
        ("attachment_per_cm","attachment_error_pct","Attachment coefficient","cm^{-1}"),
        ("effective_townsend_per_cm",None,"Effective Townsend #alpha-#eta","cm^{-1}")]
    x=array("d",[float(r["electric_field_V_per_cm"])/1000 for r in data]); zx=array("d",[0]*len(x))
    c=ROOT.TCanvas("gas_phase2","Magboltz uniform-field transport",1500,900); c.Divide(3,2)
    keep=[]
    for i,(key,error,title,unit) in enumerate(definitions,1):
        c.cd(i); ROOT.gPad.SetLogx(); ROOT.gPad.SetGrid(); ROOT.gPad.SetLeftMargin(.15)
        y=array("d",[float(r[key]) for r in data]); errors=array("d",[(abs(v)*float(r[error])/100 if error and math.isfinite(float(r[error])) else 0.) for v,r in zip(y,data)])
        g=ROOT.TGraphErrors(len(x),x,y,zx,errors); g.SetTitle(f"{title};E (kV/cm);{unit}")
        g.SetMarkerStyle(20); g.SetMarkerSize(.7); g.SetLineColor(ROOT.kBlue+1); g.Draw("ALP"); keep.append(g)
    c.SaveAs(str(run/"gas_transport_distributions.png")); c.SaveAs(str(run/"gas_transport_distributions.pdf")); c.Close()
    write_json(run/"gas_plot_metadata.json",{"source_csv_sha256":sha(run/"csv/gas_transport.csv"),"points":len(data),"error_bars":"native MC relative percent converted to absolute; unavailable errors drawn without bars, alpha-eta covariance unavailable; lines guide the eye between simulated points"})


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("run",type=resolve_existing);plot(p.parse_args().run)
