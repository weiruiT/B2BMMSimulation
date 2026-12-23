"""Read existing tables only. No simulation. ROOT canvases with PNG and SVG."""
import argparse
from common import Path, np, read_json, write_json, rows, require, sha
import ROOT as r
r.gROOT.SetBatch(True)
r.gStyle.SetOptStat(0)
r.gStyle.SetTextFont(42)
r.gStyle.SetTitleFont(42,"XYZ")
r.gStyle.SetLabelFont(42,"XYZ")
r.gStyle.SetEndErrorSize(3)
colors=[r.TColor.GetColor(c) for c in ("#006493","#cf5723","#008364","#863c86")]
keep=[]


def graph(x,y,err=None):
    x,y=[np.ascontiguousarray(z,dtype="d") for z in (x,y)]
    if err is None:
        return r.TGraph(len(x),x,y)
    return r.TGraphErrors(len(x),x,y,np.zeros(len(x)),np.ascontiguousarray(err,dtype="d"))


def label(x,y,text,size=.035,color=1):
    a=r.TLatex()
    a.SetNDC()
    a.SetTextFont(42)
    a.SetTextSize(size)
    a.SetTextColor(color)
    a.DrawLatex(x,y,text)
    keep.append(a)


def panel(c,i,title,axes,items,log=False,style="L"):
    pad=c.cd(i)
    pad.SetMargin(.15,.04,.14,.19)
    pad.SetTicks(1,1)
    pad.SetGridy()
    pad.SetLogy(log)
    m=r.TMultiGraph()
    legend=r.TLegend(.115,.825,.96,.887)
    legend.SetNColumns(len(items))
    legend.SetFillStyle(0)
    legend.SetBorderSize(0)
    legend.SetTextSize(.031)
    for j,(key,g) in enumerate(items):
        g.SetMarkerStyle([20,24,21,25][j])
        g.SetMarkerSize(1.25)
        g.SetMarkerColor(colors[j])
        g.SetLineColor(colors[j])
        g.SetLineWidth(3)
        g.SetLineStyle([1,2,3,4][j])
        m.Add(g,style)
        legend.AddEntry(g,key,"p" if style=="P" else "l")
    m.SetTitle(";"+axes)
    m.Draw("A")
    if axes.startswith("Depth from mesh"):
        m.GetXaxis().SetLimits(.008,3.4)
    for ax in (m.GetXaxis(),m.GetYaxis()):
        ax.SetTitleSize(.042)
        ax.SetLabelSize(.036)
        ax.SetNdivisions(505)
    m.GetYaxis().SetTitleOffset(1.6)
    legend.Draw()
    label(.09,.94,title,.043)
    keep.extend([m,legend])


def main(d,out,summary):
    out.mkdir()
    f=r.TFile.Open(str(out/"figures.root"),"CREATE")
    index={}
    def canvas(name):
        c=r.TCanvas(name,name,1440,650)
        c.Divide(2,1,.006,.005)
        return c
    def save(c,note,inputs):
        name=c.GetName()
        c.cd()
        label(.06,.014,note,.027)
        c.Write()
        for ext in ["png","svg"]:
            c.SaveAs(str(out/f"{name}.{ext}"))
        index[name]=dict(note=note,inputs={str(k):sha(k) for k in inputs})
        c.Close()
    if (d/"audit/data.root").exists():
        a=r.TFile.Open(str(d/"audit/data.root"))
        c=canvas("births")
        for j,(expr,lo,hi,xtitle) in enumerate([("(abs(z_cm)-0.1)*10000",0,125,"d from anode [#mum]"),
                                               ("t_ns",14,16.6,"Birth time [ns]")],1):
            pad=c.cd(j)
            pad.SetMargin(.15,.04,.14,.19)
            pad.SetLogy()
            pad.SetTicks()
            items=[]
            for s in "AB":
                h=r.TH1D("birth"+str(j)+s,";"+xtitle+";Ionisations / bin",100,lo,hi)
                h.SetDirectory(0)
                for run in ("16","64"):
                    tree=a.Get("Births"+s+run)
                    tree.SetEstimate(tree.GetEntries()+1)
                    n=tree.Draw(expr,"","goff")
                    x=tree.GetV1()
                    x.reshape((n,))
                    h.FillN(n,np.asarray(x),np.ones(n))
                require(h.Integral()==h.GetEntries(),"overflow")
                items.append(h)
            for i,h in enumerate(items):
                h.SetLineWidth(3)
                h.SetLineColor(colors[i])
                h.SetMinimum(.5)
                h.SetMaximum(max(v.GetMaximum() for v in items)*3)
                h.Draw("hist same" if i else "hist")
                label(.17+.41*i,.85,f"{'AB'[i]}   {int(h.GetEntries())} births",.037,colors[i])
            label(.09,.94,"Reference   /   "+("Birth depth" if j==1 else "Avalanche clock"),.043)
            keep.extend(items)
        a.Close()
        f.cd()
        save(c,"760 V   |   80 injections per side, including zero yield   |   Correlated births, raw counts   |   No underflow or overflow",[d/"audit/data.root"])
    path=d/"fields/results.json"
    if path.exists():
        data=read_json(path)["grid"]
        c=canvas("fields")
        for j,(k,stat,axis) in enumerate([("sEz_Vcm","std","SD(sE_{z}) [V/cm]"),
                                         ("phi_AB","mean","Mean #phi_{w,AB}")],1):
            items=[]
            for s,side in [(1,"A"),(-1,"B")]:
                v=[p for p in data if p["sign"]==s]
                items.append((side,graph([p["u_mm"] for p in v],[p[k][stat] for p in v])))
            panel(c,j,"Reference   /   "+("Field variation" if j==1 else "Weighting potential"),
                  "Depth from mesh [mm];"+axis,items,j==1,"LP")
            r.gPad.SetLogx()
        save(c,"32 #times 32 positions per side and depth   |   Spatial variation, no statistical errors   |   A and B overlap",[path])
    if (d/"TEST_ONLY_center/results.json").exists():
        c=canvas("TEST_ONLY_ions")
        p=d/"TEST_ONLY_center"
        a=np.genfromtxt(p/"plate.csv",names=True,delimiter=",")
        a=a[(a["sign"]==1)&(a["n"]==1)]
        panel(c,1,"TEST_ONLY   /   Plate closure","Time [#mus];Accumulated Q [10^{-5} fC]",
              [(name,graph(a["t_ns"]/1e3,np.cumsum(a[k])*1e6))
               for name,k in [("DriftIon","I_fC_ns"),("Analytic","analytic_fC_ns")]])
        b=np.genfromtxt(p/"long.csv",names=True,delimiter=",")
        dt=read_json(p/"results.json")["config"]["long_dt_ns"]
        ids=np.unique(np.r_[np.arange(np.searchsorted(b["t_ns"],800.125),len(b),24),len(b)-1])
        q=np.cumsum(b["AB_fC_ns"])*dt
        panel(c,2,"TEST_ONLY   /   Backflow example","Time [#mus];Remaining signed Q [10^{-6} fC]",
              [("A, birth 17130",graph(b["t_ns"][ids]/1e3,(q[-1]-q[ids])*1e6))])
        save(c,"Constant mobility, no diffusion   |   One selected trajectory per panel   |   Right panel zooms in on the tail after 0.8 #mus",[p/"plate.csv",p/"long.csv"])
    p=d/"TEST_ONLY_pair/shaped.csv"
    if p.exists():
        from iteration3_signal import ELECTRON,TOTAL,COLLECTION_MODEL
        data=[x for x in rows(p) if x["side"]=="AB"]
        c=canvas("TEST_ONLY_pair")
        for j,(field,axis) in enumerate([("I_fC_ns","-I [10^{-6} fC/ns]"),("value_norm","Output [10^{-6} norm]")],1):
            items=[]
            for key,name in [(ELECTRON,"Electron"),("ion","Ion"),(TOTAL,"Sum"),(COLLECTION_MODEL,"Proxy")]:
                a=[x for x in data if x["model"]==key]
                x=np.array([float(v["t_ns"]) for v in a])
                y=np.array([float(v[field]) for v in a])
                if j==1:
                    x,y=x[(x>=-1)&(x<=3)],-y[(x>=-1)&(x<=3)]
                items.append((name,graph(x,y*1e6)))
            panel(c,j,"TEST_ONLY   /   "+("Prompt current" if j==1 else "CR-RC, 50 ns"),"Time [ns];"+axis,items)
        save(c,"Analytic plate pair at 0.37 ns   |   Prompt zoom at left   |   Full observation window at right   |   Proxy is separate",[p])
    p=summary/"observations.csv"
    if p.exists():
        data=list(rows(p))
        c=canvas("reference")
        panels=[("dt_res_ns","Time residual [ns]"),("dx_cm","#Deltax [#mum]")]
        for j,(k,axis) in enumerate(panels,1):
            items=[]
            for side in "AB":
                a=[v for v in data if v["side"]==side and float(v["depth_um"])>300 and np.isfinite(float(v["t_ns"]))]
                if a:
                    items.append((side,graph([float(v["ref_cm"])*10 for v in a],
                        [float(v[k])*(1e4 if j==2 else 1) for v in a],
                        [float(v["bracket_ns"]) for v in a] if j==1 else None)))
            if items:
                panel(c,j,"Reference   /   "+("First passage" if j==1 else "Transverse displacement"),
                      "Surface depth [mm];"+axis,items,False,"P")
        if any(float(v["depth_um"])>300 and np.isfinite(float(v["t_ns"])) for v in data):
            save(c,"Repeated planes on each path   |   t minus L/v at 3500 V/cm   |   Bars denote full step interval, not statistical uncertainty",[p])
        c=canvas("response")
        for j,(k,axis) in enumerate([("first_rel_ns","First arrival [ns]"),("Q_rel_fC","Induced Q [fC]")],1):
            items=[]
            for side in "AB":
                for direct in ["0","1"]:
                    a=[v for v in data if v["side"]==side and v["kernel"]=="1" and v["direct"]==direct and np.isfinite(float(v[k]))]
                    if a:
                        items.append((side+(" direct" if int(direct) else " crossing"),graph([float(v["n_collected"]) for v in a],[float(v[k]) for v in a])))
            if items:
                panel(c,j,"Reference   /   "+("Relative timing" if j==1 else "Electron integral"),
                      "Collected electrons;"+axis,items,False,"P")
        if any(v["kernel"]=="1" for v in data):
            save(c,"Individual injections   |   u = 0.20 mm   |   First arrival conditional on collection   |   No population error estimate",[p])
    f.Close()
    f=r.TFile.Open(str(out/"figures.root"))
    for k in index:
        require(f.Get(k) and all((out/(k+"."+e)).stat().st_size>1000 for e in ("svg","png")),"figure readback")
    f.Close()
    write_json(out/"plot_index.json",index)


if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("data",type=Path)
    p.add_argument("out",type=Path)
    p.add_argument("--summary",type=Path)
    a=p.parse_args()
    main(a.data,a.out,a.summary or a.data/"summary")
