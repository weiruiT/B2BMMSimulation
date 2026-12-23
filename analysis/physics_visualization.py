#!/usr/bin/env python3
"""Publication-style plots of existing measured simulation tables (no synthetic data)."""
import argparse
import math
from pathlib import Path
from array import array
from collections import defaultdict,Counter
import numpy as np
import ROOT
from phase2_common import rows,read_json,write_json,sha,stats,wilson,save_root,resolve_existing

ROOT.gROOT.SetBatch(True)
ROOT.gStyle.SetOptStat(0);ROOT.gStyle.SetPalette(ROOT.kViridis)
ROOT.gStyle.SetTitleFontSize(.043)
ROOT.gStyle.SetLabelSize(.036,"XYZ")
ROOT.gStyle.SetTitleSize(.04,"XYZ")
ROOT.gStyle.SetTitleOffset(1.25,"Y")
COLORS=[ROOT.kAzure+2,ROOT.kRed+1,ROOT.kGreen+2,ROOT.kMagenta+2,ROOT.kOrange+7]
REF="3 mm B2B, HV=760 V, Ed=3500 V/cm, Ar/CO2/CF4=45/15/40"
PION="pi- 350 MeV/c, Ar/CO2/CF4=45/15/40, 293.15 K, 760 Torr"

class Book:
    def __init__(self,out,label=""):
        self.out=out;out.mkdir(parents=True,exist_ok=False)
        self.root=ROOT.TFile.Open(str(out/"figures.root"),"RECREATE")
        self.plots=[];self.serial=0;self.label=label;self.grids={}
    def canvas(self,name,nx,ny):
        c=ROOT.TCanvas(name,name,600*nx,470*ny+40)
        grid=ROOT.TPad(name+"_panels","",0.,0.,1.,.92);grid.Draw();grid.Divide(nx,ny);self.grids[name]=grid;return c
    def pad(self,c,i):
        self.grids[c.GetName()].cd(i);ROOT.gPad.SetLeftMargin(.15);ROOT.gPad.SetBottomMargin(.14);ROOT.gPad.SetGrid();return ROOT.gPad
    def name(self,prefix):
        self.serial+=1;return f"{prefix}_{self.serial:04d}"
    def finish(self,c,objects,description):
        c.cd()
        header=ROOT.TLatex(.025,.975,self.label);header.SetNDC(True);header.SetTextSize(.024);header.Draw()
        # The selection/condition is also visible without opening the plot index.
        note=ROOT.TLatex(.025,.945,description);note.SetNDC(True);note.SetTextFont(42)
        note.SetTextSize(min(.018,.018*130/max(len(description),1)));note.Draw()
        c.Update();name=c.GetName()
        for ext in ("png","svg"):c.SaveAs(str(self.out/f"{name}.{ext}"))
        self.root.cd()
        for obj in objects:
            if hasattr(obj,"Write"):obj.Write(obj.GetName() if obj.GetName()!="TLegend" else self.name("legend"))
        c.Write();self.plots.append({"name":name,"description":description});c.Close()
    def close(self,metadata):
        self.root.cd();ROOT.TObjString(__import__("json").dumps(metadata,allow_nan=False)).Write("Metadata")
        self.root.Close();write_json(self.out/"plot_index.json",{"plots":self.plots,**metadata})

def arr(v):return np.ascontiguousarray([float(x) for x in v if math.isfinite(float(x))],dtype="d")
def overlay(book, title,unit,series,keep,range_=None,logy=False,density=False):
    arrays={k:arr(v) for k,v in series.items()}
    allv=np.concatenate(list(arrays.values())) if arrays else np.array([])
    if range_ is None:
        lo=float(allv.min()) if len(allv) else 0.
        hi=float(np.quantile(allv,.995)) if len(allv) else 1.
        if hi<=lo:hi=lo+1.
        hi+=(hi-lo)*.02
    else:lo,hi=range_
    legend=ROOT.TLegend(.55,.70,.88,.88);legend.SetBorderSize(0);legend.SetFillStyle(0)
    hs=[];nb=60
    # Fixed common bin edges across the overlaid sides.
    if unit=="count" and hi-lo<100:
        lo=math.floor(lo)-.5;hi=math.ceil(hi)+.5;nb=max(1,round(hi-lo))
    for i,(k,v) in enumerate(arrays.items()):
        h=ROOT.TH1D(book.name("distribution"),f"{title};{unit};"+("Density" if density else "Entries per bin"),nb,lo,hi);h.SetDirectory(0)
        if len(v):h.FillN(len(v),v,np.ones(len(v),dtype="d"))
        under=int(h.GetBinContent(0));over=int(h.GetBinContent(nb+1))
        if density and h.Integral("width")>0:h.Scale(1./h.Integral("width"))
        h.SetLineColor(COLORS[i%len(COLORS)]);h.SetLineWidth(2)
        hs.append(h);legend.AddEntry(h,f"{k}: n={len(v)}, out={under+over}","l")
    if hs:
        mx=max(h.GetMaximum() for h in hs);hs[0].SetMaximum(max(1.,mx*(3 if logy else 1.22)))
        if logy:ROOT.gPad.SetLogy();hs[0].SetMinimum(max(1e-6,min((h.GetMinimum(0.) for h in hs if h.GetMaximum()>0),default=1.)*.5))
        for i,h in enumerate(hs):h.Draw("hist"+(" same" if i else ""))
        legend.Draw()
    keep.extend(hs+[legend])
    return hs

def graphs(book,title,xlabel,ylabel,series,keep,logx=False):
    mg=ROOT.TMultiGraph();mg.SetName(book.name("multigraph"));mg.SetTitle(f"{title};{xlabel};{ylabel}")
    legend=ROOT.TLegend(.53,.70,.88,.88);legend.SetBorderSize(0);legend.SetFillStyle(0)
    drawn=0
    for i,(label,points) in enumerate(series.items()):
        p=[q for q in points if all(math.isfinite(float(v)) for v in q[:2])]
        if not p:continue
        x=array("d",[q[0] for q in p]);y=array("d",[q[1] for q in p])
        low=array("d",[q[2] if len(q)>2 and q[2] is not None and math.isfinite(q[2]) else 0. for q in p])
        high=array("d",[q[3] if len(q)>3 and q[3] is not None and math.isfinite(q[3]) else low[j] for j,q in enumerate(p)])
        z=array("d",[0.]*len(p));g=ROOT.TGraphAsymmErrors(len(p),x,y,z,z,low,high)
        g.SetName(book.name("series"));g.SetMarkerStyle(20+i%5);g.SetMarkerSize(1.)
        g.SetMarkerColor(COLORS[i%len(COLORS)]);g.SetLineColor(COLORS[i%len(COLORS)])
        mg.Add(g,"P");legend.AddEntry(g,label,"p");keep.append(g);drawn+=1
    if logx:ROOT.gPad.SetLogx()
    if drawn:mg.Draw("A");legend.Draw();keep.extend([mg,legend])
    else:
        msg=ROOT.TLatex(.2,.5,"No valid observations");msg.SetNDC(True);msg.Draw();keep.append(msg)

def point(x,s):
    return (x,s["mean"],s["mean_sem"])

def ratio(x,p):
    return (x,p["estimate"],p["estimate"]-p["wilson95"][0],p["wilson95"][1]-p["estimate"])

def field_section(a):
    run=a.field;book=Book(a.output,REF);data=defaultdict(list)
    for r in rows(run/"field_grid.csv"):data[r["view"]].append(r)
    def map_plot(view,field,keep,gas_only):
        d=data[view];nx=max(int(r["ix"]) for r in d)+1;nz=max(int(r["iz"]) for r in d)+1
        zscale=10 if view=="full" else 1e4
        zs=sorted(set(float(r["u_cm"])*zscale for r in d));xs=sorted(set(float(r["x_cm"])*1e4 for r in d))
        xmax=xs[-1]+(xs[1]-xs[0])/2;zlo=zs[0]-(zs[1]-zs[0])/2;zhi=zs[-1]+(zs[1]-zs[0])/2
        title=("Potential (all valid FE materials)" if field=="potential_V" else "|E| (gas only, blank non-gas)")
        ztitle="Global z (mm)" if view=="full" else "Distance from anode (#mum)"
        h=ROOT.TH2D(book.name("field"),f"{view}: {title};x (#mum);{ztitle};"+("V" if field=="potential_V" else "kV/cm"),nx,0,xmax,nz,zlo,zhi);h.SetDirectory(0)
        for r in d:
            val=float(r[field])
            if math.isfinite(val) and (not gas_only or int(r["is_gas"])):
                h.SetBinContent(int(r["ix"])+1,int(r["iz"])+1,val if field=="potential_V" else val/1000)
        if field=="potential_V":h.SetMinimum(-1810.);h.SetMaximum(0.)
        else:h.SetMinimum(0.)
        ROOT.gPad.SetRightMargin(.16);h.Draw("COLZ");keep.append(h)
    c=book.canvas("field_cross_section",2,1);keep=[]
    for i,k in enumerate(("potential_V","E_Vcm"),1):
        book.pad(c,i);map_plot("full",k,keep,k!="potential_V")
    book.finish(c,keep,"Actual 3 mm FEM cross-section at y=0.25 pitch (HV760, Ed3500); blank non-gas in field panel.")
    c=book.canvas("mesh_local_fields",2,2);keep=[]
    for i,(s,k) in enumerate((("meshA","potential_V"),("meshA","E_Vcm"),("meshB","potential_V"),("meshB","E_Vcm")),1):
        book.pad(c,i);map_plot(s,k,keep,k!="potential_V")
    book.finish(c,keep,"Actual sampled mesh/amp region; physical geometry, no interpolation of missing FEM values.")
    c=book.canvas("field_z_profiles",2,1);keep=[]
    for i,(k,l,scale) in enumerate((("Ez_Vcm","E_z (V/cm)",1.),("E_Vcm","|E| (kV/cm)",.001)),1):
        book.pad(c,i);graphs(book,"3 mm reference, gas points only","Global z (mm)",l,
            {v:[(float(r["z_cm"])*10,float(r[k])*scale) for r in data[v] if int(r["is_gas"])] for v in ("line_hole","line_quarter")},keep)
    book.finish(c,keep,"Field along gas-only lines across both sides; no line segments bridging non-gas.")
    checks=defaultdict(list)
    for r in rows(run/"periodic_checks.csv"):
        if int(r["is_gas"]) and int(r["partner_is_gas"]):checks[r["test"]].append(r)
    summary={k:{"gas_pairs":len(v),"max_abs_delta_V":max(abs(float(r["delta_V"])) for r in v),
                "max_vector_delta_Vcm":max(math.hypot(*(float(r[f]) for f in ("delta_Ex","delta_Ey","delta_Ez"))) for r in v)} for k,v in checks.items()}
    save_root(a.output/"field_samples.root",[("FieldGrid",run/"field_grid.csv",{"ix","iz","status","is_gas"},{"view"}),
             ("PeriodicChecks",run/"periodic_checks.csv",{"status","partner_status","is_gas","partner_is_gas"},{"test"})],
             {"Metadata":{"scope":"sampled native field, not convergence","source":str(run)}})
    book.close({"condition":REF,"source":str(run),"periodicity_and_reflection_gas_pairs":summary})

def gas_section(a):
    run=a.gas;book=Book(a.output,"Ar/CO2/CF4=45/15/40, 293.15 K, 760 Torr, Penning off; 19 actual points".replace(";"," |"));data=list(rows(run/"csv/gas_transport.csv"))
    defs=[("drift_velocity_cm_per_ns","drift_velocity_error_pct","Drift velocity","cm/ns"),
      ("longitudinal_diffusion_sqrt_cm","longitudinal_diffusion_error_pct","Longitudinal diffusion","#sqrt{cm}"),
      ("transverse_diffusion_sqrt_cm","transverse_diffusion_error_pct","Transverse diffusion","#sqrt{cm}"),
      ("townsend_per_cm","townsend_error_pct","Townsend #alpha","1/cm"),
      ("attachment_per_cm","attachment_error_pct","Attachment #eta","1/cm"),
      ("effective_townsend_per_cm",None,"Effective #alpha-#eta","1/cm")]
    c=book.canvas("gas_transport",3,2);keep=[]
    for i,(k,e,title,u) in enumerate(defs,1):
        book.pad(c,i);p=[]
        for r in data:
            v=float(r[k]);err=abs(v)*float(r[e])/100 if e else math.nan
            p.append((float(r["electric_field_V_per_cm"])/1000,v,err if math.isfinite(err) else None))
        graphs(book,title,"Electric field (kV/cm)",u,{"19 Magboltz points":p},keep,True)
    book.finish(c,keep,"Swarm gas scan: native relative errors where available; effective coefficient covariance unknown, no fabricated error.")
    book.close({"condition":"Ar/CO2/CF4=45/15/40; 293.15 K, 760 Torr, Penning off; actual 19 points","source":str(run)})

def primary_section(a):
    book=Book(a.output,PION);runs=a.primary;reports=[read_json(r/"primary_summary.json") for r in runs]
    base=runs[0];d=defaultdict(list)
    for r in rows(base/"csv/primary_events.csv"):d[r["side"]].append(r)
    c=book.canvas("pion_primary_distributions",2,2);keep=[]
    for i,(key,title,unit) in enumerate((("n_clusters","Clusters / pion","count"),("n_electrons","Conduction electrons / pion","count"),
             ("nearest_cluster_cm","Nearest cluster to Mesh","cm"),("nearest_electron_cm","Nearest electron to Mesh","cm")),1):
        book.pad(c,i);overlay(book,title,unit,{s:[r[key] for r in rr] for s,rr in d.items()},keep,logy=key=="n_electrons")
    book.finish(c,keep,"3 mm normal 10000 pion tracks, A/B; finite values, under/overflow shown; no selection on response.")
    c=book.canvas("pion_path_scaling",2,1);keep=[]
    for i,key in enumerate(("n_clusters","n_electrons"),1):
        book.pad(c,i);p=defaultdict(list)
        for r in reports:
            for s,g in r["sides"].items():
                path=g["statistics"]["path_length_cm"]["mean"]
                p[s].append(point(path,g["statistics"][key]))
                if key=="n_clusters" and s=="A":p["HEED density x path"].append((path,g["heed_api_density_per_cm"]*path))
        graphs(book,"Mean "+key+" vs actual gas path","Path length (cm)","Count / track (SEM)",p,keep)
    book.finish(c,keep,"2/3/3.5 mm normal and 3 mm 30 degrees (gas-only); 10000 independent tracks per condition.")
    inter=defaultdict(list)
    for r in rows(base/"csv/intercluster.csv"):inter[r["side"]].append(float(r["spacing_cm"]))
    c=book.canvas("pion_nearest_spacing",2,1);keep=[]
    rho=reports[0]["sides"]["A"]["heed_api_density_per_cm"];gap=reports[0]["settings"]["gap_a_cm"]
    for i,(key,series) in enumerate((("Nearest cluster, N>0",{s:[r["nearest_cluster_cm"] for r in rr] for s,rr in d.items()}),
                                   ("Finite-window adjacent cluster spacing",inter)),1):
        book.pad(c,i);overlay(book,key,"Distance (cm)",series,keep,range_=(0,gap),logy=False,density=True)
        if i==1:fun=ROOT.TF1(book.name("poisson"),"[0]*exp(-[1]*x)",0,gap);fun.SetParameters(rho/(1-math.exp(-rho*gap)),rho)
        else:
            fun=ROOT.TF1(book.name("poisson"),"[0]*([1]-x)*exp(-[2]*x)",0,gap);fun.SetParameters(1.,gap,rho);fun.SetParameter(0,1./fun.Integral(0,gap))
        fun.SetLineColor(ROOT.kBlack);fun.SetLineStyle(2);fun.SetLineWidth(2);fun.Draw("SAME");keep.append(fun)
    book.finish(c,keep,"Finite-window Poisson reference (black dashed), not imposed fit; normal 3 mm pion.")
    c=book.canvas("pion_AB_joint",2,1);keep=[];pair=list(rows(base/"csv/primary_paired.csv"));correlation={}
    for i,k in enumerate(("clusters","electrons"),1):
        book.pad(c,i);ROOT.gPad.SetRightMargin(.15);ROOT.gPad.SetLogz()
        x=arr(r[f"A_{k}"] for r in pair);y=arr(r[f"B_{k}"] for r in pair)
        lim=max(1.,float(np.quantile(np.concatenate([x,y]),.995))+1)
        correlation[k]=float(np.corrcoef(x,y)[0,1]);noutside=int(np.count_nonzero((x>=lim)|(y>=lim)))
        h=ROOT.TH2D(book.name("joint"),f"Same pion {k}: n={len(x)}, out={noutside};A;B;Counts",60,0,lim,60,0,lim);h.SetDirectory(0)
        h.FillN(len(x),x,y,np.ones(len(x),dtype="d"));h.Draw("COLZ");keep.append(h)
    book.finish(c,keep,"Joint initial ionisation association, not signal correlation; same incoming line, separately generated slabs.")
    book.close({"condition":PION,"source_runs":[str(r) for r in runs],"AB_Pearson":correlation})

def single_section(a):
    ref=a.reference;book=Book(a.output,REF+" | all injections retained")
    d=defaultdict(list)
    for r in rows(ref/"reference_events.csv"):d[r["side"]].append(r)
    c=book.canvas("single_reference_gain_timing",2,2);keep=[]
    for i,(k,title,u,logy) in enumerate((("n_collected","Effective gain incl. zero","count",True),
         ("pre_mesh_time_ns","Primary pre-Mesh arrival (valid)","ns",False),
         ("t_first_ns","First collected arrival (valid)","ns",False),
         ("anode_time_spread_ns","Within-avalanche collection RMS","ns",False)),1):
        book.pad(c,i);overlay(book,title,u,{s:[r[k] for r in rr] for s,rr in d.items()},keep,logy=logy)
    book.finish(c,keep,"Reference per-injection gain and conditional timing; sum of independent seed batches, some mirrored A/B position pairs.")
    planes=read_json(a.planes/"single_comparison.json")["reference"]
    c=book.canvas("mesh_transparency_and_yield",2,1);keep=[]
    for pad,k,title in ((1,"primary_post","Primary vs any-lineage post probability"),(2,"yield","Crossing yield per eligible seed")):
        book.pad(c,pad);plots={}
        for s in "AB":
            for key in ((k,"any_lineage_post") if pad==1 else (k,)):
                label=s+" "+key;plots[label]=[]
                for off,p in planes[s]["planes"].items():
                    plots[label].append(ratio(float(off),p[key]) if pad==1 else point(float(off),p[key]))
        graphs(book,title,"Offset from wire envelope (#mum)","Probability (Wilson95)" if pad==1 else "Mean (SEM)",plots,keep)
    book.finish(c,keep,"Same original 80/side continuous histories at 2/5/10/20 um; probabilities and electron number yield are different.")
    ion=defaultdict(lambda:defaultdict(list));all_ion=defaultdict(lambda:defaultdict(list))
    for run in a.ion_runs:
        for s in "AB":
            for r in rows(run/f"csv/ionisation_summary_{s}.csv"):
                for k in ("first_field_Vcm","first_ionisation_z_cm","amp_to_last_ionisation_ns"):
                    ion[s][k].append(float(r[k]))
            for r in rows(run/f"csv/validation_{s}.csv.ionisations.csv"):
                # Positive local distance from Ge plane, not global signed z.
                all_ion[s]["u_um"].append(((1 if s=="A" else -1)*float(r["z_cm"])-.1)*1e4)
                v=float(r["field_magnitude_Vcm"])
                all_ion[s]["field_kVcm"].append(v/1000)
    c=book.canvas("avalanche_positions_and_fields",2,2);keep=[]
    for i,(title,u,series) in enumerate((("All ionisations: distance from anode","#mum",{s:all_ion[s]["u_um"] for s in "AB"}),
         ("All ionisations: local |E|","kV/cm",{s:all_ion[s]["field_kVcm"] for s in "AB"}),
         ("First ionisation local field","kV/cm",{s:[v/1000 for v in ion[s]["first_field_Vcm"]] for s in "AB"}),
         ("First amp to last ionisation","ns",{s:ion[s]["amp_to_last_ionisation_ns"] for s in "AB"})),1):
        book.pad(c,i);overlay(book,title,u,series,keep,logy=i<=2)
    book.finish(c,keep,"First/last and local ionisation quantities use the 80/side diagnostic cohort. Ionisation callbacks within one avalanche are correlated.")
    book.close({"condition":REF,"reference":str(ref),"diagnostic_runs":[str(p) for p in a.ion_runs],"plane_source":str(a.planes)})

def scan_section(a):
    scan=read_json(a.scan/"scan_physics.json");pts=scan["points"]
    book=Book(a.output,"3 mm B2B, Ar/CO2/CF4=45/15/40 | HV scan Ed=3500 V/cm; Ed scan HV=760 V")
    c=book.canvas("scan_transparency",3,1);keep=[]
    full=[p for p in pts if p["mode"]!="amp_entry"]
    for pad,xkey,xlab in ((1,"HV_V","HV amplitude (V)"),(2,"Ed_Vcm","Drift field (V/cm)"),(3,"Eamp_over_Ed","Nominal Eamp/Ed")):
        book.pad(c,pad);ROOT.gPad.SetLeftMargin(.18);ss=defaultdict(list)
        for p in full:
            if xkey=="HV_V" and p["axis"]!="hv" or xkey=="Ed_Vcm" and p["axis"]!="ed" or xkey=="Eamp_over_Ed" and p["axis"] not in ("hv","ed"):continue
            prob=p["initial_mesh_conditional"]
            if prob["estimate"] is not None:ss[f"{p['axis']} scan {p['side']}, {p['active_sides']}, n={p['n']}"].append(ratio(p[xkey],prob))
        graphs(book,"P(primary post | pre)",xlab,"Probability (Wilson95)",ss,keep)
    book.finish(c,keep,"Initial-electron conditional transmission from full-drift scans, not lineage yield or collection efficiency.")
    c=book.canvas("scan_effective_intrinsic_gain",2,1);keep=[]
    for pad,xkey,xlab,axis in ((1,"HV_V","HV amplitude (V)","hv"),(2,"Ed_Vcm","Drift field (V/cm)","ed")):
        book.pad(c,pad);ROOT.gPad.SetLeftMargin(.18);ss=defaultdict(list)
        for p in pts:
            if p["axis"]!=axis:continue
            mode="Amp-entry" if p["mode"]=="amp_entry" else "Effective"
            ss[f"{mode}, {p['side']}-only, n={p['n']}"].append(point(p[xkey],p["effective_or_amp_entry_gain"]))
        graphs(book,"Mean collected per injected electron",xlab,"Gain (mean #pm SEM)",ss,keep)
    book.finish(c,keep,"Operational amp-entry intrinsic/collection gain bypasses drift and mesh; it is not an exact transmitted-energy-spectrum conditional gain.")
    c=book.canvas("scan_drift_depth",2,1);keep=[]
    for i,k,title in ((1,"mean","Pre-Mesh mean"),(2,"rms","Pre-Mesh population RMS")):
        book.pad(c,i);ss=defaultdict(list)
        for p in full:
            if p["axis"]!="depth":continue
            st=p["pre_measured_ns"];x=p["pre_distance_cm"]["mean"]
            ss[f"Measured {p['side']}, n={st['n']}"].append((x,st[k],st["mean_sem"] if k=="mean" else st["rms_se_delta_method"]))
            if k=="mean":ss["Uniform field d/v"].append((x,p["pre_nominal_ns"]["mean"]))
        if a.reference:
            r=read_json(a.reference/"reference_summary.json")["sides"]["A"]
            # reference nominal is from actual stored statistical surface and seed depth.
            data=next(row for row in rows(a.reference/"reference_events.csv") if row["side"]=="A")
            x=abs(float(data["z0_cm"])-float(data["pre_mesh_z_cm"]));st=r["pre_measured_ns"]
            ss[f"AB reference A, n={st['n']}"].append((x,st[k],st["mean_sem"] if k=="mean" else st["rms_se_delta_method"]))
        graphs(book,title,"Initial-to-pre distance (cm)","ns",ss,keep)
    book.finish(c,keep,"Depth scan at reference HV/Ed, A-only points distinguished from AB reference; times conditional on reaching pre.")
    amp=[p for p in pts if p["mode"]=="amp_entry" and p["HV_V"]==760 and p["Ed_Vcm"]==3500]
    if amp:
        p=amp[0];path=Path(p["run_path"])/f"csv/validation_{p['side']}.csv.endpoints.csv";data=defaultdict(list)
        for r in rows(path):
            if int(r["collected"]):data["event "+r["event"]].append(float(r["t1_ns"]))
        c=book.canvas("amp_entry_collected_arrivals",1,1);keep=[];book.pad(c,1)
        overlay(book,"Actual collected endpoint time, amp-entry 760 V","ns",data,keep)
        book.finish(c,keep,"Independent actual amp-entry injection events, raw collected endpoints; not a muon or detector timing resolution.")
    book.close({"source":str(a.scan),"definition":scan["gain_definition"],"points":len(pts)})

def draw_completion_comparison(book,report):
    comp=report["before_after"];c=book.canvas("particle_before_after_completion",2,2);keep=[]
    for i,(key,title,u) in enumerate((("charge_fC","Mean collected charge","fC"),("collection","Nonzero collection","Probability"),
                         ("first_anode_ns","First time sample STD","ns"),("charge_centroid_ns","Centroid sample STD","ns")),1):
        book.pad(c,i);ss={}
        for label,cases in (("Before",comp["old_cases"]),("After",comp["new_cases"])):
            ps=[]
            for x,name in enumerate(("actual_A","actual_B","AB_joint"),1):
                g=cases[name]
                if key=="collection":ps.append(ratio(x,g[key]))
                elif key=="charge_fC":ps.append(point(x,g[key]))
                else:
                    t=g["native_timing"][key];y=t["sample_std"];ci=(t["bootstrap95"] or {}).get("sample_std")
                    if y is not None:ps.append((x,y,max(0.,y-ci[0]),max(0.,ci[1]-y)) if ci else (x,y))
            ss[f"{label} n={len(comp['old_ids'] if label=='Before' else comp['new_ids'])}"]=ps
        graphs(book,title,"1=A-only; 2=B-only; 3=AB joint",u,ss,keep)
    book.finish(c,keep,"Actual frozen-source before/after cohorts; after contains old IDs and newly completed events. No simulated missing responses.")

def particle_section(a):
    run=a.particle;report=read_json(run/"particle_comparison.json");d=defaultdict(list)
    common=set(report["common_event_ids"]);pairs=list(rows(run/"particle_common_pairs.csv"))
    examples=set(a.particle_example_events) if a.particle_example_events is not None else set(sorted(common)[:2])
    if not a.particle_comparison_only and examples-common:raise ValueError(f"Requested endpoint examples not complete common IDs: {sorted(examples-common)}")
    if a.particle_comparison_only and "before_after" not in report:raise ValueError("No actual before/after comparison in selected report")
    for r in rows(run/"particle_case_events.csv"):
        if int(r["event"]) in common:d[r["case"]].append(r)
    book=Book(a.output,REF+" | pi- 350 MeV/c normal | complete common events="+str(len(common)))
    if a.particle_comparison_only:
        draw_completion_comparison(book,report)
        book.close({"source":str(run),"common_event_ids":sorted(common),"endpoint_example_ids":[],"selection":report.get("selection")})
        return
    c=book.canvas("particle_case_response",2,2);keep=[]
    for i,(title,k,x,u) in enumerate((("Actual collected charge vs source electrons","charge_magnitude_fC","n_primary","fC"),
        ("First collected time by event","first_anode_ns","event","ns"),
        ("Charge centroid by event","charge_centroid_ns","event","ns"),
        ("Within-event arrival RMS","arrival_rms_ns","event","ns")),1):
        book.pad(c,i);ss={}
        for case,rr in d.items():
            ss[f"{case}, n={len(rr)}"]=[(float(r[x]),float(r[k])) for r in rr if int(r["event"]) in common]
        graphs(book,title,"Source electrons" if x=="n_primary" else "Event ID",u,ss,keep)
    book.finish(c,keep,"Five scopes on the same complete common event IDs. Events with zero collection are retained in charge.")
    c=book.canvas("particle_AB_correlations",2,2);keep=[]
    for i,(x,y,title,u) in enumerate((("A_charge_fC","B_charge_fC","AB collected charge","fC"),
          ("A_first_ns","B_first_ns","AB first arrival","ns"),
          ("A_centroid_ns","B_centroid_ns","AB charge centroid","ns")),1):
        book.pad(c,i);graphs(book,title,"A "+u,"B "+u,{"Complete common events":[(float(r[x]),float(r[y])) for r in pairs]},keep)
    book.pad(c,4);ss={}
    for case,g in report["cases"].items():
        p=g["collection"]
        if p["estimate"] is not None:ss[f"{case}: {p['numerator']}/{p['denominator']}"]=[ratio(len(ss)+1,p)]
    graphs(book,"Nonzero collection (Wilson95)","Scope index (legend)","Probability",ss,keep)
    book.finish(c,keep,"Same-event charge/time association and nonzero collection efficiency; missing times not plotted. Intrinsic carrier response.")
    c=book.canvas("particle_min_average_time",2,1);keep=[]
    for i,(base,title) in enumerate((("first","First-anode event time"),("centroid","Charge-centroid time")),1):
        book.pad(c,i);ss={}
        for k in (f"A_{base}_ns",f"B_{base}_ns",f"{base}_min_ns",f"{base}_avg_ns"):
            ss[k]=[(int(r["event"]),float(r[k])) for r in pairs if int(r["both_collected"])]
        graphs(book,title+" (both collected)","Event ID","ns",ss,keep)
    book.finish(c,keep,"Both-valid paired min/mean; covariance and common IDs saved in particle_comparison.json. Not readout timing.")
    c=book.canvas("particle_event_distributions",2,2);keep=[]
    book.pad(c,1)
    overlay(book,"Collected charge; complete common events","fC",{case:[float(r["charge_magnitude_fC"]) for r in rr if int(r["event"]) in common] for case,rr in d.items()},keep)
    for i,(base,title) in enumerate((("first","First collected time"),("centroid","Charge centroid time")),2):
        book.pad(c,i)
        overlay(book,title+"; both collected","ns",{k:[float(r[k]) for r in pairs if int(r["both_collected"])] for k in (f"A_{base}_ns",f"B_{base}_ns",f"{base}_min_ns",f"{base}_avg_ns")},keep)
    book.pad(c,4)
    overlay(book,"Within-event arrival RMS","ns",{case:[float(r["arrival_rms_ns"]) for r in d[case] if int(r["event"]) in common] for case in ("AB_A","AB_B","AB_joint")},keep)
    book.finish(c,keep,"One entry per common event. Charge includes zero; paired times require both sides collected. Out-of-range counts shown in legends.")
    c=book.canvas("particle_primary_charge",2,2);keep=[]
    for pad,(key,title,unit) in enumerate((("n_primary","Initial conduction electrons","count"),("n_collected","Collected electrons","count"),
                ("charge_magnitude_fC","Collected charge magnitude","fC")),1):
        book.pad(c,pad)
        overlay(book,title,unit,{case:[float(r[key]) for r in d[case]] for case in ("AB_A","AB_B","AB_joint")},keep,logy=True)
    book.pad(c,4)
    graphs(book,"Source electrons vs collected charge","Initial electrons","fC",
           {case:[(float(r["n_primary"]),float(r["charge_magnitude_fC"])) for r in d[case]] for case in ("actual_A","actual_B","AB_joint")},keep)
    book.finish(c,keep,"One entry per response scope and complete common event; zero charge retained; long tails stored in ROOT/CSV and overflow indicated.")
    c=book.canvas("particle_native_times",2,2);keep=[]
    for i,(key,title) in enumerate((("first_anode_ns","First collected electron"),("charge_centroid_ns","Collection charge centroid"),
                                      ("arrival_rms_ns","Within-event arrival RMS")),1):
        book.pad(c,i)
        overlay(book,title,"ns",{case:[float(r[key]) for r in d[case]] for case in ("actual_A","actual_B","AB_joint")},keep)
    book.pad(c,4)
    overlay(book,"Paired first-anode difference A-B","ns",{"AB both collected":[float(r["A_first_ns"])-float(r["B_first_ns"]) for r in pairs if int(r["both_collected"])]},keep)
    book.finish(c,keep,"Native finite-time samples within the common event cohort; single-sided missing times never become zero. Signed difference uses both-valid pairs.")

    if (run/"stability.csv").is_file():
        stability=list(rows(run/"stability.csv"))
        c=book.canvas("particle_cumulative_stability",2,2);keep=[]
        defs=(("charge_magnitude_fC","mean","Mean collected charge","fC"),
              ("first_anode_ns","sample_std","First arrival sample STD","ns"),
              ("charge_centroid_ns","sample_std","Centroid sample STD","ns"),
              ("arrival_rms_ns","mean","Mean within-event RMS","ns"))
        for i,(obs,metric,title,unit) in enumerate(defs,1):
            book.pad(c,i);series=defaultdict(list)
            allowed=("actual_A","actual_B","AB_joint","AB_min","AB_avg") if metric=="sample_std" else ("actual_A","actual_B","AB_joint")
            for r in stability:
                if r["observable"]!=obs or r["scope"] not in allowed:continue
                x=float(r["cumulative_n"]);y=float(r[metric])
                if metric=="mean":p=(x,y,float(r["mean_sem"]))
                else:
                    lo,hi=float(r["std_ci_low"]),float(r["std_ci_high"])
                    p=(x,y,max(0.,y-lo),max(0.,hi-y)) if math.isfinite(lo) and math.isfinite(hi) else (x,y)
                series[r["scope"]].append(p)
            graphs(book,title,"Cumulative common event count",unit,series,keep)
        book.finish(c,keep,"Growing sorted common-ID subsets (may skip missing IDs); mean SEM and sample STD bootstrap 95% bars. Paired min/avg both-valid.")

    if (run/"source_selection.csv").is_file():
        sel=list(rows(run/"source_selection.csv"))
        c=book.canvas("particle_missing_source_bias",2,1);keep=[]
        for i,(key,title) in enumerate((("n_primary_AB","Frozen A+B source electrons"),("n_primary_AB","Source count distribution")),1):
            book.pad(c,i)
            yes=[r for r in sel if int(r["complete_common"])];no=[r for r in sel if not int(r["complete_common"])]
            if i==1:
                graphs(book,title,"Source event ID","Initial electrons",{"Complete common":[(float(r["event"]),float(r[key])) for r in yes],
                       "Missing response":[(float(r["event"]),float(r[key])) for r in no]},keep)
            else:
                # Use full source range so the high-multiplicity excluded
                # events remain visible; histograms are raw entries.
                rr=[float(r[key]) for r in sel]
                overlay(book,title,"count",{"Complete common":[r[key] for r in yes],"Missing response":[r[key] for r in no]},keep,
                        range_=(0,max(rr)+1),logy=True)
        book.finish(c,keep,"Frozen source only: missing response IDs are displayed, never assigned zero charge/time. Shows possible timeout selection bias.")

    if "before_after" in report:
        draw_completion_comparison(book,report)
    # Actual endpoint collections per event in physical AB configuration.
    for source in report["input_runs"]:
        p=resolve_existing(source)
        m=read_json(p/"run_parameters.json")
        if m["active_sides"]!="AB" or not (p/"csv/collected_arrivals.csv").is_file():continue
        if not examples.intersection(range(m["start_event"],m["start_event"]+m["events"])):continue
        v=defaultdict(lambda:defaultdict(list))
        for r in rows(p/"csv/collected_arrivals.csv"):
            if int(r["event"]) in common and int(r["event"]) in examples:v[int(r["event"])][r["side"]].append(float(r["t_ns"]))
        for event,series in v.items():
            c=book.canvas(f"particle_collected_arrivals_e{event}",1,1);keep=[];book.pad(c,1)
            overlay(book,f"AB event {event}: actual collected endpoints","Absolute time (ns)",series,keep)
            book.finish(c,keep,"Actual microscopic arrival distribution within a single pion event; endpoint counts are not independent events.")
    book.close({"source":str(run),"common_event_ids":sorted(common),"endpoint_example_ids":sorted(examples),
                "selection":report.get("selection"),"single_MM":"BLOCKED","physical_scope":"intrinsic whole-event carrier response; no signal or electronics"})

def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("section",choices=("field","gas","primary","single","scan","particle"))
    p.add_argument("--output",required=True,type=Path);p.add_argument("--field",type=resolve_existing)
    p.add_argument("--gas",type=resolve_existing);p.add_argument("--primary",type=resolve_existing,nargs="+")
    p.add_argument("--reference",type=resolve_existing);p.add_argument("--planes",type=resolve_existing)
    p.add_argument("--ion-runs",type=resolve_existing,nargs="+");p.add_argument("--scan",type=resolve_existing);p.add_argument("--particle",type=resolve_existing)
    p.add_argument("--particle-example-events",type=int,nargs="*",help="Raw endpoint plots only for these complete event IDs; default first two, empty for none")
    p.add_argument("--particle-comparison-only",action="store_true",help="Only draw an actual before/after comparison from --compare-to analysis output")
    a=p.parse_args();{"field":field_section,"gas":gas_section,"primary":primary_section,"single":single_section,"scan":scan_section,"particle":particle_section}[a.section](a)
if __name__=="__main__":main()
