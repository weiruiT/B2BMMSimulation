"""Shared Phase 2 statistics and typed ROOT serialization."""
import csv
import hashlib
import json
import math
import statistics
from array import array
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config.result_paths import resolve_existing


def read_json(path):
    return json.loads(Path(path).read_text(encoding="utf-8"))


def write_json(path, payload):
    Path(path).write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def rows(path):
    with Path(path).open(newline="", encoding="utf-8") as f:
        yield from csv.DictReader(f)


def wilson(success, total):
    if not 0 <= success <= total:
        raise ValueError("Invalid binomial population")
    if total == 0:
        return {"numerator": success, "denominator": total, "estimate": None, "wilson95": None}
    z = 1.959963984540054
    p = success / total
    scale = 1 + z*z/total
    center = (p + z*z/(2*total))/scale
    radius = z*math.sqrt(p*(1-p)/total + z*z/(4*total*total))/scale
    return {"numerator": success, "denominator": total, "estimate": p,
            "wilson95": [max(0., center-radius), min(1., center+radius)]}


def quantile(sorted_values, q):
    if not sorted_values:
        return None
    i = q * (len(sorted_values)-1)
    lo = math.floor(i); hi = math.ceil(i)
    return sorted_values[lo] + (i-lo)*(sorted_values[hi]-sorted_values[lo])


def stats(values):
    x = sorted(float(v) for v in values if math.isfinite(float(v)))
    n = len(x)
    keys = ("mean", "rms", "sample_std", "mean_sem", "rms_se_delta_method", "median", "q16", "q84")
    if not n:
        return {"n": 0, **dict.fromkeys(keys)}
    mean = statistics.mean(x)
    variance = math.fsum((v-mean)**2 for v in x)/n
    rms = math.sqrt(variance)
    fourth = math.fsum((v-mean)**4 for v in x)/n
    sample_std = math.sqrt(variance*n/(n-1)) if n>1 else None
    rms_se = math.sqrt(max(0., fourth-variance*variance)/(4*n*variance)) if n>1 and variance>0 else None
    return {"n": n, "mean": mean, "rms": rms, "sample_std": sample_std,
            "mean_sem": sample_std/math.sqrt(n) if sample_std is not None else None,
            "rms_se_delta_method": rms_se, "median": quantile(x,.5), "q16": quantile(x,.16), "q84": quantile(x,.84)}


def covariances(columns):
    """Sample covariance on a shared complete-case population."""
    names = list(columns)
    n = len(columns[names[0]]) if names else 0
    if any(len(column)!=n for column in columns.values()):
        raise ValueError("Covariance requires aligned common events")
    matrix = [[statistics.covariance(columns[a], columns[b]) if n>1 else None
               for b in names] for a in names]
    return {"n":n,"columns":names,"sample_covariance":matrix}


def save_root(path, tables, objects):
    """CSV-backed typed TTrees; verify entries and deterministic sampled rows."""
    import ROOT
    ROOT.gROOT.SetBatch(True)
    checks = {}
    output = ROOT.TFile.Open(str(path), "RECREATE")
    if not output or output.IsZombie():
        raise RuntimeError(f"Cannot create {path}")
    sampled = {}
    for name, csv_path, integers, strings in tables:
        with Path(csv_path).open(newline="", encoding="utf-8") as f:
            reader = csv.DictReader(f)
            tree = ROOT.TTree(name, name)
            buffers = {}
            for key in reader.fieldnames:
                if key in strings:
                    buf = ROOT.std.string(); tree.Branch(key, buf)
                elif key in integers:
                    buf = array("q", [0]); tree.Branch(key, buf, key+"/L")
                else:
                    buf = array("d", [0.]); tree.Branch(key, buf, key+"/D")
                buffers[key] = buf
            samples={}; n=0; last=None
            for row in reader:
                for key,buf in buffers.items():
                    if key in strings: buf.assign(row[key])
                    elif key in integers: buf[0]=int(row[key])
                    else: buf[0]=float(row[key])
                if tree.Fill() <= 0: raise RuntimeError(f"ROOT Fill failed: {name}")
                if n<3 or n%10000==0: samples[n]=row
                last=row; n+=1
            if n: samples[n-1]=last
            tree.Write()
            sampled[name]=(n,samples,integers,strings)
    for name,value in objects.items():
        ROOT.TObjString(json.dumps(value,allow_nan=False)).Write(name)
    output.Close()
    f=ROOT.TFile.Open(str(path))
    for name,(n,samples,integers,strings) in sampled.items():
        tree=f.Get(name)
        if not tree or tree.GetEntries()!=n: raise RuntimeError(f"ROOT count mismatch {name}")
        for i,row in samples.items():
            tree.GetEntry(i)
            for key,v in row.items():
                actual=getattr(tree,key)
                if key in strings: ok=str(actual)==v
                elif key in integers: ok=int(actual)==int(v)
                else:
                    v=float(v); actual=float(actual); ok=actual==v or math.isnan(actual) and math.isnan(v)
                if not ok: raise RuntimeError(f"ROOT readback mismatch {name}/{i}/{key}")
        checks[name]={"entries":n,"sampled_rows_readback":len(samples)}
    for name,value in objects.items():
        if json.loads(str(f.Get(name).GetString())) != value: raise RuntimeError(f"ROOT object mismatch {name}")
    f.Close()
    return checks


def plot_distributions(path, panels, title):
    """Overlay A/B distributions with a common 99.5% display range.

    ROOT retains the original raw tables; overflow is visible in the legend.
    """
    import ROOT
    import numpy as np
    ROOT.gROOT.SetBatch(True)
    ROOT.gStyle.SetOptStat(0)
    n=len(panels); nx=3; ny=math.ceil(n/nx)
    canvas=ROOT.TCanvas("phase2_distributions",title,1500,430*ny)
    canvas.Divide(nx,ny)
    keep=[]
    for i,(label,unit,series) in enumerate(panels,1):
        canvas.cd(i)
        arrays={s:np.asarray(v,dtype=np.float64) for s,v in series.items()}
        arrays={s:v[np.isfinite(v)] for s,v in arrays.items()}
        combined=np.concatenate(list(arrays.values())) if arrays else np.array([])
        lo=float(np.min(combined)) if len(combined) else 0.
        hi=float(np.quantile(combined,.995)) if len(combined) else 1.
        if hi<=lo: hi=lo+1.
        hi+=max(1.e-12,(hi-lo)*.01)
        hists=[]
        legend=ROOT.TLegend(.55,.70,.89,.88); legend.SetBorderSize(0)
        for side,values in arrays.items():
            h=ROOT.TH1D(f"phase2_hist_{i}_{side}",f"{label};{unit};Events / entries per bin",60,lo,hi)
            h.SetDirectory(0); h.SetLineColor(ROOT.kBlue+1 if side=="A" else ROOT.kRed+1)
            h.SetLineWidth(2)
            if len(values): h.FillN(len(values),values,np.ones(len(values),dtype=np.float64))
            legend.AddEntry(h,f"{side}: {len(values)}, overflow {int(h.GetBinContent(61))}","l")
            hists.append(h)
        if hists:
            hists[0].SetMaximum(max(1.,max(h.GetMaximum() for h in hists)*1.18))
            for j,h in enumerate(hists): h.Draw("hist" if j==0 else "hist same")
            legend.Draw()
        keep.extend(hists+[legend])
    canvas.SaveAs(str(path)); canvas.Close()
