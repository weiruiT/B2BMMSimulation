#!/usr/bin/env python3
"""Read-only independent full-row check of derived campaign ROOT and plots."""
import argparse
import csv
import json
import math
from pathlib import Path
import ROOT

def check(run):
    report=json.loads((run/"particle_comparison.json").read_text())
    f=ROOT.TFile.Open(str(run/"particle_comparison.root"),"READ")
    assert f and not f.IsZombie()
    result={}
    for name,filename in (("ParticleCaseEvents","particle_case_events.csv"),("ParticleCommonPairs","particle_common_pairs.csv"),
                          ("SourceSelection","source_selection.csv"),("Stability","stability.csv")):
        t=f.Get(name);assert t
        with (run/filename).open(newline="") as stream:
            data=list(csv.DictReader(stream))
        assert t.GetEntries()==len(data)
        for i,r in enumerate(data):
            assert t.GetEntry(i)>0
            for k,v in r.items():
                actual=getattr(t,k)
                try:x=float(v)
                except ValueError: assert str(actual)==v,(name,i,k);continue
                y=float(actual)
                assert x==y or math.isnan(x) and math.isnan(y),(name,i,k,x,y)
        result[name]={"entries":len(data),"all_csv_fields_checked":True}
    f.Close()
    # Rendering output index and reusable drawing objects.
    plots=run/"figures";index=json.loads((plots/"plot_index.json").read_text())
    f=ROOT.TFile.Open(str(plots/"figures.root"),"READ");assert f and not f.IsZombie()
    assert index["common_event_ids"]==report["common_event_ids"]
    assert json.loads(str(f.Get("Metadata").GetString()))["common_event_ids"]==report["common_event_ids"]
    names=[]
    for p in index["plots"]:
        name=p["name"];obj=f.Get(name)
        assert obj and obj.InheritsFrom("TCanvas"),name
        for ext in ("png","svg"):assert (plots/f"{name}.{ext}").stat().st_size>0
        names.append(name)
    assert len(names)==len(set(names))
    classes={}
    for key in f.GetListOfKeys():classes[key.GetClassName()]=classes.get(key.GetClassName(),0)+1
    f.Close()
    return {"run":str(run),"root_trees":result,"canvas_names":names,"plot_object_classes":classes,"status":"VERIFIED"}

if __name__=="__main__":
    ROOT.gROOT.SetBatch(True)
    p=argparse.ArgumentParser();p.add_argument("run",type=Path,nargs="+");p.add_argument("--output",type=Path);a=p.parse_args()
    result=[check(r) for r in a.run]
    if a.output:
        with a.output.open("x",encoding="utf-8") as f:json.dump(result,f,indent=2)
    for r in result:print(r["run"],r["root_trees"],len(r["canvas_names"]),"canvases read back")
