"""Five ROOT/PNG/SVG plot groups for validated parallel plates and reference signals."""

from pathlib import Path
import math

import numpy as np
import ROOT

from electronics_figures import draw_curves
from iteration3_signal import COLLECTION_MODEL, ELECTRON, TOTAL
from physics_visualization import Book, graphs


def make_figures(out, weighting, plate, entries, raw, summary, sample_time, metadata, requested_event):
    book=Book(out,"B2BMM reference | ideal full-plane anodes | Shockley-Ramo")
    names={COLLECTION_MODEL:"Collection-only proxy",ELECTRON:"Electron induction",TOTAL:"Electron + ion induction"}
    blocked=metadata["electron_ion_status"]=="BLOCKED"
    availability="Mixture ion mobility unavailable; full ion model BLOCKED." if blocked else "Positive avalanche ion drift included where enabled."
    weights=np.genfromtxt(Path(weighting)/"weighting_samples.csv",delimiter=",",names=True)
    canvas=book.canvas("ideal_weighting",2,1)
    keep=[]
    for pad, fields, ylabel in ((1,("phi_A","phi_B","phi_AB"),"Weighting potential"),
                               (2,("Ew_A_z_per_cm","Ew_B_z_per_cm","Ew_AB_z_per_cm"),"E_{w,z} (1/cm)")):
        book.pad(canvas,pad)
        draw_curves(book,ylabel,"Global z (cm)",ylabel,[(s,weights["z_cm"],weights[k],"L")
                    for s,k in zip(("A","B","AB"),fields)],keep)
    book.finish(canvas,keep,"Garfield++ interpolation on a line at fixed x,y. AB weights both ideal planes at one.")

    single=next((c for c in ("single_A","single_B") if c in entries),None)
    cohort=single or ("particle_AB" if "particle_AB" in entries else next(iter(entries)))
    ids=sorted(entries[cohort],key=lambda e:abs(entries[cohort][e][COLLECTION_MODEL]["row"]["Q_fC"]))
    event=requested_event if requested_event is not None else ids[len(ids)//2]
    if event not in entries[cohort]:
        raise ValueError(f"Requested event {event} unavailable in {cohort}")
    t, trace, settings, _=raw[cohort,event]
    models=entries[cohort][event]
    selected=np.flatnonzero((trace["counts"]!=0)|(np.abs(trace["e"])>1e-10))
    if len(selected):
        mask=(t>=t[selected[0]]-2)&(t<=t[selected[-1]]+2)
    else:
        mask=(t>=-5)&(t<=40)
    proxy=models[COLLECTION_MODEL]["q"]/settings["dt_ns"]
    canvas=book.canvas("single_avalanche_current",2,1)
    keep=[]
    book.pad(canvas,1)
    draw_curves(book,f"{cohort}, event {event}","Event time (ns)","Current (fC/ns)",
                [(names[COLLECTION_MODEL],t[mask],proxy[mask],"L"),(names[ELECTRON],t[mask],trace["e"][mask],"L")],keep)
    book.pad(canvas,2)
    draw_curves(book,"Cumulative charge","Event time (ns)","Integrated charge (fC)",
                [(names[m],t[mask],np.cumsum(models[m]["q"])[mask],"L") for m in (COLLECTION_MODEL,ELECTRON)],keep)
    book.finish(canvas,keep,"Same continuous microscopic event, native anode arrivals and induced charge.")

    bench=np.genfromtxt(Path(plate)/"parallel_plate.csv",delimiter=",",names=True)
    canvas=book.canvas("electron_ion_and_integral",2,1)
    keep=[]
    for pad, names_, unit in ((1,("I_e_fC_per_ns","I_ion_fC_per_ns","I_total_fC_per_ns"),"Current (fC/ns)"),
                             (2,("Q_e_fC","Q_ion_fC","Q_total_fC"),"Integrated charge (fC)")):
        book.pad(canvas,pad)
        if not blocked and "particle_AB" in entries:
            particle=next(iter(entries["particle_AB"]))
            ts,tr,setup,_=raw["particle_AB",particle]
            if setup["ions_enabled"]:
                vectors=[tr[k] if pad==1 else setup["dt_ns"]*np.cumsum(tr[k]) for k in ("e","ion","total")]
                series=[(label,ts,y,"L") for label,y in zip(("Electron","Ion","Sum"),vectors)]
                draw_curves(book,f"AB particle {particle}", "Event time (ns)",unit,series,keep)
                continue
        draw_curves(book,"Analytic parallel plates","Time (ns)",unit,[(label,bench["t_ns"],bench[key],"L")
                    for label,key in zip(("Electron","Positive ion","Sum"),names_)],keep)
    book.finish(canvas,keep,("Known deterministic paths in parallel plates. " if blocked else "")+availability)

    cohort="particle_AB" if "particle_AB" in entries else cohort
    if cohort=="particle_AB" and (single or requested_event is None):
        event=sorted(entries[cohort],key=lambda e:abs(entries[cohort][e][COLLECTION_MODEL]["row"]["Q_fC"]))[len(entries[cohort])//2]
    t,_,_,_=raw[cohort,event]
    models=entries[cohort][event]
    visible=(t>=sample_time[0])&(t<=sample_time[-1])
    canvas=book.canvas("shaped_model_comparison",1,1)
    keep=[]
    book.pad(canvas,1)
    curves=[(names[k],t[visible],v["wave"][visible],"L") for k,v in models.items()]
    curves.extend((names[k]+" samples",sample_time,v["samples"],"P") for k,v in models.items())
    draw_curves(book,f"{cohort} event {event}, CR-RC {metadata['tau_ns']:g} ns",
                "Event time (ns)","Normalized amplitude",curves,keep)
    book.finish(canvas,keep,"Same event. 25 ns clock, zero phase, noiseless. "+availability)

    canvas=book.canvas("timing_model_comparison",2,1)
    keep=[]
    for pad,(field,title) in enumerate((("cfd_ns","Continuous 20% CFD"),("fit_t20_ns","Sampled fit 20% crossing")),1):
        book.pad(canvas,pad)
        series={}
        for group,r in summary.items():
            matched=r["paired"][field]
            for j,model in enumerate(names):
                if model not in matched:
                    continue
                s=matched[model]
                value=s["sample_std"]
                ci=s["bootstrap95"]["sample_std"] if s["bootstrap95"] else None
                if value is not None:
                    series.setdefault(f"{group}, n={s['n']}",[]).append(
                        (j+1,value,max(0.,value-ci[0]),max(0.,ci[1]-value)) if ci else (j+1,value))
        graphs(book,title,"1 collection-only | 2 electron | 3 electron+ion","Sample std (ns)",series,keep)
    book.finish(canvas,keep,"Same finite event IDs per group. Distinct single-electron and particle cohorts. "+availability)
    book.close({"electron_ion_status":metadata["electron_ion_status"]})
    f=ROOT.TFile.Open(str(out/"figures.root"),"READ")
    try:
        if len(book.plots)!=5:
            raise ValueError("Expected five plot groups")
        for row in book.plots:
            name=row["name"]
            if not f.Get(name).InheritsFrom("TCanvas") or any(
                    (out/f"{name}.{ext}").stat().st_size==0 for ext in ("png","svg")):
                raise ValueError(f"Invalid figure output {name}")
    finally:
        f.Close()
