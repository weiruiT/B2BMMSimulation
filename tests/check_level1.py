"""Full numerical readback of a Level 1 run, using an independent pulse formula."""
from pathlib import Path
import sys
import math

import numpy as np
import ROOT

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"analysis"))
from level1_inputs import REFERENCE
from phase2_common import read_json, rows

ROOT.gROOT.SetBatch(True)


def audit(path):
    cfg = read_json(path/"metadata.json")
    n = cfg["events"]
    gain_path=Path(cfg["library_path"])/"gain.csv" if cfg.get("library_path") else REFERENCE/"reference_events.csv"
    gain = {(r["run_id"], r["side"], int(r["event"])):int(r["n_collected"])
            for r in rows(gain_path)}
    template = cfg.get("ion_template")
    if template:
        m = template["source_metadata"]
        ni_bank = {(r["run_id"],r["side"],int(r["event"])):int(r["ni"])
                   for r in rows(gain_path)}
        tf = np.arange(0.,1000.25,.25)
        delay = (tf[:,None]-(np.arange(len(m["shape_per_ns"]))+.5)*.25)/cfg["tau_ns"]
        shaped = (np.maximum(delay,0)*np.exp(1-np.maximum(delay,0))) @ np.array(m["shape_per_ns"])*.25
    file = ROOT.TFile.Open(str(path/"level1.root"))
    assert file and not file.IsZombie()
    events, electrons, samples = (file.Get(k) for k in ("Events","ElectronDraws","Samples"))
    component = file.Get("TemplateCharge") if template else None
    if template:
        assert component.GetEntries()==3*n
    assert events.GetEntries() == 3*n and samples.GetEntries() == 16*n
    e, worst = 0, 0.
    for i in range(n):
        samples.GetEntry(16*i)
        source = samples.source_event
        events.GetEntry(3*i)
        clock = events.phase_ns
        time = -50 + clock + np.arange(16)*25
        waves = []
        charges = []
        ions = []
        for j,side in enumerate(("A","B","AB")):
            events.GetEntry(3*i+j)
            assert str(events.side)==side and (events.event,events.source_event,events.phase_ns)==(i,source,clock)
            if j < 2:
                q, t, ni = [], [], []
                for _ in range(events.n_inside):
                    assert electrons.GetEntry(e)>0
                    e += 1
                    assert (electrons.event,electrons.source_event,str(electrons.side))==(i,source,side)
                    g = gain[str(electrons.gain_run),side,electrons.gain_event]
                    assert g == electrons.n_collected
                    q.append(g)
                    if template:
                        ni.append(ni_bank[str(electrons.gain_run),side,electrons.gain_event])
                    t.append(electrons.creation_ns+electrons.depth_cm/cfg["speed_cm_per_ns"])
                    assert abs(t[-1]-electrons.proxy_ns)<1e-12
                x = (time[:,None]-np.array(t))/cfg["tau_ns"]
                prompt = np.where(x > 0,x*np.exp(1-x),0) @ np.array(q)
                if template:
                    waves.append(prompt*m["prompt_charge_per_collected_fC"]
                        + np.interp(time[:,None]-np.array(t),tf,shaped,left=0.) @ np.array(ni)*m["ion_charge_per_birth_fC"])
                    ions.append(ni)
                else:
                    waves.append(prompt*1.602176634e-4)
                charges.append((q,t))
            else:
                q,t = [a+b for a,b in zip(*charges)]
                waves.append(waves[0]+waves[1])
                if template:
                    ni=ions[0]+ions[1]
            if template:
                component.GetEntry(3*i+j)
                assert (component.event,str(component.side),component.ni)==(i,side,sum(ni))
                assert math.isclose(component.prompt_fC,sum(q)*m["prompt_charge_per_collected_fC"],abs_tol=1e-12)
                assert math.isclose(component.ion_fC,sum(ni)*m["ion_charge_per_birth_fC"],abs_tol=1e-12)
            assert len(q)==events.n_inside and sum(q)==events.n_collected
            assert math.isclose(events.charge_fC,sum(q)*1.602176634e-4,abs_tol=1e-12)
            if sum(q):
                assert math.isclose(events.centroid_ns,math.fsum(a*b for a,b in zip(q,t))/sum(q),abs_tol=1e-12)
            else:
                assert math.isnan(events.centroid_ns) and math.isnan(events.first_ns)
        actual = []
        for k in range(16):
            samples.GetEntry(i*16+k)
            assert (samples.event,samples.source_event,samples.sample,samples.t_ns)==(i,source,k,time[k])
            actual.append((samples.A_norm,samples.B_norm,samples.AB_norm))
        worst = max(worst,float(np.max(np.abs(np.asarray(waves).T-actual))))
    assert e == electrons.GetEntries() and worst < 1e-9
    file.Close()
    print(path.name, "events", n, "electrons", e, "sample values", n*48, "max abs error", worst)


if __name__=="__main__":
    if not __debug__ or len(sys.argv)<2:
        raise SystemExit("Use python tests/check_level1.py RUN [RUN ...] with assertions enabled")
    for run in sys.argv[1:]:
        audit(Path(run))
