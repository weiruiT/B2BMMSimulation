"""Exploratory signed ion-current template and prompt electron approximation."""
from pathlib import Path
import numpy as np

from phase2_common import read_json, rows, sha
from level1_inputs import REFERENCE
from electronics_response import CRRC


class IonTemplate:
    def __init__(self, path, reference, tau_ns, gain_path=None):
        self.meta = read_json(path)
        m = self.meta
        if (m["model"]!="AR_ION_TEMPLATE_EXPLORATORY"
                or any(m[k]!=reference[k] for k in ("field_sha256","gas","mesh_V","drift_V_per_cm"))):
            raise ValueError("Ion template incompatible with Level 1 conditions")
        self.shape = np.asarray(m["shape_per_ns"],dtype=float)
        self.dt = float(m["dt_ns"])
        self.ion_scale = float(m["ion_charge_per_birth_fC"])
        self.prompt_scale = float(m["prompt_charge_per_collected_fC"])
        if (self.shape.ndim!=1 or self.dt!=.25 or len(self.shape)*self.dt!=m["duration_ns"]
                or not np.all(np.isfinite(self.shape)) or not np.isclose(self.shape.sum()*self.dt,1.)
                or not np.isfinite([self.ion_scale,self.prompt_scale]).all()
                or min(self.ion_scale,self.prompt_scale)<=0):
            raise ValueError("Invalid normalised template or charge calibration")
        # All gain records have ni from the SAME injection. Zero collected
        # electrons can coexist with positive ni, so retain their ion signal.
        gain_path = gain_path or REFERENCE/"reference_events.csv"
        self.counts = {(r["run_id"],r["side"],int(r["event"])):(int(r["ni"]),int(r["n_collected"]))
                       for r in rows(gain_path)}
        self.provenance = dict(path=str(Path(path).resolve()),sha256=sha(path),
                gain_sha256=sha(gain_path),training=m["training"],pilot=m["pilot"],
                ion_charge_per_birth_fC=self.ion_scale,prompt_charge_per_collected_fC=self.prompt_scale,
                ion_count_range=m["ion_count_range"],origin=m["origin"],
                source_metadata=m)
        # Each template current bin carries -shape*dt fC per unit magnitude.
        # CR-RC uses positive output for negative input; midpoint quadrature.
        self.time = np.arange(0.,1000.+self.dt,self.dt)
        response = CRRC(tau_ns)(self.time-self.dt/2)
        self.shaped = np.convolve(self.shape*self.dt,response)[:len(self.time)]

    def charges(self, draws):
        n_ions = []
        collected = []
        for d in draws:
            ni,g = self.counts[d.gain_run,d.side,d.gain_event]
            if ni<0 or g!=d.n_collected:
                raise ValueError("Gain/ion identity mismatch")
            n_ions.append(ni)
            collected.append(g)
        return np.asarray(n_ions,dtype=int),np.asarray(collected)*self.prompt_scale

    def response(self, delays):
        if np.any(delays>self.time[-1]):
            raise ValueError("Ion shaping outside tabulation")
        return np.interp(delays,self.time,self.shaped,left=0.)
