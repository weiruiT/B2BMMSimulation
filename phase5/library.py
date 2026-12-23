"""Research prototype, lengths cm, times ns. No implicit extrapolation."""
from dataclasses import dataclass
import numpy as np
from common import PITCH, require, gas_point
from depth_response import accumulate


@dataclass(frozen=True)
class Swarm:
    v: float
    dl: float
    dt: float
    eta: float

    @classmethod
    def nominal(cls):
        g=gas_point()
        require(float(g["townsend_per_cm"])==0,"multiplication requires a different model")
        return cls(*(float(g[k]) for k in ("drift_velocity_cm_per_ns","longitudinal_diffusion_sqrt_cm",
                                           "transverse_diffusion_sqrt_cm","attachment_per_cm")))

    def predict(self,L):
        require(L>0 and self.v>0 and min(self.dl,self.dt,self.eta)>=0,"invalid propagation")
        return L/self.v, self.dl*np.sqrt(L)/self.v, self.dt*np.sqrt(L), np.exp(-self.eta*L)

    def advance(self,L,x,y,rng):
        mean,sigma,width,survival=self.predict(L)
        if rng.random()>=survival:
            return None
        # Drift-diffusion first passage: Var(T) = mean^3 / shape.
        t=rng.wald(mean,mean**3/sigma**2) if sigma else mean
        require(t>0 and np.isfinite(t),"invalid first-passage time")
        dx,dy=rng.normal(0.,width*np.sqrt(t/mean),2)
        return t,x+dx,y+dy


@dataclass(frozen=True)
class Kernel:
    key: str
    side: str
    u: float
    kind: str          # direct (full injection) or crossing (downstream only)
    phase: tuple
    ne_collected: int
    clock: float       # absolute time of the reference state in birth CSV
    current: np.ndarray  # relative time bins, 3 electrodes, fC/ns
    births: str        # original file, same key as current
    component: str="electron"


def assemble(bank, primaries, rng, *, component="electron", use_bulk=False,
             swarm=None, phase_bins=8, dt=.25, bins=3401):
    """Preserve each source cluster's x,y,t. Exact or conditional downstream draw.
    A missing phase cell is a hard error. No upstream induced current in bulk mode.
    Returns draw identities and time translations for later same-history ion replay.
    """
    require(component in ("electron","ion","joint","proxy") and dt>0 and phase_bins>=1,"model")
    dest=np.zeros((3,bins))
    selected=[]
    for key,side,u,x,y,t in primaries:
        require(side in ("A","B") and 0<=u<.3 and np.isfinite([x,y,t]).all(),"primary")
        mode="direct"
        if use_bulk and u>.020+1e-12:
            require(swarm is not None,"explicit propagation parameters required")
            state=swarm.advance(u-.020,x,y,rng)
            if state is None:
                selected.append((key,"lost",None))
                continue
            elapsed,x,y=state
            t+=elapsed
            u=.020
            mode="crossing"
        def cell(phase):
            return tuple(np.floor(np.array(phase)%1*phase_bins).astype(int))
        target=cell((x/PITCH,y/PITCH))
        pool=[k for k in bank if k.side==side and k.kind==mode and abs(k.u-u)<1e-12
              and k.component==component and cell(k.phase)==target]
        require(pool,"missing phase, depth, component or reference state")
        k=pool[rng.integers(len(pool))]
        require(k.current.shape==(3,bins) and np.isfinite(k.current).all(),"incomplete kernel")
        for dst,src in zip(dest,k.current):
            accumulate(dst,src,t/dt)
        selected.append((key,k.key,t-k.clock))
    return dest,selected
