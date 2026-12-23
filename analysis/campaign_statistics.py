"""Event-level nonparametric statistics for frozen pion campaign data."""
import math
import numpy as np
from phase2_common import stats, covariances, wilson

def detailed_stats(values, reps=1000, seed=20261208):
    """Keep all finite observations (no clipping); deterministic event bootstrap."""
    a=np.asarray([float(v) for v in values if math.isfinite(float(v))],dtype=float)
    r=stats(a)
    if not len(a):
        return {**r,"min":None,"max":None,"q05":None,"q95":None,"q99":None,
                "central68_halfwidth":None,"bootstrap95":None}
    q=np.quantile(a,[.05,.95,.99])
    r.update(min=float(a.min()),max=float(a.max()),q05=float(q[0]),q95=float(q[1]),q99=float(q[2]),
             central68_halfwidth=(r["q84"]-r["q16"])/2,bootstrap95=None)
    if len(a)>=4 and reps:
        rng=np.random.default_rng(seed)
        # Only independent event IDs are resampled, never individual avalanche
        # electrons. Chunk to bound memory at large production sample sizes.
        estimates=[]
        for j in range(0,reps,128):
            x=a[rng.integers(len(a),size=(min(128,reps-j),len(a)))]
            qq=np.quantile(x,[.16,.5,.84],axis=1)
            estimates.append(np.column_stack((x.mean(axis=1),x.std(axis=1,ddof=1),qq[1],qq[0],qq[2],(qq[2]-qq[0])/2)))
        bounds=np.quantile(np.concatenate(estimates),[.025,.975],axis=0)
        r["bootstrap95"]={k:[float(bounds[0,i]),float(bounds[1,i])] for i,k in enumerate(("mean","sample_std","median","q16","q84","central68_halfwidth"))}
    return r

def paired_association(a,b,reps=1000,seed=20261208):
    """Aligned finite event pairs; retain covariance and bootstrap uncertainty."""
    if len(a)!=len(b):raise ValueError("Unaligned event pairs")
    x=np.array([(float(u),float(v)) for u,v in zip(a,b) if math.isfinite(float(u)) and math.isfinite(float(v))],dtype=float).reshape(-1,2)
    n=len(x);c=covariances({"A":x[:,0].tolist(),"B":x[:,1].tolist()})
    def measures(y):
        if len(y)<2:return None,None
        cov=float(np.cov(y.T,ddof=1)[0,1])
        std=y.std(axis=0,ddof=1)
        return cov,float(cov/(std[0]*std[1])) if all(std>0) else None
    cov,corr=measures(x)
    result={"n":n,"covariance":c,"pearson_r":corr,"sample_covariance_AB":cov,"bootstrap95":None}
    if n>=4 and reps:
        rng=np.random.default_rng(seed);cv=[];cor=[]
        for _ in range(reps):
            c0,r0=measures(x[rng.integers(n,size=n)])
            if c0 is not None:cv.append(c0)
            if r0 is not None:cor.append(r0)
        result["bootstrap95"]={"sample_covariance_AB":np.quantile(cv,[.025,.975]).tolist() if cv else None,
                               "pearson_r":np.quantile(cor,[.025,.975]).tolist() if cor else None}
    return result

def common_selection(scopes,start,stop,require=False):
    intended=set(range(start,stop+1))
    common=sorted(intended.intersection(*(set(v) for v in scopes.values())))
    missing=sorted(intended-set(common))
    if require and missing:raise ValueError(f"Requested continuous event range incomplete: {missing[:30]} (n={len(missing)})")
    return common,missing

def scope_stats(events,times,reps,seed):
    return {"event_count":len(events),"collection":wilson(sum(int(r["n_collected"])>0 for r in events),len(events)),
            "totals":{"n_primary":sum(int(r["n_primary"]) for r in events),"n_collected":sum(int(r["n_collected"]) for r in events)},
            "n_primary":detailed_stats((int(r["n_primary"]) for r in events),reps,seed),
            "n_collected":detailed_stats((int(r["n_collected"]) for r in events),reps,seed),
            "charge_fC":detailed_stats((float(r["charge_magnitude_fC"]) for r in events),reps,seed),
            "native_timing":{t:detailed_stats((float(r[t]) for r in events),reps if t in ("first_anode_ns","charge_centroid_ns","arrival_rms_ns") else 0,seed) for t in times}}
