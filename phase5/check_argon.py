"""Independent whole-history current checks and step-size comparison."""
from common import Path, np, read_json, require, sha, write_json, rows
from iteration3_signal import ELECTRON
import argparse
import ROOT


def read(folder):
    info = read_json(folder/"results.json")
    require(info["model"]=="AR_ION_PROXY" and info["full_history"] and info["complete"],
            "incomplete or non-Ar run")
    f = ROOT.TFile.Open(str(folder/"AR_ION_PROXY.root"))
    require(f and not f.IsZombie(),"cannot read ion file")
    tree = f.Get("currents")
    require(tree.GetEntries()==3*3401,"wrong number of time bins")
    grid = np.arange(3401)*.25-50
    data = np.empty((3,3,len(grid)))
    for j,key in enumerate(("A","B","AB")):
        for i,t in enumerate(grid):
            tree.GetEntry(j*len(grid)+i)
            require(str(tree.side)==key and tree.t_ns==t,"electrode or clock")
            data[j,:,i] = tree.I_e_fC_ns,tree.I_ion_fC_ns,tree.I_total_fC_ns
    f.Close()
    require(np.isfinite(data).all(),"nonfinite current")
    np.testing.assert_allclose(data[:,0]+data[:,1],data[:,2],atol=1e-14,rtol=0)
    np.testing.assert_allclose(data[0]+data[1],data[2],atol=2e-8,rtol=2e-8)
    # Integrate before shaping. The response to a signed electron current has
    # opposite polarity, with peak normalisation of one per fC of input.
    times = {r["model"]:r for r in rows(folder/"timing.csv") if r["side"]=="AB"}
    models = (ELECTRON,"AR_ION_PROXY","IDEAL_ANODE_ELECTRON_PLUS_AR_ION_PROXY")
    charge = data[2].sum(axis=1)*.25
    np.testing.assert_allclose(charge,[float(times[k]["Q_fC"]) for k in models],atol=1e-13,rtol=0)
    x = (grid-grid[0])/50.
    y = -np.convolve(data[2,2]*.25,x*np.exp(1.-x))[:len(grid)]
    saved = [float(r["value_norm"]) for r in rows(folder/"shaped.csv")
             if r["side"]=="AB" and r["model"]==models[-1]]
    np.testing.assert_allclose(y,saved,atol=1e-13,rtol=0)
    total = times[models[-1]]
    return info, data[2], y, dict(Q_e_fC=charge[0], Q_ion_fC=charge[1], Q_sum_fC=charge[2],
            peak_norm=float(total["shaped_peak_norm"]), cfd20_ns=float(total["cfd_ns"]),
            max_sum_error_fC_ns=float(np.max(abs(data[:,2]-data[:,0]-data[:,1]))),
            max_shape_error=float(np.max(abs(y-saved))))


def compare(base, fine):
    require(sha(base/"input.txt")==sha(fine/"input.txt"),"different births or seeds")
    a, ia, wa, sa = read(base)
    b, ib, wb, sb = read(fine)
    require(all(a[k]==b[k] for k in ("binary","inputs","side","signal_sha","birth_sha","ni")),
            "different histories or software")
    require(a["config"]["step_cm"]==2*b["config"]["step_cm"]
            and a["config"]["long_dt_ns"]==2*b["config"]["long_dt_ns"]
            and a["config"]["table_sha256"]==b["config"]["table_sha256"],"step or table")
    np.testing.assert_array_equal(ia[0],ib[0])
    labels = [[r["boundary"] for r in rows(p/"tracks.csv")] for p in (base,fine)]
    require(len(labels[0])==len(labels[1])==a["ni"],"track count")
    return dict(base=sa, fine=sb, delta_Q_ion_fC=sb["Q_ion_fC"]-sa["Q_ion_fC"],
        delta_CFD20_ns=sb["cfd20_ns"]-sa["cfd20_ns"],
        max_delta_wave_norm=float(np.max(abs(wa-wb))),
        changed_inferred_boundaries=sum(u!=v for u,v in zip(*labels)))


if __name__=="__main__":
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("base",type=Path)
    parser.add_argument("fine",type=Path)
    parser.add_argument("output",type=Path)
    args=parser.parse_args()
    require(not args.output.exists(),"refuse overwrite")
    result=compare(args.base,args.fine)
    write_json(args.output,result)
    print(result)
