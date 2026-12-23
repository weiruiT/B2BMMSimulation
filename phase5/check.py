"""Independent cross-file checks on the delivered diagnostic sample, read only."""
import sys
from common import Path, np, math, S, rows, read_json, require, sha, wilson, write_json
from library import Swarm, assemble
from plan import accepted
from summary import interval, kernels


def validate(d, dest):
    require(not dest.exists(), "refusing overwrite")
    report={}
    swarm=Swarm.nominal()
    records=list(rows(S/"phase02_reference_combined_20261205/reference_events.csv"))
    for side in "AB":
        data=[r for r in records if r["side"]==side]
        report[side+"_legacy_5um"]=dict(
            mean_std_ns=interval([r["drift_time_ns"] for r in data]),
            all_gain=interval([r["n_collected"] for r in data]),
            before_pre_loss=[r["primary_loss_type"] for r in data if r["primary_reached_pre"]=="0"])
    plan=d/"smoke"
    hits=list(rows(d/"summary/observations.csv"))
    for task in read_json(plan/"plan.json")["tasks"]:
        folder=accepted(plan/task["task"])
        group=[r for r in hits if r["task"]==task["task"]]
        require(len(group)==3,"missing observations")
        h=group[1]
        bank=list(kernels(folder,task))
        for kernel in bank:
            if kernel.kind=="direct":
                x,y=(float(h[k]) for k in ["x0_cm","y0_cm"])
                t=0.
                u=kernel.u
                use_bulk=False
                g=None
            else:
                x,y=(float(h[k]) for k in ["x_cm","y_cm"])
                t=kernel.clock
                u=.15
                use_bulk=True
                g=Swarm((u-.02)/t,0,0,0)
            # A deterministic time shift checks library bookkeeping, not diffusion.
            out,draw=assemble(bank,[(1,kernel.side,u,x,y,0.)],np.random.default_rng(1),
                              use_bulk=use_bulk,swarm=g)
            np.testing.assert_allclose(out.sum(axis=1),kernel.current.sum(axis=1),rtol=1e-11,atol=1e-12)
            require(abs(draw[0][2])<1e-10,"double clock")
        report[task["task"]]=dict(kinds=[k.kind for k in bank],
                                   upstream_net_fC=float(h["Q_full_fC"])-float(h["Q_rel_fC"]))
    report["test_only"]={}
    for name in ["A","B","Afine","center"]:
        p=d/("TEST_ONLY_"+name)
        a=np.genfromtxt(p/"long.csv",names=True,delimiter=",")
        data=read_json(p/"results.json")
        dt=data["config"]["long_dt_ns"]
        err=max(np.max(abs(a[k+"_fC_ns"]-a["native_"+k])) for k in ("A","B","AB"))
        require(err<1e-8,"native signal mismatch")
        v=np.genfromtxt(p/"plate.csv",names=True,delimiter=",")
        report["test_only"][name]=dict(max_I_error_fC_ns=float(err),
             max_plate_error_ns=float(np.nanmax(abs(v["end_ns"]-v["expected_ns"]))),
             max_plate_bin_fC=float(10*max(abs(v["I_fC_ns"]-v["analytic_fC_ns"]))),
             Q_AB_fC=float(sum(a["AB_fC_ns"])*dt))
    first,second=[{v["id"]:v for v in rows(d/k/"tracks.csv")} for k in ["TEST_ONLY_A","TEST_ONLY_Afine"]]
    require(first.keys()==second.keys() and all(first[k]["seed"]==second[k]["seed"] for k in first),"stream changed")
    report["step_changes"]={k:max(abs(float(first[i][k])-float(second[i][k])) for i in first)
                            for k in ("t_ns","x_cm","y_cm","z_cm","Q_AB_fC")}
    # Aggregate two fine bins onto exactly the same coarse edges.
    a,b=[np.genfromtxt(d/k/"long.csv",names=True,delimiter=",")["AB_fC_ns"] for k in ["TEST_ONLY_A","TEST_ONLY_Afine"]]
    report["step_changes"]["max_bin_fC"]=float(max(abs(a-b.reshape(-1,2).mean(axis=1)))*2.5)
    a=np.genfromtxt(d/"TEST_ONLY_pair/samples.csv",names=True,dtype=None,encoding="utf8",delimiter=",")
    y={m:a["value_norm"][(a["side"]=="AB")&(a["model"]==m)] for m in set(a["model"])}
    err=max(abs(y["IDEAL_ANODE_ELECTRON_ION_SIGNAL"]-y["IDEAL_ANODE_ELECTRON_SIGNAL"]-y["ion"]))
    require(err<1e-14,"shaping linearity")
    report["pair_max_sample_error"]=float(err)
    budget={}
    for um in (500,1500,2900,2990):
        mean,sd,width,S0=swarm.predict((um-200)*1e-4)
        budget[str(um)]=dict(mean_ns=mean,sigma_ns=sd,sigma_xy_cm=width,attachment=1-S0,
                             n95_one_loss=math.ceil(math.log(.05)/math.log(S0)),
                             n25_expected=math.ceil(25/(1-S0)))
    report["nominal_planning"]=budget
    write_json(dest,report)


if __name__=="__main__":
    validate(*map(Path,sys.argv[1:]))
