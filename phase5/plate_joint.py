"""One exact parallel-plate e/ion pair for the complete same-clock readout test."""
from common import Path, np, E, read_json, write_json, write_csv, root, require, sha
from offline import joint
import sys


def box(t,a,b,q):
    return q*np.maximum(0.,np.minimum(t+.125,b)-np.maximum(t-.125,a))/(b-a)/.25


def demo(out):
    require("TEST_ONLY" in str(out),"synthetic isolation")
    out.mkdir()
    folder=out/"csv"
    folder.mkdir()
    t=np.arange(3401)*.25-50
    # Uniform 100 um gap. Birth at 40 um. Artificial electron speed and ion
    # mobility, neither calibrated. Full motion of both charges is in-window.
    test=Path(__file__).with_name("TEST_ONLY.json")
    mu=read_json(test)["actual_mu_cm2_V_ns"]
    meta=dict(model="TEST_ONLY",test_sha=sha(test),actual_mu_cm2_V_ns=mu,
              E_Vcm=10000.,electron_speed_cm_ns=.01,gap_cm=.01,z_cm=.004,t0_ns=.37)
    e=box(t,.37,.77,-.4*E)
    ion=box(t,.37,.37+.006/(mu*10000.),-.6*E)
    np.testing.assert_allclose(.25*np.sum(e+ion),-E,rtol=0,atol=1e-16)
    write_json(out/"signal_settings.json",dict(start_center_ns=-50,dt_ns=.25,bins=len(t),
               ions_enabled=False,sensor_events_per_particle=1,model="TEST_ONLY"))
    write_csv(folder/"signal_checks.csv",(dict(event=0,electrode=k,ionisation_births=1,
              n_collected=int(k!="B"),Q_e_ramo_fC=-.4*E if k!="B" else 0) for k in ("A","B","AB")))
    write_csv(folder/"raw_signal.csv",(dict(event=0,electrode=k,bin=j,t_ns=u,
              n_collected_bin=int(k!="B" and j==203),I_e_fC_per_ns=e[j] if k!="B" else 0.,
              I_ion_fC_per_ns=np.nan,I_total_fC_per_ns=np.nan)
              for k in ("A","B","AB") for j,u in enumerate(t)))
    joint(out,out,[0],dict(t_ns=t,A_fC_ns=ion,B_fC_ns=ion*0,AB_fC_ns=ion))
    write_json(out/"results.json",meta)
    root(out,{k:out/(k+".csv") for k in ["timing","samples","shaped"]},meta,"TEST_ONLY")


if __name__=="__main__":
    demo(Path(sys.argv[1]))
