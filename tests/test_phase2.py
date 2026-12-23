import math
import sys
import unittest
import tempfile
from pathlib import Path

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"analysis"))
from phase2_common import stats,wilson
from phase2_muon import aggregate_event,combine_arrivals,time_statistics,TIMES
from phase2_compare_muon import seed_metrics
from phase2_extract_prefix import complete_rows


class Phase2Tests(unittest.TestCase):
    def test_no_ionisation_event_retained(self):
        source={"n_clusters":0,"n_electrons":0,"n_inside":0}
        r=aggregate_event(1,"A",True,source,[],None,0.01)
        self.assertEqual(r["n_primary"],0);self.assertEqual(r["n_collected"],0)
        self.assertTrue(math.isnan(r["first_anode_ns"]) and math.isnan(r["gain_per_primary"]))
        self.assertEqual(wilson(0,1)["estimate"],0)
        self.assertIsNone(wilson(0,0)["estimate"])

    def test_initial_electron_with_zero_collection_kept(self):
        source={"n_clusters":1,"n_electrons":1,"n_inside":1}
        r=dict.fromkeys(("ne","ni","n_endpoints","n_collected","pre_eligible","post_eligible","primary_pre","primary_post","any_post","descendants_post","post_yield","n_ion_drift","n_ion_mesh","n_ion_amp","n_ion_outside"),0)
        r.update(transported=1,ne=1,n_endpoints=1,pre_eligible=1,post_eligible=1,primary_pre=1,first_pre_ns=2.,first_post_ns=math.nan,first_ionisation_ns=math.nan,first_amp_ns=math.nan)
        e=aggregate_event(1,"A",True,source,[r],(.02,0.),.01)
        self.assertEqual(e["n_primary"],1);self.assertEqual(e["gain_per_primary"],0);self.assertTrue(math.isnan(e["first_anode_ns"]))

    def test_combined_charge_weighted_moments_and_missing_side(self):
        a={"n_collected":2,"first_anode_ns":1.,"mean_anode_ns":2.,"last_anode_ns":3.,"arrival_rms_ns":1.}
        b={"n_collected":1,"first_anode_ns":5.,"mean_anode_ns":5.,"last_anode_ns":5.,"arrival_rms_ns":0.}
        c=combine_arrivals([a,b]);self.assertEqual(c["charge_centroid_ns"],3.);self.assertAlmostEqual(c["arrival_rms_ns"],math.sqrt(8/3))
        missing={"n_collected":0};self.assertEqual(combine_arrivals([missing,b])["first_anode_ns"],5.)
        self.assertTrue(math.isnan(combine_arrivals([missing,missing])["first_anode_ns"]))

    def test_native_and_common_cohorts_with_covariance(self):
        a=dict.fromkeys(TIMES,1.);a["event"]=0
        b=dict.fromkeys(TIMES,3.);b["event"]=1;b["first_anode_ns"]=4.
        c=dict.fromkeys(TIMES,5.);c["event"]=2;c["first_post_ns"]=math.nan
        result=time_statistics([a,b,c])
        self.assertEqual(result["native"]["first_anode_ns"]["n"],3)
        self.assertEqual(result["common_event_ids"],[0,1]);self.assertEqual(result["covariance"]["n"],2)
        self.assertAlmostEqual(result["sum_covariance_ns2"],result["sample_anode_variance_ns2"])

    def test_quantiles_and_missing_values(self):
        s=stats([0.,1.,2.,math.nan]);self.assertEqual(s["n"],3);self.assertEqual(s["median"],1.);self.assertAlmostEqual(s["q16"],.32)
        self.assertIsNone(stats([math.nan])["mean"])


    def test_prefix_refuses_trailing_incomplete_row(self):
        with tempfile.TemporaryDirectory() as td:
            f=Path(td)/"sample.csv"
            f.write_bytes(b"event,side,x\n0,A,1\n0,B,2")
            header,rows=complete_rows(f,0,1)
            self.assertEqual(header,["event","side","x"])
            self.assertEqual(rows,[{"event":"0","side":"A","x":"1"}])
            f.write_bytes(b"event,side,x\n0,A,1\n0,B,2\n1,A,3\n")
            _,rows=complete_rows(f,0,1)
            self.assertEqual(len(rows),2)

    def test_seed_metrics_keeps_distinct_denominators(self):
        a=dict.fromkeys(("pre_eligible","primary_pre","post_eligible","primary_post","any_post","post_yield","transported","n_collected","ne","n_ion_drift","n_ion_mesh","n_ion_amp","n_ion_outside"),0)
        a.update(pre_eligible=1,primary_pre=1,post_eligible=1,any_post=1,post_yield=2,transported=1,n_collected=12,ne=13)
        b=a.copy();b.update(primary_pre=0,any_post=0,post_yield=0,n_collected=0,ne=1)
        c=a.copy();c.update(pre_eligible=0,primary_pre=0,primary_post=1,post_yield=1,n_collected=1,ne=1)
        r=seed_metrics([a,b,c])
        self.assertEqual(r["initial_drift_survival"]["numerator"],1)
        self.assertEqual(r["initial_drift_survival"]["denominator"],2)
        self.assertEqual(r["conditional_primary_mesh_transmission"]["numerator"],0)
        self.assertEqual(r["conditional_primary_mesh_transmission"]["denominator"],1)
        self.assertEqual(r["any_lineage_post_probability"]["numerator"],2)
        self.assertEqual(r["primary_post_probability"]["numerator"],1)
        self.assertEqual(r["seed_collection_probability"]["denominator"],3)
        self.assertEqual(r["zero_seed_gain_probability"]["numerator"],1)
        self.assertEqual(r["gain_per_source_seed"]["mean"],13/3)
if __name__=="__main__":unittest.main()
