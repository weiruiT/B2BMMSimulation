"""Level 1 analytical checks. No Garfield++ transport or production data."""
from pathlib import Path
import sys
import tempfile
import unittest
import math
import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "analysis"))
from level1 import CRRC, ELECTRON_FC, TimeGrid, load_tracks, pulse, schedule, simulate, summary


class Level1Test(unittest.TestCase):
    def response(self, a=(0.02,), b=(0.1,), ga=100, gb=300, phase=0.):
        # cm, ns. Both gas slabs share a source event. B enters 0.02 ns later.
        tracks, counts = {}, {}
        for s, depths, t in (("A",a,0.), ("B",b,.02)):
            tracks[9,s] = [(0,i,0.,0.,0.,t,u) for i,u in enumerate(depths)]
            counts[9,s] = (int(bool(depths)),len(depths),len(depths))
        bank = {"A":[("r",5,ga)], "B":[("s",1,gb)]}
        rng = schedule(12,1,10)[2]
        return simulate(0,9,phase,counts,tracks,.01,bank,rng,CRRC(50),TimeGrid().time_ns)

    def test_exact_pulse_non_grid_and_causality(self):
        w = pulse(np.array([0.,.123,50.123]),np.array([.123]),np.array([500]),CRRC(50))
        np.testing.assert_allclose(w, [0,0,500*ELECTRON_FC])

    def test_clock_charge_and_common_event(self):
        draws, records, samples, waves = self.response()
        a,b,ab = records
        self.assertEqual([d.source_event for d in draws],[9,9])
        self.assertEqual([d.n_collected for d in draws],[100,300])
        self.assertEqual([a["first_ns"],b["first_ns"],ab["first_ns"]],[2.,10.02,2.])
        self.assertAlmostEqual(ab["centroid_ns"],(2+3*10.02)/4)
        self.assertAlmostEqual(ab["equal_ns"],6.01)
        self.assertAlmostEqual(ab["charge_fC"],400*ELECTRON_FC)
        self.assertEqual(len(samples),16)
        np.testing.assert_array_equal(waves["AB"],waves["A"]+waves["B"])
        row = samples[3]
        self.assertEqual(row[3],25)
        self.assertAlmostEqual(row[4],100*ELECTRON_FC*.46*math.exp(.54))
        self.assertEqual(row[-1],row[-2]+row[-3])
        self.assertEqual(ab["cfd_status"],"ok")

    def test_zero_primary_and_zero_gain(self):
        empty = self.response(a=(),b=())
        zero = self.response(ga=0,gb=0)
        for _, rec, _, waves in (empty,zero):
            self.assertFalse(waves["AB"].any())
            self.assertEqual(rec[-1]["cfd_status"],"no_signal")
            for k in ("first_ns","centroid_ns","positive_ns","cfd20_ns"):
                self.assertTrue(math.isnan(rec[-1][k]))
        self.assertEqual(zero[1][-1]["n_inside"],2)
        report = summary(empty[1]+zero[1]+self.response()[1])["AB"]
        self.assertEqual(report["nonzero_collection"]["denominator"],3)
        self.assertEqual(report["nonzero_collection"]["numerator"],1)
        self.assertEqual(report["centroid_ns"]["n"],1)

    def test_missing_side_and_paired_shifts(self):
        _, (_,b,ab), _, _ = self.response(ga=0)
        self.assertEqual(ab["first_ns"],b["first_ns"])
        self.assertAlmostEqual(ab["loss_shift_ns"],4.01)
        self.assertAlmostEqual(ab["gain_shift_ns"],0)
        self.assertEqual(ab["n_positive"],1)

    def test_streams_and_phase(self):
        ids, _, rng = schedule(123,100,10)
        same, clock, other = schedule(123,100,10,fixed_phase=1)
        np.testing.assert_array_equal(ids,same)
        self.assertTrue((clock==1).all())
        for s in "AB":
            np.testing.assert_array_equal(rng[s].integers(240,size=100),other[s].integers(240,size=100))
        self.assertEqual(schedule(123,5,10,4)[0].tolist(),[4]*5)
        for args in ((0,0,1),(0,1,1,1),(0,1,1,None,25),(-1,1,1)):
            with self.assertRaises(ValueError):
                schedule(*args)

    def test_source_integrity(self):
        with tempfile.TemporaryDirectory() as d:
            e,p = Path(d)/"events",Path(d)/"electrons"
            e.write_text("event,side,n_clusters,n_electrons,n_inside\n0,A,1,1,1\n0,B,0,0,0\n")
            header = "event,side,cluster,electron,in_drift,x_cm,y_cm,z_cm,t_ns,mesh_distance_cm\n"
            valid = "0,A,0,0,1,0,0,.15,0,.05\n"
            settings = dict(events=1,mesh_a_z_cm=.1,gap_a_cm=.3)
            p.write_text(header+valid)
            self.assertEqual(load_tracks(e,p,settings,{0})[1][0,"B"],[])
            for body in ("", valid*2, valid.replace(".15","-.15")):
                p.write_text(header+body)
                with self.assertRaises(ValueError):
                    load_tracks(e,p,settings,{0})


if __name__ == "__main__":
    unittest.main()
