"""Small analytic pulse and acceptance tests, no production data required."""
import json
from pathlib import Path
import sys
import tempfile
import unittest

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]/"analysis"))
from reference_waveforms import ELECTRON, ReferenceLibrary


class ReferenceDrawTest(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.path = Path(tmp.name)/"fixture.npz"
        t = np.arange(-50, 400.25, .25)
        meta = dict(model=ELECTRON, version=1, sides=["A","B"], time_unit="ns", current_unit="fC/ns",
                    conditions=dict(grid=dict(dt_ns=.25, start_center_ns=-50, bins=len(t)),
                                    incident_particle=dict(particle="pi-", momentum_eV_c=350e6,
                                                           theta_deg=0, phi_deg=0)))
        current = np.zeros((2,2,len(t)))
        # At t=0 deposit -1 and -2 fC. The other event is entirely silent.
        current[0,:,200] = [-4., -8.]
        np.savez(self.path, metadata=json.dumps(meta), event=[7,9], time_ns=t, current=current,
                 n_primary=np.ones((2,2)), n_collected=[[3,2],[0,0]])
        self.bank = ReferenceLibrary(self.path)

    def test_normalization_and_silent_event(self):
        ids, times, wave = self.bank.draw("pi-",350,0,0,32,14,phase_ns=0.)
        self.assertEqual(set(ids), {7,9})
        self.assertTrue(np.all(times[:,4] == 50))
        np.testing.assert_allclose(wave[ids==7,2,4], 3.)
        self.assertTrue(np.all(wave[ids==9] == 0))
        self.assertTrue(np.all(wave[:,:,:3] == 0))

    def test_shared_clock_and_random_replay(self):
        args = ("pi-",350,0,0,17,20261213)
        first = self.bank.draw(*args)
        for x,y in zip(first, self.bank.draw(*args)):
            np.testing.assert_array_equal(x,y)
        _, t, wave = first
        np.testing.assert_allclose(np.diff(t),25.)
        self.assertGreater(np.ptp(t[:,0]),0)
        np.testing.assert_allclose(wave[:,1],2*wave[:,0])
        np.testing.assert_allclose(wave[:,2],wave[:,0]+wave[:,1])

    def test_reject_uncovered_points(self):
        for args in (("pi+",350,0,0), ("pi-",400,0,0), ("pi-",350,30,0)):
            with self.assertRaises(ValueError):
                self.bank.draw(*args,1,42)
        with self.assertRaises(ValueError):
            self.bank.draw("pi-",350,0,0,2,12,phase_ns=25.)
