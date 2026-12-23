import math
from pathlib import Path
import sys
import unittest

import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"analysis"))
from electronics_response import CRRC, Sampling
from iteration3_signal import COLLECTION_MODEL, ELECTRON, TOTAL, analyze_models, charge_width, summaries


class InducedSignalTests(unittest.TestCase):
    def test_signed_charge_width_includes_both_polarities(self):
        self.assertAlmostEqual(charge_width(np.array([0.,1.,2.]),[1.,0.,-1.],1.),2.6)
        self.assertTrue(math.isnan(charge_width(np.arange(3),[0.,0.,0.],1.)))

    def test_ion_unavailable_and_collection_failure_keep_event(self):
        t=np.arange(-50.,801.)
        e=np.zeros_like(t)
        e[54]=-1.
        trace={"counts":np.zeros_like(t,dtype=int),"e":e,"total":e-.25}
        sample=Sampling().times(0.)
        models=analyze_models(t,trace,{"dt_ns":1.,"ions_enabled":False},CRRC(50.),sample)
        self.assertNotIn(TOTAL,models)
        self.assertEqual(models[ELECTRON]["row"]["Q_fC"],-1.)
        self.assertAlmostEqual(models[ELECTRON]["row"]["fit_t30_ns"]-models[ELECTRON]["row"]["fit_t20_ns"],2.26944112355)
        report=summaries({"particle_AB":{12:models}})["particle_AB"]
        self.assertEqual(report["models"][TOTAL]["status"],"BLOCKED")
        self.assertEqual(report["models"][COLLECTION_MODEL]["efficiency"]["cfd_ns"]["denominator"],1)
        self.assertEqual(report["models"][COLLECTION_MODEL]["efficiency"]["cfd_ns"]["numerator"],0)
        self.assertEqual(report["models"][ELECTRON]["efficiency"]["cfd_ns"]["numerator"],1)
        self.assertEqual(report["paired"]["cfd_ns"]["event_ids"],[])
