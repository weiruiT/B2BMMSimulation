"""Analytical checks of normalisation, causal alignment and gain/ion pairing."""
import unittest
from tempfile import TemporaryDirectory
from unittest.mock import patch
from common import Path,np,write_json
from ion_template import normalize, metrics, DT, LEFT
from level1_ion import IonTemplate
from level1 import Draw


class TestIonTemplate(unittest.TestCase):
    def test_normalize_charge_and_alignment(self):
        t=LEFT+(np.arange(3401)+.5)*DT
        y=np.zeros_like(t)
        y[240:244]=-2
        f,q,origin=normalize(t,y,t[240])
        self.assertAlmostEqual(q,2.)
        self.assertAlmostEqual(f.sum()*DT,1.)
        self.assertEqual(origin,LEFT+240*DT)
        self.assertEqual(metrics(f,f)["l1"],0.)
        self.assertAlmostEqual(metrics(f,f)["cfd_delta_ns"],0.)
        with self.assertRaises(ValueError):
            normalize(t,y,t[241])

    def test_prompt_and_ions_are_distinct(self):
        reference=dict(field_sha256="field",gas={},mesh_V=-760,drift_V_per_cm=3500)
        with TemporaryDirectory() as tmp:
            path=Path(tmp)/"template.json"
            write_json(path,dict(**reference,model="AR_ION_TEMPLATE_EXPLORATORY",
                dt_ns=.25,duration_ns=.5,shape_per_ns=[2.,2.],
                ion_charge_per_birth_fC=.00012,prompt_charge_per_collected_fC=.00002,
                training=["demo"],pilot=True,ion_count_range=[1,2],origin="test"))
            gain=Path(tmp)/"reference_events.csv"
            gain.write_text("run_id,side,event,ni,n_collected\nr,A,1,3,0\n")
            with patch("level1_ion.REFERENCE",Path(tmp)):
                model=IonTemplate(path,reference,50.)
            d=Draw(0,0,"A",0,0,0,0,0,0,.1,10,10,"r",1,0)
            ni,prompt=model.charges([d])
            self.assertEqual(ni.tolist(),[3])
            self.assertEqual(prompt.tolist(),[0.])
            self.assertGreater(model.response(np.array([50.]))[0],.99)
            self.assertEqual(model.response(np.array([-1.]))[0],0.)


if __name__=="__main__":
    unittest.main()
