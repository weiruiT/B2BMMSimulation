"""V1 packing, angular selection and portable readback without production."""
import sys
from pathlib import Path
import tempfile
import unittest
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"analysis"))
from response_library import ResponseLibrary,pack,beam_key
from phase2_common import sha,write_json


class LibraryTest(unittest.TestCase):
    def test_exact_angle(self):
        self.assertEqual(beam_key("pi-",350,0,45),("pi-",350.,0.,0.))
        self.assertNotEqual(beam_key("mu-",1000,30,0),beam_key("mu-",1000,30,45))
        for args in (("pi-",0,0,0),("pi-",350,90,0),("mu-",1000,30,360)):
            with self.assertRaises(ValueError): beam_key(*args)

    def test_partial_and_corruption(self):
        with tempfile.TemporaryDirectory() as folder:
            root=Path(folder)
            with self.assertRaises(FileNotFoundError): ResponseLibrary(root)
            counts={(0,"A"):(1,1,1),(0,"B"):(0,0,0)}
            tracks={(0,"A"):[(0,0,.1,.2,.3,0.,.15)],(0,"B"):[]}
            p=root/"primary.npz"
            pack(p,counts,tracks,1)
            g=root/"gain.csv"
            g.write_text("run_id,side,event,n_collected,ni\nr,A,0,2,3\nr,B,0,0,0\n")
            point=dict(particle="pi-",momentum_MeV_c=350,theta_deg=15,phi_deg=90,events=1,file=p.name)
            write_json(root/"manifest.json",dict(schema=1,model="REFERENCE_RESPONSE_LIBRARY_V1",
                   points=[point],files={p.name:sha(p),g.name:sha(g)}))
            lib=ResponseLibrary(root)
            selected=lib.point("pi-",350,15,90)
            self.assertEqual(lib.tracks(selected,{0}),(counts,tracks))
            with self.assertRaises(ValueError): lib.point("pi-",350,15,0)
            g.write_text("changed")
            with self.assertRaises(ValueError): ResponseLibrary(root)


if __name__=="__main__":
    unittest.main()
