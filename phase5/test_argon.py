"""Offline Ar approximation. No microscopic transport."""
import unittest
from tempfile import TemporaryDirectory
from unittest.mock import patch

from common import Path, np, rows, write_csv, write_json, sha
from offline import joint, validate_mobility, ELECTRON, TOTAL


class TestArgon(unittest.TestCase):
    def test_reduced_field_and_units(self):
        with TemporaryDirectory() as tmp, patch("offline.GAS", Path(tmp)):
            # The analytical fixture defines its gas state independently of
            # archived production results, which may not be present yet.
            write_json(Path(tmp)/"run_parameters.json", {
                "gas": {"temperature_K": 293.15, "pressure_Torr": 760.}})
            table = Path(tmp)/"fixture.txt"
            table.write_text("0 2\n50 1\n")
            cfg = dict(table=str(table),table_sha256=sha(table))
            path = Path(tmp)/"mobility.csv"
            def probe(td, factor=1.):
                density = 273.15/293.15
                E = td*268.67774*density
                mu = (2.-td/50.)/density*1e-9*factor
                return dict(EN_Td=td,E_Vcm=E,mu_cm2_V_ns=mu,speed_cm_ns=E*mu,T_K=293.15,p_Torr=760.)
            write_csv(path,[probe(x) for x in (0,25,50)])
            self.assertAlmostEqual(validate_mobility(path,cfg)["nominal_mu_cm2_V_s"][0],1.5*293.15/273.15)
            for number,bad in enumerate([probe(51),probe(25,1e9)]):
                invalid = Path(tmp)/f"invalid{number}.csv"
                write_csv(invalid,[probe(10),bad])
                with self.assertRaises((ValueError,AssertionError)):
                    validate_mobility(invalid,cfg)

    def test_sum_and_partial_history_rejection(self):
        t = np.arange(3401)*.25-50.
        e,ion = np.zeros_like(t),np.zeros_like(t)
        e[220] = -.4
        ion[220:320] = -.006
        meta = dict(dt_ns=.25,ions_enabled=False,sensor_events_per_particle=1)
        event = {s:dict(counts=np.zeros_like(t),e=e if s!="B" else e*0,
                        audit={"ionisation_births":"1"}) for s in ("A","B","AB")}
        ions = dict(t_ns=t,A_fC_ns=ion,B_fC_ns=ion*0,AB_fC_ns=ion)
        with TemporaryDirectory() as tmp, patch("offline.raw_events",return_value=(meta,t,{0:event})):
            dest = Path(tmp)
            with self.assertRaisesRegex(ValueError,"incomplete history"):
                joint(dest,None,[],ions,True)
            self.assertFalse((dest/"currents.csv").exists())
            joint(dest,None,[{}],ions,True)
            result = {r["model"]:float(r["Q_fC"]) for r in rows(dest/"timing.csv") if r["side"]=="AB"}
            self.assertNotIn(TOTAL,result)
            self.assertAlmostEqual(result[ELECTRON],-.1)
            self.assertAlmostEqual(result["AR_ION_PROXY"],-.15)
            self.assertAlmostEqual(result["IDEAL_ANODE_ELECTRON_PLUS_AR_ION_PROXY"],-.25)


if __name__=="__main__":
    unittest.main()
