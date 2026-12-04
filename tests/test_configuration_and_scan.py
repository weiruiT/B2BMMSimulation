"""Independent config and scan tests (standard library, no ANSYS/ROOT required)."""
from pathlib import Path
import sys
from types import SimpleNamespace
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config.defaults import DEFAULT_PATH, parse_defaults, read_defaults
from scripts.run_scan import build_point, scan_row, validate_point


class TestConfig(unittest.TestCase):
    def test_verified_defaults(self):
        defaults = read_defaults(DEFAULT_PATH)
        self.assertEqual([defaults[f"GAS_{g}_PERCENT"] for g in ("AR", "CO2", "CF4")], [45, 15, 40])
        self.assertEqual([defaults[k] for k in ("HV_A_V", "HV_B_V", "ED_A_V_PER_CM", "ED_B_V_PER_CM")],
                         [650, 700, 3500, 1000])
        self.assertEqual(defaults["PENNING_ENABLED"], 0)
        self.assertEqual(defaults["COLLECTION_TOLERANCE_UM"], 2)

    def test_reject_malformed_or_unverified_config(self):
        content = DEFAULT_PATH.read_text(encoding="utf-8")
        for text in (content + "GAS_AR_PERCENT=45\n", content.replace("GAS_AR_PERCENT=45", "GAS_AR_PERCENT=nan"),
                     content.replace("GAS_AR_PERCENT=45", "GAS_AR_PERCENT=46"),
                     content.replace("PENNING_ENABLED=0", "PENNING_ENABLED=1"),
                     content.replace("DRIFT_FRACTION=0.5", "DRIFT_FRACTION=1"),
                     content.replace("OFF_HV_V=0", "OFF_HV_V=-1")):
            with self.subTest(text=text):
                with self.assertRaises(ValueError):
                    parse_defaults(DEFAULT_PATH, text)


class TestScan(unittest.TestCase):
    def setUp(self):
        self.args = SimpleNamespace(hv_a=650, ed_a=3500, hv_b=700, ed_b=1000, off_hv=0, off_ed=0,
                                    axis="hv", active_sides="A", scan_side="both", start_mode="mid_drift",
                                    drift_fraction=0.5, events=1, seed_a=123, seed_b=456, timeout=900,
                                    output_level="summary")

    def test_a_only_hv_scan(self):
        point = build_point(self.args, 660)
        self.assertEqual((point["HV_A"], point["ED_A"], point["HV_B"], point["ED_B"]), (660, 3500, 0, 0))

    def test_b_only_ed_scan_with_explicit_parked_side(self):
        self.args.active_sides, self.args.axis, self.args.off_hv, self.args.off_ed = "B", "ed", 10, 20
        point = build_point(self.args, 1100)
        self.assertEqual((point["HV_A"], point["ED_A"], point["HV_B"], point["ED_B"]), (10, 20, 700, 1100))

    def test_ab_depth_scan(self):
        self.args.active_sides, self.args.axis = "AB", "depth"
        point = build_point(self.args, 0.25)
        self.assertEqual((point["START_MODE"], point["DRIFT_FRACTION"]), ("depth", 0.25))
        self.assertEqual((point["HV_A"], point["ED_A"], point["HV_B"], point["ED_B"]), (650, 3500, 700, 1000))

    def test_zero_gain_and_off_side_not_discarded(self):
        point = build_point(self.args, 650)
        run = {"run_id": "synthetic", "active_sides": "A", "start_mode": "mid_drift",
               "drift_fraction": None, "output_level": "summary", "events_per_side": 1,
               "seeds": {"A": 123, "B": 456}, "field_settings": {
                   "side_a": {"hv_V": 650, "edrift_V_cm": 3500, "v_mesh_V": -650, "v_cathode_V": -1700},
                   "side_b": {"hv_V": 0, "edrift_V_cm": 0, "v_mesh_V": 0, "v_cathode_V": 0}}}
        summary = {"validation_A": {"events": 1, "mean_ne": 0, "mean_collected_electrons_per_injected_electron": 0,
                                     "events_with_collected_charge": 0, "single_electron_collection_probability": 0,
                                     "collection_probability_wilson95": [0, 0.8],
                                     "conditional_first_arrival_mean_ns": None, "conditional_first_arrival_sample_std_ns": None,
                                     "gain_statistics": {"zero_count": 1, "zero_probability": 1},
                                     "transport_efficiencies": {"conditional_mesh_transmission":
                                         {"numerator": 0, "denominator": 0, "estimate": None, "wilson95": None}}}}
        identity = {"run_id": "synthetic"}
        validate_point(identity, point, run, summary, {"status": "completed"})
        row = scan_row(0, 650, "hv", "both", run, summary, "A")
        self.assertEqual((row["collection_numerator"], row["collection_denominator"], row["mean_effective_gain"]), (0, 1, 0))
        self.assertEqual(row["zero_gain_count"], 1)
        self.assertEqual(row["conditional_mesh_transmission_denominator"], 0)
        self.assertIsNone(row["conditional_mesh_transmission_estimate"])
        self.assertIsNone(row["conditional_first_arrival_mean_ns"])
        run["field_settings"]["side_b"]["hv_V"] = 1
        with self.assertRaisesRegex(RuntimeError, "applied field mismatch"):
            validate_point(identity, point, run, summary, {"status": "completed"})


if __name__ == "__main__":
    unittest.main()
