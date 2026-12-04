"""Independent stdlib tests of Phase 1 analysis and statistic denominators."""
import csv
import hashlib
import json
import math
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from analysis import summarize as subject


def event(event_id, hit):
    row = {key: math.nan for key in subject.PHASE1_FIELDS | subject.LEGACY_FIELDS}
    row.update(event=event_id, side="A", seed=20261202, start_mode="mid_drift",
               x0_cm=0.001, y0_cm=0.001, z0_cm=0.26, ne=2 if hit else 0,
               ni=int(hit), n_endpoints=2 if hit else 1, n_collected=2 if hit else 0,
               initial_electron_id=0, creation_time_ns=0, initial_energy_eV=0.1,
               initial_kx=0, initial_ky=0, initial_kz=-1,
               pre_mesh_z_cm=0.1125, post_mesh_z_cm=0.1098,
               transmission_applicable=1, primary_reached_pre=int(hit), primary_reached_post=int(hit),
               primary_status=-5 if hit else -7, primary_loss_type="anode" if hit else "drift_attachment",
               n_ionizations_upstream_post=0, descendants_crossed_post=0,
               descendants_born_downstream_post=int(hit), effective_gain=2 if hit else 0,
               collected_electron_charge_magnitude_fC=2 * subject.ELEMENTARY_CHARGE_FC if hit else 0)
    if hit:
        row.update(t_first_ns=12, t_mean_ns=12.1, t_last_ns=12.2,
                   pre_mesh_time_ns=10, post_mesh_time_ns=11, pre_cross_bracket_ns=10,
                   post_cross_bracket_ns=1, first_ionization_amp_ns=11.2,
                   drift_time_ns=10, mesh_transit_time_ns=1, first_anode_minus_primary_post_ns=1,
                   first_ionization_amp_minus_primary_post_ns=0.2, anode_time_spread_ns=0.1,
                   anode_arrival_range_ns=0.2)
    return row


def write_csv(path, rows):
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=sorted(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def endpoint(event_id, index, hit, t0, t1, z0, z1):
    return dict(event=event_id, endpoint=index, x0_cm=0.001, y0_cm=0.001, z0_cm=z0,
                t0_ns=t0, e0_eV=0.1, x1_cm=0.001, y1_cm=0.001, z1_cm=z1,
                t1_ns=t1, e1_eV=0.2, status=-5 if hit else -7, collected=int(hit))


def debug_point(event_id, point, z, time, energy=0.1):
    return dict(event=event_id, point=point, x_cm=0.001, y_cm=0.001, z_cm=z,
                t_ns=time, energy_eV=energy, kx=0, ky=0, kz=-1)


class SummaryTest(unittest.TestCase):
    def test_efficiency_and_gain(self):
        self.assertIsNone(subject.efficiency(0, 0)["estimate"])
        self.assertIsNone(subject.efficiency(0, 0)["wilson95"])
        self.assertGreater(subject.efficiency(0, 4)["wilson95"][1], 0)
        self.assertLess(subject.efficiency(4, 4)["wilson95"][0], 1)
        with self.assertRaises(ValueError):
            subject.efficiency(2, 1)
        gain = subject.gain_statistics([0, 2, 4])
        self.assertEqual(gain["mean"], 2)
        self.assertEqual(gain["sample_std"], 2)
        self.assertAlmostEqual(gain["standard_error"], 2 / math.sqrt(3))
        self.assertEqual(gain["zero_count"], 1)
        self.assertEqual(gain["positive_mean"], 3)
        self.assertEqual(gain["positive_gain_frequency"], {"2": 1, "4": 1})

    def test_summary_no_endpoints_and_invalid_flags(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "validation_A.csv"
            rows = [event(0, True), event(1, False)]
            write_csv(path, rows)
            _, summary = subject.summarize(path, 2, 0.2, "summary")
            self.assertEqual(summary["collection_efficiency"]["denominator"], 2)
            self.assertEqual(summary["gain_statistics"]["mean"], 1)
            self.assertEqual(summary["transport_efficiencies"]["conditional_mesh_transmission"]["denominator"], 1)
            self.assertEqual(summary["transport_efficiencies"]["total_primary_transmission"]["estimate"], 0.5)
            self.assertFalse(summary["validation"]["endpoint_recalculation"])
            self.assertIsNone(summary["endpoint_status_counts"])
            self.assertIsNone(summary["anode_tolerance_sensitivity"])
            self.assertEqual(summary["timing_observables"]["anode_time_spread_ns"]["count"], 1)
            with self.assertRaises(FileNotFoundError):
                subject.summarize(path, 2, 0.2, "standard")
            rows[1]["primary_reached_post"] = 1
            write_csv(path, rows)
            with self.assertRaisesRegex(ValueError, "primary transmission flags"):
                subject.summarize(path, 2, 0.2, "summary")

    def test_amplification_only_denominator_is_undefined(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "validation_A.csv"
            row = event(0, True)
            row.update(start_mode="amp_entry", z0_cm=row["post_mesh_z_cm"],
                       transmission_applicable=0, primary_reached_pre=0, primary_reached_post=0)
            for field in ("pre_mesh_time_ns", "post_mesh_time_ns", "pre_cross_bracket_ns",
                          "post_cross_bracket_ns", "drift_time_ns", "mesh_transit_time_ns",
                          "first_anode_minus_primary_post_ns", "first_ionization_amp_minus_primary_post_ns"):
                row[field] = math.nan
            write_csv(path, [row])
            _, report = subject.summarize(path, 1, 0.2, "summary")
            stats = report["transport_efficiencies"]
            self.assertEqual(stats["inapplicable_initial_electrons"], 1)
            self.assertIsNone(stats["total_primary_transmission"]["estimate"])
            self.assertEqual(report["collection_efficiency"]["estimate"], 1)

    def test_debug_and_endpoint_cross_checks(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "validation_A.csv"
            rows = [event(0, True), event(1, False)]
            records = [endpoint(0, 0, True, 0, 12, 0.26, 0.1),
                       endpoint(0, 1, True, 11.2, 12.2, 0.105, 0.1),
                       endpoint(1, 0, False, 0, 3, 0.26, 0.2)]
            points = [debug_point(0, 0, 0.26, 0), debug_point(0, 1, 0.1125, 10),
                      debug_point(0, 2, 0.1098, 11), debug_point(0, 3, 0.1, 12, 0.2),
                      debug_point(1, 0, 0.26, 0), debug_point(1, 1, 0.2, 3, 0.2)]
            endpoints = Path(str(path) + ".endpoints.csv")
            debug = Path(str(path) + ".primary_path.csv")
            write_csv(path, rows)
            write_csv(endpoints, records)
            write_csv(debug, points)
            _, report = subject.summarize(path, 2, 0.2, "debug")
            self.assertTrue(report["validation"]["debug_primary_path_recalculation"])
            self.assertEqual(report["endpoint_status_counts"], {"-5": 2, "-7": 1})
            rows[0]["anode_time_spread_ns"] = 0.05
            write_csv(path, rows)
            with self.assertRaisesRegex(ValueError, "RMS mismatch"):
                subject.summarize(path, 2, 0.2, "debug")
            rows[0]["anode_time_spread_ns"] = 0.1
            write_csv(path, rows)
            points[1]["t_ns"] = 9.9
            write_csv(debug, points)
            with self.assertRaisesRegex(ValueError, "crossing mismatch"):
                subject.summarize(path, 2, 0.2, "debug")

    def test_saved_configuration_snapshot(self):
        with tempfile.TemporaryDirectory() as directory:
            run = Path(directory)
            (run / "csv").mkdir()
            snapshot = run / "snapshot.env"
            raw = (Path(__file__).resolve().parents[1] / "config/defaults.env").read_text()
            snapshot.write_text(raw.replace("COLLECTION_TOLERANCE_UM=2", "COLLECTION_TOLERANCE_UM=3"))
            params = {"collection_tolerance_um": 3,
                      "configuration": {"snapshot": snapshot.name,
                                        "snapshot_sha256": hashlib.sha256(snapshot.read_bytes()).hexdigest()}}
            (run / "run_parameters.json").write_text(json.dumps(params))
            meta, _, tolerance = subject.read_run_metadata([run / "csv/validation_A.csv"], run / "other.json")
            self.assertEqual(meta["run_id"], run.name)
            self.assertEqual(tolerance, 3)
            snapshot.write_text(raw)
            with self.assertRaisesRegex(ValueError, "SHA256 mismatch"):
                subject.read_run_metadata([run / "csv/validation_A.csv"], run / "other.json")

    def test_historical_snapshot_and_runtime_field_report(self):
        with tempfile.TemporaryDirectory() as directory:
            run = Path(directory)
            (run / "csv").mkdir()
            snapshot = run / "old.env"
            snapshot.write_text("# Historical schema without Phase 1 settings\nCOLLECTION_TOLERANCE_UM=2\n")
            params = {"collection_tolerance_um": 2,
                      "configuration": {"snapshot": snapshot.name,
                                        "snapshot_sha256": hashlib.sha256(snapshot.read_bytes()).hexdigest()}}
            (run / "run_parameters.json").write_text(json.dumps(params))
            (run / "csv/field_runtime_validation.json").write_text(json.dumps({"status": "passed"}))
            _, report, tolerance = subject.read_run_metadata([run / "csv/validation_A.csv"], run / "other.json")
            self.assertEqual(tolerance, 2)
            self.assertEqual(report["runtime_validation"]["status"], "passed")


if __name__ == "__main__":
    unittest.main()
