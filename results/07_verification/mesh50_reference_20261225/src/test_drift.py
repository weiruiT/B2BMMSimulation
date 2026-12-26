"""Drift routing tests with mocked bank and microscopic driver."""
import csv, math, sys, tempfile, unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
import fast
from fast import BINS, SIGMA_FACTOR, V_DRIFT_CM_NS, Z_PLANE_CM

HEADER = ("event,side,cluster,electron,x_cm,y_cm,z_cm,t_ns,mesh_distance_cm,in_drift,"
          "heed_energy_placeholder_eV,heed_dx_placeholder,heed_dy_placeholder,heed_dz_placeholder")


class FakeBank:
    def __init__(self, answers):
        self.answers, self.sides = list(answers), []

    def draw(self, side, rng):
        self.sides.append(side)
        want, row, wave = self.answers[len(self.sides) - 1]
        if side != want:
            raise AssertionError(f"draw side {side} != {want}")
        return row, wave

class DriftTests(unittest.TestCase):
    def test_drift_routes_and_superposition(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            primary, out = root / "primary", root / "out"
            (primary / "csv").mkdir(parents=True)
            data = [(0, "A", 0.0, 0.0, 0), (1, "A", Z_PLANE_CM, 10.0, 1),
                    (2, "A", Z_PLANE_CM + 100.0 * V_DRIFT_CM_NS, 20.0, 1),
                    (3, "B", -Z_PLANE_CM, 30.0, 1), (4, "A", 0.0, 0.0, 1),
                    (6, "B", 0.0, 0.0, 1), (6, "B", -Z_PLANE_CM, 40.0, 1),
                    (7, "B", 0.0, 0.0, 1), (9, "A", 0.0, 0.0, 1)]
            (primary / "csv" / "primary_electrons.csv").write_text(
                HEADER + "\n" + "\n".join(
                    f"{e},{s},0,0,0,0,{z},{t},0,{d},0,0,0,0" for e, s, z, t, d in data) + "\n")
            w1, w2, w3, w4 = (np.zeros((3, BINS)) for _ in range(4))
            w1[:, 300] = [5.0, 0.0, 5.0]
            w2[0, 100] = w2[2, 100] = 2.0
            w3[:, 100] = [0.0, 4.0, 4.0]
            w4[:, 200] = [1.0, 2.0, 3.0]
            bank = FakeBank([
                ("A", {"response_id": 1, "side": "A", "seed": 101, "n_collected": 2, "t_first_ns": 2.0}, w1),
                ("A", {"response_id": 2, "side": "A", "seed": 102, "n_collected": 1, "t_first_ns": 3.0}, w2),
                ("B", {"response_id": 3, "side": "B", "seed": 103, "n_collected": 0, "t_first_ns": 999.0}, w3),
                ("B", {"response_id": 4, "side": "B", "seed": 104, "n_collected": 1, "t_first_ns": 4.0}, w4),
            ])
            calls = []
            def micro(primary_arg, start, n, folder, *args):
                calls.append((start, n))
                cur = np.zeros((n, 3, BINS))
                cnt, fir = np.zeros((n, 3), np.int64), np.full((n, 3), np.nan)
                spec = {4: ("A", 400, 4.0, 2, 1.5), 6: ("B", 360, 7.0, 3, 10.0),
                        7: ("B", 600, 6.0, 2, 0.5), 9: ("A", 700, 9.0, 5, 2.5)}
                for ev in range(start, start + n):
                    if ev in spec:
                        side, b, v, c, f = spec[ev]
                        ch = "AB".index(side)
                        cur[ev - start, ch, b], cnt[ev - start, ch], fir[ev - start, ch] = v, c, f
                return cur, cnt, fir

            seed = 20261225
            with patch("fast.run_transport", side_effect=micro):
                current, counts, first = fast.run_fast(
                    primary, bank, 10, seed, out, None, None, None, None, None, None, jobs=2)
            self.assertEqual(bank.sides, ["A", "A", "B", "B"])
            self.assertEqual(sorted(calls), [(4, 3), (7, 3)])
            drift = float(np.random.default_rng(seed).normal(
                100.0, SIGMA_FACTOR * math.sqrt(100.0 * V_DRIFT_CM_NS) / V_DRIFT_CM_NS))
            arrival2 = 20.0 + drift + 3.0
            for ev, ch, b, val in ((1, 0, 340, 5.0), (1, 2, 340, 5.0), (3, 1, 220, 4.0),
                                   (4, 0, 400, 4.0), (6, 0, 360, 1.0), (6, 1, 360, 9.0),
                                   (6, 2, 360, 3.0), (7, 1, 600, 6.0), (9, 0, 700, 9.0)):
                self.assertAlmostEqual(current[ev, ch, b], val)
            self.assertAlmostEqual(current[2].sum(), 4.0)
            for ev in (0, 5, 8):
                self.assertFalse(current[ev].any())
            exp_cnt = {1: [2, 0, 2], 2: [1, 0, 1], 4: [2, 0, 2], 6: [0, 4, 4], 7: [0, 2, 2], 9: [5, 0, 5]}
            exp_first = {1: [12.0, np.nan, 12.0], 2: [arrival2, np.nan, arrival2], 4: [1.5, np.nan, 1.5],
                         6: [np.nan, 10.0, 10.0], 7: [np.nan, 0.5, 0.5], 9: [2.5, np.nan, 2.5]}
            for ev in range(10):
                np.testing.assert_array_equal(counts[ev], exp_cnt.get(ev, [0, 0, 0]))
                np.testing.assert_allclose(first[ev], exp_first.get(ev, [np.nan] * 3), equal_nan=True)
            samples = {(int(r["event"]), r["route"]): r for r in csv.DictReader((out / "fast_samples.csv").read_text().splitlines())}
            self.assertEqual((samples[1, "fast"]["response_id"], samples[1, "fast"]["n_collected"], samples[1, "fast"]["lib_first_ns"]), ("1", "2", "2.0"))
            self.assertEqual((samples[3, "fast"]["n_collected"], math.isnan(float(samples[3, "fast"]["arrival_ns"]))), ("0", True))
            self.assertAlmostEqual(float(samples[2, "fast"]["drift_ns"]), drift)
            self.assertEqual((samples[0, "in_drift0"]["route"], samples[4, "downstream"]["route"]), ("in_drift0", "downstream"))
            self.assertEqual({(int(r["event"]), r["side"]) for r in csv.DictReader(
                (out / "downstream_input/csv/primary_electrons.csv").read_text().splitlines())}, {(4, "A"), (6, "B"), (7, "B"), (9, "A")})

if __name__ == "__main__":
    unittest.main()
