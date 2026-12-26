"""Offline acceptance tests for the Mesh50 bank, transport and readout chain."""

import argparse
import csv
import json
import math
import os
import sys
import tempfile
import types
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from bank import Bank, add_shifted
import compare as compare_module
import run as run_module
import transport

ROOT = Path(os.environ.get(
    "MESH50_BANK", Path(__file__).resolve().parents[1] / "data" / "mesh50_electron_v1"))
T0, DT, BINS = -50.0, 0.25, 3401
SHAPE = (3, BINS)
CHANNELS = ("A", "B", "AB")
TIME = T0 + DT * np.arange(BINS)


class BankTests(unittest.TestCase):
    def setUp(self):
        if not (ROOT / "plan.json").is_file():
            self.skipTest(f"response library not available: {ROOT}")
        plan = json.loads((ROOT / "plan.json").read_text())
        self.batch_size = int(plan["batch_size"])
        self.per_side = int(plan["per_side"])

    def assert_get_matches(self, bank, side, rid):
        row, wave = bank.get(side, rid)
        folder = ROOT / side / f"batch_{rid // self.batch_size:06d}"
        with (folder / "events.csv").open(newline="") as f:
            raw = next(r for r in csv.DictReader(f) if int(r["response_id"]) == rid)
        self.assertEqual(set(row), set(raw))
        self.assertEqual((int(row["response_id"]), int(row["event"]), row["side"],
                          int(row["n_collected"])),
                         (rid, int(raw["event"]), side, int(raw["n_collected"])))
        self.assertAlmostEqual(float(row["x0_cm"]), float(raw["x0_cm"]), places=15)
        self.assertEqual(wave.shape, SHAPE)
        with np.load(folder / "currents.npz", allow_pickle=False) as data:
            j = int(np.flatnonzero(np.asarray(data["response_id"]) == rid)[0])
            np.testing.assert_array_equal(wave, data["I_e_fC_per_ns"][j])
        return row, wave

    def test_library_complete_20k(self):
        self.assertEqual(self.per_side, 10000)
        for side in "AB":
            total = 0
            for i, start in enumerate(range(0, self.per_side, self.batch_size)):
                folder = ROOT / side / f"batch_{i:06d}"
                self.assertTrue((folder / "accepted.json").is_file())
                self.assertTrue((folder / "currents.npz").is_file())
                with (folder / "events.csv").open(newline="") as f:
                    rows = list(csv.DictReader(f))
                self.assertEqual(len(rows), min(self.batch_size, self.per_side - start))
                self.assertTrue(all(r["side"] == side and int(r["response_id"]) == start + j
                                    for j, r in enumerate(rows)))
                total += len(rows)
            self.assertEqual(total, self.per_side)

    def test_zero_collection_lookup(self):
        bank = Bank(ROOT)
        for side in "AB":
            with (ROOT / side / "batch_000000/events.csv").open(newline="") as f:
                rid = next(int(r["response_id"]) for r in csv.DictReader(f)
                           if int(r["n_collected"]) == 0)
            row, _ = self.assert_get_matches(bank, side, rid)
            self.assertEqual(int(row["n_collected"]), 0)
            self.assertEqual(row["side"], side)

    def test_tail_batch_and_side_separation(self):
        bank = Bank(ROOT)
        last = (self.per_side - 1) // self.batch_size
        tail = last * self.batch_size
        for side in "AB":
            receipt = json.loads((ROOT / side / f"batch_{last:06d}/accepted.json").read_text())
            self.assertEqual(receipt["task"]["side"], side)
            self.assertEqual(receipt["task"]["first_response"], tail)
            self.assertEqual(receipt["task"]["count"], self.per_side - tail)
            for rid in (tail, self.per_side - 1):
                self.assert_get_matches(bank, side, rid)
        for rid in (tail, self.per_side - 1):
            ra, _ = bank.get("A", rid)
            rb, _ = bank.get("B", rid)
            self.assertEqual((ra["side"], rb["side"]), ("A", "B"))
            self.assertNotEqual(int(ra["seed"]), int(rb["seed"]))

    def test_draw_side_rng(self):
        bank = Bank(ROOT)
        for side in "AB":
            row, wave = bank.draw(side, np.random.default_rng(20261225))
            again, wave2 = bank.draw(side, np.random.default_rng(20261225))
            rid = int(row["response_id"])
            self.assertEqual(row["side"], side)
            self.assertTrue(0 <= rid < self.per_side)
            self.assertEqual(int(again["response_id"]), rid)
            _, stored = self.assert_get_matches(bank, side, rid)
            np.testing.assert_array_equal(wave, stored)
            np.testing.assert_array_equal(wave2, stored)


class ShiftTests(unittest.TestCase):
    def test_fractional_negative_inplace_and_integral(self):
        dst = np.zeros(SHAPE); dst[0, 12] = 5.0
        before = dst.copy()
        I = np.zeros(SHAPE); I[:, 10] = [1.0, -2.0, 3.0]; I[1, 20] = 4.0
        original = I.copy()
        add_shifted(dst, I, 0.7)
        exp = before.copy()
        exp[:, 12] += 0.2 * I[:, 10]; exp[:, 13] += 0.8 * I[:, 10]
        exp[1, 22] += 0.2 * I[1, 20]; exp[1, 23] += 0.8 * I[1, 20]
        np.testing.assert_allclose(dst, exp, rtol=0, atol=1e-12)
        np.testing.assert_array_equal(I, original)
        self.assertAlmostEqual(dst.sum(), before.sum() + I.sum(), places=12)
        dst = np.zeros(SHAPE); I = np.zeros(SHAPE); I[:, 10] = [1.0, -2.0, 3.0]
        add_shifted(dst, I, -0.7)
        exp = np.zeros(SHAPE); exp[:, 7] = 0.8 * I[:, 10]; exp[:, 8] = 0.2 * I[:, 10]
        np.testing.assert_allclose(dst, exp, rtol=0, atol=1e-12)
        self.assertAlmostEqual(dst.sum(), I.sum(), places=12)

    def test_nonzero_out_of_bounds_raises(self):
        for idx, shift in ((BINS - 1, 0.25), (0, -0.25), (BINS - 1, 0.01)):
            I = np.zeros(SHAPE); I[0, idx] = 1.0
            with self.assertRaises(ValueError):
                add_shifted(np.zeros(SHAPE), I, shift)
        I = np.zeros(SHAPE); I[0, 5] = 3.0; dst = np.zeros(SHAPE)
        add_shifted(dst, I, 0.25)
        self.assertEqual(dst[0, 6], 3.0)


def write_transport_block(folder, ions_enabled=True, bad_time=False):
    csv_dir = folder / "csv"
    csv_dir.mkdir(parents=True)
    settings = {"start_center_ns": T0, "stop_center_ns": 800.0, "dt_ns": DT,
                "bins": BINS, "electron_engine": "binned",
                "ions_enabled": ions_enabled}
    if bad_time:
        settings["stop_center_ns"] = 700.0
    (folder / "signal_settings.json").write_text(json.dumps(settings))
    (folder / "response_settings.json").write_text(
        json.dumps({"start_event": 0, "events": 2}))
    header = ["event", "electrode", "bin", "t_ns", "n_collected_bin",
              "I_e_fC_per_ns", "I_ion_fC_per_ns", "I_total_fC_per_ns", "ion_note"]
    with (csv_dir / "raw_signal.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(header)
        for event in range(2):
            for electrode in CHANNELS:
                for index in range(BINS):
                    collected = 1 if (event == 0 and electrode in ("A", "AB")
                                      and index == 200) else 0
                    electron = -1.5 if collected else 0.0
                    writer.writerow([event, electrode, index, repr(T0 + index * DT),
                                     collected, electron, "nan", "nan", "ignored"])
    with (csv_dir / "avalanche_ions.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["event", "x_cm", "y_cm", "z_cm", "t_ns"])
        writer.writerow([0, 0.001, 0.002, 0.11, 12.5])
    with (csv_dir / "electron_transport.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["event", "side", "cluster", "electron", "n_collected",
                         "first_anode_ns"])
        writer.writerow([0, "A", 0, 0, 1, 12.5])
        writer.writerow([0, "B", 0, 0, 0, "nan"])
        writer.writerow([1, "A", 0, 0, 0, "nan"])
        writer.writerow([1, "B", 0, 0, 0, "nan"])


class TransportTests(unittest.TestCase):
    def test_read_transport_accepts_enabled_ions_and_extra_columns(self):
        with tempfile.TemporaryDirectory() as tmp:
            block = Path(tmp) / "block"
            write_transport_block(block, ions_enabled=True)
            current, counts, first = transport.read_transport(block, 0, 2)
            self.assertEqual(current[0, 0, 200], -1.5)
            self.assertEqual(current[0, 2, 200], -1.5)
            self.assertEqual(current[0, 1].sum(), 0.0)
            np.testing.assert_array_equal(counts, [[1, 0, 1], [0, 0, 0]])
            np.testing.assert_allclose(first[0], [12.5, np.nan, 12.5], equal_nan=True)
            self.assertTrue(all(math.isnan(v) for v in first[1]))

    def test_read_transport_rejects_bad_time_grid(self):
        with tempfile.TemporaryDirectory() as tmp:
            block = Path(tmp) / "block"
            write_transport_block(block, ions_enabled=True, bad_time=True)
            with self.assertRaises(ValueError):
                transport.read_transport(block, 0, 2)


def make_primary(folder, events, seed):
    csv_dir = folder / "csv"
    csv_dir.mkdir(parents=True)
    settings = {"events": events, "sides": "AB", "particle": "pi-",
                "momentum_eV_c": 350e6, "theta_deg": 0.0, "phi_deg": 45.0,
                "gap_a_cm": 0.3, "gap_b_cm": 0.3,
                "anchor_position_mode": "uniform_pitch", "seed": seed}
    (folder / "primary_settings.json").write_text(json.dumps(settings))
    with (csv_dir / "primary_events.csv").open("w", newline="") as handle:
        writer = csv.writer(handle)
        writer.writerow(["event", "side", "entry_x_cm", "entry_y_cm", "entry_t_ns"])
        for event in range(events):
            writer.writerow([event, "A", 0.0, 0.0, 0.0])
            writer.writerow([event, "B", 0.0, 0.0, 0.5])
    (csv_dir / "primary_clusters.csv").write_text("event\n")
    (csv_dir / "primary_electrons.csv").write_text(
        "event,side,cluster,electron,x_cm,y_cm,z_cm,t_ns,in_drift\n")


class RunDriverTests(unittest.TestCase):
    def setUp(self):
        self.tmp = tempfile.TemporaryDirectory()
        self.root = Path(self.tmp.name)
        self.repo = self.root / "repo"
        self.repo.mkdir()
        self.bin_dir = self.root / "bin"
        self.bin_dir.mkdir()
        for name in run_module.EXECUTABLES:
            path = self.bin_dir / name
            path.write_text("#!/bin/sh\n")
            path.chmod(0o755)
        self.library = self.root / "library"
        self.library.mkdir()
        (self.library / "plan.json").write_text(
            json.dumps({"batch_size": 64, "per_side": 10000}))
        self.primary = self.root / "existing_primary"
        make_primary(self.primary, events=2, seed=1234)
        self.ions = types.ModuleType("ions")
        self.readout = types.ModuleType("garfield_readout")

    def tearDown(self):
        self.tmp.cleanup()

    def base_args(self, out):
        return ["--repo", str(self.repo), "--bin-dir", str(self.bin_dir),
                "--library", str(self.library), "--out", str(out),
                "--events", "2", "--particle", "pi-", "--momentum-mev", "350",
                "--theta", "0", "--phi", "45", "--seed", "1234", "--jobs", "1",
                "--existing-primary", str(self.primary), "--tau-ns", "37.5"]

    def test_fast_uses_ions_and_readout_contract(self):
        out = self.root / "run_fast"
        ion_calls, analyze_calls = [], []
        sentinel = object()
        self.ions.ion_current = lambda *a: (ion_calls.append(a), sentinel)[1]
        self.readout.analyze = lambda *a, **k: analyze_calls.append((a, k))
        fast_calls = []
        expected = (np.zeros((2, 3, BINS)), np.zeros((2, 3), dtype=np.int64),
                    np.full((2, 3), np.nan))

        def fake_fast(primary, bank, n, seed, fast_out, muon_binary, env, cwd,
                      base, solution, micro_seed, jobs=1):
            fast_calls.append((primary, n, seed, fast_out, muon_binary, jobs))
            return expected

        with patch.dict(sys.modules, {"ions": self.ions, "garfield_readout": self.readout}), \
             patch.object(run_module, "run_fast", side_effect=fake_fast):
            self.assertEqual(run_module.main(self.base_args(out)), 0)
        self.assertEqual(len(fast_calls), 1)
        fast_out = out.resolve() / "fast"
        self.assertEqual(len(ion_calls), 1)
        self.assertEqual(ion_calls[0], (self.repo.resolve(), self.bin_dir.resolve(),
                                        self.primary.resolve(), self.library.resolve(),
                                        fast_out, 2, "fast"))
        self.assertEqual(len(analyze_calls), 1)
        args, kwargs = analyze_calls[0]
        self.assertEqual(args[:4], expected + (fast_out,))
        self.assertIs(kwargs["ion"], sentinel)
        self.assertEqual(kwargs["bin_dir"], self.bin_dir.resolve())
        self.assertEqual(kwargs["tau_ns"], 37.5)
        info = json.loads((out / "run.json").read_text())
        self.assertEqual(info["status"], "completed")
        self.assertEqual(info["mode"], "fast")
        self.assertEqual(info["parameters"]["tau_ns"], 37.5)
        self.assertFalse(info["parameters"]["full_only"])
        self.assertTrue(info["parameters"]["library_used"])
        self.assertEqual(info["model"]["readout"]["tau_ns"], 37.5)
        self.assertIn("executables", info["sources"])
        self.assertEqual(set(info["sources"]["executables"]), set(run_module.EXECUTABLES))
        self.assertFalse((out / "full").exists())
        self.assertFalse((out / "micro").exists())

    def test_full_only_skips_library_and_fast(self):
        out = self.root / "run_full"
        args = [a for a in self.base_args(out)]
        idx = args.index("--library")
        del args[idx:idx + 2]
        args.append("--full-only")
        ion_calls, analyze_calls, transport_calls = [], [], []
        self.ions.ion_current = lambda *a: (ion_calls.append(a), "ion-full")[1]
        self.readout.analyze = lambda *a, **k: analyze_calls.append((a, k))

        def fake_transport(primary, start, size, subout, muon_binary, env, cwd,
                           base, solution, micro_seed):
            transport_calls.append((start, size, subout))
            cur = np.arange(size * 3 * BINS, dtype=float).reshape(size, 3, BINS)
            cnt = np.zeros((size, 3), dtype=np.int64)
            fir = np.full((size, 3), np.nan)
            return cur, cnt, fir

        def forbidden_fast(*a, **k):
            raise AssertionError("fast path must not run with --full-only")

        with patch.dict(sys.modules, {"ions": self.ions, "garfield_readout": self.readout}), \
             patch.object(run_module, "run_transport", side_effect=fake_transport), \
             patch.object(run_module, "run_fast", side_effect=forbidden_fast):
            self.assertEqual(run_module.main(args), 0)
        self.assertFalse((out / "fast").exists())
        self.assertTrue((out / "micro").exists())
        self.assertEqual(len(transport_calls), 1)
        self.assertEqual(transport_calls[0][:2], (0, 2))
        self.assertEqual(len(ion_calls), 1)
        self.assertEqual(ion_calls[0][-2:], (2, "full"))
        self.assertEqual(ion_calls[0][4], out.resolve() / "full")
        self.assertEqual(len(analyze_calls), 1)
        a, k = analyze_calls[0]
        self.assertEqual(a[0].shape, (2, 3, BINS))
        self.assertEqual(a[3], out.resolve() / "full")
        self.assertEqual(k["ion"], "ion-full")
        self.assertEqual(k["tau_ns"], 37.5)
        info = json.loads((out / "run.json").read_text())
        self.assertEqual(info["status"], "completed")
        self.assertEqual(info["mode"], "full-only")
        self.assertFalse(info["parameters"]["library_used"])
        self.assertTrue(info["parameters"]["full_only"])
        self.assertEqual(set(info["outputs"]), {"full"})
        self.assertEqual(info["chunks"], [{"index": 0, "start": 0, "events": 2}])
        self.assertEqual(info["model"]["ion"]["modes"], ["full"])

    def test_tau_validation(self):
        self.assertEqual(run_module.positive_finite_float("50"), 50.0)
        for bad in ("0", "-1", "nan", "inf"):
            with self.assertRaises(argparse.ArgumentTypeError):
                run_module.positive_finite_float(bad)


class CompareCompatibilityTests(unittest.TestCase):
    def test_compare_extra_columns_and_nonfinite_peak(self):
        def write_metrics(folder, bad_peak=False, include_charge=True):
            folder.mkdir(parents=True)
            columns = ["event", "channel", "collected", "first_ns", "peak",
                       "cfd20_ns", "rise_ns"]
            if include_charge:
                columns.append("charge_fC")
            columns += ["ion_peak_norm", "total_peak_norm"]
            with (folder / "metrics.csv").open("w", newline="") as handle:
                writer = csv.writer(handle)
                writer.writerow(columns)
                for event in range(5):
                    for channel in ("A", "B", "AB"):
                        peak = ("nan" if (bad_peak and event == 4 and channel == "AB")
                                else 1.0)
                        row = [event, channel, 1, 10.0 + event, peak,
                               20.0 + event, 5.0]
                        if include_charge:
                            row.append(0.5)
                        row += [0.2, 1.2]
                        writer.writerow(row)

        with tempfile.TemporaryDirectory() as tmp:
            run = Path(tmp) / "normal"
            for name in ("fast", "full"):
                write_metrics(run / name)
            payload = compare_module.compare(run, reps=100, min_n=4)
            self.assertEqual(payload["status"], "needs_physics_review")
            self.assertEqual(
                payload["channels"]["AB"]["measures"]["efficiency"]["common"]["n"], 5)
            self.assertEqual(payload["warnings"], [])
            self.assertTrue((run / "comparison.csv").is_file())
            self.assertTrue((run / "comparison.json").is_file())

            bad = Path(tmp) / "bad_peak"
            write_metrics(bad / "fast", bad_peak=True)
            write_metrics(bad / "full")
            with self.assertRaises(ValueError):
                compare_module.compare(bad, reps=100, min_n=4)

            missing = Path(tmp) / "missing_charge"
            write_metrics(missing / "fast", include_charge=False)
            write_metrics(missing / "full")
            with self.assertRaises(ValueError):
                compare_module.compare(missing, reps=100, min_n=4)


if __name__ == "__main__":
    unittest.main()
