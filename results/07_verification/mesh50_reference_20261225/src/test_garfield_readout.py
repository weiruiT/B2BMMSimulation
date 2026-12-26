#!/usr/bin/env python3
"""Tests for the electron + positive-ion Garfield Sensor/Shaper readout."""

import csv
import json
import math
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import garfield_readout as gr

BINS = gr.BINS
CHANNELS = gr.CHANNELS
TIME = gr._time_grid()
SAMPLE_T = gr._sample_times()
ELECTRON_FC = gr.ELECTRON_FC
DT = gr.DT_NS
T0 = gr.T0_NS
METRIC_COLUMNS = ["event", "channel", "collected", "first_ns", "peak",
                  "cfd20_ns", "rise_ns", "charge_fC", "collection_proxy_fC"]
REQUIRED_WAVE_KEYS = {
    "current", "I_e_fC_per_ns", "I_ion_fC_per_ns", "I_total_fC_per_ns",
    "waveform", "waveform_e", "waveform_ion", "samples", "t_ns",
    "sample_t_ns", "counts", "first",
}


def find_bin_dir():
    candidates = []
    env_dir = os.environ.get("SHAPE_SENSOR_BIN_DIR")
    if env_dir:
        candidates.append(Path(env_dir))
    env_v = os.environ.get("GARFIELD_READOUT_V")
    if env_v:
        candidates.extend([Path(env_v) / "bin", Path(env_v) / "shape"])
    d_root = HERE.parent
    if d_root.name == "mesh50_reference_20261225":
        v_dir = d_root.parent / "garfield_readout_20261226"
        candidates.extend([v_dir / "bin", v_dir / "shape"])
    candidates.append(d_root / "bin")
    for candidate in candidates:
        if (candidate / "shape_sensor").is_file():
            return candidate
    return None


BIN_DIR = find_bin_dir()
HAS_SHAPER = BIN_DIR is not None


def write_ion_file(path, array):
    np.ascontiguousarray(array, dtype="<f8").tofile(path)
    return Path(path)


def expected_impulse(onset_bin, charge_fC, tau_ns=50.0):
    lags = (np.arange(BINS, dtype=np.float64) - onset_bin) * DT
    result = np.zeros(BINS, dtype=np.float64)
    mask = lags >= 0.0
    x = lags[mask] / tau_ns
    result[mask] = charge_fC * x * np.exp(1.0 - x)
    return result


def crossing_test(time, wave, fraction, peak_index):
    threshold = fraction * wave[peak_index]
    if wave[0] >= threshold:
        return math.nan
    seg = wave[:peak_index + 1]
    hit = np.flatnonzero((seg[:-1] < threshold) & (seg[1:] >= threshold))
    if not hit.size:
        return math.nan
    i = int(hit[0])
    return float(time[i] + (threshold - wave[i]) / (wave[i + 1] - wave[i])
                 * (time[i + 1] - time[i]))


def load_metrics(path):
    with Path(path).open(newline="", encoding="utf-8") as f:
        reader = csv.DictReader(f)
        return reader.fieldnames, list(reader)


class ValidationTests(unittest.TestCase):
    def _dummy_bin(self, root, executable=True):
        bin_dir = Path(root) / "bin"
        bin_dir.mkdir(exist_ok=True)
        if executable:
            (bin_dir / "shape_sensor").write_text("placeholder")
        return bin_dir

    def test_empty_events_and_zero_denominators(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            out = root / "out"
            out.mkdir()
            bin_dir = self._dummy_bin(root)
            ion = np.zeros((0, 3, BINS), dtype=np.float64)
            ion_path = write_ion_file(root / "ion.bin", ion)
            current = np.zeros((0, 3, BINS), dtype=np.float64)
            counts = np.zeros((0, 3), dtype=np.int64)
            first = np.zeros((0, 3), dtype=np.float64)
            summary = gr.analyze(current, counts, first, out, ion=ion_path, bin_dir=bin_dir)
            with np.load(out / "waves.npz", allow_pickle=False) as z:
                self.assertTrue(REQUIRED_WAVE_KEYS <= set(z.files))
                for key in ("current", "I_e_fC_per_ns", "I_ion_fC_per_ns",
                            "I_total_fC_per_ns", "waveform", "waveform_e",
                            "waveform_ion"):
                    self.assertEqual(z[key].shape, (0, 3, BINS))
                self.assertEqual(z["samples"].shape, (0, 3, len(SAMPLE_T)))
                self.assertEqual(z["counts"].shape, (0, 3))
                self.assertEqual(z["first"].shape, (0, 3))
                np.testing.assert_allclose(z["t_ns"], TIME, rtol=0, atol=1e-12)
                np.testing.assert_allclose(z["sample_t_ns"], SAMPLE_T, rtol=0, atol=1e-12)
            fieldnames, rows = load_metrics(out / "metrics.csv")
            self.assertEqual(fieldnames[:len(METRIC_COLUMNS)], METRIC_COLUMNS)
            self.assertEqual(rows, [])
            self.assertEqual(summary["events"], 0)
            for ch in CHANNELS:
                entry = summary["channels"][ch]
                self.assertEqual(entry["n_events"], 0)
                self.assertEqual(entry["collected_events"], 0)
                self.assertIsNone(entry["collection_efficiency"]["value"])
                self.assertEqual(entry["collection_efficiency"]["denominator"], 0)
                self.assertIsNone(entry["timing_valid_fraction"]["value"])
                self.assertEqual(entry["timing_valid_fraction"]["denominator"], 0)
                self.assertIsNone(entry["conditional_timing_fraction"]["value"])
                self.assertEqual(entry["conditional_timing_fraction"]["denominator"], 0)
                self.assertEqual(entry["amplitude"]["peak_norm"]["n"], 0)
                self.assertIsNone(entry["amplitude"]["peak_norm"]["mean"])
            model = summary["model"]
            self.assertFalse(model["electron_only"])
            self.assertTrue(model["ions_enabled"])
            text = json.dumps(model).lower()
            for token in ("fc/ns", "truncat", "heed", "argon", "proxy",
                          "superposition", "normaliz", "shape_sensor"):
                self.assertIn(token, text)

    def test_input_validation(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            out = root / "out"
            out.mkdir()
            bin_dir = self._dummy_bin(root)
            baseline_current = np.zeros((1, 3, BINS))
            baseline_counts = np.zeros((1, 3), dtype=np.int64)
            baseline_first = np.zeros((1, 3))
            baseline_ion = np.zeros((1, 3, BINS))

            cases = []
            bad_current = baseline_current.copy()
            bad_current[0, 0, 0] = np.nan
            cases.append(("wrong_current_shape", np.zeros((1, 3, BINS - 1)), baseline_counts, baseline_first, baseline_ion, bin_dir, 50.0))
            cases.append(("nonfinite_current_values", bad_current, baseline_counts, baseline_first, baseline_ion, bin_dir, 50.0))
            neg_counts = baseline_counts.copy()
            neg_counts[0, 0] = -1
            cases.append(("negative_counts", baseline_current, neg_counts, baseline_first, baseline_ion, bin_dir, 50.0))
            nan_counts = baseline_counts.astype(float)
            nan_counts[0, 0] = np.nan
            cases.append(("nan_counts", baseline_current, nan_counts, baseline_first, baseline_ion, bin_dir, 50.0))
            inf_first = baseline_first.copy()
            inf_first[0, 0] = np.inf
            cases.append(("infinite_first", baseline_current, baseline_counts, inf_first, baseline_ion, bin_dir, 50.0))
            cases.append(("wrong_counts_shape", baseline_current, np.zeros((1, 2)), baseline_first, baseline_ion, bin_dir, 50.0))
            cases.append(("wrong_first_shape", baseline_current, baseline_counts, np.zeros((1, 2)), baseline_ion, bin_dir, 50.0))
            cases.append(("none_ion", baseline_current, baseline_counts, baseline_first, None, bin_dir, 50.0))
            cases.append(("wrong_ion_shape", baseline_current, baseline_counts, baseline_first, np.zeros((1, 3, BINS - 1)), bin_dir, 50.0))
            bad_ion = baseline_ion.copy()
            bad_ion[0, 1, 7] = np.inf
            cases.append(("nonfinite_ion", baseline_current, baseline_counts, baseline_first, bad_ion, bin_dir, 50.0))
            cases.append(("zero_tau", baseline_current, baseline_counts, baseline_first, baseline_ion, bin_dir, 0.0))
            cases.append(("nan_tau", baseline_current, baseline_counts, baseline_first, baseline_ion, bin_dir, math.nan))
            for name, current, counts, first, ion, bdir, tau in cases:
                with self.subTest(case=name):
                    with self.assertRaises(ValueError):
                        gr.analyze(current, counts, first, out, ion=ion, bin_dir=bdir, tau_ns=tau)
                    self.assertEqual(list(out.iterdir()), [])

            with self.subTest(case="missing_out"):
                with self.assertRaises(ValueError):
                    gr.analyze(baseline_current, baseline_counts, baseline_first,
                               root / "missing_out", ion=baseline_ion, bin_dir=bin_dir)
            with self.subTest(case="missing_bin_dir"):
                with self.assertRaises(FileNotFoundError):
                    gr.analyze(baseline_current, baseline_counts, baseline_first,
                               out, ion=baseline_ion, bin_dir=root / "missing_bin")
            no_exe = root / "empty_bin"
            no_exe.mkdir()
            with self.subTest(case="missing_executable"):
                with self.assertRaises(FileNotFoundError):
                    gr.analyze(baseline_current, baseline_counts, baseline_first,
                               out, ion=baseline_ion, bin_dir=no_exe)
            with self.subTest(case="ion_file_missing"):
                with self.assertRaises(FileNotFoundError):
                    gr.analyze(baseline_current, baseline_counts, baseline_first,
                               out, ion=root / "missing_ion.bin", bin_dir=bin_dir)
            bad_size = root / "bad_size.bin"
            bad_size.write_bytes(b"1234567")
            with self.subTest(case="ion_file_wrong_size"):
                with self.assertRaises(ValueError):
                    gr.analyze(baseline_current, baseline_counts, baseline_first,
                               out, ion=bad_size, bin_dir=bin_dir)
            self.assertEqual(list(out.iterdir()), [])

    def test_shape_sensor_failures_never_fall_back(self):
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            out = root / "out"
            out.mkdir()
            bin_dir = self._dummy_bin(root)
            ion_path = write_ion_file(root / "ion.bin", np.zeros((1, 3, BINS)))
            current = np.zeros((1, 3, BINS))
            counts = np.zeros((1, 3), dtype=np.int64)
            first = np.zeros((1, 3))

            failed = subprocess.CompletedProcess(args=[], returncode=1, stdout="", stderr="boom")
            with mock.patch.object(gr.subprocess, "run", return_value=failed) as run_mock:
                with self.assertRaises(RuntimeError):
                    gr.analyze(current, counts, first, out, ion=ion_path, bin_dir=bin_dir)
                self.assertEqual(run_mock.call_count, 1)
                self.assertEqual(list(out.iterdir()), [])

            def payload_runner(payload):
                def runner(command, **kwargs):
                    Path(command[-1]).write_bytes(payload)
                    return subprocess.CompletedProcess(args=command, returncode=0,
                                                       stdout="", stderr="")
                return runner

            with mock.patch.object(gr.subprocess, "run",
                                   side_effect=payload_runner(b"bad")):
                with self.assertRaises(RuntimeError):
                    gr.analyze(current, counts, first, out, ion=ion_path, bin_dir=bin_dir)
                self.assertEqual(list(out.iterdir()), [])

            nan_payload = np.full(3 * BINS, np.nan, dtype="<f8").tobytes()
            with mock.patch.object(gr.subprocess, "run",
                                   side_effect=payload_runner(nan_payload)):
                with self.assertRaises(RuntimeError):
                    gr.analyze(current, counts, first, out, ion=ion_path, bin_dir=bin_dir)
                self.assertEqual(list(out.iterdir()), [])

            def non_additive(executable, events, tau_ns, data, workdir, tag):
                wave = np.zeros((events, 3, BINS))
                if tag == "electron":
                    wave[...] = 1.0
                elif tag == "ion":
                    wave[...] = 2.0
                return wave

            with mock.patch.object(gr, "_run_shape_sensor", side_effect=non_additive):
                with self.assertRaises(ValueError):
                    gr.analyze(current, counts, first, out, ion=ion_path, bin_dir=bin_dir)
                self.assertEqual(list(out.iterdir()), [])


@unittest.skipUnless(HAS_SHAPER, "shape_sensor executable not available")
class ShapingTests(unittest.TestCase):
    def test_impulse_ion_superposition_and_metrics(self):
        tau_ns = 50.0
        n = 2
        electron_bin = round((0.0 - T0) / DT)
        ion_bin = round((10.0 - T0) / DT)
        electron = np.zeros((n, 3, BINS))
        electron[0, 0, electron_bin] = -1.0 / DT
        electron[0, 2, electron_bin] = -1.0 / DT
        ion_array = np.zeros((n, 3, BINS))
        ion_array[0, 0, ion_bin] = -2.0 / DT
        ion_array[0, 2, ion_bin] = -2.0 / DT
        counts = np.array([[1, 0, 1], [0, 0, 0]], dtype=np.int64)
        first = np.array([[12.5, np.nan, 12.5], [np.nan, np.nan, np.nan]])
        expected_e = expected_impulse(electron_bin, 1.0, tau_ns)
        expected_ion = expected_impulse(ion_bin, 2.0, tau_ns)
        expected_total = expected_e + expected_ion

        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            out = root / "out"
            out.mkdir()
            ion_path = write_ion_file(root / "ion.bin", ion_array)
            summary = gr.analyze(electron, counts, first, out, ion=ion_path, bin_dir=BIN_DIR)
            with np.load(out / "waves.npz", allow_pickle=False) as z:
                self.assertTrue(REQUIRED_WAVE_KEYS <= set(z.files))
                np.testing.assert_array_equal(z["I_e_fC_per_ns"], electron)
                np.testing.assert_array_equal(z["I_ion_fC_per_ns"], ion_array)
                np.testing.assert_array_equal(z["I_total_fC_per_ns"], electron + ion_array)
                np.testing.assert_array_equal(z["current"], electron + ion_array)
                np.testing.assert_allclose(z["waveform"][0, 0], expected_total, rtol=1e-10, atol=1e-12)
                np.testing.assert_allclose(z["waveform"][0, 2], expected_total, rtol=1e-10, atol=1e-12)
                np.testing.assert_allclose(z["waveform_e"][0, 0], expected_e, rtol=1e-10, atol=1e-12)
                np.testing.assert_allclose(z["waveform_ion"][0, 0], expected_ion, rtol=1e-10, atol=1e-12)
                self.assertTrue(np.all(z["waveform"][0, 1] == 0.0))
                self.assertTrue(np.all(z["waveform"][1] == 0.0))
                np.testing.assert_allclose(z["t_ns"], TIME, rtol=0, atol=1e-12)
                np.testing.assert_allclose(z["sample_t_ns"], SAMPLE_T, rtol=0, atol=1e-12)
                expected_samples = np.interp(SAMPLE_T, TIME, expected_total)
                np.testing.assert_allclose(z["samples"][0, 0], expected_samples,
                                           rtol=1e-10, atol=1e-12)
                np.testing.assert_allclose(z["samples"][0, 2], expected_samples,
                                           rtol=1e-10, atol=1e-12)
                self.assertTrue(np.all(z["samples"][0, 1] == 0.0))
                self.assertTrue(np.all(z["samples"][1] == 0.0))
                np.testing.assert_array_equal(z["counts"], counts)
                np.testing.assert_allclose(z["first"], first, rtol=0, atol=0, equal_nan=True)
                superposition = summary["model"]["superposition"]
                self.assertTrue(superposition["checked"])
                self.assertLess(superposition["max_abs_error"], 1e-12)

            fieldnames, rows = load_metrics(out / "metrics.csv")
            self.assertEqual(fieldnames[:len(METRIC_COLUMNS)], METRIC_COLUMNS)
            self.assertEqual(len(rows), 6)
            metrics = {(int(r["event"]), r["channel"]): r for r in rows}
            self.assertEqual(set(metrics), {(i, ch) for i in range(n) for ch in CHANNELS})
            peak_index = int(np.argmax(expected_total))
            peak = float(expected_total[peak_index])
            cfd_ns = crossing_test(TIME, expected_total, 0.2, peak_index)
            rise_ns = (crossing_test(TIME, expected_total, 0.9, peak_index)
                       - crossing_test(TIME, expected_total, 0.1, peak_index))
            for ch in ("A", "AB"):
                row = metrics[0, ch]
                self.assertEqual(int(row["collected"]), 1)
                self.assertAlmostEqual(float(row["first_ns"]), 12.5, places=12)
                self.assertAlmostEqual(float(row["peak"]), peak, places=12)
                self.assertAlmostEqual(float(row["cfd20_ns"]), cfd_ns, places=9)
                self.assertAlmostEqual(float(row["rise_ns"]), rise_ns, places=9)
                self.assertAlmostEqual(float(row["charge_fC"]), -3.0, places=12)
                self.assertAlmostEqual(float(row["collection_proxy_fC"]), ELECTRON_FC, places=15)
            for key in ((0, "B"), (1, "A"), (1, "B"), (1, "AB")):
                row = metrics[key]
                self.assertEqual(int(row["collected"]), 0)
                self.assertEqual(float(row["peak"]), 0.0)
                self.assertEqual(float(row["charge_fC"]), 0.0)
                self.assertEqual(float(row["collection_proxy_fC"]), 0.0)
                for column in ("first_ns", "cfd20_ns", "rise_ns"):
                    self.assertTrue(math.isnan(float(row[column])))

            self.assertEqual(summary["events"], n)
            for ch in ("A", "AB"):
                entry = summary["channels"][ch]
                self.assertEqual(entry["collected_events"], 1)
                self.assertAlmostEqual(entry["collection_efficiency"]["value"], 0.5)
                self.assertEqual(entry["collection_efficiency"]["denominator"], 2)
                self.assertEqual(entry["timing_valid_events"], 1)
                self.assertAlmostEqual(entry["timing_valid_fraction"]["value"], 0.5)
                self.assertAlmostEqual(entry["conditional_timing_fraction"]["value"], 1.0)
                amplitude = entry["amplitude"]
                self.assertEqual(amplitude["peak_norm"]["n"], 1)
                self.assertIsNone(amplitude["peak_norm"]["std"])
                self.assertAlmostEqual(amplitude["signed_induced_charge_fC"]["mean"], -3.0)
                self.assertAlmostEqual(amplitude["signed_induced_electron_charge_fC"]["mean"], -1.0)
                self.assertAlmostEqual(amplitude["signed_induced_ion_charge_fC"]["mean"], -2.0)
            entry_b = summary["channels"]["B"]
            self.assertEqual(entry_b["collected_events"], 0)
            self.assertAlmostEqual(entry_b["collection_efficiency"]["value"], 0.0)
            self.assertEqual(entry_b["collection_efficiency"]["denominator"], 2)
            self.assertIsNone(entry_b["conditional_timing_fraction"]["value"])
            self.assertEqual(entry_b["conditional_timing_fraction"]["denominator"], 0)
            model = summary["model"]
            self.assertFalse(model["electron_only"])
            self.assertTrue(model["ions_enabled"])
            self.assertEqual(model["tau_ns"], tau_ns)
            self.assertEqual(model["shaper"]["tau_ns"], tau_ns)
            self.assertEqual(model["time_grid"]["bins"], BINS)
            self.assertEqual(model["argon_mobility_proxy"]["drift_step_um"], 0.5)
            self.assertEqual(model["argon_mobility_proxy"]["ion_diffusion"], "none")
            self.assertIn("HEED", model["heed_ion_position_approximation"])
            self.assertIn("truncated", model["window_truncation"])
            self.assertIn("not normalized per event", model["normalization"])

    def test_custom_tau_and_ndarray_ion(self):
        tau_ns = 17.5
        onset_bin = 400
        current = np.zeros((1, 3, BINS))
        current[0, 0, onset_bin] = -1.0 / DT
        ion = np.zeros((1, 3, BINS))
        counts = np.array([[1, 0, 1]], dtype=np.int64)
        first = np.array([[5.0, np.nan, 5.0]])
        expected = expected_impulse(onset_bin, 1.0, tau_ns)
        peak_bin = onset_bin + round(tau_ns / DT)
        with tempfile.TemporaryDirectory() as tmp:
            out = Path(tmp) / "out"
            out.mkdir()
            summary = gr.analyze(current, counts, first, out, ion=ion,
                                 bin_dir=BIN_DIR, tau_ns=tau_ns)
            with np.load(out / "waves.npz", allow_pickle=False) as z:
                np.testing.assert_allclose(z["waveform"][0, 0], expected, rtol=1e-10, atol=1e-12)
                self.assertEqual(int(np.argmax(z["waveform"][0, 0])), peak_bin)
                self.assertAlmostEqual(float(z["waveform"][0, 0, peak_bin]), 1.0, places=11)
                self.assertTrue(np.all(z["waveform_ion"] == 0.0))
            self.assertEqual(summary["model"]["shaper"]["tau_ns"], tau_ns)
            self.assertEqual(summary["model"]["shaper"]["peaking_time_ns"], tau_ns)

    def test_archived_check0_electron_only_compatibility(self):
        archive = HERE.parent / "check0" / "full" / "waves.npz"
        metrics_path = HERE.parent / "check0" / "full" / "metrics.csv"
        if not (archive.is_file() and metrics_path.is_file()):
            self.skipTest(f"Archived check0 full results not found under {HERE.parent}")
        with np.load(archive, allow_pickle=False) as payload:
            old_current = np.array(payload["current"], dtype=np.float64)
            old_waveform = np.array(payload["waveform"], dtype=np.float64)
            old_samples = np.array(payload["samples"], dtype=np.float64)
            old_t = np.array(payload["t_ns"], dtype=np.float64)
            old_sample_t = np.array(payload["sample_t_ns"], dtype=np.float64)
            counts = np.array(payload["counts"])
            first = np.array(payload["first"], dtype=np.float64)
        self.assertEqual(old_current.shape, (8, 3, BINS))
        self.assertEqual(old_waveform.shape, old_current.shape)
        np.testing.assert_allclose(old_t, TIME, rtol=0, atol=1e-12)
        np.testing.assert_allclose(old_sample_t, SAMPLE_T, rtol=0, atol=1e-12)
        old_metrics = load_metrics(metrics_path)[1]
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            out = root / "out"
            out.mkdir()
            ion_path = write_ion_file(root / "ion_zero.bin",
                                      np.zeros_like(old_current))
            summary = gr.analyze(old_current, counts, first, out,
                                 ion=ion_path, bin_dir=BIN_DIR, tau_ns=50.0)
            with np.load(out / "waves.npz", allow_pickle=False) as z:
                np.testing.assert_array_equal(z["I_e_fC_per_ns"], old_current)
                np.testing.assert_array_equal(z["current"], old_current)
                np.testing.assert_array_equal(z["I_total_fC_per_ns"], old_current)
                self.assertTrue(np.all(z["I_ion_fC_per_ns"] == 0.0))
                np.testing.assert_allclose(z["waveform"], old_waveform, rtol=1e-10, atol=1e-9)
                np.testing.assert_allclose(z["waveform_e"], old_waveform, rtol=1e-10, atol=1e-9)
                self.assertTrue(np.all(z["waveform_ion"] == 0.0))
                np.testing.assert_allclose(z["samples"], old_samples, rtol=1e-10, atol=1e-9)
                np.testing.assert_allclose(z["t_ns"], TIME, rtol=0, atol=1e-12)
                np.testing.assert_allclose(z["sample_t_ns"], SAMPLE_T, rtol=0, atol=1e-12)
            fieldnames, rows = load_metrics(out / "metrics.csv")
            self.assertEqual(fieldnames[:len(METRIC_COLUMNS)], METRIC_COLUMNS)
            new_map = {(int(r["event"]), r["channel"]): r for r in rows}
            old_map = {(int(r["event"]), r["channel"]): r for r in old_metrics}
            self.assertEqual(set(new_map), set(old_map))
            for key in sorted(old_map):
                new_row, old_row = new_map[key], old_map[key]
                self.assertEqual(int(new_row["collected"]), int(old_row["collected"]))
                for column in ("first_ns", "peak", "cfd20_ns", "rise_ns",
                               "charge_fC", "collection_proxy_fC"):
                    a = float(new_row[column])
                    b = float(old_row[column])
                    if math.isnan(b):
                        self.assertTrue(math.isnan(a), f"{key} {column}: {a!r} != nan")
                    else:
                        self.assertAlmostEqual(a, b, delta=1e-8,
                                               msg=f"{key} {column}: {a!r} != {b!r}")
            self.assertFalse(summary["model"]["electron_only"])
            self.assertTrue(summary["model"]["ions_enabled"])
            self.assertIn("superposition", summary["model"])


if __name__ == "__main__":
    unittest.main(verbosity=2)
