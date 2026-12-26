#!/usr/bin/env python3
"""Automated checks for the Garfield::Sensor CR-RC shaping executable."""

import argparse
import math
import os
import subprocess
import tempfile
from pathlib import Path

import numpy as np

BINS = 3401
CHANNELS = ("A", "B", "AB")
DT_NS = 0.25
T0_NS = -50.0
T1_NS = 800.0
ELECTRON_FC = 1.602176634e-4


def response_kernel(tau_ns):
    lags = np.arange(BINS, dtype=np.float64) * DT_NS
    x = lags / tau_ns
    return x * np.exp(1.0 - x)


def reference_shaped(current, tau_ns):
    """Independent numpy reference: positive pulse for negative charge."""
    current = np.asarray(current, dtype=np.float64)
    kernel = response_kernel(tau_ns)
    out = np.zeros_like(current)
    for event in range(current.shape[0]):
        for channel in range(current.shape[1]):
            trace = current[event, channel]
            occupied = np.flatnonzero(trace != 0.0)
            if occupied.size == 0:
                continue
            first = int(occupied[0])
            last = int(occupied[-1]) + 1
            out[event, channel, first:] = -np.convolve(
                trace[first:last] * DT_NS, kernel[: BINS - first]
            )[: BINS - first]
    return out


def invoke(executable, events, tau_ns, data, input_path, output_path):
    data = np.ascontiguousarray(data, dtype="<f8")
    if data.shape != (events, len(CHANNELS), BINS):
        raise ValueError("Invalid test input shape")
    data.tofile(input_path)
    return subprocess.run(
        [str(executable), str(events), str(tau_ns), str(input_path), str(output_path)],
        capture_output=True,
        text=True,
    )


def run_case(executable, events, tau_ns, data, input_path, output_path):
    result = invoke(executable, events, tau_ns, data, input_path, output_path)
    assert result.returncode == 0, (
        f"Executable failed (rc={result.returncode}): "
        f"stdout={result.stdout!r} stderr={result.stderr!r}"
    )
    raw = output_path.read_bytes()
    expected_size = events * len(CHANNELS) * BINS * 8
    assert len(raw) == expected_size, (
        f"Unexpected headerless output size: {len(raw)} != {expected_size}"
    )
    output = np.frombuffer(raw, dtype="<f8").reshape(events, len(CHANNELS), BINS)
    assert np.all(np.isfinite(output)), "Output contains non-finite values"
    return output.copy()


def assert_close(actual, expected, label, atol=1e-11, rtol=1e-11):
    diff = np.abs(actual - expected)
    limit = atol + rtol * np.abs(expected)
    if not np.all(diff <= limit):
        worst = np.unravel_index(int(np.argmax(diff - limit)), diff.shape)
        raise AssertionError(
            f"{label}: mismatch at {worst}, actual={actual[worst]!r}, "
            f"expected={expected[worst]!r}, max_abs_diff={float(diff.max()):.3e}"
        )


def test_unit_charge_sign_and_normalization(executable, work):
    tau_ns = 50.0
    lag_bins = round(tau_ns / DT_NS)
    data = np.zeros((1, len(CHANNELS), BINS), dtype=np.float64)
    bin_a, bin_b, bin_ab = 400, 700, 1000
    data[0, 0, bin_a] = -1.0 / DT_NS
    data[0, 1, bin_b] = +1.0 / DT_NS
    data[0, 2, bin_ab] = -ELECTRON_FC / DT_NS
    output = run_case(
        executable, 1, tau_ns, data, work / "unit.bin", work / "unit_out.bin"
    )
    expected = reference_shaped(data, tau_ns)
    assert_close(output, expected, "unit charge waveform", atol=1e-12, rtol=1e-12)

    assert math.isclose(output[0, 0, bin_a + lag_bins], 1.0, abs_tol=1e-12)
    assert math.isclose(output[0, 1, bin_b + lag_bins], -1.0, abs_tol=1e-12)
    assert math.isclose(
        output[0, 2, bin_ab + lag_bins], ELECTRON_FC, rel_tol=1e-11, abs_tol=1e-17
    )
    assert output[0, 0, bin_a + lag_bins] > 0.0
    assert output[0, 1, bin_b + lag_bins] < 0.0
    assert int(np.argmax(output[0, 0])) == bin_a + lag_bins
    assert int(np.argmin(output[0, 1])) == bin_b + lag_bins
    assert int(np.argmax(output[0, 2])) == bin_ab + lag_bins
    assert np.all(output[0, 0, : bin_a + 1] == 0.0)
    assert np.all(output[0, 1, : bin_b + 1] == 0.0)
    assert np.all(output[0, 2, : bin_ab + 1] == 0.0)


def test_nonzero_delay_and_shaping_time(executable, work):
    tau_ns = 17.5
    lag_bins = round(tau_ns / DT_NS)
    data = np.zeros((2, len(CHANNELS), BINS), dtype=np.float64)
    first_bin, shift_bins = 500, 734
    data[0, 0, first_bin] = -1.0 / DT_NS
    data[0, 2, 1000] = -2.0 / DT_NS
    data[1, 0, first_bin + shift_bins] = -1.0 / DT_NS
    output = run_case(
        executable, 2, tau_ns, data, work / "delay.bin", work / "delay_out.bin"
    )
    expected = reference_shaped(data, tau_ns)
    assert_close(output, expected, "nonzero delay waveform", atol=1e-12, rtol=1e-12)

    assert math.isclose(output[0, 0, first_bin + lag_bins], 1.0, abs_tol=1e-12)
    assert math.isclose(output[0, 2, 1000 + lag_bins], 2.0, abs_tol=1e-12)
    assert int(np.argmax(output[0, 0])) == first_bin + lag_bins
    assert int(np.argmax(output[0, 2])) == 1000 + lag_bins
    assert int(np.argmax(output[1, 0])) == first_bin + shift_bins + lag_bins
    assert np.all(output[0, 0, : first_bin + 1] == 0.0)
    assert np.all(output[1, 0, : first_bin + shift_bins + 1] == 0.0)
    assert np.all(output[1, 0, first_bin + shift_bins + lag_bins :] ==
                  output[0, 0, first_bin + lag_bins : BINS - shift_bins])
    assert np.all(output[0, 1] == 0.0)
    assert np.all(output[1, 1] == 0.0)
    assert np.all(output[1, 2] == 0.0)


def test_multi_event_empty_channels(executable, work):
    tau_ns = 30.0
    lag_bins = round(tau_ns / DT_NS)
    data = np.zeros((5, len(CHANNELS), BINS), dtype=np.float64)
    data[0, 0, 300] = -1.0 / DT_NS
    data[1, 1, 600] = +1.0 / DT_NS
    data[3, 0, 100] = -0.25 / DT_NS
    data[3, 1, 800] = -2.0 / DT_NS
    data[3, 2, 500] = -3.0 / DT_NS
    data[4, 2, 1200] = -ELECTRON_FC / DT_NS
    output = run_case(
        executable, 5, tau_ns, data, work / "multi.bin", work / "multi_out.bin"
    )
    expected = reference_shaped(data, tau_ns)
    assert_close(output, expected, "multi-event waveform", atol=1e-12, rtol=1e-12)

    assert np.all(output[0, 1:] == 0.0)
    assert np.all(output[1, 0] == 0.0) and np.all(output[1, 2] == 0.0)
    assert np.all(output[2] == 0.0)
    assert np.all(output[4, :2] == 0.0)
    assert np.all(output[0, 0, :301] == 0.0)
    assert np.all(output[1, 1, :601] == 0.0)
    assert math.isclose(output[0, 0, 300 + lag_bins], 1.0, abs_tol=1e-12)
    assert math.isclose(output[1, 1, 600 + lag_bins], -1.0, abs_tol=1e-12)
    assert math.isclose(output[3, 0, 100 + lag_bins], 0.25, abs_tol=1e-12)
    assert math.isclose(output[3, 1, 800 + lag_bins], 2.0, abs_tol=1e-12)
    assert math.isclose(output[3, 2, 500 + lag_bins], 3.0, abs_tol=1e-12)
    assert math.isclose(
        output[4, 2, 1200 + lag_bins], ELECTRON_FC, rel_tol=1e-11, abs_tol=1e-17
    )


def test_archive_check0_full(executable, work, archive):
    assert archive.is_file(), f"Missing archived waveform file: {archive}"
    with np.load(archive, allow_pickle=False) as payload:
        current = np.asarray(payload["current"], dtype="<f8")
        waveform = np.asarray(payload["waveform"], dtype="<f8")
        times = np.asarray(payload["t_ns"], dtype=np.float64)
    assert current.ndim == 3 and current.shape[1:] == (len(CHANNELS), BINS)
    assert waveform.shape == current.shape
    events = current.shape[0]
    expected_times = T0_NS + DT_NS * np.arange(BINS)
    assert np.allclose(times, expected_times, atol=1e-12, rtol=0.0), "Unexpected archived time grid"

    output = run_case(
        executable, events, 50.0, current, work / "archive_in.bin", work / "archive_out.bin"
    )
    assert output.shape == waveform.shape
    diff = np.abs(output - waveform)
    max_diff = float(diff.max()) if diff.size else 0.0
    assert np.allclose(output, waveform, rtol=1e-10, atol=1e-9), (
        f"Archived check0 waveform mismatch: max_abs_diff={max_diff:.3e}"
    )
    assert output.max() > 0.0 and current.min() < 0.0
    assert np.any(output > 0.0) and np.any(current < 0.0)
    return max_diff


def test_no_overwrite_and_validation(executable, work):
    data = np.zeros((1, len(CHANNELS), BINS), dtype=np.float64)
    data[0, 0, 100] = -1.0 / DT_NS
    input_path = work / "guard_in.bin"
    data.tofile(input_path)

    existing = work / "existing_out.bin"
    sentinel = b"existing-output-must-not-change"
    existing.write_bytes(sentinel)
    result = subprocess.run(
        [str(executable), "1", "50", str(input_path), str(existing)],
        capture_output=True,
        text=True,
    )
    assert result.returncode != 0, "Executable overwrote an existing output"
    assert existing.read_bytes() == sentinel, "Existing output was modified"

    wrong_count_out = work / "wrong_count_out.bin"
    result = subprocess.run(
        [str(executable), "2", "50", str(input_path), str(wrong_count_out)],
        capture_output=True,
        text=True,
    )
    assert result.returncode != 0, "Executable accepted a mismatched event count"
    assert not wrong_count_out.exists()

    bad_tau_out = work / "bad_tau_out.bin"
    result = subprocess.run(
        [str(executable), "1", "0", str(input_path), str(bad_tau_out)],
        capture_output=True,
        text=True,
    )
    assert result.returncode != 0, "Executable accepted non-positive TAU_NS"
    assert not bad_tau_out.exists()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("executable", type=Path, help="Path to compiled shape_sensor executable")
    parser.add_argument(
        "--archive",
        type=Path,
        default=Path(__file__).resolve().parent.parent / "check0" / "full" / "waves.npz",
        help="Archived check0 full waves.npz",
    )
    args = parser.parse_args()
    executable = args.executable.resolve()
    assert executable.is_file(), f"Executable not found: {executable}"
    temp_base = Path(os.environ.get("TMPDIR", str(executable.parent)))
    temp_base.mkdir(parents=True, exist_ok=True)

    with tempfile.TemporaryDirectory(prefix="shape_sensor_test_", dir=str(temp_base)) as tmp:
        work = Path(tmp)
        test_unit_charge_sign_and_normalization(executable, work)
        print("PASS unit charge sign, time shift and normalization")
        test_nonzero_delay_and_shaping_time(executable, work)
        print("PASS nonzero delay, shaping time and translation")
        test_multi_event_empty_channels(executable, work)
        print("PASS multi-event, empty channels and event clearing")
        max_diff = test_archive_check0_full(executable, work, args.archive.resolve())
        print(f"PASS archived check0/full waveform comparison (max_abs_diff={max_diff:.3e})")
        test_no_overwrite_and_validation(executable, work)
        print("PASS no-overwrite and CLI validation")
    print("ALL TESTS PASSED")


if __name__ == "__main__":
    main()
