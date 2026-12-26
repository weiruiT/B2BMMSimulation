"""Electron + positive-ion Garfield Sensor/Shaper readout on the Reference time grid."""

import csv
import json
import math
import os
import subprocess
import tempfile
from dataclasses import dataclass
from pathlib import Path

import numpy as np

CHANNELS = ("A", "B", "AB")
TAU_NS = 50.0
CFD_FRACTION = 0.2
ELECTRON_FC = 1.602176634e-4

T0_NS = -50.0
STOP_NS = 800.0
DT_NS = 0.25
BINS = 3401
CHANNEL_COUNT = 3

SAMPLE_PERIOD_NS = 25.0
SAMPLE_POINTS = 16
TRIGGER_DELAY_NS = -50.0
TRIGGER_NS = 0.0
SAMPLE_PHASE_NS = 0.0

SUPERPOSITION_RTOL = 1e-9
SUPERPOSITION_ATOL = 1e-10


@dataclass(frozen=True)
class CFDResult:
    status: str
    time_ns: float = math.nan
    peak_ns: float = math.nan
    peak_norm: float = 0.0


def _time_grid():
    intervals = (STOP_NS - T0_NS) / DT_NS
    if DT_NS <= 0 or STOP_NS <= T0_NS or not math.isfinite(intervals):
        raise ValueError("Time grid must be increasing with a positive step")
    if intervals < 2 or not math.isclose(intervals, round(intervals), abs_tol=1e-8, rel_tol=0):
        raise ValueError("Time window must contain a whole number of steps (at least two)")
    if round(intervals) + 1 != BINS:
        raise ValueError("Time grid bin count mismatch")
    return T0_NS + DT_NS * np.arange(BINS, dtype=np.float64)


def _sample_times():
    if not (0 <= SAMPLE_PHASE_NS < SAMPLE_PERIOD_NS):
        raise ValueError("Sample phase must be in [0, period)")
    return (TRIGGER_NS + TRIGGER_DELAY_NS + SAMPLE_PHASE_NS
            + SAMPLE_PERIOD_NS * np.arange(SAMPLE_POINTS, dtype=np.float64))


def _stats(values):
    a = np.asarray([v for v in values if v is not None and math.isfinite(v)], dtype=float)
    n = int(a.size)
    if not n:
        return {"n": 0, "mean": None, "std": None, "min": None, "max": None}
    return {
        "n": n,
        "mean": float(a.mean()),
        "std": float(a.std(ddof=1)) if n > 1 else None,
        "min": float(a.min()),
        "max": float(a.max()),
    }


def _crossing(t, y, level, peak_index):
    if y[0] >= level:
        return math.nan
    seg = y[:peak_index + 1]
    hit = np.flatnonzero((seg[:-1] < level) & (seg[1:] >= level))
    if not hit.size:
        return math.nan
    i = int(hit[0])
    return float(t[i] + (level - y[i]) / (y[i + 1] - y[i]) * (t[i + 1] - t[i]))


def _rise10_90(t, wave):
    peak_index = int(np.argmax(wave))
    peak = float(wave[peak_index])
    if not math.isfinite(peak) or peak <= 0.0:
        return math.nan
    t10 = _crossing(t, wave, 0.1 * peak, peak_index)
    t90 = _crossing(t, wave, 0.9 * peak, peak_index)
    if not (math.isfinite(t10) and math.isfinite(t90)):
        return math.nan
    return float(t90 - t10)


def _cfd(time_ns, waveform, fraction=CFD_FRACTION, polarity=1):
    """First upward crossing before the global peak with linear interpolation."""
    if not 0 < fraction < 1 or polarity not in (-1, 1):
        raise ValueError("Invalid CFD fraction or polarity")
    y = polarity * waveform
    peak_index = int(np.argmax(y))
    peak = y[peak_index]
    if peak <= 0:
        return CFDResult("no_signal")
    threshold = fraction * peak
    peak_info = {"peak_ns": float(time_ns[peak_index]), "peak_norm": float(peak)}
    if y[0] >= threshold:
        return CFDResult("left_censored", **peak_info)
    if peak_index == len(y) - 1 or y[-1] >= peak:
        return CFDResult("peak_clipped", **peak_info)
    right = np.flatnonzero((y[:peak_index] < threshold) & (y[1:peak_index + 1] >= threshold))
    if not len(right):
        return CFDResult("no_rising_crossing", **peak_info)
    i = right[0]
    weight = (threshold - y[i]) / (y[i + 1] - y[i])
    return CFDResult("ok", float(time_ns[i] + weight * (time_ns[i + 1] - time_ns[i])), **peak_info)


def _load_ion_current(ion, shape):
    if ion is None:
        raise ValueError("ion current is required")
    if isinstance(ion, (str, bytes, os.PathLike)):
        path = Path(os.fsdecode(ion))
        if not path.is_file():
            raise FileNotFoundError(f"Ion current file not found: {path}")
        expected_values = int(np.prod(shape))
        expected_bytes = expected_values * 8
        size = path.stat().st_size
        if size != expected_bytes:
            raise ValueError(
                f"Ion current file size mismatch: expected {expected_bytes} bytes "
                f"for shape {shape}, got {size}"
            )
        raw = np.fromfile(path, dtype="<f8")
        if raw.size != expected_values:
            raise ValueError(
                f"Ion current file element count mismatch: expected {expected_values}, "
                f"got {raw.size}"
            )
        array = raw.reshape(shape).astype(np.float64, copy=False)
    else:
        array = np.asarray(ion, dtype=np.float64)
        if array.shape != shape:
            raise ValueError(f"ion must have shape {shape}, got {array.shape}")
    if not np.all(np.isfinite(array)):
        raise ValueError("Ion current contains non-finite values")
    return np.ascontiguousarray(array, dtype=np.float64)


def _resolve_shape_sensor(bin_dir):
    if bin_dir is None:
        raise ValueError("bin_dir is required")
    directory = Path(bin_dir)
    if not directory.is_dir():
        raise FileNotFoundError(f"shape_sensor directory not found: {directory}")
    executable = (directory / "shape_sensor").resolve()
    if not executable.is_file():
        raise FileNotFoundError(f"shape_sensor executable not found: {executable}")
    return executable


def _run_shape_sensor(executable, events, tau_ns, current, workdir, tag):
    expected_shape = (events, CHANNEL_COUNT, BINS)
    data = np.ascontiguousarray(current, dtype="<f8")
    if data.shape != expected_shape:
        raise ValueError(f"{tag} input shape mismatch: expected {expected_shape}, got {data.shape}")
    input_path = workdir / f"{tag}_input.bin"
    output_path = workdir / f"{tag}_output.bin"
    data.tofile(input_path)
    command = [str(executable), str(events), repr(float(tau_ns)),
               str(input_path), str(output_path)]
    try:
        completed = subprocess.run(
            command, capture_output=True, text=True, encoding="utf-8", errors="replace"
        )
    except OSError as error:
        raise RuntimeError(f"Failed to execute shape_sensor for {tag}: {error}") from error
    if completed.returncode != 0:
        stdout = (completed.stdout or "").strip()
        stderr = (completed.stderr or "").strip()
        raise RuntimeError(
            f"shape_sensor failed for {tag} (returncode={completed.returncode}): "
            f"stdout={stdout!r} stderr={stderr!r}"
        )
    if not output_path.is_file():
        raise RuntimeError(f"shape_sensor did not create output for {tag}: {output_path}")
    expected_bytes = events * CHANNEL_COUNT * BINS * 8
    size = output_path.stat().st_size
    if size != expected_bytes:
        raise RuntimeError(
            f"shape_sensor output size mismatch for {tag}: expected {expected_bytes} bytes, got {size}"
        )
    raw = np.fromfile(output_path, dtype="<f8")
    expected_values = events * CHANNEL_COUNT * BINS
    if raw.size != expected_values:
        raise RuntimeError(
            f"shape_sensor output element count mismatch for {tag}: "
            f"expected {expected_values}, got {raw.size}"
        )
    shaped = raw.reshape(expected_shape).astype(np.float64, copy=False)
    if not np.all(np.isfinite(shaped)):
        raise RuntimeError(f"shape_sensor returned non-finite waveform for {tag}")
    return np.ascontiguousarray(shaped, dtype=np.float64)


def _check_superposition(waveform, waveform_e, waveform_ion):
    expected = waveform_e + waveform_ion
    diff = np.abs(waveform - expected)
    max_abs = float(np.max(diff)) if diff.size else 0.0
    max_peak = max(
        float(np.max(np.abs(waveform))) if waveform.size else 0.0,
        float(np.max(np.abs(expected))) if expected.size else 0.0,
    )
    scale = max(1.0, max_peak)
    max_rel = max_abs / scale
    limit = SUPERPOSITION_ATOL * scale + SUPERPOSITION_RTOL * np.abs(expected)
    if not np.all(diff <= limit):
        raise ValueError(
            "Superposition check failed: waveform != waveform_e + waveform_ion "
            f"(max_abs_error={max_abs:.6e}, max_relative_error={max_rel:.6e})"
        )
    return {
        "checked": True,
        "definition": "waveform = waveform_e + waveform_ion",
        "max_abs_error": max_abs,
        "max_relative_error": max_rel,
        "rtol": SUPERPOSITION_RTOL,
        "atol_scale": SUPERPOSITION_ATOL,
    }


def analyze(current, counts, first, out, *, ion, bin_dir, tau_ns=TAU_NS):
    time = _time_grid()
    dt = DT_NS
    try:
        tau_ns = float(tau_ns)
    except (TypeError, ValueError) as error:
        raise ValueError("tau_ns must be finite and positive") from error
    if not math.isfinite(tau_ns) or tau_ns <= 0.0:
        raise ValueError("tau_ns must be finite and positive")

    out = Path(out)
    if not out.is_dir():
        raise ValueError("Output directory must exist")
    out_resolved = out.resolve()

    try:
        current = np.asarray(current, dtype=np.float64)
    except (TypeError, ValueError) as error:
        raise ValueError("current must be a finite numeric array") from error
    counts = np.asarray(counts)
    try:
        first = np.asarray(first, dtype=np.float64)
    except (TypeError, ValueError) as error:
        raise ValueError("first must be a numeric array") from error
    if current.ndim != 3:
        raise ValueError("current must have shape (N, 3, bins)")
    n = current.shape[0]
    if current.shape != (n, CHANNEL_COUNT, BINS):
        raise ValueError("Invalid event arrays or time grid")
    if counts.shape != (n, CHANNEL_COUNT) or first.shape != (n, CHANNEL_COUNT):
        raise ValueError("Invalid event arrays or time grid")
    if not np.all(np.isfinite(current)):
        raise ValueError("current contains non-finite values")
    try:
        counts_valid = np.all(np.isfinite(counts)) and not np.any(counts < 0)
    except TypeError as error:
        raise ValueError("counts must be numeric") from error
    if not counts_valid:
        raise ValueError("counts must be finite and non-negative")
    if not np.all(np.isfinite(first) | np.isnan(first)):
        raise ValueError("first contains non-finite values")

    electron_current = np.ascontiguousarray(current, dtype=np.float64)
    ion_current = _load_ion_current(ion, (n, CHANNEL_COUNT, BINS))
    total_current = np.ascontiguousarray(electron_current + ion_current, dtype=np.float64)
    if not np.all(np.isfinite(total_current)):
        raise ValueError("Total current contains non-finite values")

    executable = _resolve_shape_sensor(bin_dir)
    sample_t = _sample_times()
    if sample_t.min() < time[0] or sample_t.max() > time[-1]:
        raise ValueError("Sampling outside waveform grid")

    if n:
        with tempfile.TemporaryDirectory(prefix=".garfield_readout_", dir=str(out_resolved)) as tmp:
            workdir = Path(tmp)
            waveform = _run_shape_sensor(executable, n, tau_ns, total_current, workdir, "total")
            waveform_e = _run_shape_sensor(executable, n, tau_ns, electron_current, workdir, "electron")
            waveform_ion = _run_shape_sensor(executable, n, tau_ns, ion_current, workdir, "ion")
    else:
        waveform = np.zeros((0, CHANNEL_COUNT, BINS), dtype=np.float64)
        waveform_e = np.zeros((0, CHANNEL_COUNT, BINS), dtype=np.float64)
        waveform_ion = np.zeros((0, CHANNEL_COUNT, BINS), dtype=np.float64)

    for name, array in (("waveform", waveform), ("waveform_e", waveform_e),
                        ("waveform_ion", waveform_ion)):
        if array.shape != (n, CHANNEL_COUNT, BINS):
            raise RuntimeError(f"Unexpected {name} shape: {array.shape}")
        if not np.all(np.isfinite(array)):
            raise RuntimeError(f"{name} contains non-finite values")
    superposition = _check_superposition(waveform, waveform_e, waveform_ion)

    samples = np.empty((n, CHANNEL_COUNT, len(sample_t)), dtype=np.float64)
    rows = []
    acc = {ch: {"collected": 0, "valid": 0, "cfd": [], "first": [], "peak": [],
                "charge": [], "charge_e": [], "charge_ion": []}
           for ch in CHANNELS}
    for i in range(n):
        for k, ch in enumerate(CHANNELS):
            wave = waveform[i, k]
            samples[i, k] = np.interp(sample_t, time, wave)
            res = _cfd(time, wave, CFD_FRACTION, 1)
            cfd_ns = float(res.time_ns) if res.status == "ok" else math.nan
            peak = float(np.max(wave))
            rise = _rise10_90(time, wave)
            collected = int(counts[i, k])
            first_ns = float(first[i, k])
            charge = float(total_current[i, k].sum() * dt)
            charge_e = float(electron_current[i, k].sum() * dt)
            charge_ion = float(ion_current[i, k].sum() * dt)
            rows.append((i, ch, collected, first_ns, peak, cfd_ns, rise,
                         charge, collected * ELECTRON_FC))
            if collected > 0:
                a = acc[ch]
                a["collected"] += 1
                a["peak"].append(peak)
                a["charge"].append(charge)
                a["charge_e"].append(charge_e)
                a["charge_ion"].append(charge_ion)
                if math.isfinite(first_ns):
                    a["first"].append(first_ns)
                if math.isfinite(cfd_ns):
                    a["valid"] += 1
                    a["cfd"].append(cfd_ns)
    if not np.all(np.isfinite(samples)):
        raise RuntimeError("samples contain non-finite values")

    np.savez_compressed(
        out / "waves.npz",
        current=total_current,
        I_e_fC_per_ns=electron_current,
        I_ion_fC_per_ns=ion_current,
        I_total_fC_per_ns=total_current,
        waveform=waveform,
        waveform_e=waveform_e,
        waveform_ion=waveform_ion,
        samples=samples,
        t_ns=time,
        sample_t_ns=sample_t,
        counts=counts,
        first=first,
    )
    with (out / "metrics.csv").open("w", newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        w.writerow(["event", "channel", "collected", "first_ns", "peak",
                    "cfd20_ns", "rise_ns", "charge_fC", "collection_proxy_fC"])
        w.writerows(rows)

    channels = {}
    for ch in CHANNELS:
        a = acc[ch]
        ncol, nval = a["collected"], a["valid"]
        channels[ch] = {
            "n_events": n,
            "collected_events": ncol,
            "collection_efficiency": {
                "value": ncol / n if n else None,
                "numerator": ncol, "denominator": n,
                "definition": "events with collected>0 among all events; "
                              "electron collection proxy, no hardware threshold",
            },
            "timing_valid_events": nval,
            "timing_valid_fraction": {
                "value": nval / n if n else None,
                "numerator": nval, "denominator": n,
                "definition": "events with collected>0 and valid 20% CFD among all events",
            },
            "conditional_timing_fraction": {
                "value": nval / ncol if ncol else None,
                "numerator": nval, "denominator": ncol,
            },
            "time_fluctuation_ns": {
                "condition": "collected>0 and valid 20% CFD",
                "statistic": "sample std (ddof=1)", **_stats(a["cfd"]),
            },
            "first_arrival_fluctuation_ns": {
                "condition": "collected>0 and finite first_ns",
                "statistic": "sample std (ddof=1)", **_stats(a["first"]),
            },
            "amplitude": {
                "condition": "collected>0",
                "peak_norm": _stats(a["peak"]),
                "signed_induced_charge_fC": _stats(a["charge"]),
                "signed_induced_electron_charge_fC": _stats(a["charge_e"]),
                "signed_induced_ion_charge_fC": _stats(a["charge_ion"]),
            },
        }
    summary = {
        "model": {
            "electron_only": False,
            "ions_enabled": True,
            "readout_model": "garfield_sensor_shaper",
            "response": "Garfield++ built-in Sensor + Shaper (Shaper order 1, unipolar "
                        "CR-RC) applied to total induced current (electron + positive ion); "
                        f"positive-polarity normalized waveform, tau_ns={tau_ns:g}",
            "shaper": {
                "executable": "shape_sensor",
                "invocation": "shape_sensor N TAU_NS INPUT_BIN OUTPUT_BIN",
                "type": "unipolar",
                "order": 1,
                "tau_ns": tau_ns,
                "peaking_time_ns": tau_ns,
                "transfer_function": "h(t)=(t/tau)*exp(1-t/tau)*Theta(t), peak gain 1 at t=tau",
                "normalization": "peak-normalized transfer function (peak gain 1 normalized "
                                 "unit/fC); no per-event normalization; amplitude scales "
                                 "linearly with input charge",
                "polarity_mapping": "negative induced current (electron or positive ion in "
                                    "project sign convention) is inverted by shape_sensor to "
                                    "a positive shaped pulse; arbitrary input signs are preserved",
                "dt_handling": "shape_sensor performs Garfield Sensor convolution on fC/ns "
                               "current bins including the 0.25 ns bin width; readout passes "
                               "currents in fC/ns without pre-multiplying by dt",
            },
            "tau_ns": tau_ns,
            "cfd_fraction": CFD_FRACTION,
            "cfd_method": "first upward crossing before global peak, linear interpolation",
            "rise_time": "10-90% rising-edge crossing duration of shaped waveform",
            "sampling": {"period_ns": SAMPLE_PERIOD_NS, "points": SAMPLE_POINTS,
                         "start_ns": TRIGGER_NS + TRIGGER_DELAY_NS,
                         "phase_ns": SAMPLE_PHASE_NS},
            "time_grid": {"start_ns": T0_NS, "stop_ns": STOP_NS,
                          "step_ns": dt, "bins": len(time)},
            "elementary_charge_fC": ELECTRON_FC,
            "units": {
                "time": "ns",
                "current": "fC/ns",
                "induced_charge": "fC",
                "waveform": "normalized amplitude units (peak gain 1 normalized unit/fC)",
                "counts": "collected electrons",
            },
            "normalization": "Garfield Shaper unipolar order-1 transfer function is peak "
                             "normalized to 1 at t=tau (normalized unit/fC); waveform is not "
                             "normalized per event. Electron and positive-ion waveforms are "
                             "shaped separately and added linearly; superposition is verified.",
            "current_definition": "I_total = I_e + I_ion; current input is the induced electron "
                                  "current, ion is the required induced positive-ion current; "
                                  "all currents in fC/ns",
            "charge_fC_definition": "signed integral of total (electron + positive-ion) induced "
                                    "current over the stored time window: sum(I_total)*dt",
            "collection_proxy_fC_definition": "collected electron count * elementary charge magnitude",
            "window_truncation": "Finite window only: bin centers -50..800 ns at 0.25 ns step "
                                 "(3401 bins); shape_sensor uses time-window start center "
                                 "-50.125 ns with the same bins. Input induced currents and "
                                 "shaped responses outside this window are absent. Positive-ion "
                                 "drift/long tails and shaped tails beyond 800 ns (or before "
                                 "-50 ns) are truncated; charge_fC integrates only the stored "
                                 "window and no renormalization or tail correction is applied.",
            "heed_ion_position_approximation": "HEED ion position approximation: positive-ion "
                                               "birth locations/times come from the supplied "
                                               "HEED/avalanche ionization records (one ion "
                                               "per row in the birth table); the readout uses "
                                               "the resulting ion current as-is and adds no "
                                               "separate ion-birth trajectory model or spatial "
                                               "smearing.",
            "argon_mobility_proxy": {
                "description": "Ar+ in Ar field-dependent mobility proxy from Garfield++ "
                               "IonMobility_Ar+_Ar.txt, applied in the Ar/CO2/CF4 45/15/40 "
                               "mixture; not a calibrated ternary-gas ion mobility.",
                "drift_step_um": 0.5,
                "ion_diffusion": "none",
            },
            "ion_transport": {
                "source": "external ion_sensor binary [N,3,3401] little-endian float64, "
                          "channels A,B,AB, fC/ns, absolute times, 0.5 um drift step, "
                          "Ar+ in Ar mobility proxy, no ion diffusion",
                "positions": "HEED/avalanche ionization birth sites approximation",
            },
            "superposition": superposition,
            "no_hardware_threshold": True,
            "detection_efficiency_claimed": False,
        },
        "events": n,
        "channels": channels,
        "notes": "Zero-collection events remain in all efficiency and timing-fraction "
                 "denominators; zero-event inputs report null ratios with denominator 0. "
                 "Amplitude and timing statistics are conditional on collected>0 as stated "
                 "per entry. Positive-ion current is shaped together with electron current "
                 "in waveform; waveform_e and waveform_ion are saved for decomposition. "
                 "No hardware threshold, noise, ADC or saturation is modeled; no detection "
                 "efficiency is claimed.",
    }
    with (out / "summary.json").open("w", encoding="utf-8") as f:
        json.dump(summary, f, allow_nan=False, indent=2)
    return summary
