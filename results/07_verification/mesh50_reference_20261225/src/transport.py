"""Driver and parser for microscopic muon response electron signals.

The new muon_response keeps the original electron induced-current CSV and
writes avalanche ion births to csv/avalanche_ions.csv. This module only
parses the electron component; positive-ion currents are computed by the
independent ions module from the ion birth records.
"""
import csv
import json
import math
import os
import subprocess
from pathlib import Path

import numpy as np

T0_NS, DT_NS, BINS = -50.0, 0.25, 3401
STOP_NS = 800.0
CHANNELS = ("A", "B", "AB")
CHANNEL = {name: index for index, name in enumerate(CHANNELS)}
SIGNAL_COLUMNS = ("event", "electrode", "bin", "t_ns",
                  "n_collected_bin", "I_e_fC_per_ns")
ION_BIRTH_COLUMNS = ("event", "x_cm", "y_cm", "z_cm", "t_ns")


def _natural(value, name, low=0):
    if isinstance(value, (bool, np.bool_)) or not isinstance(value, (int, np.integer)):
        raise ValueError(f"{name} must be an integer")
    value = int(value)
    if value < low:
        raise ValueError(f"{name} must be >= {low}")
    return value


def _load_json(path):
    try:
        data = json.loads(path.read_text(encoding="utf-8"))
    except (OSError, UnicodeDecodeError, json.JSONDecodeError) as error:
        raise ValueError(f"Cannot read JSON settings {path}: {error}") from None
    if not isinstance(data, dict):
        raise ValueError(f"Settings must be a JSON object: {path}")
    return data


def _check_signal_settings(path):
    data = _load_json(path)
    # Positive-ion transport is performed independently from avalanche ion
    # births; signal settings may enable, disable or omit ions_enabled.
    for key, target in (("start_center_ns", T0_NS), ("stop_center_ns", STOP_NS),
                        ("dt_ns", DT_NS)):
        value = data.get(key)
        if isinstance(value, bool) or not isinstance(value, (int, float)) or \
                not math.isclose(float(value), target, rel_tol=0.0, abs_tol=1e-12):
            raise ValueError(f"{path}: unexpected {key}={value!r}")
    bins = data.get("bins")
    if isinstance(bins, bool) or bins != BINS:
        raise ValueError(f"{path}: unexpected bins={bins!r}")
    engine = data.get("electron_engine")
    if engine is not None and engine not in ("native", "binned"):
        raise ValueError(f"{path}: unexpected electron_engine={engine!r}")


def _check_response_settings(path, start, n):
    data = _load_json(path)
    if data.get("start_event") != start or data.get("events") != n:
        raise ValueError(f"{path}: event range differs from start={start}, n={n}")


def _signal_indices(header, path):
    if header is None:
        raise ValueError(f"{path}: missing header")
    names = [name.strip() for name in header]
    index = {}
    for column in SIGNAL_COLUMNS:
        hits = [i for i, name in enumerate(names) if name == column]
        if len(hits) != 1:
            raise ValueError(f"{path}: expected exactly one {column!r} column")
        index[column] = hits[0]
    return index


def read_transport(out, start, n):
    """Read electron current, counts and first arrival from a microscopic block."""
    start = _natural(start, "start")
    n = _natural(n, "n", 1)
    out = Path(out)
    if not out.is_dir():
        raise FileNotFoundError(f"Microscopic output directory not found: {out}")
    if (out / "signal_settings.json").is_file():
        _check_signal_settings(out / "signal_settings.json")
    if (out / "response_settings.json").is_file():
        _check_response_settings(out / "response_settings.json", start, n)
    raw_path = out / "csv" / "raw_signal.csv"
    if not raw_path.is_file():
        raise FileNotFoundError(f"Missing signal table: {raw_path}")
    current = np.zeros((n, 3, BINS), dtype=np.float64)
    counts = np.zeros((n, 3), dtype=np.int64)
    seen = np.zeros((n, 3, BINS), dtype=bool)
    with raw_path.open("r", newline="", encoding="utf-8-sig") as handle:
        rows = csv.reader(handle)
        header = next(rows, None)
        index = _signal_indices(header, raw_path)
        width = len(header)
        for line, row in enumerate(rows, 2):
            if not row:
                continue
            if len(row) != width:
                raise ValueError(f"{raw_path}:{line}: expected {width} fields, got {len(row)}")
            try:
                event = int(row[index["event"]])
                bin_index = int(row[index["bin"]])
                t_ns = float(row[index["t_ns"]])
                collected = int(row[index["n_collected_bin"]])
                electron = float(row[index["I_e_fC_per_ns"]])
            except ValueError as error:
                raise ValueError(f"{raw_path}:{line}: invalid numeric field: {error}") from None
            electrode = row[index["electrode"]].strip()
            if electrode not in CHANNEL:
                raise ValueError(f"{raw_path}:{line}: unknown electrode {electrode!r}")
            i, j = event - start, CHANNEL[electrode]
            if not 0 <= i < n or not 0 <= bin_index < BINS or collected < 0:
                raise ValueError(f"{raw_path}:{line}: event, bin or count out of range")
            if not math.isfinite(t_ns) or not math.isclose(
                    t_ns, T0_NS + bin_index * DT_NS, rel_tol=0.0, abs_tol=1e-9):
                raise ValueError(f"{raw_path}:{line}: misaligned sample time {t_ns!r}")
            if not math.isfinite(electron):
                raise ValueError(f"{raw_path}:{line}: non-finite current")
            if seen[i, j, bin_index]:
                raise ValueError(f"{raw_path}:{line}: duplicate event/electrode/bin row")
            seen[i, j, bin_index] = True
            current[i, j, bin_index] = electron
            counts[i, j] += collected
    if not seen.all() or np.any(counts[:, 2] != counts[:, 0] + counts[:, 1]):
        raise ValueError("Incomplete microscopic signals or inconsistent AB counts")
    # The first collected endpoint of a particle is the earliest first
    # endpoint among its seeds. No need to persist millions of descendants.
    first = np.full((n, 3), np.nan)
    expected = np.zeros((n, 2), dtype=np.int64)
    with (out / "csv" / "electron_transport.csv").open(newline="",
                                                       encoding="utf-8-sig") as handle:
        for row in csv.DictReader(handle):
            i, j = int(row["event"]) - start, CHANNEL[row["side"]]
            if not 0 <= i < n or j > 1:
                raise ValueError("Unexpected seed event or side")
            k = int(row["n_collected"])
            if not k:
                continue
            t = float(row["first_anode_ns"])
            if not math.isfinite(t):
                raise ValueError("Missing first arrival")
            expected[i, j] += k
            first[i, j] = np.fmin(first[i, j], t)
    if not np.array_equal(counts[:, :2], expected):
        raise ValueError("Different endpoint counts from binned and microscopic results")
    first[:, 2] = np.fmin(first[:, 0], first[:, 1])
    return current, counts, first


def run_transport(primary, start, n, out, muon_response, env, cwd, base, solution, micro_seed):
    """Run muon_response and return parsed electron-only results."""
    start = _natural(start, "start")
    n = _natural(n, "n", 1)
    micro_seed = _natural(micro_seed, "micro_seed", 1)
    if micro_seed > 0xFFFFFFFF:
        raise ValueError("micro_seed must fit an unsigned 32-bit integer")
    primary = Path(primary)
    if primary.is_file():
        if primary.name != "primary_electrons.csv" or primary.parent.name != "csv":
            raise ValueError("primary must be a HEED directory or its csv/primary_electrons.csv")
        primary_dir = primary.parent.parent
    else:
        primary_dir = primary
    if not (primary_dir / "csv" / "primary_electrons.csv").is_file():
        raise FileNotFoundError(
            f"Missing HEED primary table: {primary_dir / 'csv' / 'primary_electrons.csv'}")
    primary_dir = primary_dir.resolve()
    out = Path(out).resolve()
    if out.exists() and not out.is_dir():
        raise ValueError(f"Output path is not a directory: {out}")
    (out / "csv").mkdir(parents=True, exist_ok=True)
    muon_response = Path(muon_response)
    if not muon_response.is_file():
        raise FileNotFoundError(f"muon_response executable not found: {muon_response}")
    muon_response = muon_response.resolve()
    base = Path(base).resolve()
    solution = Path(solution).resolve()
    source_env = os.environ if env is None else env
    run_env = {str(key): str(value) for key, value in source_env.items()
               if value is not None}
    run_env.pop("B2B_SIGNAL_ION_MOBILITY", None)
    if not run_env.get("B2B_SIGNAL_WEIGHTING"):
        raise ValueError("env must define B2B_SIGNAL_WEIGHTING")
    for name, expected in (("B2B_SIGNAL_DT_NS", DT_NS),
                           ("B2B_SIGNAL_START_NS", T0_NS),
                           ("B2B_SIGNAL_STOP_NS", STOP_NS)):
        text = run_env.setdefault(name, repr(expected))
        try:
            value = float(text)
        except ValueError:
            raise ValueError(f"Invalid {name}: {text!r}") from None
        if not math.isclose(value, expected, rel_tol=0.0, abs_tol=1e-12):
            raise ValueError(f"{name} must equal {expected}, got {text!r}")
    run_env["B2B_MUON_ARRIVALS"] = "0"
    run_env["B2B_SIGNAL_ENGINE"] = "binned"
    command = [os.fspath(muon_response), os.fspath(base), os.fspath(solution),
               os.fspath(primary_dir), os.fspath(out), str(start), str(n), "AB",
               str(micro_seed)]
    try:
        completed = subprocess.run(
            command, cwd=None if cwd is None else os.fspath(cwd), env=run_env,
            capture_output=True, text=True, encoding="utf-8", errors="replace")
    except OSError as error:
        raise RuntimeError(f"Cannot launch muon_response: {error}") from error
    if completed.returncode != 0:
        detail = (completed.stderr or completed.stdout).strip()[-2000:]
        raise RuntimeError(f"muon_response exited with {completed.returncode}: {detail}")
    return read_transport(out, start, n)
