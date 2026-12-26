"""Fast HEED primary response: drift sampling plus library draws; transport for L<0."""

import csv
import math
from pathlib import Path

import numpy as np

from bank import add_shifted
from transport import run_transport

BINS = 3401
Z_PLANE_CM = 0.1173
V_DRIFT_CM_NS = 0.0102157901
SIGMA_FACTOR = 0.0077971627
SIDES = {"A": (0, 1.0), "B": (1, -1.0)}
NAN = math.nan
SAMPLE_COLUMNS = (
    "event", "side", "cluster", "electron", "x_cm", "y_cm", "z_cm", "t_ns",
    "in_drift", "L_cm", "route", "mean_ns", "std_ns", "drift_ns",
    "negative_drift", "shift_ns", "response_id", "response_side",
    "response_seed", "n_collected", "lib_first_ns", "arrival_ns",
)
EVENT_COLUMNS = (
    "event", "entry_t_A_ns", "entry_t_B_ns", "skip_in_drift0",
    "fast_electrons", "downstream_electrons", "collected_A", "collected_B",
    "collected_AB", "first_A_ns", "first_B_ns", "first_AB_ns",
)


def _entry_times(primary, n):
    path = primary / "csv" / "primary_events.csv"
    times = {}
    if not path.is_file():
        return times
    with path.open(newline="", encoding="utf-8") as f:
        for row in csv.DictReader(f):
            try:
                event, side = int(row["event"]), row["side"]
            except (KeyError, ValueError):
                continue
            if 0 <= event < n and side in ("A", "B"):
                times[event, side] = float(row["entry_t_ns"])
    return times


def _earliest(old, value):
    return value if not math.isfinite(old) or value < old else old


def run_fast(primary, bank, n, seed, out, muon_response, env, cwd, base, solution,
             micro_seed, jobs=1):
    primary, out = Path(primary), Path(out)
    n = int(n)
    out.mkdir(parents=True, exist_ok=True)
    rng = np.random.default_rng(seed)
    current = np.zeros((n, 3, BINS), dtype=np.float64)
    counts = np.zeros((n, 3), dtype=np.int64)
    first_side = np.full((n, 2), np.nan, dtype=np.float64)
    routes = np.zeros((n, 3), dtype=np.int64)
    entry_t = _entry_times(primary, n)
    subprimary = out / "downstream_input"
    down_stream = None
    down_writer = None

    try:
        with (out / "fast_samples.csv").open("w", newline="", encoding="utf-8") as samples, \
             (primary / "csv" / "primary_electrons.csv").open(newline="", encoding="utf-8") as source:
            sw = csv.writer(samples, lineterminator="\n")
            sw.writerow(SAMPLE_COLUMNS)
            reader = csv.reader(source)
            header = next(reader)
            col = {name: i for i, name in enumerate(header)}
            required = ("event", "side", "cluster", "electron", "x_cm", "y_cm",
                        "z_cm", "t_ns", "in_drift")
            if any(name not in col for name in required):
                raise ValueError("primary_electrons.csv is missing required columns")
            for raw in reader:
                event = int(raw[col["event"]])
                if not 0 <= event < n:
                    continue
                side = raw[col["side"]]
                if side not in SIDES:
                    raise ValueError(f"Invalid side {side!r}")
                side_index, sign = SIDES[side]
                x, y = float(raw[col["x_cm"]]), float(raw[col["y_cm"]])
                z, t = float(raw[col["z_cm"]]), float(raw[col["t_ns"]])
                in_drift = int(raw[col["in_drift"]])
                L = sign * z - Z_PLANE_CM
                prefix = [event, side, int(raw[col["cluster"]]), int(raw[col["electron"]]),
                          x, y, z, t, in_drift, L]
                if in_drift == 0:
                    routes[event, 0] += 1
                    sw.writerow(prefix + ["in_drift0", NAN, NAN, NAN, "", NAN,
                                          "", "", "", "", NAN, NAN])
                    continue
                if L >= 0.0:
                    mean = L / V_DRIFT_CM_NS
                    std = SIGMA_FACTOR * math.sqrt(L) / V_DRIFT_CM_NS if L > 0.0 else 0.0
                    drift = float(rng.normal(mean, std)) if std > 0.0 else mean
                    row, waveform = bank.draw(side, rng)
                    shift = t + drift
                    add_shifted(current[event], waveform, shift)
                    collected = int(row["n_collected"])
                    lib_first = float(row["t_first_ns"])
                    arrival = (shift + lib_first
                               if collected > 0 and math.isfinite(lib_first) else NAN)
                    if collected > 0:
                        counts[event, side_index] += collected
                    if math.isfinite(arrival):
                        first_side[event, side_index] = _earliest(
                            first_side[event, side_index], arrival)
                    routes[event, 1] += 1
                    sw.writerow(prefix + [
                        "fast", mean, std, drift, int(drift < 0.0), shift,
                        row.get("response_id", ""), row.get("side", side),
                        row.get("seed", ""), collected, lib_first, arrival])
                    continue
                if down_writer is None:
                    (subprimary / "csv").mkdir(parents=True, exist_ok=True)
                    down_stream = (subprimary / "csv" / "primary_electrons.csv").open(
                        "w", newline="", encoding="utf-8")
                    down_writer = csv.writer(down_stream, lineterminator="\n")
                    down_writer.writerow(header)
                down_writer.writerow(raw)
                routes[event, 2] += 1
                sw.writerow(prefix + ["downstream", NAN, NAN, NAN, "", NAN,
                                      "", "", "", "", NAN, NAN])
    finally:
        if down_stream is not None:
            down_stream.close()

    if down_writer is not None:
        # Only occupied downstream events need a microscopic call. Empty ones
        # retain zero current, zero counts and undefined arrival times.
        from concurrent.futures import ThreadPoolExecutor
        occupied = np.flatnonzero(routes[:, 2])
        groups = np.array_split(occupied, min(int(jobs), len(occupied)))

        def process(group):
            start = int(group[0])
            end = int(group[-1]) + 1
            folder = out / "downstream" / f"events_{start}_{end - 1}"
            data = run_transport(subprimary, start, end - start, folder,
                                 muon_response, env, cwd, base, solution, micro_seed)
            return start, end, data

        dcur = np.zeros_like(current)
        dcnt = np.zeros_like(counts)
        dfirst = np.full_like(counts, np.nan, dtype=float)
        with ThreadPoolExecutor(max_workers=len(groups)) as pool:
            for start, end, data in pool.map(process, groups):
                dcur[start:end], dcnt[start:end], dfirst[start:end] = data
        dcur = np.asarray(dcur, dtype=np.float64)
        dcnt = np.asarray(dcnt, dtype=np.int64)
        dfirst = np.asarray(dfirst, dtype=np.float64)
        if dcur.shape != current.shape or dcnt.shape != counts.shape or dfirst.shape != (n, 3):
            raise ValueError("run_transport returned unexpected array shapes")
        current += dcur
        counts[:, :2] += dcnt[:, :2]
        first_side[:, 0] = np.fmin(first_side[:, 0], dfirst[:, 0])
        first_side[:, 1] = np.fmin(first_side[:, 1], dfirst[:, 1])

    first = np.empty((n, 3), dtype=np.float64)
    first[:, :2] = first_side
    first[:, 2] = np.fmin(first_side[:, 0], first_side[:, 1])
    counts[:, 2] = counts[:, 0] + counts[:, 1]
    with (out / "fast_events.csv").open("w", newline="", encoding="utf-8") as events:
        ew = csv.writer(events, lineterminator="\n")
        ew.writerow(EVENT_COLUMNS)
        for i in range(n):
            ew.writerow([i, entry_t.get((i, "A"), NAN), entry_t.get((i, "B"), NAN),
                         *routes[i].tolist(), int(counts[i, 0]), int(counts[i, 1]),
                         int(counts[i, 2]), first[i, 0], first[i, 1], first[i, 2]])
    return current, counts, first
