"""On-demand sampled access to the mesh50 Reference electron response library."""

import csv
import json
import math
from pathlib import Path

import numpy as np

BINS = 3401
DT_NS = 0.25
T0_NS = -50.0
SHAPE = (3, BINS)
CHANNELS = ("A", "B", "AB")


def _cell(text):
    try:
        return int(text)
    except ValueError:
        try:
            return float(text)
        except ValueError:
            return text


def add_shifted(dst, I, shift_ns):
    """Accumulate I into dst with a fractional-bin shift using linear weights."""
    I = np.asarray(I, dtype=np.float64)
    if dst.shape != SHAPE or I.shape != SHAPE:
        raise ValueError(f"Both waveforms must have shape {SHAPE}")
    s = float(shift_ns) / DT_NS
    if not math.isfinite(s):
        raise ValueError("shift_ns must be finite")
    q = math.floor(s)
    f = s - q
    w0, w1 = 1.0 - f, f
    i0 = np.arange(BINS, dtype=np.int64) + q
    v0 = (i0 >= 0) & (i0 < BINS)
    if w0 != 0.0 and np.any(I[:, ~v0] != 0.0):
        raise ValueError("Shifted nonzero charge falls outside the stored time grid")
    i1 = i0 + 1
    v1 = (i1 >= 0) & (i1 < BINS)
    if w1 != 0.0 and np.any(I[:, ~v1] != 0.0):
        raise ValueError("Shifted nonzero charge falls outside the stored time grid")
    if w0 != 0.0:
        dst[:, i0[v0]] += I[:, v0] * w0
    if w1 != 0.0:
        dst[:, i1[v1]] += I[:, v1] * w1


class Bank:
    """Fixed-plane A/B response bank with compressed per-batch waveform cache."""

    def __init__(self, root):
        self.root = Path(root)
        plan = json.loads((self.root / "plan.json").read_text())
        self.batch_size = int(plan["batch_size"])
        self.counts = {side: int(plan["per_side"]) for side in "AB"}
        self._cache = {}

    @staticmethod
    def _side(side):
        if side not in ("A", "B"):
            raise ValueError("side must be 'A' or 'B'")
        return side

    def draw(self, side, rng):
        """Uniformly draw one response with replacement over all entries."""
        side = self._side(side)
        rid = int(rng.integers(0, self.counts[side]))
        return self.get(side, rid)

    def get(self, side, rid):
        """Return (event_dict, I) for response_id rid on the requested side."""
        side = self._side(side)
        rid = int(rid)
        if not 0 <= rid < self.counts[side]:
            raise IndexError(f"response_id {rid} outside side {side}")
        index = rid // self.batch_size
        batch = self._batch(side, index)
        j = batch["rows"].get(rid)
        if j is None:
            raise KeyError(f"response_id {rid} missing from {side}/batch_{index:06d}")
        out = np.zeros(SHAPE, dtype=np.float64)
        a, b = int(batch["lo"][j]), int(batch["hi"][j])
        if b > a:
            start = int(batch["off"][j])
            out[:, a:b] = batch["buf"][:, start:start + b - a]
        return dict(batch["events"][j]), out

    def _batch(self, side, index):
        key = (side, index)
        cached = self._cache.get(key)
        if cached is not None:
            return cached
        folder = self.root / side / f"batch_{index:06d}"
        with (folder / "events.csv").open(newline="") as f:
            raw = list(csv.DictReader(f))
        npz = np.load(folder / "currents.npz", allow_pickle=False)
        try:
            ids = np.asarray(npz["response_id"], dtype=np.int64)
            waveforms = np.asarray(npz["I_e_fC_per_ns"], dtype=np.float64)
            channels = tuple(str(c) for c in npz["channels"])
        finally:
            npz.close()
        if channels != CHANNELS or waveforms.shape != (len(ids),) + SHAPE:
            raise ValueError(f"Unexpected signal payload in {folder}")
        source = {int(rid): j for j, rid in enumerate(ids.tolist())}
        n = len(raw)
        rows, events = {}, [None] * n
        lo = np.zeros(n, dtype=np.int64)
        hi = np.zeros(n, dtype=np.int64)
        off = np.zeros(n + 1, dtype=np.int64)
        chunks = []
        for j, row in enumerate(raw):
            rid = int(row["response_id"])
            if rid in rows or rid not in source:
                raise ValueError(f"Bad response_id {rid} in {folder}/events.csv")
            rows[rid] = j
            events[j] = {k: _cell(v) for k, v in row.items()}
            wave = waveforms[source[rid]]
            nz = np.flatnonzero(np.any(wave != 0.0, axis=0))
            if nz.size:
                lo[j], hi[j] = nz[0], nz[-1] + 1
                chunks.append(wave[:, lo[j]:hi[j]])
            off[j + 1] = off[j] + (hi[j] - lo[j])
        if chunks:
            buf = np.concatenate(chunks, axis=1)
        else:
            buf = np.empty((3, 0), dtype=np.float64)
        batch = dict(rows=rows, events=events, lo=lo, hi=hi, off=off, buf=buf)
        self._cache[key] = batch
        return batch
