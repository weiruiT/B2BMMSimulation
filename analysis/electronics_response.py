"""Collection-only charge, causal shaping and ideal timing (ns, fC, fC/ns)."""

from dataclasses import dataclass
import math

import numpy as np


COLLECTION_MODEL = "COLLECTION_ONLY_PROXY"
CRRC_MODEL = "APV25_NOMINAL_CR_RC"
ELECTRON_FC = 1.602176634e-4
NAN = math.nan


@dataclass(frozen=True)
class TimeGrid:
    start_ns: float = -50.0
    stop_ns: float = 800.0
    step_ns: float = 0.25

    def __post_init__(self):
        if not all(map(math.isfinite, (self.start_ns, self.stop_ns, self.step_ns))):
            raise ValueError("Time grid must be finite")
        if self.step_ns <= 0 or self.stop_ns <= self.start_ns:
            raise ValueError("Time grid must be increasing with a positive step")
        intervals = (self.stop_ns - self.start_ns) / self.step_ns
        if intervals < 2 or not math.isclose(intervals, round(intervals), abs_tol=1e-8, rel_tol=0):
            raise ValueError("Time window must contain a whole number of steps (at least two)")

    @property
    def time_ns(self):
        n = round((self.stop_ns - self.start_ns) / self.step_ns) + 1
        return self.start_ns + self.step_ns * np.arange(n)

    def counts(self, arrivals_ns):
        """Assign arrivals to grid centres (half-open bins, ties go right)."""
        arrivals_ns = np.asarray(arrivals_ns, dtype=float)
        index = (arrivals_ns - self.start_ns) / self.step_ns + 0.5
        n = len(self.time_ns)
        if index.ndim != 1 or not np.all(np.isfinite(index) & (index >= 0) & (index < n)):
            raise ValueError("Arrival outside collection grid or nonfinite")
        return np.bincount(np.floor(index).astype(np.intp), minlength=n)


def proxy_charge(counts):
    """Signed electron charge per bin in fC; divide by bin width for fC/ns."""
    return -ELECTRON_FC * np.asarray(counts)


@dataclass(frozen=True)
class CRRC:
    tau_ns: float

    def __post_init__(self):
        if not math.isfinite(self.tau_ns) or self.tau_ns <= 0:
            raise ValueError("CR-RC peaking time must be finite and positive")

    def __call__(self, delay_ns):
        x = np.maximum(np.asarray(delay_ns, dtype=float) / self.tau_ns, 0.0)
        return x * np.exp(1.0 - x)


class TabulatedResponse:
    """Causal, peak-normalized response interpolated from a finite delay table."""

    def __init__(self, delay_ns, response):
        self.delay_ns = np.array(delay_ns, dtype=float, copy=True)
        response = np.asarray(response, dtype=float)
        if (self.delay_ns.ndim != 1 or len(self.delay_ns) < 3
                or response.shape != self.delay_ns.shape
                or not np.all(np.isfinite(self.delay_ns))
                or not np.all(np.isfinite(response))
                or self.delay_ns[0] != 0 or np.any(np.diff(self.delay_ns) <= 0)
                or response[0] != 0 or response[-1] != 0 or response.max() <= 0):
            raise ValueError("Response table needs increasing delays from zero and a positive peak between zero endpoints")
        self.response = response / response.max()

    def __call__(self, delay_ns):
        return np.interp(delay_ns, self.delay_ns, self.response, left=0.0, right=0.0)


def shape_charge(charge_fC, kernel, polarity=1):
    """Discrete charge convolution. Peak gain is 1 normalized unit/fC.

    Polarity is the sign of the main output pulse for negative input charge.
    The kernel is evaluated at causal grid lags and charge already includes dt.
    """
    if polarity not in (-1, 1):
        raise ValueError("Pulse polarity must be +1 or -1")
    if len(charge_fC) != len(kernel):
        raise ValueError("Charge and response must share the time grid")
    result = np.zeros(len(charge_fC))
    occupied = np.flatnonzero(charge_fC)
    if occupied.size:
        first, last = occupied[0], occupied[-1]
        result[first:] = -polarity * np.convolve(
            charge_fC[first:last + 1], kernel[:len(result) - first]
        )[:len(result) - first]
    return result


def joint_waveform(charge_a, charge_b, wave_a, wave_b):
    """Sum two contributions of a single AB-powered event before timing."""
    return charge_a + charge_b, wave_a + wave_b


@dataclass(frozen=True)
class Sampling:
    period_ns: float = 25.0
    points: int = 16
    trigger_delay_ns: float = -50.0
    trigger_ns: float = 0.0

    def __post_init__(self):
        if (not all(map(math.isfinite, (self.period_ns, self.trigger_delay_ns, self.trigger_ns)))
                or self.period_ns <= 0 or self.points < 1):
            raise ValueError("Invalid sampling configuration")

    def times(self, phase_ns):
        if not 0 <= phase_ns < self.period_ns:
            raise ValueError("Sample phase must be in [0, period)")
        return self.trigger_ns + self.trigger_delay_ns + phase_ns + self.period_ns * np.arange(self.points)


def phase_schedule(mode, period_ns, fixed_ns, scan_points, seed, event):
    if mode == "fixed":
        return [fixed_ns]
    if mode == "scan" and scan_points > 0:
        return np.linspace(0.0, period_ns, scan_points, endpoint=False)
    if mode == "random":
        return [np.random.default_rng([seed, event]).uniform(0.0, period_ns)]
    raise ValueError("Invalid phase mode or scan size")


@dataclass(frozen=True)
class CFDResult:
    status: str
    time_ns: float = NAN
    peak_ns: float = NAN
    peak_norm: float = 0.0


def cfd(time_ns, waveform, fraction=0.2, polarity=1):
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


@dataclass(frozen=True)
class FitResult:
    status: str
    t0_ns: float = NAN
    amplitude_norm: float = NAN
    pedestal_norm: float = NAN
    residual_rms_over_span: float = NAN


class TemplateFit:
    """Fit P + A h(t-t0), with oriented A > 0 and an unknown constant P.

    Profile the linear parameters on a coarse time grid, then refine the best
    bracket. Two distinct live samples beyond the onset plus independent
    waveform-shape information are required for an identifiable shift.
    """

    def __init__(self, sample_ns, response, start_ns, step_ns=1.0):
        self.times = np.asarray(sample_ns, dtype=float)
        self.response = response
        self.ready = False
        if len(self.times) < 4 or start_ns >= self.times[-2]:
            return
        stop = np.nextafter(self.times[-2], -math.inf)
        self.candidates = np.linspace(start_ns, stop, max(3, math.ceil((stop - start_ns) / step_ns) + 1))
        templates = response(self.times - self.candidates[:, None])
        centered = templates - templates.mean(axis=1, keepdims=True)
        norm = np.linalg.norm(centered, axis=1)
        self.usable = norm > 1e-14
        self.directions = centered / np.where(self.usable, norm, 1.0)[:, None]
        self.ready = True

    def fit(self, waveform, polarity=1):
        y = polarity * np.asarray(waveform)
        span = np.ptp(y)
        if not span:
            return FitResult("no_signal" if not np.any(y) else "flat_samples")
        if not self.ready:
            return FitResult("insufficient_samples")
        yc = (y - y.mean()) / span
        scores = np.where(self.usable, np.einsum("ij,j->i", self.directions, yc), -np.inf)
        best = int(np.argmax(scores))
        if scores[best] <= 0:
            return FitResult("no_positive_fit")
        if best in (0, len(scores) - 1):
            return FitResult("search_boundary")
        # Refine t0 using the loss after eliminating amplitude and pedestal.
        # Direct residual evaluation avoids subtracting nearly equal norms.
        def profile(t0):
            h = self.response(self.times - t0)
            hc = h - h.mean()
            norm2 = hc @ hc
            a = max(0.0, float(yc @ hc / norm2)) if norm2 > 1e-28 else 0.0
            residual = yc - a * hc
            return float(residual @ residual), a, float(h.mean())

        lo, hi = self.candidates[best - 1], self.candidates[best + 1]
        ratio = (math.sqrt(5.0) - 1.0) / 2.0
        x, z = hi - ratio * (hi - lo), lo + ratio * (hi - lo)
        fx, fz = profile(x)[0], profile(z)[0]
        while hi - lo > 1e-6:
            if fx < fz:
                hi, z, fz = z, x, fx
                x = hi - ratio * (hi - lo)
                fx = profile(x)[0]
            else:
                lo, x, fx = x, z, fz
                z = lo + ratio * (hi - lo)
                fz = profile(z)[0]
        t0 = float((lo + hi) / 2)
        sse, amplitude, mean = profile(t0)
        h = self.response(self.times - t0)
        if amplitude <= 0 or np.count_nonzero(h) < 2:
            return FitResult("unidentifiable")
        # Local sensitivity after profiling A and P. A flat direction can
        # occur for too few live samples or a degenerate tabulated response.
        dh = self.response(self.times - t0 - 1e-4) - self.response(self.times - t0 + 1e-4)
        dh -= dh.mean()
        hc = h - h.mean()
        orthogonal = dh - hc * (dh @ hc / (hc @ hc))
        if np.linalg.norm(orthogonal) <= 1e-8 * np.linalg.norm(dh):
            return FitResult("unidentifiable")
        return FitResult("ok", t0, amplitude * span, polarity * float(y.mean() - amplitude * span * mean),
                         math.sqrt(sse / len(y)))
