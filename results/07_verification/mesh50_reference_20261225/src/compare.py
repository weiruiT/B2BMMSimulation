#!/usr/bin/env python3
"""Pair fast/full Mesh50 readout metrics and estimate paired fast-full differences."""
import argparse, csv, json, math
from pathlib import Path
import numpy as np

CHANNELS = ("AB", "A", "B")
COLUMNS = ("event", "channel", "collected", "first_ns", "peak", "cfd20_ns", "rise_ns", "charge_fC")
METRICS = ("efficiency", "peak_mean_all_events", "first_ns_mean", "cfd20_ns_mean",
           "rise_ns_mean", "timing_resolution_cfd20_ns")
MIN_BOOT_N = 4

def _num(text):
    s = str(text).strip()
    return math.nan if s.lower() in ("", "nan", "null", "none", "na") else float(s)

def _event(text):
    s = str(text).strip()
    try: return int(s)
    except ValueError: return s

def _finite(x):
    if x is None: return None
    v = float(x)
    return v if math.isfinite(v) else None

def read_metrics(path):
    path = Path(path)
    if not path.is_file(): raise FileNotFoundError(path)
    with path.open(newline="", encoding="utf-8") as stream:
        reader = csv.DictReader(stream)
        if not reader.fieldnames: return {}
        missing = [c for c in COLUMNS if c not in reader.fieldnames]
        if missing: raise ValueError(f"{path}: missing columns {missing}")
        out = {}
        for row in reader:
            key = (_event(row["event"]), str(row["channel"]).strip())
            if key[1] not in CHANNELS: raise ValueError(f"{path}: unknown channel {key[1]!r}")
            if key in out: raise ValueError(f"{path}: duplicate event/channel {key}")
            raw = str(row["collected"]).strip().lower()
            raw = {"true": "1", "yes": "1", "1.0": "1", "false": "0", "no": "0", "0.0": "0"}.get(raw, raw)
            quantity = float(raw)
            if not quantity.is_integer() or quantity < 0:
                raise ValueError(f"{path}: invalid collected count for {key}")
            out[key] = {"collected": quantity > 0, "first_ns": _num(row["first_ns"]), "peak": _num(row["peak"]),
                        "cfd20_ns": _num(row["cfd20_ns"]), "rise_ns": _num(row["rise_ns"])}
    return out

def _stat(values, kind="mean"):
    a = np.asarray(values, dtype=float); n = int(a.size)
    if kind == "efficiency":
        num = int(a.sum()) if n else 0; val = num / n if n else None
        return {"n": n, "numerator": num, "denominator": n, "value": val, "mean": val, "std": None}
    if not n: return {"n": 0, "value": None, "mean": None, "std": None}
    mean = _finite(float(a.mean())); std = _finite(float(a.std(ddof=1))) if n > 1 else None
    return {"n": n, "value": std if kind == "std" else mean, "mean": mean, "std": std}

def _warn(warnings, code, channel, metric, n, min_n, detail, blocking=True):
    warnings.append({"code": code, "channel": channel, "metric": metric, "n": int(n),
                     "min_required_n": None if min_n is None else int(min_n),
                     "detail": detail, "blocking": bool(blocking)})

def _boot(fast, full, kind, reps, seed):
    n = len(fast)
    if n < MIN_BOOT_N or reps < 1: return None
    f, g = np.asarray(fast, float), np.asarray(full, float)
    rng = np.random.default_rng(seed); ds, rs = [], []
    for start in range(0, reps, 128):
        m = min(128, reps - start); idx = rng.integers(0, n, size=(m, n))
        if kind == "std":
            fs, gs = f[idx].std(axis=1, ddof=1), g[idx].std(axis=1, ddof=1)
        else:
            fs, gs = f[idx].mean(axis=1), g[idx].mean(axis=1)
        d = fs - gs; ds.append(d[np.isfinite(d)])
        ok = np.isfinite(d) & np.isfinite(gs) & (gs != 0)
        if np.any(ok): rs.append(d[ok] / gs[ok])
    d = np.concatenate(ds); r = np.concatenate(rs) if rs else np.array([])
    def ci(a):
        if not a.size: return None
        q = np.quantile(a, [0.025, 0.975])
        return [_finite(float(q[0])), _finite(float(q[1]))]
    return {"fast_minus_full": ci(d), "relative_bias": ci(r), "reps": int(reps),
            "delta_valid_reps": int(d.size), "relative_valid_reps": int(r.size)}

def _summarize(warnings, channel, metric, unit, statistic, fast_nat, full_nat,
               fast_common, full_common, min_n, reps, seed):
    fast_nat, full_nat = np.asarray(fast_nat, float), np.asarray(full_nat, float)
    fast_common, full_common = np.asarray(fast_common, float), np.asarray(full_common, float)
    if fast_common.size != full_common.size: raise ValueError("Unaligned common sample")
    n = int(fast_common.size); nf, ng = _stat(fast_nat, statistic), _stat(full_nat, statistic)
    cf, cg = _stat(fast_common, statistic), _stat(full_common, statistic)
    delta = _finite(cf["value"] - cg["value"]) if cf["value"] is not None and cg["value"] is not None else None
    rel = _finite(delta / cg["value"]) if delta is not None and cg["value"] not in (None, 0) else None
    if n == 0:
        _warn(warnings, "empty_sample", channel, metric, n, min_n, "common paired sample is empty")
    elif n < min_n:
        _warn(warnings, "small_sample", channel, metric, n, min_n, f"common paired sample n={n} < {min_n}")
    if n < MIN_BOOT_N:
        _warn(warnings, "bootstrap_unavailable", channel, metric, n, MIN_BOOT_N,
              f"common paired sample n={n} < {MIN_BOOT_N}; paired 95% CI is null")
    elif reps < 1:
        _warn(warnings, "bootstrap_unavailable", channel, metric, n, None, "bootstrap reps <= 0; paired 95% CI is null")
    boot = _boot(fast_common, full_common, "std" if statistic == "std" else "mean", reps, seed)
    return {"unit": unit, "statistic": "fraction" if statistic == "efficiency" else statistic,
            "native": {"fast": nf, "full": ng},
            "common": {"n": n, "fast": cf, "full": cg, "fast_minus_full": delta,
                       "relative_bias": rel, "bootstrap95": boot}}

def _native_time(rows, field):
    return np.asarray([r[field] for r in rows if r["collected"] and math.isfinite(r[field])], dtype=float)

def _common_time(pairs, field):
    fg = [(fr[field], gr[field]) for fr, gr in pairs if fr["collected"] and gr["collected"]
          and math.isfinite(fr[field]) and math.isfinite(gr[field])]
    return np.asarray([a for a, _ in fg], float), np.asarray([b for _, b in fg], float)

def _peaks(rows):
    a = np.asarray([r["peak"] for r in rows], dtype=float); bad = int((~np.isfinite(a)).sum())
    if bad: raise ValueError("Invalid peak in readout data")
    return a, bad

def compare_channel(channel, fast_rows, full_rows, pairs, min_n, reps, seed, warnings):
    m = {}; ef = [float(r["collected"]) for r in fast_rows]; eg = [float(r["collected"]) for r in full_rows]
    ecf = [float(fr["collected"]) for fr, _ in pairs]; ecg = [float(gr["collected"]) for _, gr in pairs]
    m["efficiency"] = _summarize(warnings, channel, "efficiency", "fraction", "efficiency",
                                 ef, eg, ecf, ecg, min_n, reps, seed)
    pf, bf = _peaks(fast_rows); pg, bg = _peaks(full_rows)
    pcf, _ = _peaks([fr for fr, _ in pairs]); pcg, _ = _peaks([gr for _, gr in pairs])
    if bf or bg:
        _warn(warnings, "nonfinite_peak_as_zero", channel, "peak_mean_all_events", bf + bg, None,
              f"non-finite peak rows fast={bf}, full={bg} treated as 0", False)
    m["peak_mean_all_events"] = _summarize(warnings, channel, "peak_mean_all_events", "normalized_amplitude",
                                           "mean", pf, pg, pcf, pcg, min_n, reps, seed)
    valid = {}
    for field, metric in (("first_ns", "first_ns_mean"), ("cfd20_ns", "cfd20_ns_mean"), ("rise_ns", "rise_ns_mean")):
        fn, gn = _native_time(fast_rows, field), _native_time(full_rows, field)
        fc, gc = _common_time(pairs, field); valid[field] = (fn, gn, fc, gc)
        m[metric] = _summarize(warnings, channel, metric, "ns", "mean", fn, gn, fc, gc, min_n, reps, seed)
    fn, gn, fc, gc = valid["cfd20_ns"]
    m["timing_resolution_cfd20_ns"] = _summarize(warnings, channel, "timing_resolution_cfd20_ns",
        "ns", "std", fn, gn, fc, gc, min_n, reps, seed)
    return {"fast_rows": len(fast_rows), "full_rows": len(full_rows), "common_events": len(pairs), "measures": m}

def _csv_row(ch, metric, data):
    nat, com = data["native"], data["common"]; boot = com["bootstrap95"] or {}
    dci = boot.get("fast_minus_full") or [None, None]; rci = boot.get("relative_bias") or [None, None]
    return {"channel": ch, "metric": metric, "unit": data["unit"],
            "fast_native_n": nat["fast"]["n"], "full_native_n": nat["full"]["n"], "common_n": com["n"],
            "fast_native": nat["fast"]["value"], "full_native": nat["full"]["value"],
            "fast_common": com["fast"]["value"], "full_common": com["full"]["value"],
            "fast_minus_full": com["fast_minus_full"], "relative_bias": com["relative_bias"],
            "ci95_low": dci[0], "ci95_high": dci[1], "relative_ci95_low": rci[0], "relative_ci95_high": rci[1]}

def compare(run, reps=1000, seed=20261225, min_n=30):
    run = Path(run); fast_path, full_path = run / "fast/metrics.csv", run / "full/metrics.csv"
    fast, full = read_metrics(fast_path), read_metrics(full_path)
    fast_by = {ch: {} for ch in CHANNELS}; full_by = {ch: {} for ch in CHANNELS}
    for (ev, ch), row in fast.items(): fast_by[ch][ev] = row
    for (ev, ch), row in full.items(): full_by[ch][ev] = row
    warnings = []; fast_keys, full_keys = set(fast), set(full)
    for tag, keys in (("fast_only_rows", fast_keys - full_keys), ("full_only_rows", full_keys - fast_keys)):
        if keys:
            side = "fast" if tag.startswith("fast") else "full"
            _warn(warnings, tag, "all", "pairing", len(keys), None,
                  f"{len(keys)} rows present only in {side} file; excluded from paired statistics")
    pairing_ch, channels_out = {}, {}
    for ch in CHANNELS:
        fe, ge = fast_by[ch], full_by[ch]
        common = sorted(set(fe) & set(ge), key=lambda e: (isinstance(e, str), e))
        pairs = [(fe[e], ge[e]) for e in common]
        pairing_ch[ch] = {"fast_rows": len(fe), "full_rows": len(ge), "common_events": len(common),
                          "fast_only_events": len(set(fe) - set(ge)), "full_only_events": len(set(ge) - set(fe))}
        channels_out[ch] = compare_channel(ch, list(fe.values()), list(ge.values()), pairs, min_n, reps, seed, warnings)
    blocking = [w for w in warnings if w["blocking"]]; ready = not blocking
    payload = {
        "run": str(run), "inputs": {"fast": str(fast_path), "full": str(full_path)},
        "pairing": {"unit": "(event, channel)", "fast_rows": len(fast), "full_rows": len(full),
                    "common_rows": len(fast_keys & full_keys), "fast_only_rows": len(fast_keys - full_keys),
                    "full_only_rows": len(full_keys - fast_keys), "channels": pairing_ch},
        "definitions": {
            "delta": "fast - full",
            "relative_bias": "(fast - full) / full as a fraction; null if full is zero or non-finite",
            "efficiency": "collected>0 rows / all rows for native; shared events for common comparison",
            "peak_mean_all_events": "mean normalized peak over all channel rows; non-finite peak is rejected",
            "time_samples": "native rows with collected>0 and finite value; common requires both collected>0 and finite",
            "timing_resolution_cfd20_ns": "sample std (ddof=1) of cfd20_ns across events",
            "bootstrap": f"paired nonparametric percentile 95% CI resampling common events; {reps} reps; seed {seed}"},
        "sample_guard": {"min_required_common_n": int(min_n), "bootstrap_min_n": MIN_BOOT_N,
                         "agreement_threshold": None,
                         "note": "No fast-full agreement threshold is preset; blocking warnings flag only empty/insufficient paired samples or unpaired rows."},
        "channels": channels_out, "warnings": warnings, "blocking_warning_count": len(blocking),
        "sample_size_screen_passed": ready, "status": "needs_physics_review" if ready else "insufficient_sample",
    }
    (run / "comparison.json").write_text(json.dumps(payload, indent=2, ensure_ascii=False, allow_nan=False) + "\n", encoding="utf-8")
    fields = ["channel", "metric", "unit", "fast_native_n", "full_native_n", "common_n", "fast_native", "full_native",
              "fast_common", "full_common", "fast_minus_full", "relative_bias", "ci95_low", "ci95_high",
              "relative_ci95_low", "relative_ci95_high"]
    with (run / "comparison.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        for ch in CHANNELS:
            for metric in METRICS:
                writer.writerow(_csv_row(ch, metric, payload["channels"][ch]["measures"][metric]))
    return payload

def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("run", type=Path, help="RUN directory containing fast/ and full/metrics.csv")
    args = parser.parse_args(argv)
    payload = compare(args.run)
    print(f"wrote {args.run / 'comparison.json'} and comparison.csv; status={payload['status']}, warnings={len(payload['warnings'])}")


if __name__ == "__main__": main()
