#!/usr/bin/env python3
"""Read-only physics screening of completed Phase 1 transport runs.

This is not a gas calibration or a detector-resolution measurement. The
10% uniform-field timing screen allows for fringe fields and conditioning
on primary survival. Exact permutation comparisons of small symmetric A/B
samples test consistency, not equality or validation of the whole field.
"""
import argparse
import csv
import itertools
import json
import math
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config.result_paths import resolve_existing
import statistics


def read_json(path):
    return json.loads(path.read_text(encoding="utf-8"))


def read_rows(path):
    with path.open(newline="", encoding="utf-8") as f:
        return list(csv.DictReader(f))


def completed(run):
    status = read_json(run / "run_status.json")
    if status.get("status") != "completed":
        raise ValueError(f"Run is not completed: {run}")
    return read_json(run / "run_parameters.json")


def transmission(rows):
    eligible = [r for r in rows if int(r["transmission_applicable"]) == 1]
    pre = sum(int(r["primary_reached_pre"]) for r in eligible)
    post = sum(int(r["primary_reached_post"]) for r in eligible)
    n = len(eligible)
    if not 0 <= post <= pre <= n or any(int(r["primary_reached_post"]) > int(r["primary_reached_pre"]) for r in eligible):
        raise ValueError("Primary transmission event accounting mismatch")
    direct = post / n if n else None
    decomposed = pre / n * post / pre if n and pre else None
    if decomposed is not None and not math.isclose(direct, decomposed, abs_tol=1e-15):
        raise ValueError("Transmission factorisation mismatch")
    return {"eligible": n, "pre": pre, "post": post, "total": direct,
            "survival_times_conditional": decomposed,
            "status": "passed" if decomposed is not None else "not_applicable"}


def exact_permutation(a, b):
    if not a or not b:
        return {"status": "insufficient_data"}
    pooled = a + b
    n, m = len(a), len(b)
    cases = math.comb(n + m, n)
    if cases > 500000:
        raise ValueError("Exact permutation screen is limited to small samples")
    total = math.fsum(pooled)
    observed = abs(statistics.mean(a) - statistics.mean(b))
    extreme = 0
    for indices in itertools.combinations(range(n + m), n):
        sa = math.fsum(pooled[k] for k in indices)
        difference = abs(sa / n - (total - sa) / m)
        if difference >= observed - 1e-12 * max(1., observed):
            extreme += 1
    p = extreme / cases
    return {"count_A": n, "count_B": m, "mean_A": statistics.mean(a), "mean_B": statistics.mean(b),
            "abs_mean_difference": observed, "exact_two_sided_permutation_p": p,
            "permutations": cases, "status": "no_difference_resolved" if p >= 0.05 else "difference_flagged"}


def symmetry(run):
    meta = completed(run)
    a, b = (meta["field_settings"][f"side_{s}"] for s in "ab")
    if (a["hv_V"], a["edrift_V_cm"]) != (b["hv_V"], b["edrift_V_cm"]) or meta["active_sides"] != "AB":
        raise ValueError("Symmetry test needs equal actual A/B settings and both active")
    if meta["seeds"]["A"] == meta["seeds"]["B"]:
        raise ValueError("Independent A/B samples require distinct seeds")
    k = read_json(run / "csv/field_runtime_validation.json")["AB_z_reflection"]
    if any(v["status"] != "passed" for v in k.values()):
        raise ValueError("Symmetric field screen did not pass")
    rows = [read_rows(run / f"csv/validation_{s}.csv") for s in "AB"]
    def values(r, field, predicate=lambda x: True):
        return [float(x[field]) for x in r if predicate(x)]
    metrics = {
        "primary_transmission": exact_permutation(*[values(r, "primary_reached_post", lambda x: int(x["transmission_applicable"]) == 1) for r in rows]),
        "effective_gain_all_injections": exact_permutation(*[values(r, "effective_gain") for r in rows]),
        "conditional_first_arrival_ns": exact_permutation(*[values(r, "t_first_ns", lambda x: int(x["n_collected"]) > 0) for r in rows]),
    }
    return {"run": str(run), "field_symmetry": k, "tests": metrics,
            "note": "p>=0.05 means this small sample does not resolve a difference; no correction for multiple exploratory comparisons."}


def drift_screen(transport_run, gas_run):
    meta, gas_meta = completed(transport_run), completed(gas_run)
    for key in ("composition_percent", "pressure_Torr", "temperature_K", "penning_enabled"):
        if meta["gas"][key] != gas_meta["gas"][key]:
            raise ValueError(f"Gas conditions mismatch: {key}")
    gas_rows = {float(r["electric_field_V_per_cm"]): r for r in read_rows(gas_run / "csv/gas_transport.csv")}
    report = {}
    for side in meta["simulation_sides"]:
        rows = read_rows(transport_run / f"csv/validation_{side}.csv")
        p = transmission(rows)
        ed = meta["field_settings"][f"side_{side.lower()}"]["edrift_V_cm"]
        if ed not in gas_rows:
            raise ValueError(f"No actual Magboltz point for {ed} V/cm")
        velocity = float(gas_rows[ed]["drift_velocity_cm_per_ns"])
        hits = [r for r in rows if int(r["primary_reached_pre"]) == 1]
        if not hits:
            report[side] = {"efficiency_factorisation": p, "timing_status": "insufficient_data"}
            continue
        drifts = [float(r["drift_time_ns"]) for r in hits]
        distances = [abs(float(r["z0_cm"]) - float(r["pre_mesh_z_cm"])) for r in hits]
        prediction = statistics.mean(distances) / velocity
        mean = statistics.mean(drifts)
        relative = (mean - prediction) / prediction
        report[side] = {"efficiency_factorisation": p, "pre_hits": len(hits), "ed_V_per_cm": ed,
                        "nominal_uniform_velocity_cm_per_ns": velocity,
                        "distance_to_pre_plane_mean_cm": statistics.mean(distances),
                        "uniform_prediction_ns": prediction, "measured_mean_ns": mean,
                        "measured_standard_error_ns": statistics.stdev(drifts) / math.sqrt(len(drifts)) if len(drifts) > 1 else None,
                        "relative_difference": relative,
                        "uniform_field_screen_tolerance": 0.10,
                        "timing_status": "passed" if abs(relative) <= 0.10 else "difference_flagged"}
    return {"transport_run": str(transport_run), "gas_run": str(gas_run), "sides": report,
            "note": "Nominal uniform drift field, comparison conditional on first pre-plane arrival; fringe field and diffusion not included in d/v."}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--transport-run", required=True, type=resolve_existing)
    p.add_argument("--gas-run", required=True, type=resolve_existing)
    p.add_argument("--symmetry-runs", nargs="*", type=resolve_existing, default=[])
    p.add_argument("--output", required=True, type=Path)
    args = p.parse_args()
    payload = {"drift_and_transmission": drift_screen(args.transport_run, args.gas_run),
               "symmetry": [symmetry(r) for r in args.symmetry_runs]}
    encoded = json.dumps(payload, indent=2, allow_nan=False) + "\n"
    with args.output.open("x", encoding="utf-8") as f:
        f.write(encoded)
    print(encoded)


if __name__ == "__main__":
    main()
