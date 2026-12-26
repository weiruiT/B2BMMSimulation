#!/usr/bin/env python3
"""CLI driver: HEED primary -> electron/ion transport -> readout -> optional comparison."""

import argparse
import hashlib
import json
import math
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import numpy as np

from bank import Bank
from fast import run_fast
from transport import run_transport
from compare import compare

MASS_MEV = {"pi-": 139.57018, "pi+": 139.57018, "mu-": 105.6583755, "mu+": 105.6583755}
PRIMARY_CSV = ("primary_events.csv", "primary_clusters.csv", "primary_electrons.csv")
EXECUTABLES = ("primary_heed", "muon_response", "ion_sensor", "shape_sensor")


def positive_int(text):
    value = int(text)
    if value <= 0:
        raise argparse.ArgumentTypeError("must be positive")
    return value


def finite_float(text):
    value = float(text)
    if not math.isfinite(value):
        raise argparse.ArgumentTypeError("must be finite")
    return value


def positive_finite_float(text):
    value = finite_float(text)
    if value <= 0.0:
        raise argparse.ArgumentTypeError("must be finite and positive")
    return value


def fmt(value):
    return format(float(value), ".17g")


def _file_source(path):
    path = Path(path)
    if not path.is_file():
        return {"path": str(path), "sha256": None, "bytes": None}
    digest = hashlib.sha256()
    with path.open("rb") as handle:
        for chunk in iter(lambda: handle.read(1 << 20), b""):
            digest.update(chunk)
    return {"path": str(path), "sha256": digest.hexdigest(), "bytes": path.stat().st_size}


def _module_source(name):
    module = sys.modules.get(name)
    path = getattr(module, "__file__", None)
    if path is None:
        return {"module": name, "path": None, "sha256": None, "bytes": None}
    return {"module": name, **_file_source(path)}


def _library_source(library, used):
    library = Path(library)
    info = {"path": str(library), "used": bool(used)}
    plan = library / "plan.json"
    if plan.is_file():
        info["plan"] = _file_source(plan)
        try:
            data = json.loads(plan.read_text(encoding="utf-8"))
            for key in ("per_side", "batch_size", "seed", "geometry", "injection"):
                if key in data:
                    info[key] = data[key]
        except (OSError, UnicodeDecodeError, json.JSONDecodeError):
            pass
    return info


def _is_executable(path):
    if not path.is_file():
        return False
    if os.name == "nt":
        return True
    return os.access(path, os.X_OK)


def reuse_primary(folder, args, events, particle, momentum_ev):
    folder = Path(folder).resolve()
    folder = folder.parent if folder.is_file() else folder
    if not folder.is_dir():
        raise ValueError(f"Existing primary directory not found: {folder}")
    try:
        settings = json.loads((folder / "primary_settings.json").read_text())
        close = lambda key, value: math.isclose(float(settings[key]), value,
                                                rel_tol=1e-12, abs_tol=1e-6)
        mode = "fixed" if args.x_cm is not None else "uniform_pitch"
        checks = [(settings["events"] == events, "events"),
                  (settings["sides"] == "AB", "sides"),
                  (settings["particle"] == particle, "particle"),
                  (close("momentum_eV_c", momentum_ev), "momentum"),
                  (close("theta_deg", args.theta), "theta"),
                  (close("phi_deg", args.phi), "phi"),
                  (close("gap_a_cm", 0.3), "gap_a"), (close("gap_b_cm", 0.3), "gap_b"),
                  (settings["anchor_position_mode"] == mode, "anchor_mode"),
                  (settings["seed"] == args.seed, "seed")]
    except (OSError, KeyError, TypeError, ValueError) as exc:
        raise ValueError(f"Invalid existing primary settings in {folder}: {exc}") from exc
    for ok, field in checks:
        if not ok:
            raise ValueError(f"Existing primary mismatch on {field}: {folder}")
    for name in PRIMARY_CSV:
        if not (folder / "csv" / name).is_file():
            raise ValueError(f"Existing primary missing {name}: {folder}")
    with (folder / "csv" / "primary_events.csv").open() as handle:
        rows = sum(1 for _ in handle) - 1
    if args.x_cm is not None:
        import csv
        with (folder / "csv" / "primary_events.csv").open() as handle:
            for row in csv.DictReader(handle):
                if row["side"] == "A" and not (
                    math.isclose(float(row["entry_x_cm"]), args.x_cm, abs_tol=1e-10)
                    and math.isclose(float(row["entry_y_cm"]), args.y_cm, abs_tol=1e-10)
                ):
                    raise ValueError("Fixed entry position differs from the HEED data")
    if rows != 2 * events:
        raise ValueError(f"Existing primary events mismatch: {rows} != {2 * events}")
    return folder


def split_ranges(total, jobs):
    count = min(jobs, total)
    base, rem = divmod(total, count)
    parts, start = [], 0
    for index in range(count):
        size = base + (1 if index < rem else 0)
        parts.append((index, start, size))
        start += size
    return parts


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--repo", required=True)
    parser.add_argument("--bin-dir", required=True)
    parser.add_argument("--out", required=True, help="New output directory")
    parser.add_argument("--library", default=None)
    parser.add_argument("--events", required=True, type=positive_int)
    parser.add_argument("--particle", choices=tuple(MASS_MEV), default="pi-")
    group = parser.add_mutually_exclusive_group()
    group.add_argument("--momentum-mev", type=finite_float, default=None)
    group.add_argument("--kinetic-mev", type=finite_float, default=None)
    parser.add_argument("--theta", type=finite_float, default=0.0)
    parser.add_argument("--phi", type=finite_float, default=0.0)
    parser.add_argument("--x-cm", type=finite_float, default=None)
    parser.add_argument("--y-cm", type=finite_float, default=None)
    parser.add_argument("--seed", type=positive_int, default=20261225)
    parser.add_argument("--jobs", type=positive_int, default=1)
    mode_group = parser.add_mutually_exclusive_group()
    mode_group.add_argument("--compare", action="store_true")
    mode_group.add_argument("--full-only", action="store_true",
                            help="Simulate full microscopic events without the sampling library")
    parser.add_argument("--tau-ns", type=positive_finite_float, default=50.0,
                        help="Shaping time in ns (finite positive, default 50)")
    parser.add_argument("--existing-primary", default=None)
    args = parser.parse_args(argv)
    if not 1 <= args.seed <= 4294967293:
        parser.error("--seed must be in [1, 4294967293]")
    if not 0.0 <= args.theta < 90.0:
        parser.error("--theta must be in [0, 90) degrees")
    if (args.x_cm is None) != (args.y_cm is None):
        parser.error("--x-cm and --y-cm must be given together")
    mass_mev = MASS_MEV[args.particle]
    momentum_mev = args.momentum_mev
    if args.kinetic_mev is not None and args.kinetic_mev <= 0.0:
        parser.error("--kinetic-mev must be positive")
    if momentum_mev is None and args.kinetic_mev is not None:
        total_mev = args.kinetic_mev + mass_mev
        momentum_mev = math.sqrt(total_mev * total_mev - mass_mev * mass_mev)
    if momentum_mev is None:
        momentum_mev = 350.0
    if momentum_mev <= 0.0:
        parser.error("Momentum must be positive")
    momentum_ev = momentum_mev * 1e6

    repo, out = Path(args.repo).resolve(), Path(args.out).resolve()
    bin_dir = Path(args.bin_dir).resolve()
    library = (Path(args.library).resolve() if args.library
               else repo / "results/08_response_library/mesh50_electron_v1")
    primary_bin = bin_dir / "primary_heed"
    muon_binary = bin_dir / "muon_response"
    base = repo / "field/maps/B2B_3mm"
    solution = repo / "results/03_single_electron/phase2_refpilot_1796377938/case/PRNSOL.lis"
    weighting = repo / "results/07_verification/iteration3_signal_20261210/weighting"
    checks = [(repo.is_dir(), f"--repo is not a directory: {repo}"),
              (not out.exists(), f"--out already exists: {out}")]
    for name in EXECUTABLES:
        path = bin_dir / name
        checks.append((path.is_file(), f"{name} not found: {path}"))
        checks.append((_is_executable(path), f"{name} is not executable: {path}"))
    if not args.full_only:
        checks.append((library.is_dir(), f"--library is not a directory: {library}"))
    for ok, message in checks:
        if not ok:
            parser.error(message)
    try:
        from ions import ion_current
        from garfield_readout import analyze
    except ImportError as exc:
        parser.error(f"Required readout modules are not importable: {exc}")
    env = {key: value for key, value in os.environ.items() if not key.startswith("B2B_")}
    env.update({"B2B_PRIMARY_PARTICLE": args.particle,
                "B2B_SIGNAL_WEIGHTING": str(weighting),
                "B2B_SIGNAL_ENGINE": "binned", "B2B_MUON_ARRIVALS": "0"})
    out.mkdir(parents=True, exist_ok=False)
    started = time.perf_counter()
    stages = {}
    run_mode = "full-only" if args.full_only else ("fast+full" if args.compare else "fast")
    ion_modes = []
    if not args.full_only:
        ion_modes.append("fast")
    if args.full_only or args.compare:
        ion_modes.append("full")
    electron_description = {
        "fast": "HEED primary electrons in fast mode: drift-time sampling from the mesh50 "
                "electron response library for in-drift electrons, with microscopic muon_response "
                "transport of electrons born downstream of the injection plane",
        "full": "HEED primary electrons in full mode: direct microscopic muon_response transport "
                "of all primary electrons without the sampling library",
    }
    if args.full_only:
        selected_electron = "full-only: " + electron_description["full"]
    elif args.compare:
        selected_electron = ("fast+full: " + electron_description["fast"] + "; comparison run also uses "
                             + electron_description["full"].capitalize())
    else:
        selected_electron = "fast: " + electron_description["fast"]
    info = {
        "status": "running", "mode": run_mode, "stages_s": stages, "outputs": {},
        "model": {
            "electron": {
                "description": selected_electron + "; electron induced current component only "
                               "(raw_signal.csv I_e_fC_per_ns)",
                "fast": {
                    "enabled": bool(not args.full_only),
                    "description": electron_description["fast"],
                },
                "full": {
                    "enabled": bool(args.full_only or args.compare),
                    "description": electron_description["full"],
                },
                "library_sampling": not args.full_only,
                "library_used": not args.full_only,
                "transport_module": "transport.py",
                "transport_executable": str(muon_binary),
                "ion_birth_records": "csv/avalanche_ions.csv in each muon_response block",
                "electron_signal": "raw_signal.csv I_e_fC_per_ns (electron component only)",
            },
            "ion": {
                "description": "independent positive-ion induced current from avalanche ion births, "
                               "including the approximate HEED primary positive-ion birth points",
                "heed_primary_ion_birth_approximation": True,
                "module": "ions.ion_current",
                "call": "ion_current(repo, bin_dir, primary, library, out, n, mode)",
                "input": "muon_response avalanche_ions.csv and library ion_births.csv.gz, "
                         "plus approximate HEED primary positive-ion birth points",
                "modes": ion_modes,
            },
            "readout": {
                "module": "garfield_readout.analyze",
                "call": "analyze(current, counts, first, out, ion=ion, "
                        "bin_dir=bin_dir, tau_ns=tau_ns)",
                "tau_ns": args.tau_ns,
                "time_grid": {"start_ns": -50.0, "stop_ns": 800.0,
                              "step_ns": 0.25, "bins": 3401},
                "ion_sensor": str(bin_dir / "ion_sensor"),
                "shape_sensor": str(bin_dir / "shape_sensor"),
            },
            "comparison_requested": args.compare,
            "full_only": args.full_only,
        },
        "sources": {
            "repo": str(repo),
            "bin_dir": str(bin_dir),
            "executables": {name: _file_source(bin_dir / name) for name in EXECUTABLES},
            "modules": {name: _module_source(name) for name in
                        ("ions", "garfield_readout", "transport", "fast", "bank", "compare")},
            "library": _library_source(library, not args.full_only),
            "field_basis": str(base),
            "field_solution": _file_source(solution),
            "weighting": str(weighting),
            "weighting_runtime": _file_source(weighting / "weighting_runtime.json"),
            "primary_heed": str(primary_bin),
            "muon_response": str(muon_binary),
            "ion_sensor": str(bin_dir / "ion_sensor"),
            "shape_sensor": str(bin_dir / "shape_sensor"),
        },
        "environment": {key: env[key] for key in (
            "B2B_PRIMARY_PARTICLE", "B2B_SIGNAL_WEIGHTING",
            "B2B_SIGNAL_ENGINE", "B2B_MUON_ARRIVALS")},
        "parameters": {
            "repo": str(repo), "bin_dir": str(bin_dir), "library": str(library),
            "library_used": not args.full_only, "out": str(out),
            "events": args.events, "particle": args.particle,
            "mass_mev_c2": mass_mev, "momentum_input_mev": args.momentum_mev,
            "kinetic_input_mev": args.kinetic_mev, "momentum_mev_c": momentum_mev,
            "momentum_ev_c": momentum_ev, "theta_deg": args.theta, "phi_deg": args.phi,
            "x_cm": args.x_cm, "y_cm": args.y_cm, "seed": args.seed,
            "jobs": args.jobs, "compare": args.compare, "full_only": args.full_only,
            "tau_ns": args.tau_ns, "existing_primary": args.existing_primary,
        },
    }

    def save():
        info["elapsed_s"] = time.perf_counter() - started
        (out / "run.json").write_text(json.dumps(info, indent=2, allow_nan=False) + "\n")

    try:
        if args.existing_primary:
            primary = reuse_primary(args.existing_primary, args, args.events,
                                    args.particle, momentum_ev)
            stages["primary"] = 0.0
        else:
            primary = out / "primary"
            cmd = [str(primary_bin), str(base), str(args.events), str(primary),
                   fmt(momentum_ev), str(args.seed), "AB", "3", "3",
                   fmt(args.theta), fmt(args.phi)]
            if args.x_cm is not None:
                cmd.extend([fmt(args.x_cm), fmt(args.y_cm)])
            t = time.perf_counter()
            subprocess.run(cmd, cwd=str(repo), env=env, check=True)
            stages["primary"] = time.perf_counter() - t
        info["primary"] = str(primary)
        info["sources"]["primary"] = str(primary)
        if (primary / "primary_settings.json").is_file():
            info["sources"]["primary_settings"] = _file_source(
                primary / "primary_settings.json")

        if not args.full_only:
            fast_out = out / "fast"
            fast_out.mkdir()
            t = time.perf_counter()
            current, counts, first = run_fast(
                primary, Bank(library), args.events, args.seed + 1, fast_out,
                muon_binary, env, repo, base, solution, args.seed + 2, jobs=args.jobs)
            ion = ion_current(repo, bin_dir, primary, library, fast_out,
                              args.events, "fast")
            analyze(current, counts, first, fast_out, ion=ion,
                    bin_dir=bin_dir, tau_ns=args.tau_ns)
            stages["fast"] = time.perf_counter() - t
            info["outputs"]["fast"] = str(fast_out)

        if args.full_only or args.compare:
            parts = split_ranges(args.events, args.jobs)
            sub_root = out / "micro"
            sub_root.mkdir()
            t = time.perf_counter()

            def worker(part):
                index, start, size = part
                subout = sub_root / f"chunk_{index:03d}"
                if subout.exists():
                    raise RuntimeError(f"Micro output already exists: {subout}")
                return run_transport(primary, start, size, subout, muon_binary,
                                     dict(env), repo, base, solution, args.seed + 2)

            with ThreadPoolExecutor(max_workers=len(parts)) as pool:
                results = list(pool.map(worker, parts))
            full = [np.concatenate([item[k] for item in results], axis=0) for k in range(3)]
            if full[0].shape[0] != args.events:
                raise RuntimeError("Micro event count mismatch")
            full_out = out / "full"
            full_out.mkdir()
            ion = ion_current(repo, bin_dir, primary, library, full_out,
                              args.events, "full")
            analyze(full[0], full[1], full[2], full_out, ion=ion,
                    bin_dir=bin_dir, tau_ns=args.tau_ns)
            stages["full"] = time.perf_counter() - t
            info["chunks"] = [{"index": i, "start": s, "events": c}
                              for i, s, c in parts]
            info["outputs"]["full"] = str(full_out)

        if args.compare:
            comparison = compare(out)
            info["outputs"]["comparison"] = str(out / "comparison.csv")
            info["comparison_status"] = comparison["status"]

        info["status"] = "completed"
        save()
    except BaseException as exc:
        info.update(status="failed", error=f"{type(exc).__name__}: {exc}")
        save()
        raise
    print(f"Completed: {out} ({info['elapsed_s']:.3f} s)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
