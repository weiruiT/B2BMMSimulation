"""Frozen Reference inputs. Run from project root with hep_env."""
import csv
import json
import sys
from pathlib import Path
import subprocess
import time
import math
import numpy as np

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "analysis"))
from phase2_common import rows, sha, read_json, write_json, save_root, wilson
from config.result_paths import resolve_existing

R = ROOT / "results"
S = R / "03_single_electron"
V = R / "07_verification"
PILOT = S / "phase2_refpilot_1796377938"
LARGE = S / "phase2_ref64_1796378447"
OLD = V / "reference_readout_20261213/engine/results/03_single_electron/readout_smoke"
GAS = R / "02_gas_transport/phase2_gas_1796377170"
PRIMARY = R / "04_primary_ionisation/psi_pi_minus_ab3_20261205"
WEIGHTS = V / "iteration3_signal_20261210/weighting"
BASIS = (ROOT / "field/maps/B2B_3mm").resolve()
FIELD = PILOT / "case/PRNSOL.lis"
DEFAULTS = "17442474911f2e39340059c726e7e16024a1b6601c71574d7c08bc0ccf7f71db"
SOLUTION = "1228d09f75ee3f9564e7bcc64b03c60fe4adc1e7621d334462a48918b0fa7b2d"
PITCH = (25.4 / 325) / 10
E = 1.602176487e-4
STRINGS = set("side run_id region start_mode primary_loss_type boundary model fold source kind fit_status cfd_status task".split())
INTS = set("event seed initial_electron_id ionisation id n sign status complete steps eligible direct kernel ni ne n_collected n_endpoints field_status is_gas forward_count child_cross upstream_births prior_births backflow".split())


def require(ok, message):
    if not ok:
        raise ValueError(message)


def write_csv(path, data):
    it = iter(data)
    first = next(it)
    with path.open("x", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(first))
        w.writeheader()
        w.writerow(first)
        w.writerows(it)


def root(out, tables, meta, name="data"):
    checks = save_root(out / (name+".root"),
                       [(t, p, INTS, STRINGS) for t,p in tables.items()],
                       {"Metadata": json.loads(json.dumps(meta, allow_nan=False))})
    write_json(out / "readback.json", checks)


def verify():
    w = read_json(WEIGHTS/"weighting_validation.json")
    fv = read_json(PILOT/"case/fieldmap_validation.json")
    require(w["status"]=="node_validation_passed" and w["geometry_profile"]=="reference"
            and read_json(WEIGHTS/"weighting_runtime.json")["status"]=="passed"
            and fv["status"]=="fieldmap_checks_passed" and fv["output_sha256"]==SOLUTION
            and resolve_existing(w["basis_path"], reference_basis=BASIS)==BASIS
            and resolve_existing(fv["basis_directory"], reference_basis=BASIS)==BASIS, "Invalid FEM receipts")
    files = {BASIS/k:v for k,v in fv["input_sha256"].items()}
    require(all(files[BASIS/k]==v for k,v in w["input_sha256"].items()), "Different FEM")
    files.update({WEIGHTS/r["filename"]:r["sha256"] for r in w["weighting_nodes"].values()})
    files.update({FIELD:SOLUTION,ROOT/"config/defaults.env":DEFAULTS})
    for path, digest in files.items():
        require(sha(path)==digest, str(path))
    files.update({p:sha(p) for p in (WEIGHTS/"weighting_runtime.json",WEIGHTS/"weighting_validation.json",
                                     PILOT/"case/fieldmap_validation.json",GAS/"csv/gas_transport.csv")})
    return {str(p):v for p,v in files.items()}


def run(cmd, out, seconds, env=None):
    started = time.monotonic()
    status = "interrupted"
    try:
        with (out/"process.log").open("x") as log:
            r = subprocess.run(list(map(str,cmd)),stdout=log,stderr=subprocess.STDOUT,
                               env=env,timeout=seconds)
            status = str(r.returncode)
            r.check_returncode()
    except subprocess.TimeoutExpired:
        status = "timeout"
        raise
    finally:
        write_json(out/"cost.json",dict(command=list(map(str,cmd)),seconds=time.monotonic()-started,
                                       timeout_s=seconds,status=status))


def engine(path, binary):
    exe = path/"build/bin"/binary
    for line in (path/"engine.sha256").read_text().splitlines():
        digest, file = line.split()
        require(sha(path/file)==digest, "Engine changed: "+file)
    # A frozen electron plan also hashes the separate ion executable. Preserve
    # that exact pre-Ar build without permitting it to run the new Ar mode.
    offline_sha = sha(path/"src/offline.cc")
    legacy = "3ac07bf8fb8c8ee6b169dcfa1c6db725d3ca995e7230d9b4d91c83cac84c735c"
    require(sha(path/"config/defaults.env")==DEFAULTS and
            offline_sha in (legacy, sha(ROOT/"phase5/offline.cc")) and
            all(sha(ROOT/"phase5"/f)==sha(path/"src"/f) for f in ["Plane.hh","test_plane.cc"]),
            "Rebuild independent engine")
    return exe


def gas_point():
    return next(r for r in rows(GAS/"csv/gas_transport.csv") if float(r["electric_field_V_per_cm"])==3500)
