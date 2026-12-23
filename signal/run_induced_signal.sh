#!/usr/bin/env bash
# Explicit signal runs use independently validated weights on the reference FEM.
set -eo pipefail
project_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
cd "$project_dir"
mode="${1:-particle}"
case "$mode" in
  single) driver=run_validation.sh; category=03_single_electron ;;
  particle) driver=run_muon_response.sh; category=05_muon_response ;;
  *) echo 'Use single or particle' >&2; exit 2 ;;
esac
run_id="${B2B_RUN_ID:?Use a new B2B_RUN_ID for the signal result}"
weighting="${B2B_WEIGHTING_RUN:?Set B2B_WEIGHTING_RUN to the reference weighting validation directory}"
weighting="$(python3 config/result_paths.py resolve "$weighting")"
basis="$(python3 - "$weighting" <<'PY'
import hashlib,json,os,sys
from pathlib import Path
from scripts.campaign_validation import sha
from config.result_paths import resolve_existing
w=Path(sys.argv[1]).resolve(strict=True)
d=json.loads((w/"weighting_validation.json").read_text())
r=json.loads((w/"weighting_runtime.json").read_text())
if d["status"]!="node_validation_passed" or r["status"]!="passed" or d["geometry_profile"]!="reference":
    raise SystemExit("Weighting validation has not passed")
b=resolve_existing(d["basis_path"], reference_basis=os.environ.get("B2B_BASIS"))
if os.environ.get("B2B_BASIS") and Path(os.environ["B2B_BASIS"]).resolve()!=b:
    raise SystemExit("Selected work-field basis differs from the weighting FEM")
if any(sha(b/name)!=digest for name,digest in d["input_sha256"].items()):
    raise SystemExit("Original weighting FEM inputs changed")
if any(sha(w/v["filename"])!=v["sha256"] for v in d["weighting_nodes"].values()):
    raise SystemExit("Validated weighting potential changed")
if os.environ.get("B2B_SIGNAL_ION_MOBILITY"):
    Path(os.environ["B2B_SIGNAL_ION_MOBILITY"]).resolve(strict=True)
print(b)
PY
)"
export B2B_BASIS="$basis"
export B2B_SIGNAL_WEIGHTING="$(realpath -- "$weighting")"
bash "scripts/$driver"
run="$(python3 config/result_paths.py resolve "results/$category/$run_id")"
python3 - "$run" <<'PY'
from pathlib import Path
import json, os, sys
from scripts.campaign_validation import sha
r=Path(sys.argv[1])
w=Path(os.environ["B2B_SIGNAL_WEIGHTING"])
ion=os.environ.get("B2B_SIGNAL_ION_MOBILITY")
metadata={
    "weighting_path":str(w), "weighting_receipts":{k:sha(w/k) for k in
        ("weighting_validation.json","weighting_runtime.json")},
    "positive_ion_mobility": {"path":str(Path(ion).resolve()),"sha256":sha(ion)} if ion else None,
    "mesh_profile":"reference","sign":"q times the change in ideal anode weighting potential",
    "only_avalanche_positive_ions": True,
}
with (r/"signal_provenance.json").open("x") as stream:
    json.dump(metadata,stream,indent=2)
PY
