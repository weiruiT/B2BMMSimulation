#!/usr/bin/env bash
set -eo pipefail

source "$(dirname -- "${BASH_SOURCE[0]}")/run_common.sh"
cd "$project_dir"

run_id="${B2B_RUN_ID:-heed_$(date +%Y%m%d_%H%M%S)_$$}"
events="${B2B_EVENTS:-4}"
particle="${B2B_PARTICLE:-muon}"
momentum="${B2B_MOMENTUM_EV:-1e9}"
seed="${B2B_HEED_SEED:-20261202}"
mode="${B2B_HEED_MODE:-avalanche}"

if [[ ! $run_id =~ ^[a-zA-Z0-9][a-zA-Z0-9_.-]*$ ]]; then
  echo 'B2B_RUN_ID must be a single name beginning with a letter or digit.' >&2
  exit 2
fi
if [[ ! $events =~ ^[1-9][0-9]*$ || ! $seed =~ ^[1-9][0-9]*$ ||
      ! $transport_timeout =~ ^[1-9][0-9]*$ ]]; then
  echo 'B2B_EVENTS, B2B_HEED_SEED and B2B_TIMEOUT must be positive integers.' >&2
  exit 2
fi
if ! python3 -c 'import math, sys; value = float(sys.argv[1]); sys.exit(not (math.isfinite(value) and value > 0))' "$momentum" 2>/dev/null; then
  echo 'B2B_MOMENTUM_EV must be a finite positive momentum in eV/c.' >&2
  exit 2
fi
case "$mode" in
  avalanche|ionization) ;;
  *) echo 'B2B_HEED_MODE must be avalanche or ionization.' >&2; exit 2 ;;
esac

run_dir="$project_dir/results/$run_id"
mkdir -p -- "$project_dir/results"
mkdir -- "$run_dir"
status_file="$run_dir/run_status.json"
write_status() {
  printf '%s\n' "$1" > "$status_file.tmp"
  mv -f -- "$status_file.tmp" "$status_file"
}
set_stage() {
  stage="$1"
  write_status "$(printf '{\"status\":\"running\",\"stage\":\"%s\"}' "$stage")"
}
finish_run() {
  local run_exit=$?
  if [[ $run_exit -ne 0 ]]; then
    write_status "$(printf '{\"status\":\"failed\",\"stage\":\"%s\",\"exit_code\":%s}' "$stage" "$run_exit")"
  fi
}
set_stage environment
trap finish_run EXIT
mkdir -- "$run_dir/logs" "$run_dir/csv" "$run_dir/root"
exec > >(tee "$run_dir/logs/pipeline.log") 2>&1
printf 'Project: %s\nRun directory: %s\n' "$project_dir" "$run_dir"

prepare_environment
set_stage compose
compose_working_field

set_stage build
build_simulation heed_track

"$B2B_PYTHON" - "$run_dir" "$events" "$particle" "$momentum" "$seed" "$mode" "$transport_timeout" <<'PY'
import hashlib
import json
from pathlib import Path
import sys

run_dir, events, particle, momentum, seed, transport_mode, timeout = sys.argv[1:]
run = Path(run_dir)
sources = (
    "CMakeLists.txt", "src/Simulation.hh", "src/check_field.cc", "src/heed_track.cc",
    "field/compose_field.py", "scripts/probe_environment.py", "scripts/run_common.sh",
    "scripts/run_heed_validation.sh", "analysis/summarize_heed.py",
)
metadata = {
    "scope": "paired_track_heed_smoke_validation",
    "transport_mode": transport_mode,
    "events_requested": int(events),
    "particle": particle,
    "momentum_eV_c": float(momentum),
    "seed": int(seed),
    "timeout_s": int(timeout),
    "field_settings": json.loads((run / "case/config.json").read_text(encoding="utf-8")),
    "sources_sha256": {name: hashlib.sha256(Path(name).read_bytes()).hexdigest() for name in sources},
    "executables_sha256": {
        name: hashlib.sha256((run / "build/bin" / name).read_bytes()).hexdigest()
        for name in ("check_field", "heed_track")
    },
}
(run / "run_parameters.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
PY

set_stage check_field
check_field_map

set_stage heed
timeout "${transport_timeout}s" "$build_dir/bin/heed_track" "$basis" "$case_dir/PRNSOL.lis" \
  "$events" "$run_dir" "$particle" "$momentum" "$seed" "$mode"

set_stage analysis
"$B2B_PYTHON" analysis/summarize_heed.py "$run_dir"

write_status "$(printf '{\"status\":\"completed\",\"scope\":\"paired_track_heed_smoke_validation\",\"mode\":\"%s\",\"events\":%s}' "$mode" "$events")"
printf 'Completed. Results: %s\n' "$run_dir"
