#!/usr/bin/env bash
set -eo pipefail
source "$(dirname -- "${BASH_SOURCE[0]}")/run_common.sh"
cd "$project_dir"
run_id="${B2B_RUN_ID:-$(date +%Y%m%d_%H%M%S)_$$}"
events="${B2B_EVENTS:-100}"
start_mode="${B2B_START_MODE:-mid_drift}"
if [[ ! $run_id =~ ^[a-zA-Z0-9][a-zA-Z0-9_.-]*$ ]]; then
  echo 'B2B_RUN_ID must be a single name beginning with a letter or digit.' >&2
  exit 2
fi
if [[ ! $events =~ ^[1-9][0-9]*$ || ! $transport_timeout =~ ^[1-9][0-9]*$ ]]; then
  echo 'B2B_EVENTS and B2B_TIMEOUT must be positive integers.' >&2
  exit 2
fi
case "$start_mode" in
  mid_drift|drift|mesh) ;;
  *) echo 'B2B_START_MODE must be mid_drift, drift or mesh.' >&2; exit 2 ;;
esac

run_dir="$project_dir/results/$run_id"
mkdir -p "$project_dir/results"
mkdir -- "$run_dir"
status_file="$run_dir/run_status.json"
set_stage() {
  run_stage="$1"
  printf '{"status":"running","stage":"%s"}\n' "$run_stage" > "$status_file"
}
set_stage environment
finish_run() {
  run_exit=$?
  if [ "$run_exit" -ne 0 ]; then
    printf '{"status":"failed","stage":"%s","exit_code":%s}\n' "$run_stage" "$run_exit" > "$status_file"
  fi
}
trap finish_run EXIT
mkdir "$run_dir/logs" "$run_dir/csv" "$run_dir/root"
exec > >(tee "$run_dir/logs/pipeline.log") 2>&1
printf 'Project: %s\nRun directory: %s\n' "$project_dir" "$run_dir"

prepare_environment
set_stage compose
compose_working_field

set_stage build
build_simulation single_electron
seed_a=20261202
seed_b=20261203
"$B2B_PYTHON" - "$run_dir" "$events" "$start_mode" "$transport_timeout" "$seed_a" "$seed_b" <<'PY'
import hashlib
import json
from pathlib import Path
import sys

target, events, start_mode, transport_timeout, seed_a, seed_b = sys.argv[1:]
run = Path(target)
sources = ["CMakeLists.txt", "src/Simulation.hh", "src/check_field.cc", "src/single_electron.cc",
           "field/compose_field.py", "scripts/probe_environment.py", "scripts/run_common.sh",
           "scripts/run_validation.sh", "analysis/summarize.py"]
metadata = {
    "events_per_side": int(events),
    "start_mode": start_mode,
    "initial_electron_energy_eV": 0.1,
    "timeout_per_side_s": int(transport_timeout),
    "seeds": {"A": int(seed_a), "B": int(seed_b)},
    "random_engines": {"positions": "std::mt19937_64", "collisions": "Garfield::RandomEngineSTL"},
    "field_settings": json.loads((run / "case/config.json").read_text(encoding="utf-8")),
    "sources_sha256": {name: hashlib.sha256(Path(name).read_bytes()).hexdigest() for name in sources},
    "executables_sha256": {name: hashlib.sha256((run / "build/bin" / name).read_bytes()).hexdigest()
                           for name in ("check_field", "single_electron")},
}
(run / "run_parameters.json").write_text(json.dumps(metadata, indent=2) + "\n", encoding="utf-8")
PY

set_stage check_field
check_field_map
set_stage avalanche
run_side() {
  local side="$1" seed="$2"
  timeout "${transport_timeout}s" "$build_dir/bin/single_electron" "$basis" "$case_dir/PRNSOL.lis" \
    "$side" "$events" "$run_dir/csv/validation_${side}.csv" "$seed" "$start_mode" \
    2>&1 | tee "$run_dir/logs/avalanche_${side}.log"
}
run_side A "$seed_a" &
pid_a=$!
run_side B "$seed_b" &
pid_b=$!
status_a=0
status_b=0
wait "$pid_a" || status_a=$?
wait "$pid_b" || status_b=$?
if [[ $status_a -ne 0 || $status_b -ne 0 ]]; then
  printf 'Avalanche exited with A=%s, B=%s\n' "$status_a" "$status_b" >&2
  exit 1
fi

set_stage analysis
"$B2B_PYTHON" analysis/summarize.py "$run_dir/csv/validation_A.csv" "$run_dir/csv/validation_B.csv" \
  --events "$events" --geometry "$basis/geometry.txt" --output "$run_dir/summary.json" \
  --root "$run_dir/root/validation.root"
printf '{"status":"completed","scope":"single_electron_smoke_validation","events_per_side":%s}\n' "$events" > "$status_file"
printf 'Completed. Results: %s\n' "$run_dir"
