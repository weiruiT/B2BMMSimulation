#!/usr/bin/env bash
set -eo pipefail

source "$(dirname -- "${BASH_SOURCE[0]}")/run_common.sh"
cd "$project_dir"

run_id="${B2B_RUN_ID:-heed_$(date +%Y%m%d_%H%M%S)_$$}"
events="${B2B_EVENTS:-$default_HEED_EVENTS}"
particle="${B2B_PARTICLE:-$default_HEED_PARTICLE}"
momentum="${B2B_MOMENTUM_EV:-$default_HEED_MOMENTUM_EV_C}"
seed="${B2B_HEED_SEED:-$default_HEED_SEED}"
mode="${B2B_HEED_MODE:-$default_HEED_MODE}"

if [[ ! $run_id =~ ^[a-zA-Z0-9][a-zA-Z0-9_.-]*$ ]]; then
  echo 'B2B_RUN_ID must be a single name beginning with a letter or digit.' >&2
  exit 2
fi
if ! valid_positive_int32 "$events" || ! valid_positive_int32 "$transport_timeout" || ! valid_seed "$seed"; then
  echo 'B2B_EVENTS/B2B_TIMEOUT must be positive 32-bit integers; seed must fit unsigned 32-bit.' >&2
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
if [[ $output_level != standard ]]; then
  echo 'B2B_OUTPUT_LEVEL currently supports standard only.' >&2
  exit 2
fi

if [[ $mode == ionization ]]; then
  category=04_primary_ionisation
else
  category=05_muon_response
fi
run_dir="$(python3 config/result_paths.py new-run "$category" "$run_id")"
mkdir -p -- "$(dirname -- "$run_dir")"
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
set_stage configuration
trap finish_run EXIT
mkdir -- "$run_dir/logs" "$run_dir/csv" "$run_dir/root"
exec > >(tee "$run_dir/logs/pipeline.log") 2>&1
printf 'Project: %s\nRun directory: %s\n' "$project_dir" "$run_dir"

snapshot_configuration
set_stage environment
prepare_environment
set_stage compose
compose_working_field

set_stage build
build_simulation heed_track

"$B2B_PYTHON" - "$run_dir" "$events" "$particle" "$momentum" "$seed" "$mode" "$transport_timeout" <<'PY'
import hashlib
import json
import os
from pathlib import Path
import sys
from config.defaults import read_defaults

run_dir, events, particle, momentum, seed, transport_mode, timeout = sys.argv[1:]
run = Path(run_dir)
defaults = read_defaults()
sources = (
    "CMakeLists.txt", "src/Simulation.hh", "src/check_field.cc", "src/heed_track.cc",
    "field/compose_field.py", "scripts/probe_environment.py", "scripts/run_common.sh",
    "scripts/run_heed_validation.sh", "analysis/summarize_heed.py", "config/defaults.py", "config/result_paths.py", "config/defaults.env",
)
metadata = {
    "scope": "paired_track_heed_smoke_validation",
    "transport_mode": transport_mode,
    "events_requested": int(events),
    "particle": particle,
    "momentum_eV_c": float(momentum),
    "seed": int(seed),
    "timeout_s": int(timeout),
    "output_level": "standard",
    "configuration": {
        "source": os.environ["B2B_DEFAULTS_SOURCE"],
        "source_sha256": os.environ["B2B_DEFAULTS_SOURCE_SHA256"],
        "snapshot": "configuration/defaults.env",
        "snapshot_sha256": hashlib.sha256(Path(os.environ["B2B_DEFAULTS_FILE"]).read_bytes()).hexdigest(),
        "defaults": defaults,
        "generated_cpp_sha256": hashlib.sha256((run / "build/generated/Defaults.hh").read_bytes()).hexdigest(),
    },
    "gas": {"composition_percent": {name: defaults[f"GAS_{name.upper()}_PERCENT"] for name in ("Ar", "CO2", "CF4")},
            "temperature_K": defaults["GAS_TEMPERATURE_K"], "pressure_Torr": defaults["GAS_PRESSURE_TORR"],
            "penning_enabled": bool(defaults["PENNING_ENABLED"]),
            "collision_table_initial_max_energy_eV": defaults["COLLISION_TABLE_MAX_ENERGY_EV"]},
    "initial_electron_energy_eV": defaults["INITIAL_ELECTRON_ENERGY_EV"],
    "collection_tolerance_um": defaults["COLLECTION_TOLERANCE_UM"],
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
