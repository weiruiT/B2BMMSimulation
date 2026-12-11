#!/usr/bin/env bash
set -eo pipefail
source "$(dirname -- "${BASH_SOURCE[0]}")/run_common.sh"
cd "$project_dir"
run_id="${B2B_RUN_ID:-$(date +%Y%m%d_%H%M%S)_$$}"
events="${B2B_EVENTS:-$default_EVENTS}"
start_mode="${B2B_START_MODE:-$default_START_MODE}"
seed_a="${B2B_SEED_A:-$default_SEED_A}"
seed_b="${B2B_SEED_B:-$default_SEED_B}"
active_sides="${B2B_ACTIVE_SIDES:-$default_ACTIVE_SIDES}"
off_hv="${B2B_OFF_HV:-$default_OFF_HV_V}"
off_ed="${B2B_OFF_ED:-$default_OFF_ED_V_PER_CM}"
drift_fraction="${B2B_DRIFT_FRACTION:-$default_DRIFT_FRACTION}"
if [[ ! $run_id =~ ^[a-zA-Z0-9][a-zA-Z0-9_.-]*$ ]]; then
  echo 'B2B_RUN_ID must be a single name beginning with a letter or digit.' >&2
  exit 2
fi
if ! valid_positive_int32 "$events" || ! valid_positive_int32 "$transport_timeout" ||
   ! valid_seed "$seed_a" || ! valid_seed "$seed_b"; then
  echo 'B2B_EVENTS/B2B_TIMEOUT must be positive 32-bit integers; seeds must fit unsigned 32-bit.' >&2
  exit 2
fi
case "$start_mode" in
  mid_drift|drift|mesh|amp_entry|depth) ;;
  *) echo 'B2B_START_MODE must be mid_drift, drift, mesh, amp_entry or depth.' >&2; exit 2 ;;
esac
case "$output_level" in
  summary|standard|debug) ;;
  *) echo 'B2B_OUTPUT_LEVEL must be summary, standard or debug.' >&2; exit 2 ;;
esac
case "$active_sides" in
  AB) ;;
  A) hv_b="$off_hv"; ed_b="$off_ed" ;;
  B) hv_a="$off_hv"; ed_a="$off_ed" ;;
  *) echo 'B2B_ACTIVE_SIDES must be A, B or AB.' >&2; exit 2 ;;
esac
if ! python3 - "$drift_fraction" "$off_hv" "$off_ed" "$hv_a" "$ed_a" "$hv_b" "$ed_b" <<'PY'
import math
import sys
try:
    fraction, *voltage_and_fields = map(float, sys.argv[1:])
    ok = 0 < fraction < 1 and all(math.isfinite(v) and v >= 0 for v in voltage_and_fields)
except ValueError:
    ok = False
raise SystemExit(0 if ok else 2)
PY
then
  echo 'Depth fraction must be between 0 and 1 (exclusive); field magnitudes must be finite and nonnegative.' >&2
  exit 2
fi

if [[ -n ${B2B_SCAN_ID:-} ]]; then
  run_dir="$(python3 config/result_paths.py new-run 03_single_electron "$run_id" --scan-id "$B2B_SCAN_ID")"
else
  run_dir="$(python3 config/result_paths.py new-run 03_single_electron "$run_id")"
fi
mkdir -p -- "$(dirname -- "$run_dir")"
mkdir -- "$run_dir"
status_file="$run_dir/run_status.json"
set_stage() {
  run_stage="$1"
  printf '{"status":"running","stage":"%s"}\n' "$run_stage" > "$status_file"
}
set_stage configuration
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

snapshot_configuration
set_stage environment
prepare_environment
set_stage compose
compose_working_field

set_stage build
build_simulation single_electron
"$B2B_PYTHON" - "$run_dir" "$events" "$start_mode" "$transport_timeout" "$seed_a" "$seed_b" "$output_level" \
  "$active_sides" "$off_hv" "$off_ed" "$drift_fraction" <<'PY'
import hashlib
import json
import os
from pathlib import Path
import sys
from config.defaults import read_defaults

target, events, start_mode, transport_timeout, seed_a, seed_b, output_level, active_sides, off_hv, off_ed, drift_fraction = sys.argv[1:]
run = Path(target)
defaults = read_defaults()
sources = ["CMakeLists.txt", *(str(p) for p in sorted(Path("src").glob("*.hh"))), "src/check_field.cc", "src/single_electron.cc",
           "field/compose_field.py", "scripts/probe_environment.py", "scripts/run_common.sh",
           "scripts/run_validation.sh", "analysis/summarize.py", "config/defaults.py", "config/result_paths.py", "config/defaults.env"]
if os.environ.get("B2B_PHASE2_DIAGNOSTICS") == "1":
    sources += ["analysis/phase2_single.py", "analysis/phase2_common.py"]
metadata = {
    "run_id": run.name,
    "events_per_side": int(events),
    "active_sides": active_sides,
    "simulation_sides": list(active_sides),
    "inactive_side_boundary": {
        "applied_to": [side for side in "AB" if side not in active_sides],
        "hv_V": float(off_hv), "edrift_V_cm": float(off_ed),
    },
    "start_mode": start_mode,
    "drift_fraction": float(drift_fraction) if start_mode == "depth" else None,
    "drift_fraction_definition": "local distance from mesh outer surface / drift gap",
    "mesh_plane_offset_um": defaults["MESH_PLANE_OFFSET_UM"],
    "phase2_diagnostics": os.environ.get("B2B_PHASE2_DIAGNOSTICS") == "1",
    "trajectory_observation": {
        "method": "native CPU Normal pre-step callback with exact seed-state partition and native endpoint",
        "crossing_time": "first forward sign-change bracket, linear interpolation; intra-step excursions unresolved",
        "native_drift_line_storage": False,
        "primary_identity": "single injected electron, native seed-processing order plus state/chronology checks",
        "mesh_loss": "inferred from -5 and coplanar wire geometry; no explicit material ID",
    },
    "output_level": output_level,
    "initial_electron_energy_eV": defaults["INITIAL_ELECTRON_ENERGY_EV"],
    "initial_electron_direction": "isotropic (Garfield++ zero direction vector)",
    "timeout_per_side_s": int(transport_timeout),
    "seeds": {"A": int(seed_a), "B": int(seed_b)},
    "random_engines": {"positions": "std::mt19937_64", "collisions": "Garfield::RandomEngineSTL"},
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
    "collection_tolerance_um": defaults["COLLECTION_TOLERANCE_UM"],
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
  local injection_args=()
  if [[ $start_mode == depth ]]; then injection_args=("$drift_fraction"); fi
  timeout "${transport_timeout}s" "$build_dir/bin/single_electron" "$basis" "$case_dir/PRNSOL.lis" \
    "$side" "$events" "$run_dir/csv/validation_${side}.csv" "$seed" "$start_mode" "$output_level" "${injection_args[@]}" \
    2>&1 | tee "$run_dir/logs/avalanche_${side}.log"
}
pids=()
sides=()
csv_paths=()
for side in A B; do
  [[ $active_sides == *"$side"* ]] || continue
  if [[ $side == A ]]; then seed="$seed_a"; else seed="$seed_b"; fi
  run_side "$side" "$seed" &
  pids+=("$!")
  sides+=("$side")
  csv_paths+=("$run_dir/csv/validation_${side}.csv")
done
failed=0
for i in "${!pids[@]}"; do
  status=0
  wait "${pids[$i]}" || status=$?
  if [[ $status -ne 0 ]]; then
    printf 'Avalanche side %s exited with %s\n' "${sides[$i]}" "$status" >&2
    failed=1
  fi
done
[[ $failed -eq 0 ]] || exit 1

set_stage analysis
"$B2B_PYTHON" analysis/summarize.py "${csv_paths[@]}" \
  --events "$events" --geometry "$basis/geometry.txt" --output "$run_dir/summary.json" \
  --root "$run_dir/root/validation.root" --output-level "$output_level" --run-parameters "$run_dir/run_parameters.json"
if [[ ${B2B_PHASE2_DIAGNOSTICS:-0} == 1 ]]; then
  set_stage phase2_diagnostics
  "$B2B_PYTHON" analysis/phase2_single.py "$run_dir"
fi
printf '{"status":"completed","scope":"single_electron_smoke_validation","active_sides":"%s","events_per_side":%s,"output_level":"%s"}\n' \
  "$active_sides" "$events" "$output_level" > "$status_file"
printf 'Completed. Results: %s\n' "$run_dir"
