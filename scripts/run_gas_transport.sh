#!/usr/bin/env bash
# Independent macroscopic Magboltz scan. An explicit list needs no field map;
# otherwise derive the range from the current validated detector working point.
set -eo pipefail
source "$(dirname -- "${BASH_SOURCE[0]}")/run_common.sh"
cd "$project_dir"
run_id="${B2B_RUN_ID:-gas_$(date +%Y%m%d_%H%M%S)_$$}"
collision_units="${B2B_MAGBOLTZ_COLLISIONS:-1}"
if [[ ! $run_id =~ ^[a-zA-Z0-9][a-zA-Z0-9_.-]*$ ]] ||
   ! valid_positive_int32 "$collision_units" || ! valid_positive_int32 "$transport_timeout"; then
  echo 'Invalid run ID, collision units, or timeout' >&2
  exit 2
fi

run_dir="$(python3 config/result_paths.py new-run 02_gas_transport "$run_id")"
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
if [[ -z ${B2B_GAS_FIELDS:-} ]]; then
  set_stage compose
  compose_working_field
fi

set_stage build
build_simulation gas_transport

set_stage scan_plan
if [[ -n ${B2B_GAS_FIELDS:-} ]]; then
  plan_args=(--fields "$B2B_GAS_FIELDS")
else
  check_field_map
  plan_args=(--field-validation "$run_dir/csv/field_runtime_validation.json")
fi
scan_fields_text="$("$B2B_PYTHON" analysis/gas_transport.py plan "${plan_args[@]}" \
  --collisions "$collision_units" --output "$run_dir/gas_scan_plan.json")"
read -r -a scan_fields <<< "$scan_fields_text"
printf 'Electric field scan (V/cm): %s\n' "$scan_fields_text"
# A separately built, opt-in diagnostic library is used ONLY for this gas
# process. The default remains the installed Magboltz, and its provenance is
# recorded even in failed runs. Do not change the installed Garfield++ setup.
gas_env=()
if [[ -n ${B2B_MAGBOLTZ_LOCAL_LIB:-} ]]; then
  export B2B_MAGBOLTZ_LOCAL_LIB="$(python3 config/result_paths.py resolve "$B2B_MAGBOLTZ_LOCAL_LIB")"
  [[ $(basename -- "$B2B_MAGBOLTZ_LOCAL_LIB") == libMagboltz.so.11 ]] || exit 2
  # Garfield's installed ELF has a legacy RPATH, so LD_LIBRARY_PATH alone
  # may still resolve the original. Preload only for this process, using the
  # same SONAME, and verify the actual loader resolution before computation.
  gas_env=(env "LD_PRELOAD=$B2B_MAGBOLTZ_LOCAL_LIB${LD_PRELOAD:+:$LD_PRELOAD}")
fi
"${gas_env[@]}" ldd "$build_dir/bin/gas_transport" > "$run_dir/logs/gas_dynamic_libraries.txt"
"$B2B_PYTHON" analysis/gas_transport.py metadata --run "$run_dir"

set_stage magboltz
"${gas_env[@]}" timeout "${transport_timeout}s" "$build_dir/bin/gas_transport" "$run_dir/csv/gas_transport.csv" \
  "$collision_units" "${scan_fields[@]}"

set_stage analysis
"$B2B_PYTHON" analysis/gas_transport.py archive --run "$run_dir"
printf '{"status":"completed","scope":"macroscopic_uniform_field_gas_transport","points":%s}\n' \
  "${#scan_fields[@]}" > "$status_file"
printf 'Completed. Results: %s\n' "$run_dir"
