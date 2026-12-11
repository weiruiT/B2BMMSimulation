#!/usr/bin/env bash
set -eo pipefail
source "$(dirname -- "${BASH_SOURCE[0]}")/run_common.sh"
cd "$project_dir"
primary="${B2B_PRIMARY_RUN:?Set B2B_PRIMARY_RUN to a completed independent HEED batch}"
gas_run="${B2B_GAS_RUN:?Set B2B_GAS_RUN to a completed gas transport batch}"
primary="$(python3 config/result_paths.py resolve "$primary")"
gas_run="$(python3 config/result_paths.py resolve "$gas_run")"
run_id="${B2B_RUN_ID:-muon_$(date +%Y%m%d_%H%M%S)_$$}"
start="${B2B_MUON_START_EVENT:-0}"; events="${B2B_EVENTS:-2}"; seed="${B2B_MUON_SEED:-$default_SEED_A}"
sides="${B2B_ACTIVE_SIDES:-AB}"
# Phase 2 reference magnitudes are user-specified 760 V / 3500 V/cm.
hv_a="${B2B_HV_A:-760}"; hv_b="${B2B_HV_B:-760}"
ed_a="${B2B_ED_A:-3500}"; ed_b="${B2B_ED_B:-3500}"
case "$sides" in
  A) hv_b="${B2B_OFF_HV:-$default_OFF_HV_V}"; ed_b="${B2B_OFF_ED:-$default_OFF_ED_V_PER_CM}";;
  B) hv_a="${B2B_OFF_HV:-$default_OFF_HV_V}"; ed_a="${B2B_OFF_ED:-$default_OFF_ED_V_PER_CM}";;
  AB) ;; *) exit 2;;
esac
[[ $run_id =~ ^[a-zA-Z0-9][a-zA-Z0-9_.-]*$ && $start =~ ^[0-9]+$ ]] && valid_positive_int32 "$events" && valid_seed "$seed" || exit 2
run_dir="$(python3 config/result_paths.py new-run 05_muon_response "$run_id")"; mkdir -p -- "$(dirname -- "$run_dir")"; mkdir -- "$run_dir"; mkdir -- "$run_dir/logs" "$run_dir/csv" "$run_dir/root"
stage=configuration
trap 'code=$?; if [[ $code -ne 0 ]]; then printf "{\"status\":\"failed\",\"stage\":\"%s\",\"exit_code\":%d}\n" "$stage" "$code" > "$run_dir/run_status.json"; fi' EXIT
set_stage() { stage="$1"; printf '{"status":"running","stage":"%s"}\n' "$stage" > "$run_dir/run_status.json"; }
exec > >(tee "$run_dir/logs/pipeline.log") 2>&1
set_stage configuration; snapshot_configuration
set_stage environment; prepare_environment
set_stage compose; compose_working_field
set_stage build; build_simulation muon_response
set_stage check_field; check_field_map
ldd "$build_dir/bin/muon_response" > "$run_dir/logs/dynamic_libraries.txt"
set_stage source_validation
"$B2B_PYTHON" analysis/phase2_muon.py prepare "$run_dir" "$primary" "$gas_run" "$basis" "$start" "$events" "$sides" "$seed"
set_stage transport
timeout "${transport_timeout}s" "$build_dir/bin/muon_response" "$basis" "$case_dir/PRNSOL.lis" "$primary" "$run_dir" "$start" "$events" "$sides" "$seed"
set_stage analysis
"$B2B_PYTHON" analysis/phase2_muon.py analyze "$run_dir"
printf '{"status":"completed","scope":"muon_intrinsic_response","events":%s,"active_sides":"%s"}\n' "$events" "$sides" > "$run_dir/run_status.json"
