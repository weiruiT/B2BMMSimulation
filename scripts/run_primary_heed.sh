#!/usr/bin/env bash
# Independent gas-slab HEED study: no ANSYS potential or avalanche required.
set -eo pipefail
source "$(dirname -- "${BASH_SOURCE[0]}")/run_common.sh"
cd "$project_dir"
run_id="${B2B_RUN_ID:-primary_$(date +%Y%m%d_%H%M%S)_$$}"
events="${B2B_EVENTS:-10000}"
seed="${B2B_HEED_SEED:-$default_HEED_SEED}"
momentum="${B2B_MOMENTUM_EV:-$default_HEED_MOMENTUM_EV_C}"
particle="${B2B_PRIMARY_PARTICLE:-$default_HEED_PARTICLE}"
case "$particle" in muon|mu-|mu+|pi-|pi+) ;; *) echo 'Use muon, mu-, mu+, pi- or pi+ (explicit pion charge)' >&2; exit 2;; esac
export B2B_PRIMARY_PARTICLE="$particle"
sides="${B2B_PRIMARY_SIDES:-AB}"
theta="${B2B_THETA_DEG:-0}"
phi="${B2B_PHI_DEG:-0}"
basis="${B2B_BASIS:-$project_dir/field/maps/B2B_3mm}"
if [[ -z ${B2B_BASIS:-} && ! -d $basis ]]; then basis=/mnt/f/ANSYScleanWork/B2B_MM/fieldmaps/B2B_3mm; fi
read -r pitch gapamp_a gapamp_b < "$basis/geometry.txt"
# Read default gas slab lengths from the actual reference map, not a second
# independent set of detector dimensions.
read -r gap_a gap_b pcb < <(sed -n '2p' "$basis/geometry.txt")
gap_a="${B2B_PRIMARY_GAP_A_MM:-$gap_a}"
gap_b="${B2B_PRIMARY_GAP_B_MM:-$gap_b}"
position=()
if [[ -n ${B2B_PRIMARY_X_CM:-} || -n ${B2B_PRIMARY_Y_CM:-} ]]; then
  [[ -n ${B2B_PRIMARY_X_CM:-} && -n ${B2B_PRIMARY_Y_CM:-} ]] || { echo 'Specify both anchor coordinates.' >&2; exit 2; }
  position=("$B2B_PRIMARY_X_CM" "$B2B_PRIMARY_Y_CM")
fi
[[ $run_id =~ ^[a-zA-Z0-9][a-zA-Z0-9_.-]*$ ]] && valid_positive_int32 "$events" && valid_seed "$seed" || exit 2
run_dir="$(python3 config/result_paths.py new-run 04_primary_ionisation "$run_id")"
mkdir -p -- "$(dirname -- "$run_dir")"
mkdir -- "$run_dir"
mkdir -- "$run_dir/logs" "$run_dir/csv" "$run_dir/root"
stage=configuration
trap 'code=$?; if [[ $code -ne 0 ]]; then printf "{\"status\":\"failed\",\"stage\":\"%s\",\"exit_code\":%d}\n" "$stage" "$code" > "$run_dir/run_status.json"; fi' EXIT
set_stage() { stage="$1"; printf '{"status":"running","stage":"%s"}\n' "$stage" > "$run_dir/run_status.json"; }
exec > >(tee "$run_dir/logs/pipeline.log") 2>&1
set_stage configuration
snapshot_configuration
set_stage environment
prepare_environment
set_stage build
build_simulation primary_heed
ldd "$build_dir/bin/primary_heed" > "$run_dir/logs/dynamic_libraries.txt"
"$B2B_PYTHON" - "$run_dir" "$basis" "$events" "$seed" "$momentum" "$sides" "$gap_a" "$gap_b" "$theta" "$phi" "${position[@]}" <<'PY'
import hashlib,json,sys,os
from pathlib import Path
from config.defaults import read_defaults
run,basis,*args=sys.argv[1:]; run=Path(run); basis=Path(basis).resolve(strict=True)
sha=lambda p:hashlib.sha256(Path(p).read_bytes()).hexdigest()
d=read_defaults()
metadata={"run_id":run.name,"scope":"independent_Heed_gas_slabs","reference_basis":str(basis),"reference_geometry_sha256":sha(basis/"geometry.txt"),"configuration":{"snapshot":"configuration/defaults.env","snapshot_sha256":sha(run/"configuration/defaults.env"),"defaults":d},"arguments":args,"particle_request":os.environ["B2B_PRIMARY_PARTICLE"],"gas":{"composition_percent":{g:d[f"GAS_{g.upper()}_PERCENT"] for g in ("Ar","CO2","CF4")},"temperature_K":d["GAS_TEMPERATURE_K"],"pressure_Torr":d["GAS_PRESSURE_TORR"],"penning_enabled":False},"source_sha256":{p:sha(p) for p in ("src/PrimaryIonisation.hh","src/primary_heed.cc","src/Simulation.hh","scripts/run_primary_heed.sh","config/defaults.py", "config/result_paths.py","analysis/phase2_primary.py","analysis/phase2_common.py","CMakeLists.txt")},"executable_sha256":sha(run/"build/bin/primary_heed"),"approximation":"Independent finite gas slabs; same prescribed incident-particle line and clock; no solid interactions. Gap override is gas-only."}
(run/"run_parameters.json").write_text(json.dumps(metadata,indent=2)+"\n")
PY
set_stage primary
timeout "${transport_timeout}s" "$build_dir/bin/primary_heed" "$basis" "$events" "$run_dir" "$momentum" "$seed" "$sides" "$gap_a" "$gap_b" "$theta" "$phi" "${position[@]}"
set_stage analysis
"$B2B_PYTHON" analysis/phase2_primary.py "$run_dir"
printf '{"status":"completed","scope":"independent_Heed_gas_slabs","events":%s}\n' "$events" > "$run_dir/run_status.json"
printf 'Completed. Results: %s\n' "$run_dir"
