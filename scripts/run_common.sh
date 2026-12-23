#!/usr/bin/env bash
# Sourced by the two run scripts.

project_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
# Load only validated data; the config parser, not Bash, interprets the file.
defaults_shell="$(python3 "$project_dir/config/defaults.py" --shell)"
eval "$defaults_shell"
transport_timeout="${B2B_TIMEOUT:-$default_TIMEOUT_S}"
hv_a="${B2B_HV_A:-$default_HV_A_V}"
ed_a="${B2B_ED_A:-$default_ED_A_V_PER_CM}"
hv_b="${B2B_HV_B:-$default_HV_B_V}"
ed_b="${B2B_ED_B:-$default_ED_B_V_PER_CM}"
output_level="${B2B_OUTPUT_LEVEL:-$default_OUTPUT_LEVEL}"

valid_positive_int32() {
  [[ $1 =~ ^[1-9][0-9]{0,9}$ ]] && (( 10#$1 <= 2147483647 ))
}

valid_seed() {
  [[ $1 =~ ^[1-9][0-9]{0,9}$ ]] && (( 10#$1 <= 4294967295 ))
}

snapshot_configuration() {
  mkdir -- "$run_dir/configuration"
  export B2B_DEFAULTS_FILE="$run_dir/configuration/defaults.env"
  export B2B_DEFAULTS_SOURCE="$defaults_source"
  export B2B_DEFAULTS_SOURCE_SHA256="$defaults_source_sha256"
  cp -- "$defaults_source" "$B2B_DEFAULTS_FILE"
  # A run uses one immutable copy for its generated C++ header and Python tools.
  # Detect a source change between initial parsing and snapshot creation.
  python3 - "$B2B_DEFAULTS_FILE" "$defaults_source_sha256" <<'PY'
import hashlib
from pathlib import Path
import sys
snapshot, expected = Path(sys.argv[1]), sys.argv[2]
if hashlib.sha256(snapshot.read_bytes()).hexdigest() != expected:
    raise SystemExit("Configuration changed during run initialization")
PY
}

prepare_environment() {
  python3 scripts/probe_environment.py --output "$run_dir/environment.json" --shell "$run_dir/environment.sh"
  source "$run_dir/environment.sh"
  if [[ -n $B2B_CONDA_SH && -z ${B2B_SKIP_CONDA:-} ]]; then
    source "$B2B_CONDA_SH"
    conda activate "$B2B_ENV_PREFIX"
  else
    export PATH="$B2B_ENV_PREFIX/bin:$PATH"
  fi
  local garfield_install="$GARFIELD_INSTALL"
  source "$B2B_GARFIELD_SETUP"
  export CMAKE_PREFIX_PATH="$garfield_install:$B2B_ENV_PREFIX${CMAKE_PREFIX_PATH:+:$CMAKE_PREFIX_PATH}"
  for command_name in python3 root-config cmake c++ timeout; do command -v "$command_name"; done
  python3 --version
  root-config --version
  cmake --version
  c++ --version
  "$B2B_PYTHON" -c 'import ROOT; print("PyROOT", ROOT.gROOT.GetVersion())'
}

resolve_basis() {
  local selected="${B2B_BASIS:-$project_dir/field/maps/B2B_3mm}"
  local legacy=/mnt/f/ANSYScleanWork/B2B_MM/fieldmaps/B2B_3mm
  if [[ -z ${B2B_BASIS:-} && ! -d $selected && -d $legacy ]]; then
    selected="$legacy"
  fi
  if [[ ! -f "$selected/geometry.txt" ]]; then
    echo "Missing reference geometry: $selected/geometry.txt (set B2B_BASIS)" >&2
    return 2
  fi
  printf '%s\n' "$selected"
}

compose_working_field() {
  basis="$(resolve_basis)"
  case_dir="$run_dir/case"
  "$B2B_PYTHON" field/compose_field.py --basis "$basis" --output "$case_dir" \
    --hv-a "$hv_a" --ed-a "$ed_a" --hv-b "$hv_b" --ed-b "$ed_b" --verify --audit
}

build_simulation() {
  build_dir="$run_dir/build"
  cmake -S . -B "$build_dir" -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH="${CMAKE_PREFIX_PATH//:/;}" \
    -DPython3_EXECUTABLE="$B2B_PYTHON" -DB2B_DEFAULTS_FILE="$B2B_DEFAULTS_FILE"
  cmake --build "$build_dir" --target check_field "$@" --parallel 2
}

check_field_map() {
  timeout 180s "$build_dir/bin/check_field" "$basis" "$case_dir/PRNSOL.lis" \
    "$run_dir/csv/field_probes.csv" --working-point "$hv_a" "$ed_a" "$hv_b" "$ed_b"
}
