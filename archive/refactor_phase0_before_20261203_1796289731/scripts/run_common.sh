#!/usr/bin/env bash
# Sourced by the two run scripts.

project_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
transport_timeout="${B2B_TIMEOUT:-900}"
hv_a="${B2B_HV_A:-650}"
ed_a="${B2B_ED_A:-3500}"
hv_b="${B2B_HV_B:-700}"
ed_b="${B2B_ED_B:-1000}"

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
  export CMAKE_PREFIX_PATH="$garfield_install${CMAKE_PREFIX_PATH:+:$CMAKE_PREFIX_PATH}"
  for command_name in python3 root-config cmake c++ timeout; do command -v "$command_name"; done
  python3 --version
  root-config --version
  cmake --version
  c++ --version
  "$B2B_PYTHON" -c 'import ROOT; print("PyROOT", ROOT.gROOT.GetVersion())'
}

compose_working_field() {
  basis="${B2B_BASIS:-$project_dir/field/maps/B2B_3mm}"
  if [[ -z ${B2B_BASIS:-} && ! -d $basis ]]; then
    basis=/mnt/f/ANSYScleanWork/B2B_MM/fieldmaps/B2B_3mm
  fi
  case_dir="$run_dir/case"
  "$B2B_PYTHON" field/compose_field.py --basis "$basis" --output "$case_dir" \
    --hv-a "$hv_a" --ed-a "$ed_a" --hv-b "$hv_b" --ed-b "$ed_b" --verify --audit
}

build_simulation() {
  build_dir="$run_dir/build"
  cmake -S . -B "$build_dir" -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH="$CMAKE_PREFIX_PATH"
  cmake --build "$build_dir" --target check_field "$@" --parallel 2
}

check_field_map() {
  timeout 180s "$build_dir/bin/check_field" "$basis" "$case_dir/PRNSOL.lis" \
    "$run_dir/csv/field_probes.csv" "$ed_a" "$ed_b"
}
