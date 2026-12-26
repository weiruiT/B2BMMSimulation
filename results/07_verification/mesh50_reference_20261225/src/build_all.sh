#!/usr/bin/env bash
set -euo pipefail

[[ $# -eq 2 ]] || { echo "Usage: $0 REPO NEW_BIN_DIR" >&2; exit 2; }

repo=$(realpath -e -- "$1")
bin_dir=$(realpath -m -- "$2")
script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)

for script in build_transport.sh build_ion.sh build_shape.sh; do
  [[ -f "$script_dir/$script" ]] ||
    { echo "Missing build script: $script_dir/$script" >&2; exit 2; }
done
[[ ! -e $bin_dir && ! -L $bin_dir ]] ||
  { echo "Output directory already exists: $bin_dir" >&2; exit 2; }

bash "$script_dir/build_transport.sh" "$repo" "$bin_dir"
for binary in primary_heed muon_response field_pairs; do
  [[ -x "$bin_dir/$binary" ]] ||
    { echo "Missing built executable: $bin_dir/$binary" >&2; exit 1; }
done

bash "$script_dir/build_ion.sh" "$repo" "$bin_dir/ion_sensor"
[[ -x "$bin_dir/ion_sensor" ]] ||
  { echo "Missing built executable: $bin_dir/ion_sensor" >&2; exit 1; }

bash "$script_dir/build_shape.sh" "$repo" "$bin_dir/shape_sensor"
[[ -x "$bin_dir/shape_sensor" ]] ||
  { echo "Missing built executable: $bin_dir/shape_sensor" >&2; exit 1; }

printf 'Built in %s: primary_heed muon_response field_pairs ion_sensor shape_sensor\n' "$bin_dir"
