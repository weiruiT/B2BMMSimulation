#!/usr/bin/env bash
set -eo pipefail

xlab_root=/data/home/tongsr
root_prefix=/opt/root/v6-28-06
[[ $# -eq 2 ]] || { echo "Usage: $0 REPO NEW_BIN_DIR" >&2; exit 2; }

repo=$(realpath -e -- "$1")
bin_dir=$(realpath -m -- "$2")
script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
field_pairs="$script_dir/field_pairs.cc"
ion_patch="$script_dir/muon_avalanche_ions.patch"

for path in "$repo" "$bin_dir" "$field_pairs" "$ion_patch"; do
  case "$path" in
    "$xlab_root"/*) ;;
    *) echo "Path outside $xlab_root: $path" >&2; exit 2 ;;
  esac
done
[[ ! -e $bin_dir && ! -L $bin_dir ]] || { echo "Output directory already exists: $bin_dir" >&2; exit 2; }
command -v patch >/dev/null || { echo "Missing patch utility" >&2; exit 2; }
mkdir -p -- "$bin_dir"

tmp_dir="$bin_dir/.tmp"
mkdir -- "$tmp_dir"
trap 'rm -rf -- "$tmp_dir" 2>/dev/null || true' EXIT
export HOME="$xlab_root"
export TMPDIR="$tmp_dir" TMP="$tmp_dir" TEMP="$tmp_dir"
export B2B_SOFTWARE_PREFIX="$xlab_root/software/b2bmm"
export B2B_ROOT_PREFIX="$root_prefix"

source "$repo/scripts/setup_xlab.sh"
: "${GARFIELD_INSTALL:?Garfield++ environment did not set GARFIELD_INSTALL}"
garfield=$(realpath -e -- "$GARFIELD_INSTALL")
case "$garfield" in
  "$xlab_root"/*) ;;
  *) echo "Garfield++ install outside $xlab_root: $garfield" >&2; exit 2 ;;
esac
[[ -d "$garfield/include/Garfield" && -d "$garfield/lib" ]] ||
  { echo "Incomplete Garfield++ install: $garfield" >&2; exit 2; }

engine="$repo/build-mesh50-library-engine"
src="$engine/src"
generated="$engine/build/generated"
for input in "$repo/scripts/setup_xlab.sh" "$src/Simulation.hh" \
  "$src/ElectronTransport.hh" "$src/InducedSignal.hh" "$src/primary_heed.cc" \
  "$src/muon_response.cc" "$generated/Defaults.hh" "$field_pairs" "$ion_patch"; do
  [[ -r $input ]] || { echo "Missing input: $input" >&2; exit 2; }
done

patched_src="$tmp_dir/src"
mkdir -- "$patched_src"
cp -a -- "$src/." "$patched_src/"
patch --batch --forward -p1 -d "$patched_src" --input "$ion_patch"
if cmp -s -- "$src/muon_response.cc" "$patched_src/muon_response.cc"; then
  echo "Ion birth patch did not modify muon_response.cc" >&2
  exit 2
fi

read -ra root_cflags <<< "$(root-config --cflags)"
read -ra root_libs <<< "$(root-config --libs)"
cflags=(-std=c++17 -O2 -Wall -Wextra -Wpedantic "${root_cflags[@]}"
  -I"$src" -I"$generated" -I"$garfield/include")
transport_cflags=(-std=c++17 -O2 -Wall -Wextra -Wpedantic "${root_cflags[@]}"
  -I"$patched_src" -I"$generated" -I"$garfield/include")
libs=(-L"$garfield/lib" -Wl,-rpath,"$garfield/lib"
  -Wl,--start-group -lGarfield -lGarfieldRandom -lHeed -lMagboltz -Wl,--end-group
  "${root_libs[@]}" -pthread)

g++ "${cflags[@]}" "$src/primary_heed.cc" -o "$bin_dir/primary_heed" "${libs[@]}"
g++ "${transport_cflags[@]}" "$patched_src/muon_response.cc" -o "$bin_dir/muon_response" "${libs[@]}"
g++ "${cflags[@]}" "$field_pairs" -o "$bin_dir/field_pairs" "${libs[@]}"
for binary in primary_heed muon_response field_pairs; do
  [[ -x "$bin_dir/$binary" ]] || { echo "Build output missing: $bin_dir/$binary" >&2; exit 2; }
done
printf 'Built in %s: primary_heed muon_response field_pairs\n' "$bin_dir"
