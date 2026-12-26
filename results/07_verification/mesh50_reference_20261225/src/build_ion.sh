#!/usr/bin/env bash
set -eo pipefail

xlab_root=/data/home/tongsr
root_prefix=/opt/root/v6-28-06
[[ $# -eq 2 ]] || { echo "Usage: $0 REPO NEW_BIN_PATH" >&2; exit 2; }

repo=$(realpath -e -- "$1")
bin_path=$(realpath -m -- "$2")
script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
src_file="$script_dir/ion_sensor.cc"

for path in "$repo" "$bin_path" "$script_dir" "$src_file"; do
  case "$path" in
    "$xlab_root"/*) ;;
    *) echo "Path outside $xlab_root: $path" >&2; exit 2 ;;
  esac
done
[[ -d $repo ]] || { echo "Repo is not a directory: $repo" >&2; exit 2; }
[[ -r $src_file ]] || { echo "Missing source: $src_file" >&2; exit 2; }
[[ ! -e $bin_path && ! -L $bin_path ]] || { echo "Output already exists: $bin_path" >&2; exit 2; }

bin_parent=$(dirname -- "$bin_path")
mkdir -p -- "$bin_parent"
bin_parent=$(realpath -e -- "$bin_parent")
case "$bin_parent" in
  "$xlab_root"/*) ;;
  *) echo "Output parent outside $xlab_root: $bin_parent" >&2; exit 2 ;;
esac
bin_path="$bin_parent/$(basename -- "$bin_path")"

tmp_dir=$(mktemp -d "$bin_parent/.build_ion.XXXXXX")
trap 'rm -rf -- "$tmp_dir"' EXIT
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
engine_src="$engine/src"
generated="$engine/build/generated"
for input in "$repo/scripts/setup_xlab.sh" "$engine_src/Simulation.hh" \
  "$generated/Defaults.hh" "$src_file"; do
  [[ -r $input ]] || { echo "Missing input: $input" >&2; exit 2; }
done

read -ra root_cflags <<< "$(root-config --cflags)"
read -ra root_libs <<< "$(root-config --libs)"
cflags=(-std=c++17 -O2 -Wall -Wextra -Wpedantic "${root_cflags[@]}"
  -I"$engine_src" -I"$generated" -I"$garfield/include")
libs=(-L"$garfield/lib" -Wl,-rpath,"$garfield/lib"
  -Wl,--start-group -lGarfield -lGarfieldRandom -lHeed -lMagboltz -Wl,--end-group
  "${root_libs[@]}" -pthread)

g++ "${cflags[@]}" "$src_file" -o "$tmp_dir/ion_sensor" "${libs[@]}"
mv -- "$tmp_dir/ion_sensor" "$bin_path"
printf 'Built %s\n' "$bin_path"
