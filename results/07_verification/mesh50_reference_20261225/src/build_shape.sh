#!/usr/bin/env bash
set -eo pipefail

xlab_root=/data/home/tongsr
root_prefix=/opt/root/v6-28-06
[[ $# -eq 2 ]] || { echo "Usage: $0 REPO NEW_BIN_PATH" >&2; exit 2; }

repo=$(realpath -e -- "$1")
bin_path=$(realpath -m -- "$2")
script_dir=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
source_file="$script_dir/shape_sensor.cc"
setup_file="$repo/scripts/setup_xlab.sh"

for path in "$repo" "$bin_path" "$script_dir" "$source_file"; do
  case "$path" in
    "$xlab_root"/*) ;;
    *) echo "Path outside $xlab_root: $path" >&2; exit 2 ;;
  esac
done
[[ -d $repo ]] || { echo "Repository not found: $repo" >&2; exit 2; }
[[ -r $setup_file ]] || { echo "Missing setup script: $setup_file" >&2; exit 2; }
[[ -r $source_file ]] || { echo "Missing source file: $source_file" >&2; exit 2; }
[[ ! -e $bin_path && ! -L $bin_path ]] ||
  { echo "Output already exists: $bin_path" >&2; exit 2; }

bin_dir=$(dirname -- "$bin_path")
mkdir -p -- "$bin_dir"
tmp_dir=$(mktemp -d "$bin_dir/.shape_build.XXXXXX")
out_tmp="$bin_dir/.shape_sensor.$$"
trap 'rm -rf -- "$tmp_dir" "$out_tmp"' EXIT

export HOME="$xlab_root"
export TMPDIR="$tmp_dir" TMP="$tmp_dir" TEMP="$tmp_dir"
export B2B_SOFTWARE_PREFIX="$xlab_root/software/b2bmm"
export B2B_ROOT_PREFIX="$root_prefix"

source "$setup_file"
: "${GARFIELD_INSTALL:?Garfield++ environment did not set GARFIELD_INSTALL}"
garfield=$(realpath -e -- "$GARFIELD_INSTALL")
case "$garfield" in
  "$xlab_root"/*) ;;
  *) echo "Garfield++ install outside $xlab_root: $garfield" >&2; exit 2 ;;
esac
[[ -d "$garfield/include/Garfield" && -d "$garfield/lib" ]] ||
  { echo "Incomplete Garfield++ install: $garfield" >&2; exit 2; }

read -ra root_cflags <<< "$(root-config --cflags)"
read -ra root_libs <<< "$(root-config --libs)"
root_lib_dir=$(root-config --libdir)
cflags=(-std=c++17 -O2 -Wall -Wextra -Wpedantic "${root_cflags[@]}"
  -I"$garfield/include")
libs=(-Wl,--disable-new-dtags -L"$garfield/lib" -Wl,-rpath,"$garfield/lib"
  -Wl,-rpath,"$root_lib_dir"
  -Wl,--start-group -lGarfield -lGarfieldRandom -lHeed -lMagboltz
  -Wl,--end-group "${root_libs[@]}" -pthread)

g++ "${cflags[@]}" "$source_file" -o "$out_tmp" "${libs[@]}"
[[ ! -e $bin_path && ! -L $bin_path ]] ||
  { echo "Output already exists: $bin_path" >&2; exit 2; }
mv -- "$out_tmp" "$bin_path"
printf 'Built %s from %s\n' "$bin_path" "$source_file"
