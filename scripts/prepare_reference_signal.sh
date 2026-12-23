#!/usr/bin/env bash
# Keep the SHA-locked intrinsic campaign sources unchanged. Build and run
# signal jobs in a separate, new source directory, never in a production run.
set -euo pipefail
cd "$(dirname "$0")/.."
dest=${1:?Pass a new directory relative to the project or an absolute path}
mkdir -- "$dest"
mkdir "$dest/field"
cp CMakeLists.txt "$dest/"
cp -R src tests config analysis scripts "$dest/"
cp field/*.py "$dest/field/"
cp signal/*.cc signal/*.hh "$dest/src/"
cp signal/run_induced_signal.sh "$dest/scripts/"
patch --batch --fuzz=0 -d "$dest" -p1 < signal/reference_signal.patch
grep -q 'signal->record' "$dest/src/muon_response.cc"
grep -q 'signal->record' "$dest/src/single_electron.cc"
echo "Reference signal sources prepared in $dest"
