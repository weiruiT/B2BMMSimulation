#!/usr/bin/env bash
# Offline only. Use the project's isolated PyROOT without inherited ROOT paths.
set -eo pipefail
cd "$(dirname "$0")/.."
if [[ -n ${B2B_PYTHON:-} ]]; then
  python_bin="$B2B_PYTHON"
else
  unset LD_LIBRARY_PATH PYTHONPATH ROOTSYS CMAKE_PREFIX_PATH
  source "$HOME/miniforge3/etc/profile.d/conda.sh"
  conda activate hep_env
  python_bin="$(command -v python)"
fi
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
"$python_bin" analysis/level1.py "$@"
