#!/usr/bin/env bash
# Offline only. Use the project's isolated PyROOT without inherited ROOT paths.
set -eo pipefail
cd "$(dirname "$0")/.."
unset LD_LIBRARY_PATH PYTHONPATH ROOTSYS CMAKE_PREFIX_PATH
source "$HOME/miniforge3/etc/profile.d/conda.sh"
conda activate hep_env
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
python analysis/level1.py "$@"
