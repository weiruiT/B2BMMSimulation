#!/usr/bin/env bash
# Source in a Bash session dedicated to the B2BMM project.
if [[ "${BASH_SOURCE[0]}" == "$0" ]]; then
  echo 'Source this script in Bash: source scripts/setup_xlab.sh' >&2
  exit 2
fi

export B2B_SOFTWARE_PREFIX="${B2B_SOFTWARE_PREFIX:-$HOME/software/b2bmm}"
export B2B_ROOT_PREFIX="${B2B_ROOT_PREFIX:-/opt/root/v6-28-06}"
root_setup="$B2B_ROOT_PREFIX/bin/thisroot.sh"
garfield_setup="$B2B_SOFTWARE_PREFIX/garfield/share/Garfield/setupGarfield.sh"
if [[ ! -r $root_setup || ! -r $garfield_setup ]]; then
  echo 'The selected ROOT or Garfield++ installation is incomplete.' >&2
  return 2
fi

# Avoid loading mixed ROOT libraries from a previously activated environment.
unset LD_LIBRARY_PATH PYTHONPATH ROOTSYS CMAKE_PREFIX_PATH CONDA_PREFIX
export PATH="/usr/bin:/bin:$PATH"
source "$root_setup" || return
source "$garfield_setup" || return
export B2B_PYTHON=/usr/bin/python3
export B2B_CONDA_ENV="$B2B_ROOT_PREFIX"
export B2B_SKIP_CONDA=1
export CMAKE_PREFIX_PATH="$GARFIELD_INSTALL:$B2B_ROOT_PREFIX"
export PYTHONPATH="$B2B_SOFTWARE_PREFIX/python${PYTHONPATH:+:$PYTHONPATH}"
export OPENBLAS_NUM_THREADS=1 PYTHONDONTWRITEBYTECODE=1
