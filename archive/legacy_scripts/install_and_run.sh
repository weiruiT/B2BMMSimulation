#!/usr/bin/env bash
# Run this script from WSL. It preserves replaced source files before installing.
set -eo pipefail
source_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")/.." && pwd)"
target_dir="${B2B_PROJECT_ROOT:-$HOME/workplace/B2BMM_Simulation}"
receipt_dir="$(cd -- "$source_dir/../.." && pwd)/outputs/wsl_run"
mkdir -p "$receipt_dir"
run_id="$(date +%Y%m%d_%H%M%S)"
python3 - "$source_dir" "$target_dir" "$run_id" <<'PY'
from pathlib import Path
import shutil
import sys
source, target = [Path(s).resolve() for s in sys.argv[1:3]]
if target == Path('/') or target == Path.home() or target == source:
    raise SystemExit('Refusing unsafe or identical installation target')
target.mkdir(parents=True, exist_ok=True)
backup = target / 'backups' / sys.argv[3]
files = [p for p in source.rglob('*') if p.is_file() and not any(
    part in {'results', 'cases', 'build', '__pycache__', 'backups'} for part in p.relative_to(source).parts)]
for path in files:
    relative = path.relative_to(source)
    destination = target / relative
    if destination.is_symlink() or not destination.resolve().is_relative_to(target):
        raise SystemExit(f'Refusing symlink or path escape: {relative}')
    if destination.exists() and destination.read_bytes() == path.read_bytes():
        continue
    if destination.exists():
        preserved = backup / relative
        preserved.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(destination, preserved)
    destination.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(path, destination)
    print('Installed', relative)
print('Project:', target)
print('Replaced originals, if any:', backup)
PY
export B2B_RUN_ID="$run_id"
set +e
bash "$target_dir/scripts/run_validation.sh" > "$receipt_dir/launcher.log" 2>&1
run_exit=$?
set -e
if [ -d "$target_dir/results/$run_id" ]; then
  cp -a "$target_dir/results/$run_id" "$receipt_dir/"
fi
# Installed headers allow checking API compatibility against the actual local version.
if [ -f "$target_dir/results/$run_id/environment.sh" ]; then
  source "$target_dir/results/$run_id/environment.sh"
fi
header_root="${GARFIELD_INSTALL:-$HOME/workplace/garfieldpp/install}/include/Garfield"
mkdir -p "$receipt_dir/headers"
for header in Random.hh AvalancheMicroscopic.hh MediumMagboltz.hh; do
  if [ -f "$header_root/$header" ]; then cp "$header_root/$header" "$receipt_dir/headers/"; fi
done
cat "$receipt_dir/launcher.log"
printf '\nExit code: %s\nReviewable outputs: %s\n' "$run_exit" "$receipt_dir"
exit "$run_exit"
