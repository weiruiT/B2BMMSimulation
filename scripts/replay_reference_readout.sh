#!/usr/bin/env bash
# No transport. Reuse three archived, low-multiplicity pi- trajectories.
set -euo pipefail
cd "$(dirname "$0")/.."
out=${1:?Pass a fresh output directory}
v=results/07_verification/iteration3_signal_20261210
p=$v/checkout/results/05_muon_response
runs=("$p/iteration3_signal_pi_e431_20261210" "$p/iteration3_binned_pi_e1059_20261210"
      "$p/iteration3_signal_pi_e5464_20261210")
mkdir -- "$out"
export OPENBLAS_NUM_THREADS=1
python analysis/iteration3_signal.py --particle "${runs[@]}" --weighting "$v/weighting" \
    --plate "$v/plate" --event-id 431 --output "$out/particles"
python analysis/reference_waveforms.py build --runs "${runs[@]}" --weighting "$v/weighting" \
    --output "$out/pilot.npz"
python analysis/reference_waveforms.py draw "$out/pilot.npz" --output "$out/draws" \
    --particle pi- --momentum 350 --theta 0 --phi 0 --seed 20261213 --draws 32
PYTHONPATH=analysis python - "$v" "$out" <<'PY'
from pathlib import Path
import sys
import numpy as np
from reference_waveforms import ELECTRON, ReferenceLibrary
from phase2_common import rows, write_json

archive, out = map(Path, sys.argv[1:])
bank = ReferenceLibrary(out/"pilot.npz")
ids, times, wave = bank.draw("pi-",350,0,0,32,20261213,phase_ns=0.)
if set(ids) != {431,1059,5464}:
    raise ValueError("Replay did not cover all three particle histories")
checks = {}
for folder in (archive/"signal_comparison", out/"particles"):
    expected = {(int(r["event"]),r["cohort"],int(r["bin"])): (float(r["t_ns"]),float(r["response_norm"]))
                for r in rows(folder/"sampled.csv")
                if r["model"] == ELECTRON and r["cohort"].startswith("particle_")}
    if len(expected) != 3*3*16:
        raise ValueError("Missing particle samples")
    errors = []
    for (event, cohort, index), (time, value) in expected.items():
        pick = ids == event
        np.testing.assert_array_equal(times[pick,index],time)
        side = ("particle_A","particle_B","particle_AB").index(cohort)
        errors.extend(abs(wave[pick,side,index]-value))
    np.testing.assert_allclose(errors, 0., atol=1e-10, rtol=0)
    checks[folder.name] = dict(unique_samples=len(expected), max_abs_norm=float(max(errors)))
write_json(out/"replay.json", checks)
print(checks)
PY
# Minimal NumPy-only runtime. Keep a copy of the exact sampler alongside the bank.
cp analysis/{electronics_response,reference_waveforms}.py "$out/"
(
    cd "$out"
    sha256sum pilot.npz electronics_response.py reference_waveforms.py > SHA256SUMS
    python - <<'PY'
from pathlib import Path
from reference_waveforms import ReferenceLibrary
ids, times, signals = ReferenceLibrary(Path("pilot.npz")).draw("pi-",350,0,0,32,20261213)
print("Standalone event, clock and waveform shapes", ids.shape, times.shape, signals.shape)
PY
)
