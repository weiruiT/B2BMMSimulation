"""Verify a two-sided one-injection run against independent single-side outputs."""
import sys
from pathlib import Path

import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"analysis"))
from depth_response import DepthResponse
from iteration3_signal import ELECTRON
from phase2_common import rows, write_json


def check(folder, weighting):
    run = folder/"engine/results/03_single_electron/readout_smoke"
    library = DepthResponse([run], weighting)
    checks = {}
    for side in "AB":
        pulse = library.synthesize([(side, .15, 0.)], 1)
        expected = [float(r["response_norm"]) for r in rows(folder/"single_analysis/sampled.csv")
                    if r["cohort"] == "single_"+side and r["model"] == ELECTRON]
        np.testing.assert_allclose(pulse["samples_AB_norm"], expected, rtol=0, atol=1.e-12)
        checks[side] = pulse["samples_AB_norm"]
    pair = library.synthesize([("A",.15,0.), ("B",.15,0.)], 42)
    diff = pair["samples_AB_norm"] - (checks["A"] + checks["B"])
    np.testing.assert_allclose(diff,0.,atol=1.e-12)
    empty = library.synthesize([], 42)
    np.testing.assert_array_equal(empty["wave_AB_norm"], 0.)
    try:
        library.synthesize([("A",.10,0.)], 42)
    except ValueError:
        pass
    else:
        raise AssertionError("Off-grid injection accepted")
    result = dict(depth_cm=.15, selected=pair["selected"], max_abs_norm=float(np.max(abs(diff))),
                  description="Software superposition only, two independent single injections")
    print(result)
    write_json(folder/"depth_replay.json",result)


if __name__ == "__main__":
    check(*map(Path,sys.argv[1:]))
