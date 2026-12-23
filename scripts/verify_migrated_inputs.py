"""Read-only Reference data and small V1 migration checks (no transport)."""
import argparse
from collections import Counter
import json
from pathlib import Path
import sys

import numpy as np

PROJECT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(PROJECT))
sys.path.insert(0, str(PROJECT / "analysis"))
from config.result_paths import resolve_existing
from phase5.common import BASIS, FIELD, WEIGHTS, verify
from level1_inputs import RESULTS, load_reference, load_tracks
from phase2_common import read_json, rows, sha
from response_library import ResponseLibrary


def check_raw_heed(library, name):
    info, bank, events, electrons = load_reference(name)
    folder = RESULTS / "04_primary_ionisation" / info["primary_run"]
    provenance = read_json(folder / "run_parameters.json")
    if resolve_existing(provenance["reference_basis"], reference_basis=BASIS) != BASIS:
        raise ValueError("HEED reference basis differs from migrated geometry")
    settings = info["primary_settings"]
    selected = {0, settings["events"] // 2, settings["events"] - 1}
    counts, tracks = load_tracks(events, electrons, settings, selected)
    point = library.point(info["particle"], settings["momentum_eV_c"] / 1e6,
                          settings["theta_deg"], settings["phi_deg"])
    packed_counts, packed_tracks = library.tracks(point, selected)
    if bank != library.bank:
        raise ValueError("Packed gain records differ from verified source")
    for key, packed in packed_counts.items():
        if counts[key] != packed or tracks.get(key, []) != packed_tracks[key]:
            raise ValueError(f"Packed HEED event differs from raw source: {name}/{key}")

    cluster_sizes = {}
    cluster_counts, inside_counts, electron_counts = Counter(), Counter(), Counter()
    for row in rows(folder / "csv/primary_clusters.csv"):
        event = int(row["event"])
        if event in selected:
            key = (event, row["side"], int(row["cluster"]))
            if key in cluster_sizes:
                raise ValueError(f"Duplicate selected HEED cluster: {key}")
            cluster_sizes[key] = int(row["n_electrons"])
            cluster_counts[key[:2]] += 1
    electron_per_cluster = Counter()
    for row in rows(electrons):
        event = int(row["event"])
        if event in selected:
            key = (event, row["side"], int(row["cluster"]))
            if key not in cluster_sizes or int(row["electron"]) != electron_per_cluster[key]:
                raise ValueError(f"Selected HEED electron identity: {key}")
            electron_per_cluster[key] += 1
            electron_counts[key[:2]] += 1
            inside_counts[key[:2]] += int(row["in_drift"])
    if any(electron_per_cluster[k] != n for k, n in cluster_sizes.items()):
        raise ValueError("Selected cluster/electron counts differ")
    for key in packed_counts:
        if (cluster_counts[key], electron_counts[key], inside_counts[key]) != counts[key]:
            raise ValueError(f"Selected HEED event/child counts differ: {key}")
    return dict(run=info["primary_run"], events=settings["events"],
                checked_source_events=sorted(selected), paired_source_rows=len(counts),
                input_sha256=info["input_sha256"], packed_raw_match=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    hashes = verify()
    library = ResponseLibrary(RESULTS / "08_response_library/reference_v1_pilot")
    report = dict(reference=dict(basis=str(BASIS), working_potential=str(FIELD),
                                  weighting=str(WEIGHTS), input_sha256=hashes),
                  raw_heed=[check_raw_heed(library, name) for name in ("pi0", "pi30")],
                  v1=dict(status=library.meta["status"],
                          physics_validation=library.meta["physics_validation"],
                          manifest_sha256=sha(library.path / "manifest.json"), points=[]))
    for key, point in library.points.items():
        draw = library.draw(*key, size=2, seed=20261223, source_event=0, phase_ns=0.)
        amplitude = draw["amplitude_norm"]
        if amplitude.shape != (2, 3, 16) or not np.isfinite(amplitude).all():
            raise ValueError(f"Invalid V1 waveform: {key}")
        np.testing.assert_allclose(amplitude[:, 0] + amplitude[:, 1], amplitude[:, 2], atol=1e-10, rtol=0)
        report["v1"]["points"].append(dict(beam=key, packed_events=point["events"],
                                           draws=2, shape=list(amplitude.shape),
                                           source_event=0, channel_sum_passed=True))
    with args.output.open("x", encoding="utf-8") as f:
        json.dump(report, f, indent=2, allow_nan=False)
        f.write("\n")
    print("Migrated Reference hashes, two raw HEED sources, and four V1 points verified.")


if __name__ == "__main__":
    main()
