"""Read complete Phase 2 campaign responses on a single frozen source."""

from collections import defaultdict
import json
import math

import numpy as np

from phase02_particle_campaign import CASES as SCOPES
from phase2_common import resolve_existing
from phase2_muon import combine_arrivals
from scripts.campaign_validation import CASES, check_manifest, inputs, inspect_run
from scripts.campaign_validation import reference_provenance, rows, sha, source_counts


def campaign_runs(manifest, extra_runs, start_event, through_event):
    # Read once so in-flight production cannot change this analysis population.
    from hashlib import sha256

    raw = manifest.read_bytes()
    plan = json.loads(raw)
    check_manifest(plan)
    primary, gas = (resolve_existing(plan[k]) for k in ("primary", "gas"))
    if any(plan[k] != v for k, v in inputs(primary, gas).items()):
        raise ValueError("Frozen campaign inputs differ from their recorded hashes")
    frozen = source_counts(primary)
    tasks = [task for task in plan["tasks"] if task["accepted_run"]]
    for run in extra_runs:
        run = resolve_existing(run)
        m = json.loads((run / "run_parameters.json").read_text())
        tasks.append({"start_event": m["start_event"], "events": m["events"],
                      "case": m["active_sides"], "accepted_run": str(run)})
    if not tasks:
        raise ValueError("No accepted campaign runs or supplemental completed runs")
    lo = min(plan["start_event"], *(t["start_event"] for t in tasks)) if start_event is None else start_event
    hi = plan["start_event"] + plan["events"] - 1 if through_event is None else through_event
    if lo < 0 or hi < lo or any((i, s) not in frozen for i in range(lo, hi + 1) for s in "AB"):
        raise ValueError("Selected interval is invalid or extends beyond the frozen source")
    coverage = {case: {} for case in CASES}
    work = []
    for t in tasks:
        first, stop = t["start_event"], t["start_event"] + t["events"]
        ids = range(max(first, lo), min(stop, hi + 1))
        if not ids:
            continue
        run = resolve_existing(t["accepted_run"])
        for event in ids:
            case_coverage = coverage[t["case"]]
            if event in case_coverage:
                raise ValueError(f"Overlapping completed runs for {event}/{t['case']}")
            case_coverage[event] = str(run)
        work.append((run, t, set(ids)))
    common = sorted(set.intersection(*(set(c) for c in coverage.values())))
    if not common:
        raise ValueError("No common complete A, B and AB events")

    requested = range(lo, hi + 1)
    planned = {(i, t["case"]): t for t in plan["tasks"]
               for i in range(t["start_event"], t["start_event"] + t["events"])}
    missing = {}
    for event in requested:
        missing_cases = {}
        for case in CASES:
            if event in coverage[case]:
                continue
            task = planned.get((event, case))
            attempts = task["attempts"] if task is not None else []
            state = attempts[-1]["status"] if attempts else "unstarted" if task else "outside_manifest"
            missing_cases[case] = state
        if missing_cases:
            missing[str(event)] = missing_cases

    def primary_total(ids):
        return sum(frozen[event, side]["n_electrons"] for event in ids for side in "AB")

    attempted = sorted(set(common) | {event for event in requested if any(
        event in coverage[case] or planned.get((event, case), {}).get("attempts") for case in CASES)})
    metadata = {
        "manifest_snapshot": str(manifest.resolve()), "manifest_sha256": sha256(raw).hexdigest(),
        "campaign": plan["campaign"], "primary": str(primary), "gas_table_run": str(gas),
        "primary_input_sha256": plan["primary_input_sha256"],
        "gas_table_sha256": plan["gas_table_sha256"], "seed": plan["seed"],
        "working_point": {"mesh_V": -plan["HV_V"], "drift_V_per_cm": plan["Ed_Vcm"]},
        "reference_provenance": plan.get("reference_provenance") or reference_provenance(work[0][0]),
        "requested_range_inclusive": [lo, hi], "attempted_range_inclusive": [min(attempted), max(attempted)],
        "accepted_scope_event_ids": {case: sorted(c) for case, c in coverage.items()},
        "common_complete_event_ids": common, "missing_case_status": missing,
        "source_primary_totals": {"requested": primary_total(requested), "attempted": primary_total(attempted),
                                  "common": primary_total(common)},
        "attempted_event_count": len(attempted),
        "source_root_runs": [str(run) for run, _, _ in work],
        "supplemental_completed_runs": [str(resolve_existing(run)) for run in extra_runs],
    }
    return plan, frozen, work, metadata


def read_arrival_arrays(ROOT, tree):
    """Read just the saved event/side/time branches via ROOT's typed reader."""
    if not hasattr(ROOT, "b2b_electronics_read_arrivals"):
        ok = ROOT.gInterpreter.Declare("""
            #include <TTreeReader.h>
            #include <TTreeReaderValue.h>
            #include <stdexcept>
            #include <vector>
            struct B2BElectronicsArrivals {
              std::vector<Long64_t> event;
              std::vector<int> side;
              std::vector<double> time;
            };
            B2BElectronicsArrivals b2b_electronics_read_arrivals(TTree* tree) {
              TTreeReader reader(tree);
              TTreeReaderValue<Long64_t> event(reader, "event");
              TTreeReaderValue<std::string> side(reader, "side");
              TTreeReaderValue<double> time(reader, "t_ns");
              B2BElectronicsArrivals result;
              const auto n = tree->GetEntries();
              result.event.reserve(n); result.side.reserve(n); result.time.reserve(n);
              while (reader.Next()) {
                result.event.push_back(*event);
                result.side.push_back(*side == "A" ? 0 : (*side == "B" ? 1 : -1));
                result.time.push_back(*time);
              }
              if (result.event.size() != static_cast<std::size_t>(n))
                throw std::runtime_error("CollectedArrivals could not be read in full");
              return result;
            }
        """)
        if not ok:
            raise RuntimeError("ROOT could not initialize CollectedArrivals reader")
    return ROOT.b2b_electronics_read_arrivals(tree)


def load_charge_events(plan, frozen, work, metadata, grid):
    """Independently check each physical run and rebin its saved anode arrivals."""
    import ROOT

    ROOT.gROOT.SetBatch(True)
    if not plan["raw_arrivals"]:
        raise ValueError("Campaign did not save per-electron charge arrivals")
    event_data = {scope: {} for scope in SCOPES}
    seeds = defaultdict(dict)
    reference = metadata["reference_provenance"]
    geometry = reference["geometry"]
    field_identity = sha(work[0][0] / "case/fieldmap_validation.json")
    metadata["first_fieldmap_validation_sha256"] = field_identity
    metadata["input_arrival_tree"] = "CollectedArrivals"
    metadata["available_input_endpoint_entries"] = 0
    metadata["verified_input_runs"] = 0
    for n, (run, task, ids) in enumerate(work, 1):
        checked = inspect_run(run, task, plan, frozen, reference, root_check=True)
        metadata["verified_input_runs"] += 1
        metadata["available_input_endpoint_entries"] += checked["collected"]
        case = task["case"]
        params = json.loads((run / "run_parameters.json").read_text())
        particle = params["incident_particle"]
        if (particle["particle"], particle["momentum_eV_c"]) != (plan["incident_particle"], plan["momentum_eV_c"]):
            raise ValueError(f"Incident particle differs from manifest in {run.name}")
        if n == 1:
            metadata["incident_particle"] = particle
        elif particle != metadata["incident_particle"]:
            raise ValueError(f"Incident conditions differ in {run.name}")
        seeds_this = defaultdict(dict)
        for row in rows(run / "csv/electron_transport.csv"):
            key = (row["side"], int(row["cluster"]), int(row["electron"]))
            seeds_this[int(row["event"])][key] = int(row["seed"])
        for event in ids:
            seeds[event][case] = seeds_this[event]

        f = ROOT.TFile.Open(str(run / "root/muon_response.root"), "READ")
        if not f or f.IsZombie():
            raise ValueError(f"Cannot open {run.name} ROOT file")
        try:
            payload = read_arrival_arrays(ROOT, f.Get("CollectedArrivals"))
            events, sides, times = (np.asarray(v) for v in (payload.event, payload.side, payload.time))
            if (np.any((sides < 0) | (sides > 1)) or not np.all(np.isfinite(times))
                    or np.any(events < task["start_event"])
                    or np.any(events >= task["start_event"] + task["events"])):
                raise ValueError(f"Invalid arrival identity/time in {run.name}")
            if len(times) and (case == "A" and np.any(sides != 0) or case == "B" and np.any(sides != 1)):
                raise ValueError(f"Inactive side collected charge in {run.name}")
            for row in rows(run / "csv/muon_events.csv"):
                event, side = int(row["event"]), row["side"]
                if event not in ids or side not in case:
                    continue
                scope = "AB_" + side if case == "AB" else "actual_" + side
                arrival = times[(sides == "AB".index(side)) & (events == event)]
                count = int(row["n_collected"])
                first, mean, last, rms = (float(row[k]) for k in
                                         ("first_anode_ns", "mean_anode_ns", "last_anode_ns", "arrival_rms_ns"))
                if len(arrival) != count:
                    raise ValueError(f"Arrival count differs from Phase 2 in {run.name}/{event}/{scope}")
                if count:
                    observed = (arrival.min(), arrival.mean(), arrival.max(), arrival.std())
                    if not np.allclose(observed, (first, mean, last, rms), rtol=1e-8, atol=1e-9):
                        raise ValueError(f"Arrival moments differ from Phase 2 in {run.name}/{event}/{scope}")
                elif not all(map(math.isnan, (first, mean, last, rms))):
                    raise ValueError(f"Phase 2 zero-collection event has a time in {run.name}/{event}/{scope}")
                event_data[scope][event] = {
                    "source_run": run.name, "n_collected": count, "n_primary": int(row["n_primary"]),
                    "first_anode_ns": first, "mean_anode_ns": mean, "last_anode_ns": last,
                    "arrival_rms_ns": rms, "counts": grid.counts(arrival),
                }
        finally:
            f.Close()
        if n % 100 == 0 or n == len(work):
            print(f"Verified and rebinned {n}/{len(work)} input ROOT runs", flush=True)
    for event, cases in seeds.items():
        seed_maps = list(cases.values())
        if any(seeds != seed_maps[0] for seeds in seed_maps[1:]):
            raise ValueError(f"Frozen primary seed identities differ between supply modes in event {event}")
    for event, a in event_data["AB_A"].items():
        b = event_data["AB_B"][event]
        parts = (a, b)
        combined = combine_arrivals(parts)
        if a["n_collected"] and b["n_collected"]:
            for name in ("first_anode", "mean_anode"):
                x, y = (p[name + "_ns"] for p in parts)
                combined[name + "_min_ns"] = min(x, y)
                combined[name + "_avg_ns"] = (x + y) / 2.0
        event_data["AB_joint"][event] = {
            **combined, "source_run": a["source_run"],
            "n_primary": sum(p["n_primary"] for p in parts),
            "n_collected": sum(p["n_collected"] for p in parts),
            "counts": a["counts"] + b["counts"],
        }
    metadata["drift_gap_mm"] = [geometry["drift_a_mm"], geometry["drift_b_mm"]]
    return event_data
