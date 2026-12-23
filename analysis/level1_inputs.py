"""Frozen Reference 3 mm inputs for the Level 1 collection proxy."""
from collections import defaultdict
from pathlib import Path
import math

from phase2_common import read_json, rows, sha

RESULTS = Path(__file__).resolve().parents[1] / "results"
SINGLE = RESULTS / "03_single_electron"
REFERENCE = SINGLE / "phase02_reference_combined_20261205"
GAS = RESULTS / "02_gas_transport/phase2_gas_1796377170"
# Legacy muon tables predate the particle column. Restrict that convention to
# the two documented Phase 2 runs, never infer species from momentum alone.
BEAMS = {
    "pi0": ("psi_pi_minus_ab3_20261205", "pi-", 350, 0, 0),
    "pi30": ("psi_pi_minus_ab3_angle30_20261205", "pi-", 350, 30, 45),
    "mu0": ("phase2_primary_ab3_1796377612", "mu-", 1000, 0, 0),
    "mu30": ("phase2_primary_angled_1796377612", "mu-", 1000, 30, 45),
}
GEOMETRY = "6efd3116d1014cef57c1dbb8f5ab2ae585c2baabd1b136fa3b581e5cbf9b631f"
SOLUTION = "1228d09f75ee3f9564e7bcc64b03c60fe4adc1e7621d334462a48918b0fa7b2d"


def check(ok, detail):
    if not ok:
        raise ValueError(f"Invalid Level 1 input: {detail}")


def load_reference(beam=None, primary_run=None):
    if primary_run is None:
        name, particle, momentum, theta, phi = BEAMS[beam]
    else:
        name = primary_run
        check(Path(name).name==name and name not in (".",".."),"primary run ID")
        settings = read_json(RESULTS/"04_primary_ionisation"/name/"primary_settings.json")
        legacy_entry = next((v for v in BEAMS.values() if v[0]==name),None)
        if legacy_entry:
            name,particle,momentum,theta,phi = legacy_entry
        else:
            particle = settings["particle"]
            momentum = settings["momentum_eV_c"]/1e6
            theta,phi = settings["theta_deg"],settings["phi_deg"]
            check(particle in ("pi-","pi+","mu-","mu+") and
                  all(map(math.isfinite,(momentum,theta,phi))) and momentum>0 and
                  0<=theta<90 and 0<=phi<360,"beam coordinates")
        beam = name
    primary = RESULTS / "04_primary_ionisation" / name
    files = {}

    def track(path):
        files[str(path.relative_to(RESULTS))] = sha(path)
        return path

    def metadata(folder):
        return read_json(track(folder / "run_parameters.json"))

    gas = metadata(GAS)["gas"]
    settings = read_json(track(primary / "primary_settings.json"))
    meta = metadata(primary)
    status = read_json(track(primary / "run_status.json"))
    check(status["status"] == "completed" and status["events"] == settings["events"]
          and settings["sides"] == "AB" and settings["delta_transport"], name)
    check(meta["gas"] == gas and meta["reference_geometry_sha256"] == GEOMETRY,
          "HEED gas or geometry")
    legacy = "particle" not in settings
    check((not legacy or (name in (BEAMS["mu0"][0],BEAMS["mu30"][0])
                          and particle == "mu-" and "muon" in meta["approximation"]))
          and settings.get("particle", "mu-") == particle
          and settings["momentum_eV_c"] == momentum * 1e6
          and (settings["theta_deg"], settings["phi_deg"]) == (theta, phi),
          "frozen beam point")
    check(settings["anchor_position_mode"]=="uniform_pitch" and settings["photon_reabsorption"]
          and not settings["coulomb_scattering"],"HEED simulation convention")
    for s in "ab":
        check(math.isclose(settings[f"gap_{s}_cm"], .3)
              and math.isclose(settings[f"mesh_{s}_z_cm"], .1123 if s == "a" else -.1123),
              "gas slab coordinates")
    table = track(GAS / "csv/gas_transport.csv")
    speeds = [float(r["drift_velocity_cm_per_ns"]) for r in rows(table)
              if float(r["electric_field_V_per_cm"]) == 3500]
    check(len(speeds) == 1 and 0 < speeds[0] < math.inf, "nominal gas speed")

    # Trace the combined sample to all original injections. Do not add the
    # pilot twice, discard zeros, or use the avalanche size ne as charge.
    combined = track(REFERENCE / "reference_events.csv")
    check(files[str(combined.relative_to(RESULTS))] ==
          "7c9ad562e777df80acd9f8cad841e56c380580fe0a17c6fed837fafb2d8896a5",
          "frozen reference_events.csv")
    summary = read_json(track(REFERENCE / "reference_summary.json"))
    expected = {}
    for group in summary["groups"]:
        run = SINGLE / group["run"]
        cfg = metadata(run)
        fields = cfg["field_settings"]
        receipt = read_json(track(run / "case/fieldmap_validation.json"))
        check(cfg["active_sides"] == "AB" and cfg["start_mode"] == "mid_drift"
              and all(cfg["gas"][k] == v for k, v in gas.items())
              and receipt["output_sha256"] == SOLUTION
              and receipt["input_sha256"]["geometry.txt"] == GEOMETRY, run)
        for side in "AB":
            f = fields["side_" + side.lower()]
            check(f["v_mesh_V"] == -760 and f["edrift_V_cm"] == 3500, f)
            for i in range(cfg["events_per_side"]):
                expected[run.name, side, i] = cfg["seeds"][side]
    bank = {"A": [], "B": []}
    for r in rows(combined):
        side = r["side"]
        key = (r["run_id"], side, int(r["event"]))
        gain = int(r["n_collected"])
        check(expected.pop(key, None) == int(r["seed"]) and gain >= 0
              and gain == float(r["effective_gain"]), key)
        bank[side].append((key[0], key[2], gain))
    check(not expected and all(len(b) == 240 for b in bank.values()), "gain coverage")
    events = track(primary / "csv/primary_events.csv")
    electrons = track(primary / "csv/primary_electrons.csv")
    info = dict(beam=beam, primary_run=name, particle=particle, legacy_muon=legacy,
                primary_settings=settings, gas=gas, field_sha256=SOLUTION,
                mesh_V=-760, drift_V_per_cm=3500, speed_cm_per_ns=speeds[0],
                gain_counts={s:dict(total=len(b), zero=sum(g == 0 for _, _, g in b))
                             for s, b in bank.items()}, input_sha256=files)
    return info, bank, events, electrons


def load_tracks(events, electrons, settings, selected):
    """Keep the two slabs on the original HEED clock, including empty sides."""
    counts = {}
    for r in rows(events):
        key = int(r["event"]), r["side"]
        check(key not in counts and key[1] in "AB" and 0 <= key[0] < settings["events"], key)
        counts[key] = tuple(int(r[k]) for k in ("n_clusters", "n_electrons", "n_inside"))
    check(len(counts) == 2 * settings["events"], "incomplete A/B source")
    tracks = defaultdict(list)
    seen = set()
    total = defaultdict(int)
    for r in rows(electrons):
        event = int(r["event"])
        if event not in selected:
            continue
        side = r["side"]
        key = event, side
        cluster, electron = int(r["cluster"]), int(r["electron"])
        identity = key + (cluster, electron)
        check(identity not in seen and 0 <= cluster < counts[key][0] and electron >= 0, identity)
        seen.add(identity)
        total[key] += 1
        check(r["in_drift"] in ("0", "1"), identity)
        if r["in_drift"] == "0":
            continue
        x, y, z, t, u = (float(r[k]) for k in ("x_cm", "y_cm", "z_cm", "t_ns", "mesh_distance_cm"))
        mesh = settings[f"mesh_{side.lower()}_z_cm"]
        check(all(map(math.isfinite, (x,y,z,t,u))) and 0 <= u <= settings[f"gap_{side.lower()}_cm"]
              and math.isclose(u, (z-mesh)*(1 if side == "A" else -1), abs_tol=1e-10),
              identity)
        tracks[key].append((cluster, electron, x, y, z, t, u))
    for event in selected:
        for side in "AB":
            key = event, side
            check((total[key], len(tracks[key])) == counts[key][1:], key)
    return counts, tracks
