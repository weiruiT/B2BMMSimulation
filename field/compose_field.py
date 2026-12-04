"""Validate and compose this project's ANSYS SOLID123 field maps (stdlib only)."""
from __future__ import annotations

import argparse
from array import array
from collections import Counter
from dataclasses import asdict, dataclass
import hashlib
import json
import math
from pathlib import Path
import re
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config.defaults import read_defaults

FLOAT = r"[+-]?(?:\d+(?:\.\d*)?|\.\d+)(?:[EeDd][+-]?\d+)?"
POTENTIAL = re.compile(rf"^\s*(\d+)\s+({FLOAT})\s*$")
NODE = re.compile(rf"^\s*(\d+)\s+({FLOAT})\s+({FLOAT})\s+({FLOAT})\s*$")
BASIS_NAMES = ("PHI_AMP_A", "PHI_DRIFT_A", "PHI_AMP_B", "PHI_DRIFT_B")
# The direct solution is a fixed APDL validation case, not the scan defaults.
DIRECT_BENCHMARK = (650., 3500., 700., 1000.)


def number(s: str) -> float:
    value = float(s.replace("D", "E").replace("d", "e"))
    if not math.isfinite(value):
        raise ValueError(f"Non-finite number: {s}")
    return value


@dataclass(frozen=True)
class Geometry:
    pitch_mm: float
    gap_a_mm: float
    gap_b_mm: float
    drift_a_mm: float
    drift_b_mm: float
    pcb_mm: float
    nodes: int
    elements: int
    wire_mm: float

    @classmethod
    def read(cls, path: Path) -> "Geometry":
        values = [number(x) for x in path.read_text().split()]
        if len(values) != 9:
            raise ValueError(f"{path}: expected 9 numbers, got {len(values)}")
        for i in (6, 7):
            if values[i] != int(values[i]) or values[i] <= 0:
                raise ValueError("Node/element counts must be positive integers")
            values[i] = int(values[i])
        result = cls(*values)
        if min(values) <= 0 or result.wire_mm >= result.pitch_mm:
            raise ValueError("Invalid geometry dimensions")
        return result

    def electrodes(self) -> dict[str, float]:
        a, b = self.pcb_mm / 2, -self.pcb_mm / 2
        return {"anode_a": a, "anode_b": b,
                "cathode_a": a + self.gap_a_mm + self.wire_mm + self.drift_a_mm,
                "cathode_b": b - self.gap_b_mm - self.wire_mm - self.drift_b_mm}


def read_potential(path: Path, count: int) -> array:
    values = array("d", [math.nan]) * (count + 1)
    found = 0
    with path.open(encoding="ascii", errors="strict") as stream:
        for line in stream:
            match = POTENTIAL.fullmatch(line.rstrip("\r\n"))
            if match is None:
                continue
            idx = int(match[1])
            if not 1 <= idx <= count or not math.isnan(values[idx]):
                raise ValueError(f"{path}: invalid/duplicate node {idx}")
            values[idx] = number(match[2])
            found += 1
    if found != count:
        raise ValueError(f"{path}: expected {count} potentials, got {found}")
    return values


def read_nodes(path: Path, count: int) -> tuple[array, array, array]:
    coords = tuple(array("d", [math.nan]) * (count + 1) for _ in range(3))
    found = 0
    with path.open(encoding="ascii") as stream:
        for line in stream:
            match = NODE.fullmatch(line.rstrip("\r\n"))
            if match is None:
                continue
            idx = int(match[1])
            if not 1 <= idx <= count or not math.isnan(coords[0][idx]):
                raise ValueError(f"{path}: invalid/duplicate node {idx}")
            for axis in range(3):
                coords[axis][idx] = number(match[axis + 2])
            found += 1
    if found != count:
        raise ValueError(f"{path}: expected {count} coordinates, got {found}")
    return coords


def read_elements(path: Path, g: Geometry) -> tuple[dict, dict[str, set[int]]]:
    counts = Counter()
    mesh_nodes = {"mesh_a": set(), "mesh_b": set()}
    seen = set()
    pending = None
    with path.open(encoding="ascii") as stream:
        for line in stream:
            fields = line.split()
            if not fields or not all(x.isdigit() for x in fields):
                continue
            ints = list(map(int, fields))
            if len(ints) == 14:
                if pending is not None:
                    raise ValueError("Missing element continuation")
                idx, mat, typ = ints[:3]
                if idx in seen or not 1 <= idx <= g.elements or typ != 1 or mat not in (1, 2, 3, 4):
                    raise ValueError(f"Invalid element header {ints[:6]}")
                pending = (idx, mat, ints[6:])
            elif len(ints) == 2 and pending is not None:
                idx, mat, nodes = pending
                nodes += ints
                if len(set(nodes)) != 10 or min(nodes) < 1 or max(nodes) > g.nodes:
                    raise ValueError(f"Element {idx} is not a valid 10-node tetrahedron")
                counts[mat] += 1
                seen.add(idx)
                if mat in (3, 4):
                    mesh_nodes["mesh_a" if mat == 3 else "mesh_b"].update(nodes)
                pending = None
            else:
                raise ValueError(f"Unexpected numeric element record: {line[:100]}")
    if pending is not None or len(seen) != g.elements or set(counts) != {1, 2, 3, 4}:
        raise ValueError(f"Element list incomplete: {len(seen)} vs {g.elements}")
    return dict(counts), mesh_nodes


def compose(basis: list[array], weights: list[float], count: int) -> array:
    return array("d", [math.nan] + [math.fsum(w * v[i] for w, v in zip(weights, basis))
                                   for i in range(1, count + 1)])


def read_materials(path: Path) -> dict[int, float]:
    """Read the scalar, temperature-independent PERX records in this ANSYS export."""
    material = None
    expect_value = False
    values = {}
    seen = set()
    for line in path.read_text(encoding="ascii").splitlines():
        line = line.strip()
        if not line:
            continue
        match = re.fullmatch(r"MATERIAL NUMBER\s+(\d+)", line)
        if match:
            if expect_value or (material is not None and material not in values) or int(match[1]) in seen:
                raise ValueError(f"{path}: missing or duplicate material record")
            material = int(match[1])
            seen.add(material)
            continue
        if re.fullmatch(r"TEMP\s+PERX", line):
            if material is None or expect_value or material in values:
                raise ValueError(f"{path}: unexpected PERX header")
            expect_value = True
        elif expect_value:
            if not re.fullmatch(FLOAT, line):
                raise ValueError(f"{path}: expected scalar PERX, found {line!r}")
            values[material] = number(line)
            expect_value = False
        elif all(re.fullmatch(FLOAT, token) for token in line.split()):
            raise ValueError(f"{path}: unexpected additional temperature/PERX value")
    if expect_value or set(values) != {1, 2, 3, 4}:
        raise ValueError(f"{path}: expected materials 1–4 with scalar PERX")
    return values


def electrode_error(potential: array, groups: dict[str, set[int]], expected: dict[str, float]) -> dict:
    """Compare voltage by electrode-node ID, not by array traversal order."""
    return {name: max(abs(potential[i] - expected[name]) for i in ids)
            for name, ids in groups.items()}


def residual(actual: array, expected: array) -> dict:
    if len(actual) != len(expected) or len(actual) < 2:
        raise ValueError("Potential arrays have different lengths or no data")
    n = len(actual) - 1
    maximum, where, square = 0.0, 1, 0.0
    for i in range(1, n + 1):
        delta = abs(actual[i] - expected[i])
        if not math.isfinite(delta):
            raise ValueError(f"Non-finite potential residual at node {i}")
        square += delta * delta
        if delta > maximum:
            maximum, where = delta, i
    return {"max_abs_V": maximum, "rms_V": math.sqrt(square / n), "worst_node": where}


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def write_potential(path: Path, values: array, template: Path) -> None:
    with path.open("w", encoding="ascii", newline="\n") as stream:
        with template.open(encoding="ascii") as original:
            for line in original:
                match = POTENTIAL.fullmatch(line.rstrip("\r\n"))
                if match:
                    idx = int(match[1])
                    stream.write(f"{idx:11d} {values[idx]: .16E}\n")
                else:
                    stream.write(line)


def main() -> int:
    defaults = read_defaults()
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--basis", required=True, type=Path)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--hv-a", type=float, default=defaults["HV_A_V"])
    parser.add_argument("--ed-a", type=float, default=defaults["ED_A_V_PER_CM"], help="V/cm")
    parser.add_argument("--hv-b", type=float, default=defaults["HV_B_V"])
    parser.add_argument("--ed-b", type=float, default=defaults["ED_B_V_PER_CM"], help="V/cm")
    parser.add_argument("--verify", action="store_true", help="Compare DIRECT_CHECK at 650/3500/700/1000")
    parser.add_argument("--audit", action="store_true", help="Validate all nodes, elements and electrodes")
    parser.add_argument("--tolerance", type=float, default=1e-6, help="Absolute potential tolerance in V")
    args = parser.parse_args()
    for value in (args.hv_a, args.hv_b, args.ed_a, args.ed_b):
        if not math.isfinite(value) or value < 0:
            parser.error("HV and nominal drift-field magnitudes must be finite and nonnegative")
    if not math.isfinite(args.tolerance) or args.tolerance <= 0:
        parser.error("Tolerance must be positive and finite")
    try:
        return compose_case(args, defaults)
    except (ValueError, OSError, OverflowError) as exc:
        # Keep a failed validation receipt next to this attempted output. A
        # direct-comparison/readback failure provides its richer report below.
        failure = args.output / "validation_failed.json"
        if not failure.exists():
            args.output.mkdir(parents=True, exist_ok=True)
            failure.write_text(json.dumps({"status": "failed", "error": str(exc),
                                           "mesh_convergence": "not_tested"}, indent=2), encoding="utf-8")
        raise


def compose_case(args, defaults) -> int:
    root = args.basis.resolve(strict=True)
    g = Geometry.read(root / "geometry.txt")
    weights = [args.hv_a, args.ed_a * g.drift_a_mm / 10,
               args.hv_b, args.ed_b * g.drift_b_mm / 10]
    files = [root / (name + ".lis") for name in BASIS_NAMES]
    potentials = [read_potential(path, g.nodes) for path in files]
    composed = compose(potentials, weights, g.nodes)
    report = {"basis_directory": str(root), "geometry": asdict(g),
              "settings": {"hv_a_V": args.hv_a, "ed_a_V_per_cm": args.ed_a,
                           "hv_b_V": args.hv_b, "ed_b_V_per_cm": args.ed_b},
              "basis_weights_V": dict(zip(BASIS_NAMES, weights)),
              "electrode_potentials_V": {"anodes": 0, "mesh_a": -weights[0],
                    "cathode_a": -weights[0] - weights[1], "mesh_b": -weights[2],
                    "cathode_b": -weights[2] - weights[3]}, "checks": {},
              "limitations": ["No Garfield++ avalanche has been run by this Python program.",
                 "The model grounds two complete effective anode planes; PCB coupling is screened.",
                 "Single-electron transport alone does not predict APV25 or MIP time resolution.",
                 "Direct-solution consistency on this mesh is not finite-element mesh convergence."]}
    checks = report["checks"]
    report["requested_checks"] = {"audit": args.audit, "direct_solution": args.verify}
    report["mesh_convergence"] = "not_tested_no_independent_mesh"
    if args.audit:
        coords = read_nodes(root / "NLIST.lis", g.nodes)
        counts, electrodes = read_elements(root / "ELIST.lis", g)
        material_values = read_materials(root / "MPLIST.lis")
        expected_materials = {1: defaults["GAS_PERMITTIVITY"], 2: defaults["PCB_PERMITTIVITY"],
                              3: defaults["MESH_MATERIAL_MARKER_PERMITTIVITY"],
                              4: defaults["MESH_MATERIAL_MARKER_PERMITTIVITY"]}
        checks["relative_permittivity_by_material"] = material_values
        checks["expected_relative_permittivity_by_material"] = expected_materials
        if any(not math.isclose(material_values[k], expected_materials[k], rel_tol=0, abs_tol=1e-9)
               for k in expected_materials):
            raise ValueError("MPLIST PERX does not match declared gas/PCB/wire marker model")
        for name, z in g.electrodes().items():
            electrodes[name] = {i for i in range(1, g.nodes + 1) if abs(coords[2][i] - z) < 1e-7}
        if any(not group for group in electrodes.values()):
            raise ValueError("Empty electrode node group")
        if len(set.union(*electrodes.values())) != sum(map(len, electrodes.values())):
            raise ValueError("Electrode node groups overlap")
        checks["elements_by_material"] = counts
        checks["electrode_nodes"] = {name: len(group) for name, group in electrodes.items()}
        bounds = [[min(c[1:]), max(c[1:])] for c in coords]
        checks["coordinate_bounds_mm"] = bounds
        expected_bounds = [[0, g.pitch_mm], [0, g.pitch_mm],
                           [g.electrodes()["cathode_b"], g.electrodes()["cathode_a"]]]
        if any(abs(a - b) > 1e-7 for xs, ys in zip(bounds, expected_bounds) for a, b in zip(xs, ys)):
            raise ValueError("NLIST coordinate bounds disagree with geometry.txt")
        expected = {"anode_a": [0, 0, 0, 0], "anode_b": [0, 0, 0, 0],
                    "mesh_a": [-1, 0, 0, 0], "cathode_a": [-1, -1, 0, 0],
                    "mesh_b": [0, 0, -1, 0], "cathode_b": [0, 0, -1, -1]}
        boundary_error = max(abs(potentials[k][i] - expected[name][k])
                             for name, group in electrodes.items() for i in group for k in range(4))
        checks["basis_boundary_max_abs_error"] = boundary_error
        if boundary_error > args.tolerance:
            raise ValueError(f"Basis boundary voltage mismatch: {boundary_error}")
        actual_expected = {name: math.fsum(w * v for w, v in zip(weights, values))
                           for name, values in expected.items()}
        checks["composed_boundary_max_abs_error_by_electrode_V"] = electrode_error(
            composed, electrodes, actual_expected)
        if max(checks["composed_boundary_max_abs_error_by_electrode_V"].values()) > args.tolerance:
            raise ValueError("Composed electrode voltage mismatch")
        pcb_nodes = [i for i in range(1, g.nodes + 1) if abs(coords[2][i]) <= g.pcb_mm / 2 + 1e-8]
        checks["pcb_max_abs_basis_potential"] = max(abs(v[i]) for v in potentials for i in pcb_nodes)
        checks["opposite_side_max_abs_basis_potential"] = max(
            abs(potentials[k][i]) for k in range(4) for i in range(1, g.nodes + 1)
            if (coords[2][i] < -g.pcb_mm / 2 if k < 2 else coords[2][i] > g.pcb_mm / 2))
        if max(checks["pcb_max_abs_basis_potential"],
               checks["opposite_side_max_abs_basis_potential"]) > args.tolerance:
            raise ValueError("Unexpected coupling in the grounded-plane linear basis model")
        range_error = max(max(max(v[1:]), -1 - min(v[1:]), 0) for v in potentials)
        checks["basis_range_overshoot"] = range_error
        checks["basis_range_overshoot_note"] = "Quadratic FEM may have small interior overshoots; inspect before production."
    if args.verify:
        direct = read_potential(root / "DIRECT_CHECK.lis", g.nodes)
        hv_a, ed_a, hv_b, ed_b = DIRECT_BENCHMARK
        benchmark = compose(potentials, [hv_a, ed_a * g.drift_a_mm / 10,
                                        hv_b, ed_b * g.drift_b_mm / 10], g.nodes)
        check = residual(benchmark, direct)
        check["benchmark_settings"] = "HV_A=650 V, Ed_A=3500 V/cm; HV_B=700 V, Ed_B=1000 V/cm"
        check["passed"] = check["max_abs_V"] <= args.tolerance
        checks["direct_solution_comparison"] = check
        if not check["passed"]:
            report["status"] = "failed"
            args.output.mkdir(parents=True, exist_ok=True)
            (args.output / "validation_failed.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
            raise ValueError(f"Direct solution comparison failed: {check}")
        files.append(root / "DIRECT_CHECK.lis")
    files += [root / name for name in ("geometry.txt", "NLIST.lis", "ELIST.lis", "MPLIST.lis")]
    report["input_sha256"] = {path.name: sha256(path) for path in files}
    args.output.mkdir(parents=True, exist_ok=True)
    target = args.output / "PRNSOL.lis"
    write_potential(target, composed, root / "PHI_AMP_A.lis")
    readback = read_potential(target, g.nodes)
    checks["written_potential_readback"] = residual(readback, composed)
    if checks["written_potential_readback"]["max_abs_V"] > args.tolerance:
        report["status"] = "failed"
        (args.output / "validation_failed.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
        raise ValueError("Written potential readback mismatch")
    report["output_sha256"] = sha256(target)
    report["status"] = "fieldmap_checks_passed" if args.audit and args.verify else "requested_checks_passed"
    (args.output / "fieldmap_validation.json").write_text(json.dumps(report, indent=2), encoding="utf-8")
    config = {"basis_directory": str(root), "geometry": {
        "pitch_mm": g.pitch_mm, "wire_d_mm": g.wire_mm, "gap_a_mm": g.gap_a_mm,
        "gap_b_mm": g.gap_b_mm, "drift_a_mm": g.drift_a_mm, "drift_b_mm": g.drift_b_mm,
        "pcb_h_mm": g.pcb_mm}, "n_nodes": g.nodes}
    for side in ("a", "b"):
        hv, ed, drift = (args.hv_a, args.ed_a, g.drift_a_mm) if side == "a" else (args.hv_b, args.ed_b, g.drift_b_mm)
        config["side_" + side] = {"hv_V": hv, "edrift_V_cm": ed, "v_anode_V": 0,
                                 "v_mesh_V": -hv, "v_cathode_V": -hv - ed * drift / 10}
    (args.output / "config.json").write_text(json.dumps(config, indent=2), encoding="utf-8")
    print(json.dumps(report, indent=2))
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except (ValueError, OSError, OverflowError) as exc:
        print(f"ERROR: {exc}", file=sys.stderr)
        sys.exit(1)
