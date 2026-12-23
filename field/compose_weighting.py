#!/usr/bin/env python3
"""Construct ideal full-plane weighting potentials on the audited reference FEM."""

import argparse
from array import array
from itertools import combinations
import json
import math
from pathlib import Path
import re

from compose_field import Geometry, read_nodes, read_elements, read_materials
from compose_field import read_potential, electrode_error, residual, sha256, write_potential
from config.result_paths import resolve_existing


INPUTS = ("geometry.txt", "NLIST.lis", "ELIST.lis", "MPLIST.lis", "PHI_AMP_A.lis", "PHI_AMP_B.lis")
LABELS = ("A", "B", "AB")


def check_full_anodes(path, xyz, g):
    """Find coincident gas/PCB corner faces covering both entire electrode planes."""
    xs, ys, zs = xyz
    planes = {"A": g.pcb_mm / 2, "B": -g.pcb_mm / 2}
    faces = {key: {1: set(), 2: set()} for key in planes}
    for line in path.open(encoding="ascii"):
        fields = line.split()
        if len(fields) != 14 or not all(v.isdigit() for v in fields):
            continue
        mat = int(fields[1])
        if mat not in (1, 2):
            continue
        corners = [int(v) for v in fields[6:10]]
        inside = [abs(zs[i]) < g.pcb_mm / 2 - 1e-7 for i in corners]
        if (mat == 2 and any(abs(zs[i]) > g.pcb_mm / 2 + 1e-7 for i in corners)
                or mat == 1 and any(inside)):
            raise ValueError("PCB slab contains an unexpected material or straddles an anode")
        for label, z in planes.items():
            boundary = [i for i in corners if abs(zs[i] - z) < 1e-7]
            if len(boundary) < 3:
                continue
            for face in combinations(sorted(boundary), 3):
                if face in faces[label][mat]:
                    raise ValueError("Duplicate gas/PCB anode face")
                faces[label][mat].add(face)
    result = {}
    for label, sides in faces.items():
        if not sides[1] or sides[1] != sides[2]:
            raise ValueError(f"Gas and PCB do not share a complete anode {label}")
        area = math.fsum(abs((xs[b]-xs[a])*(ys[c]-ys[a])-(xs[c]-xs[a])*(ys[b]-ys[a])) / 2
                         for a, b, c in sides[1])
        if not math.isclose(area, g.pitch_mm**2, rel_tol=1e-7, abs_tol=1e-12):
            raise ValueError(f"Anode {label} does not cover the entire lateral cell")
        result[label] = {"triangles": len(sides[1]), "covered_area_mm2": area}
    return result


def construct(basis, case, macro, output):
    if (basis / "woven_geometry.txt").exists():
        raise ValueError("H32 field is outside the accepted reference signal domain")
    validation = json.loads((case / "fieldmap_validation.json").read_text())
    actual = json.loads((case / "config.json").read_text())
    input_hashes = {key: sha256(basis / key) for key in INPUTS}
    if (validation["status"] != "fieldmap_checks_passed"
            or any(validation["input_sha256"][key] != h for key, h in input_hashes.items())
            or sha256(case / "PRNSOL.lis") != validation["output_sha256"]
            or resolve_existing(actual["basis_directory"], reference_basis=basis) != basis.resolve()
            or resolve_existing(validation["basis_directory"], reference_basis=basis) != basis.resolve()):
        raise ValueError("Working potential and reference FEM audit do not match")
    g = Geometry.read(basis / "geometry.txt")
    materials = read_materials(basis / "MPLIST.lis")
    if materials != {1: 1., 2: 4.2, 3: 10., 4: 10.}:
        raise ValueError("Unexpected reference material definitions")
    deck = macro.read_text(encoding="ascii")
    applied = re.findall(r"^\s*D,([^\r\n!]+)", deck, flags=re.M | re.I)
    wanted = ["N_ANODE,VOLT,0", "N_MESH_A,VOLT,bc(1,ib)", "N_CATHODE_A,VOLT,bc(2,ib)",
              "N_MESH_B,VOLT,bc(3,ib)", "N_CATHODE_B,VOLT,bc(4,ib)"]
    if [row.strip() for row in applied] != wanted:
        raise ValueError("Reference APDL electrode constraints differ from the full-plane model")
    coords = read_nodes(basis / "NLIST.lis", g.nodes)
    element_counts, electrodes = read_elements(basis / "ELIST.lis", g)
    full_anodes = check_full_anodes(basis / "ELIST.lis", coords, g)
    for name, z in g.electrodes().items():
        electrodes[name] = {i for i in range(1, g.nodes+1) if abs(coords[2][i]-z) < 1e-7}
    all_electrodes = set(electrodes)
    amp = {s: read_potential(basis / f"PHI_AMP_{s}.lis", g.nodes) for s in "AB"}
    amp_errors = {s: electrode_error(amp[s], electrodes, {
        name: -1. if name in {f"cathode_{s.lower()}", f"mesh_{s.lower()}"} else 0.
        for name in all_electrodes}) for s in "AB"}
    half = g.pcb_mm / 2
    zero_errors = {s: max(abs(amp[s][i]) for i in range(1, g.nodes+1)
                         if (coords[2][i] <= half + 1e-8 if s == "A" else coords[2][i] >= -half - 1e-8))
                   for s in "AB"}
    if max(max(err.values()) for err in amp_errors.values()) > 1e-8 or max(zero_errors.values()) > 1e-8:
        raise ValueError("AMP electrode conditions or grounded PCB/opposite gas isolation failed")
    weighting = {s: array("d", [math.nan]) for s in LABELS}
    gas_relation_error = 0.
    for i in range(1, g.nodes+1):
        z = coords[2][i]
        f = 0. if z <= -half + 1e-8 else 1. if z >= half - 1e-8 else (z + half) / (2 * half)
        a, b = amp["A"][i] + f, amp["B"][i] + (1.-f)
        weighting["A"].append(a)
        weighting["B"].append(b)
        weighting["AB"].append(a+b)
        if z >= half or z <= -half:
            s, w = ("A", a) if z >= half else ("B", b)
            gas_relation_error = max(gas_relation_error, abs(w-(1.+amp[s][i])))
    boundary = {s: electrode_error(weights, electrodes, {name: float(
        name in ({"anode_a", "anode_b"} if s == "AB" else {"anode_"+s.lower()}))
        for name in all_electrodes}) for s, weights in weighting.items()}
    if max(max(e.values()) for e in boundary.values()) > 1e-8 or gas_relation_error > 1e-12:
        raise ValueError("Derived weighting boundary values or AMP relation failed")
    output.mkdir(parents=True, exist_ok=False)
    output_records = {}
    for label, potentials in weighting.items():
        path = output / f"PHI_WEIGHTING_{label}.lis"
        write_potential(path, potentials, basis / "PHI_AMP_A.lis")
        check = residual(read_potential(path, g.nodes), potentials)
        if check["max_abs_V"] > 1e-14:
            raise ValueError("Weighting potential writeback mismatch")
        output_records[label] = {"filename": path.name, "sha256": sha256(path), "readback": check,
                                "min": min(potentials[1:]), "max": max(potentials[1:])}
    report = {
        "status": "node_validation_passed", "geometry_profile": "reference",
        "lateral_boundary": "mirror_xy", "n_nodes": g.nodes, "elements_by_material": element_counts,
        "basis_path": str(basis.resolve()), "input_sha256": input_hashes,
        "apdl_source": str(macro.resolve()), "apdl_sha256": sha256(macro), "materials": materials,
        "anode_coverage": full_anodes, "amp_electrode_errors_V": amp_errors,
        "amp_grounded_pcb_and_opposite_gas_max_abs_V": zero_errors,
        "weighting_electrode_errors": boundary, "gas_weighting_potential_relation_max_error": gas_relation_error,
        "weighting_nodes": output_records, "independent_weighting_direct_solution": None,
    }
    (output / "weighting_validation.json").write_text(json.dumps(report, indent=2, allow_nan=False)+"\n")
    print(f"Weighting potentials validated on {g.nodes} reference nodes and both complete anodes")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--basis", required=True, type=Path)
    parser.add_argument("--working-case", required=True, type=Path)
    parser.add_argument("--macro", type=Path, default=Path(__file__).with_name("B2B_MM_basis.mac"))
    parser.add_argument("--output", required=True, type=Path)
    a = parser.parse_args()
    construct(a.basis, a.working_case, a.macro, a.output)
