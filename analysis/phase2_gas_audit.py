#!/usr/bin/env python3
"""Verify Phase 2 macro/micro gas provenance without altering either library."""
import argparse
import csv
import json
from pathlib import Path
from phase2_common import read_json, sha, write_json,resolve_existing

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--macro",required=True,type=resolve_existing)
    p.add_argument("--micro",required=True,type=resolve_existing)
    p.add_argument("--primary",required=True,type=resolve_existing)
    p.add_argument("--output",required=True,type=Path)
    a=p.parse_args()
    ma,mi,he=[read_json(d/"run_parameters.json") for d in (a.macro,a.micro,a.primary)]
    common=("composition_percent","temperature_K","pressure_Torr","penning_enabled")
    for k in common:
        if not ma["gas"][k]==mi["gas"][k]==he["gas"][k]:
            raise ValueError(f"Gas mismatch {k}")
    patch=ma["magboltz_library"]["manifest"]
    paths={k:resolve_existing(patch[k]) for k in ("original_source","installed_library","library")}
    actual={k:sha(v) for k,v in paths.items()}
    for k,h in actual.items():
        if h!=patch[k+"_sha256"]:raise ValueError(f"Library/source hash changed: {k}")
    src=paths["original_source"].read_bytes()
    patched=paths["library"].parent/"magboltz.f"
    before=patch["patch"]["before"].encode();after=patch["patch"]["after"].encode()
    if src.count(before)!=1 or src.replace(before,after)!=patched.read_bytes():
        raise ValueError("Unexpected local Magboltz physics/source difference")
    libraries={}
    for label,d,file in (("macro",a.macro,"gas_dynamic_libraries.txt"),("micro",a.micro,"dynamic_libraries.txt"),("primary",a.primary,"dynamic_libraries.txt")):
        libraries[label]=[line.strip() for line in (d/"logs"/file).read_text().splitlines() if any(x in line for x in ("Magboltz","libGarfield","libCore.so"))]
    if ma["magboltz_library"]["path"] not in "\n".join(libraries["macro"]) or resolve_existing(ma["magboltz_library"]["path"])!=paths["library"] or str(paths["installed_library"].parent/"libMagboltz.so.11") not in "\n".join(libraries["micro"]):
        raise ValueError("Dynamic loader mismatch")
    if len({next(line.split("=>")[1].strip().split()[0] for line in libs if "libGarfield.so" in line) for libs in libraries.values()})!=1:
        raise ValueError("Garfield library mismatch")
    with (a.macro/"csv/gas_transport.csv").open() as f:
        points=list(csv.DictReader(f))
    if len(points)!=19:raise ValueError("Expected 19 actual points")
    write_json(a.output,{"runs":[str(d) for d in (a.macro,a.micro,a.primary)],"gas":{k:ma["gas"][k] for k in common},"micro_initial_collision_table_max_energy_eV":mi["configuration"]["defaults"]["COLLISION_TABLE_MAX_ENERGY_EV"],"library_sha256":actual,"library_bindings":libraries,"macro_patch":patch["patch"],"patch_source_exact":True,"macro_points":len(points),"note":"Macro swarm and micro collision tables differ in purpose. Fortran FORMAT-only local patch; no installed library changed. Phase 1 exact low-field comparison, not a high-field micro/macro rate equivalence proof."})
    print("Gas, actual library bindings, unmodified original hashes and one-byte FORMAT patch verified.")
if __name__=="__main__":main()
