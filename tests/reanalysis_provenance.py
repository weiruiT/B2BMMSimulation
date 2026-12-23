#!/usr/bin/env python3
"""Recheck the two historical derivative ROOTs against their recorded CSV inputs."""
import sys
from pathlib import Path

project=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(project/"analysis"))
from audit_results import crosscheck
from phase2_common import read_json,write_json,resolve_existing,sha
import ROOT

archive=project/"results/07_verification/phase1/phase1_reanalysis_1796353807"
provenance=read_json(archive/"analysis_provenance.json")
reports={}
for phase in ("phase0","phase1"):
    p=provenance["sources"][phase]
    source=resolve_existing(project/"results"/p["run_id"])
    assert sha(source/"run_parameters.json")==p["run_parameters_sha256"]
    for rel,expected in p["files_sha256"].items():
        assert sha(source/rel.replace("\\","/"))==expected
    root_path=archive/f"{phase}_validation.root"
    assert sha(root_path)==provenance["outputs"][root_path.name]
    f=ROOT.TFile.Open(str(root_path));assert f and not f.IsZombie()
    reports[phase]={"source":str(source),"tree_checks":{}}
    for side in "AB":
        tree=f"validation_{side}"
        check=crosscheck(f.Get(tree),source/"csv"/f"{tree}.csv")
        summary=read_json(archive/f"{phase}_summary.json")[tree]
        assert check["entries"]==summary["events"]
        assert check["aggregate"]["n_collected"]["positive"]==summary["events_with_collected_charge"]
        assert check["aggregate"]["n_collected"]["sum"]/summary["events"]==summary["mean_collected_electrons_per_injected_electron"]
        reports[phase]["tree_checks"][tree]=check
    f.Close()
write_json(Path(sys.argv[1]),{"status":"VERIFIED","reports":reports})
print("Verified 2 historical derivative ROOTs / 4 trees against frozen source CSV and provenance hashes.")
