import json
from pathlib import Path
import sys
import tempfile
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from config.result_paths import (SINGLE, GAS, SCANS, LEGACY_PROJECT, LEGACY_REFERENCE_BASIS,
                                 resolve_existing, new_run_path, run_id_exists)


class TestResultPaths(unittest.TestCase):
    def test_relocated_file_and_archived_id(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td)
            result=root/"results";result.mkdir()
            destination=root/"results"/GAS/"old_gas"
            destination.mkdir(parents=True)
            data=destination/"gas.csv";data.write_text("data")
            archive=root/"archive/results/unused";archive.mkdir(parents=True)
            (result/"catalog.json").write_text(json.dumps({"moves":[
                {"old":"results/old_gas","new":f"results/{GAS}/old_gas","status":"moved"},
                {"old":"results/unused","new":"archive/results/unused","status":"moved"},
            ]}))
            self.assertEqual(resolve_existing(root/"results/old_gas/gas.csv",root), data)
            self.assertEqual(resolve_existing("results/old_gas/gas.csv",root), data)
            self.assertEqual(resolve_existing(root/"results/unused",root), archive)
            self.assertTrue(run_id_exists("old_gas",root))
            self.assertTrue(run_id_exists("unused",root))
            with self.assertRaises(FileExistsError):
                new_run_path(SINGLE,"old_gas",project=root)
            with self.assertRaises(FileNotFoundError):
                resolve_existing(root/"results/missing",root)

    def test_known_wsl_migration_paths(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            basis = root / "field/maps/B2B_3mm"
            basis.mkdir(parents=True)
            marker = basis / "unit_test_migrated_geometry.txt"
            marker.write_text("geometry")
            target = root / "results/04_primary_ionisation/unit_test_migrated_input"
            target.mkdir(parents=True)
            primary = target / "primary_settings.json"
            primary.write_text("{}")
            self.assertEqual(resolve_existing(LEGACY_REFERENCE_BASIS / marker.name, root), marker)
            self.assertEqual(resolve_existing(LEGACY_REFERENCE_BASIS, root,
                                             reference_basis=basis), basis)
            self.assertEqual(resolve_existing(LEGACY_PROJECT / primary.relative_to(root), root), primary)
            with self.assertRaises(FileNotFoundError):
                resolve_existing(Path("/some_unrelated_reference") / marker.name, root)
            with self.assertRaises(ValueError):
                resolve_existing(LEGACY_REFERENCE_BASIS / "../unsafe", root,
                                 reference_basis=basis)

    def test_new_run_and_scan_layout(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td)
            path=new_run_path(GAS,"gas_new",project=root)
            self.assertEqual(path,root/"results"/GAS/"gas_new")
            path.mkdir(parents=True)
            self.assertTrue(run_id_exists("gas_new",root))
            point=new_run_path(SINGLE,"scan_test_0000","test",project=root)
            self.assertEqual(point,root/"results"/SCANS/"test/points/scan_test_0000")
            point.mkdir(parents=True)
            self.assertTrue(run_id_exists(point.name,root))
            with self.assertRaises(ValueError):
                new_run_path(SINGLE,"../unsafe",project=root)
            with self.assertRaises(ValueError):
                new_run_path(GAS,"safe","unexpected_scan",project=root)

    def test_scan_prefix_and_catalog_safety(self):
        with tempfile.TemporaryDirectory() as td:
            root=Path(td)
            target=root/"results"/SCANS/"test";target.mkdir(parents=True)
            (target/"scan_manifest.json").write_text("{}")
            (root/"results/catalog.json").write_text(json.dumps({"moves":[
                {"old":"results/scans","new":f"results/{SCANS}","status":"moved"}]}))
            self.assertEqual(resolve_existing(root/"results/scans/test/scan_manifest.json",root),
                             target/"scan_manifest.json")

if __name__=="__main__":
    unittest.main()
