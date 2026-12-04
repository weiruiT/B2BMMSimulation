"""Independent parser and potential-assembly regression checks (no Garfield)."""
from array import array
import math
from pathlib import Path
import tempfile
import unittest

from field.compose_field import compose, electrode_error, read_materials, read_potential, residual, write_potential


class FieldValidationTests(unittest.TestCase):
    def test_basis_assembly_and_electrode_errors(self):
        # Node ordering and signs intentionally differ; index zero is unused.
        basis = [array("d", [math.nan, 0, -1, -1, 0, 0]),
                 array("d", [math.nan, 0, 0, -1, 0, 0]),
                 array("d", [math.nan, 0, 0, 0, -1, -1]),
                 array("d", [math.nan, 0, 0, 0, 0, -1])]
        working = compose(basis, [650., 1050., 700., 300.], 5)
        self.assertEqual(list(working)[1:], [0., -650., -1700., -700., -1000.])
        groups = {"anode": {1}, "mesh_a": {2}, "cathode_a": {3},
                  "mesh_b": {4}, "cathode_b": {5}}
        expected = dict(zip(groups, working[1:]))
        self.assertEqual(set(electrode_error(working, groups, expected).values()), {0.})
        off = compose(basis, [650., 1050., 0., 0.], 5)
        self.assertEqual(list(off)[4:], [0., 0.])

    def test_scalar_material_parser(self):
        data = "LIST MATERIALS         1 TO 4 BY 1\n PROPERTY= ALL\n" + "\n".join(
            f"MATERIAL NUMBER {i}\n\n TEMP   PERX\n {value}\n"
            for i, value in enumerate([1, 4.2, 10, 10], start=1))
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "MPLIST.lis"
            path.write_text(data, encoding="ascii")
            self.assertEqual(read_materials(path), {1: 1., 2: 4.2, 3: 10., 4: 10.})
            path.write_text(data.replace("4.2", "295 4.2"), encoding="ascii")
            with self.assertRaises(ValueError):
                read_materials(path)
            path.write_text(data + "MATERIAL NUMBER 1\n TEMP PERX\n 1.0", encoding="ascii")
            with self.assertRaises(ValueError):
                read_materials(path)

    def test_potential_writeback_and_id_validation(self):
        with tempfile.TemporaryDirectory() as tmp:
            template = Path(tmp) / "PHI.lis"
            template.write_text(" TEST HEADER\n    2   -1.000D+00\n    1   0.0\n", encoding="ascii")
            potential = read_potential(template, 2)
            self.assertEqual(list(potential)[1:], [0., -1.])
            target = Path(tmp) / "PRNSOL.lis"
            write_potential(target, array("d", [math.nan, 0., -650.]), template)
            readback = read_potential(target, 2)
            self.assertEqual(residual(readback, array("d", [math.nan, 0., -650.]))["max_abs_V"], 0.)
            template.write_text("1 0.0\n1 -1.0\n", encoding="ascii")
            with self.assertRaises(ValueError):
                read_potential(template, 2)
            with self.assertRaises(ValueError):
                residual(array("d", [math.nan, math.nan]), array("d", [math.nan, 0.]))


if __name__ == "__main__":
    unittest.main()
