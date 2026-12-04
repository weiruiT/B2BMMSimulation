"""Checks independent of Garfield/Magboltz and ROOT."""
import csv
from pathlib import Path
import tempfile
import unittest

from analysis.gas_transport import COLUMNS, derive_fields, parse_fields, valid_rows


class GasTransportTests(unittest.TestCase):
    def test_field_plan(self):
        self.assertEqual(parse_fields("70000, 1000 3500"), [1000, 3500, 70000])
        for malformed in ("", "-1", "inf", "1000 1000", "0"):
            with self.assertRaises(ValueError):
                parse_fields(malformed)
        fields, info = derive_fields({"status": "passed", "sample_definition": "bulk sample",
          "regions": [dict(side=s, region=r, nominal_field_V_per_cm=n,
                           max_sampled_field_magnitude_V_per_cm=m)
                      for s, r, n, m in (("A", "drift", 3500, 3510), ("B", "drift", 1000, 1016),
                                         ("A", "amplification", 64999.99999999998, 64379),
                                         ("B", "amplification", 70000, 69296))]})
        self.assertTrue({1000, 3500, 65000, 70000}.issubset(fields))
        self.assertGreater(fields[-1], 70000)
        self.assertEqual(info["max_sampled_field_V_per_cm"], 69296)

    def test_null_uncertainties_and_signed_effective_alpha(self):
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "scan.csv"
            row = [3500, 0.01, 0.02, 0.03, 0., 0.1, -0.1, 1, 1., 2., 2., "nan", 3.]
            def write(row):
                with path.open("w", newline="") as stream:
                    writer = csv.writer(stream)
                    writer.writerow(COLUMNS)
                    writer.writerow(row)
            write(row)
            self.assertEqual(len(valid_rows(path, [3500], 1)), 1)
            row[6] = 0.
            write(row)
            with self.assertRaises(ValueError):
                valid_rows(path, [3500], 1)
            row[6] = -0.1
            row[-2] = 0.
            write(row)
            with self.assertRaises(ValueError):
                valid_rows(path, [3500], 1)


if __name__ == "__main__":
    unittest.main()
