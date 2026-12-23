from pathlib import Path
import sys
import unittest
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"analysis"))
from depth_response import accumulate


class TimeShiftTests(unittest.TestCase):
    def test_fractional_bin_conserves_charge_and_centroid(self):
        current = np.array([0.,-1.,-3.,0.,0.])
        for shift in (-1., -.3, 0., .5, 1.7):
            out = np.zeros_like(current)
            accumulate(out, current, shift)
            self.assertAlmostEqual(out.sum(),current.sum())
            self.assertAlmostEqual(np.dot(out,np.arange(5)),np.dot(current,np.arange(5)+shift))

    def test_cannot_wrap_or_crop(self):
        for shift in (-.01, 1., np.nan):
            with self.assertRaises(ValueError):
                accumulate(np.zeros(2),np.ones(2),shift)
