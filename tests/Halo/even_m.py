"""EVEN_M must be equivalent to explicitly zeroing odd spherical orders."""

from pathlib import Path
from tempfile import TemporaryDirectory
import unittest

import numpy as np
import pyEXP


class EvenMTest(unittest.TestCase):
    def test_spherical_modes(self):
        with TemporaryDirectory() as directory:
            config = f"""
id: sphereSL
parameters:
  numr: 400
  rmin: 0.0001
  rmax: 1.95
  rmapping: 0.0667
  Lmax: 4
  nmax: 4
  modelname: "{Path(__file__).with_name('SLGridSph.model').resolve()}"
  cachename: "{directory}/cache.h5"
"""
            plain = pyEXP.basis.Basis.factory(config)
            even = pyEXP.basis.Basis.factory(config + "  EVEN_M: true\n")
            points = np.array([[0.06, 0.02, 0.03], [-0.3, 0.5, 0.4],
                               [0.2, -0.7, -0.1]])
            coefs = plain.createFromArray(np.ones(2) / 2, points[:2].T.copy(), 0.0)

            def evaluate(basis, values):
                coefs.assign(values, 4, 4)
                basis.set_coefs(coefs)
                return np.array([np.r_[basis.getFields(*p), basis.getAccel(*p)]
                                 for p in points])

            for degree, order in [(0, 0), (2, 1), (2, 2), (3, 2),
                                  (4, 2), (4, 3), (4, 4)]:
                with self.subTest(degree=degree, order=order):
                    values = np.zeros((15, 4), complex)
                    row = degree * (degree + 1) // 2 + order
                    values[row, 0] = 1 + 0.5j if order else 1
                    actual = evaluate(even, values)
                    if order % 2:
                        values.fill(0)
                    expected = evaluate(plain, values)
                    if order % 2 == 0:
                        self.assertGreater(np.max(np.abs(expected)), 0)
                    np.testing.assert_allclose(actual, expected, atol=1e-12,
                                               rtol=1e-12, equal_nan=False)


if __name__ == "__main__":
    unittest.main()
