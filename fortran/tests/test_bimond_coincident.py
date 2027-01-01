"""Algebraic checks for the constrained vector interface, independent of the full action audit."""

import sys
import unittest
from pathlib import Path

import mpmath as mp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
from bimond_coincident import CoincidentVector, effective_weights, relative_coefficients  # noqa: E402


class SharedVectorTest(unittest.TestCase):
    def test_bare_dust(self):
        mode = CoincidentVector.at(2, 2, -6, 5, 0, 0, 3, 1)
        self.assertEqual((mode.b, mode.c), (mp.mpf("1.5"), mp.mpf("-1.5")))
        self.assertEqual(mode.common_shear, mp.mpf("0.2"))
        p, y = mode.algebraic()
        self.assertEqual(p, 0)
        self.assertEqual(mode.c * y + mode.source, 0)
        with self.assertRaisesRegex(ValueError, "algebraic"):
            mode.rates(0, 0)

    def test_exchange(self):
        with mp.workdps(50):
            first = CoincidentVector.at(3, 1, -2, 4, "0.25", "0.2", 2, 7)
            second = CoincidentVector.at(3, 1, -2, 4, "0.25", "0.2", 7, 2)
            self.assertEqual(first.common_shear, second.common_shear)
            self.assertEqual(first.rates(1, -2), tuple(-x for x in second.rates(-1, 2)))
            with self.assertRaisesRegex(ValueError, "initial data"):
                first.algebraic()

    def test_reconstruction(self):
        with mp.workdps(60):
            for a in (mp.mpf("0.01"), mp.mpf("1.5")):
                mode = CoincidentVector.at(a, 3, -8, 5, "0.25", "0.2", 11, -4)
                y, m = mp.mpf(3), mp.mpf(-2)
                dy, dm, p = mode.rates(y, m)
                self.assertLess(abs(mode.b * p + 5 * m / a), mp.mpf("1e-47"))
                self.assertLess(abs((dy + 12 * y + 5 * p / a) / 4 - m), mp.mpf("1e-47"))
                self.assertLess(abs(a**3 * (dm - 3 * m - mode.c * y) - 15 / (2 * a)), mp.mpf("1e-47"))
                self.assertLess(abs(a**3 * 5 * mode.common_shear / 2 - 7), mp.mpf("1e-47"))

    def test_crossing(self):
        # Radiation background with B=1/4. Eliminating p using dy/dt would divide by zero.
        mode = CoincidentVector.at(2, 1, -2, 4, "-0.0625", 0, 7, -7)
        self.assertEqual(mode.b + mode.eta_trace * mode.physical_k**2, 0)
        self.assertEqual(mode.common_shear, 0)
        for m in (0, 1, -3):
            dy, dm, p = mode.rates(2, m)
            self.assertEqual(dy, -8)
            self.assertEqual(mode.b * p + mode.physical_k * m, 0)
            self.assertEqual(dm, m - mp.mpf("0.5") + mp.mpf(14) / 32)

    def test_degeneracy(self):
        for h, slope, q in [(0, 0, 0), (1, -2, "0.125"), (1, "-1.5", "0.15"), (1, 0, "0.1875")]:
            with self.assertRaisesRegex(ValueError, "constraint B"):
                CoincidentVector.at(1, h, slope, 1, 1, q)
        with self.assertRaisesRegex(ValueError, "constraint C"):
            CoincidentVector.at(1, 1, -2, 1, 0, "-0.125")
        self.assertEqual(CoincidentVector.at(1, 1, -2, 1, 1, "-0.125").c, 0)

    def test_invalid_state(self):
        for k in (0, -1, "nan", "inf"):
            with self.assertRaises(ValueError):
                CoincidentVector.at(1, 1, -2, k, 1, 0)
        with self.assertRaises(ValueError):
            CoincidentVector.at(1, 1, -2, 2, 1, 0).rates(1, "nan")

    def test_centres_and_units(self):
        self.assertEqual(effective_weights(2, 4, 3, 5, 7, 11, 13), (-85, -92))
        for slope in (-2, -1.5, 0):
            b, c = relative_coefficients(1, slope, 0.25)
            self.assertEqual(relative_coefficients(2, 4 * slope, 0.25), (4 * b, 4 * c))


if __name__ == "__main__":
    unittest.main()
