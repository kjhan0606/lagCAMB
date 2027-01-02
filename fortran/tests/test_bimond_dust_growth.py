"""Algebra and precision checks for the two regular amplitudes."""

import sys
import unittest
from pathlib import Path

import mpmath as mp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
from bimond_dust_growth import RegularMatterMode, _shape  # noqa: E402
from bimond_shared_dust import SharedDust  # noqa: E402


class RegularModeTest(unittest.TestCase):
    def test_regular_limit(self):
        with mp.workdps(40):
            x = mp.mpf("1e-70")
            log, slope = _shape(x)
            self.assertTrue(mp.almosteq(log / x**2, mp.mpf(1) / 6))
            self.assertTrue(mp.almosteq(slope / x, mp.mpf(1) / 3))

    def test_shape(self):
        with mp.workdps(60):
            for x in map(mp.mpf, ["0.05", "0.9999999", "1", "2.5", "1000"]):
                log, slope = _shape(x)
                self.assertTrue(mp.almosteq(log, mp.log(mp.sinh(x) / x)))
                self.assertLess(abs(slope - (mp.coth(x) - 1 / x)), mp.mpf("1e-55"))
            log, slope = _shape(mp.mpf("1e7"))
            self.assertEqual(log, mp.mpf("1e7") - mp.log(2 * 10**7))
            self.assertEqual(slope, mp.mpf("0.9999999"))

    def test_normalization(self):
        with mp.workdps(45):
            model = SharedDust(3, 0, 4)
            start, end = (RegularMatterMode.at(model, a) for a in ("0.25", 1))
            self.assertEqual(start.x, 4)
            self.assertEqual(end.x, 8)
            self.assertTrue(mp.almosteq(mp.exp(end.log_gain_from(start)), mp.cosh(4)))
            self.assertEqual(end.state(3, 0), (3, 8, 0, 0))
            _, scale = end.crest_scales(5)
            seed = mp.exp(end.log_initial_ceiling(start, 5, "0.01"))
            self.assertTrue(mp.almosteq(seed * mp.cosh(4) * scale, mp.mpf("0.01")))

    def test_same_parameters_at_higher_precision(self):
        model = SharedDust(5, 0, 3)
        start = RegularMatterMode.at(model, 2)
        with mp.workdps(65):
            end = RegularMatterMode.at(model, 3)
            self.assertGreater(end.log_gain_from(start), 0)

    def test_crest_source(self):
        with mp.workdps(50):
            for k in ("0.0001", "2", "500"):
                mode = RegularMatterMode.at(SharedDust(3, 0, k), 1)
                y, ratio = mode.crest_scales(5)
                # At a=H=1, x=2k and the regular count is sinh(x)/x.
                x = 2 * mp.mpf(k)
                r = (x * mp.coth(x) - 1) / 2
                self.assertAlmostEqual(float(y / (r / 5)), 1.0, places=13)
                self.assertAlmostEqual(float(ratio / (r * (4 * r + x**2 / 4) / 60)), 1.0, places=13)

    def test_domain(self):
        with self.assertRaises(ValueError):
            RegularMatterMode.at(SharedDust(1, 1, 3), 1)
        mode = RegularMatterMode.at(SharedDust(3, 0, 1), 1)
        for mass, k in [(4, 1), (3, 2)]:
            with self.assertRaises(ValueError):
                mode.log_gain_from(RegularMatterMode.at(SharedDust(mass, 0, k), 1))
        for value in ("inf", 0, -1):
            with self.assertRaises(ValueError):
                mode.crest_scales(value)
            with self.assertRaises(ValueError):
                mode.log_initial_ceiling(mode, 1, value)


if __name__ == "__main__":
    unittest.main()
