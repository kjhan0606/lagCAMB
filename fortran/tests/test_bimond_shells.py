"""Spherical inverse tests against the independent forward interaction."""
import unittest
from pathlib import Path

import mpmath as mp
from verify_bimond_scalar_history import load_module

root = Path(__file__).resolve().parents[2] / "camb"
history = load_module("shell_history", root / "bimond_history.py")
shells = load_module("shell_inverse", root / "bimond_shells.py")


class ShellTest(unittest.TestCase):
    def test_mimic_and_slope(self):
        with mp.workdps(80):
            for a in map(mp.mpf, ("1e-12", ".01", "1", "100", "1e12")):
                twin = shells.mimic_mass(1, a)
                target = history.spherical_force_limits(a, 0)[1].ordinary
                self.assertTrue(mp.almosteq(history.spherical_force_limits(a, twin)[0].ordinary, target))
                critical = 4 / (a + 6)
                for slope in (critical / 2, critical * 2):
                    derivative = mp.diff(lambda r: shells.mimic_mass(r, a * r**slope), 1)
                    self.assertEqual(mp.sign(derivative), mp.sign(slope - critical))

    def test_compact_source(self):
        with mp.workdps(80):
            r = [1, 2, 4]
            target = [history.spherical_force_limits(mp.mpf(1) / x**2, 0)[1].ordinary for x in r]
            fit = shells.shell_fit(r, [1] * 3, target, target, positive_eh=True)
            self.assertEqual(fit.conflict, (0, 1))
            fit = shells.shell_fit(r, [1] * 3, [x - .05 for x in target], [x + .05 for x in target], positive_eh=True)
            self.assertTrue(fit.feasible)
            self.assertEqual(list(fit.enclosed), sorted(fit.enclosed))

    def test_saturated_and_signed(self):
        for positive, cap in ((True, 2), (False, 1)):
            def fit(lo, hi):
                return shells.shell_fit([1], [1], [lo], [hi], positive_eh=positive)

            self.assertFalse(fit(1 - cap, 1 - cap).feasible)
            self.assertFalse(fit(1 + cap, 1 + cap).feasible)
            self.assertFalse(fit(2.5, 3).feasible)
            self.assertEqual(fit(-10, 10).enclosed, (0,))
            for g in (.5, 1., 1.5):
                (mass,) = fit(g, g).enclosed
                actual = history.spherical_force_limits(1, mass)[int(not positive)].ordinary
                self.assertTrue(mp.almosteq(g, actual))

    def test_zero_twin_and_constant_mass_boundaries(self):
        for precision in (15, 45, 80):
            with mp.workdps(precision):
                for branch in (True, False):
                    for twin in (0, 2):
                        radii = list(map(mp.mpf, (1, 2, 4)))
                        g = [history.spherical_force_limits(1 / r**2, twin / r**2)[int(not branch)].ordinary
                             for r in radii]
                        fit = shells.shell_fit(radii, [1] * 3, g, g, positive_eh=branch)
                        self.assertTrue(fit.feasible)
                        for mass in fit.enclosed:
                            self.assertTrue(mp.almosteq(mass, twin))

    def test_invalid(self):
        for r, m in (([1, 1], [0, 1]), ([1, 2], [1, 0]), ([1, 2], [1]), ([0, 1], [1, 1])):
            with self.assertRaises(ValueError):
                shells.shell_fit(r, m, [0, 0], [1, 1], positive_eh=True)
