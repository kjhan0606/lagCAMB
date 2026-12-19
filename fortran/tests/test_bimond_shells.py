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
            fit = shells.shell_fit(r, [1] * 3, [x - 0.05 for x in target], [x + 0.05 for x in target], positive_eh=True)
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
            for g in (0.5, 1.0, 1.5):
                (mass,) = fit(g, g).enclosed
                actual = history.spherical_force_limits(1, mass)[int(not positive)].ordinary
                self.assertTrue(mp.almosteq(g, actual))

    def test_zero_twin_and_constant_mass_boundaries(self):
        for precision in (15, 45, 80):
            with mp.workdps(precision):
                for branch in (True, False):
                    for twin in (0, 2):
                        radii = list(map(mp.mpf, (1, 2, 4)))
                        g = [
                            history.spherical_force_limits(1 / r**2, twin / r**2)[int(not branch)].ordinary
                            for r in radii
                        ]
                        fit = shells.shell_fit(radii, [1] * 3, g, g, positive_eh=branch)
                        self.assertTrue(fit.feasible)
                        for mass in fit.enclosed:
                            self.assertTrue(mp.almosteq(mass, twin))

    def test_invalid(self):
        for r, m in (([1, 1], [0, 1]), ([1, 2], [1, 0]), ([1, 2], [1]), ([0, 1], [1, 1])):
            with self.assertRaises(ValueError):
                shells.shell_fit(r, m, [0, 0], [1, 1], positive_eh=True)


class ExponentialTest(unittest.TestCase):
    def test_forward_and_outer_order(self):
        with mp.workdps(70):
            for branch in (True, False):
                for ratio in map(mp.mpf, ("0.3", "1", "1.05", "2", "5")):
                    last = None
                    for t in map(mp.mpf, ("0.001", "0.1", "0.5", "1", "2", "4", "8", "16")):
                        x = ratio * t**2
                        target = x / (-mp.expm1(-t))
                        b = shells.empirical_twin_fraction(x, ratio, positive_eh=branch)
                        forward = history.spherical_force_limits(x, 0 if b is None else b * x)[int(not branch)]
                        if b is None:
                            self.assertIsNone(last)
                            self.assertLess(forward.ordinary, target)
                        else:
                            self.assertLess(abs(forward.ordinary / target - 1), mp.mpf("1e-55"))
                            if last is not None:
                                self.assertGreater(b, last)
                            last = b
                    self.assertIsNotNone(last)

    def test_low_acceleration(self):
        with mp.workdps(40):
            x = mp.mpf("1e-80")
            for positive, leading in ((True, mp.sqrt(x) / 2), (False, x / 12)):

                def fraction(ratio):
                    return shells.empirical_twin_fraction(x, ratio, positive_eh=positive)

                self.assertLess(abs(fraction(1) / leading - 1), mp.mpf("1e-35"))
                self.assertTrue(mp.almosteq(fraction(".5"), mp.mpf(".5")))
                self.assertIsNone(fraction("1.01"))

    def test_exterior_shell_conflict(self):
        with mp.workdps(60):
            radii = [mp.mpf(1), mp.mpf(2)]
            for ratio in map(mp.mpf, (".5", "1", "2")):
                target = [1 / (-(r**2) * mp.expm1(-1 / (r * mp.sqrt(ratio)))) for r in radii]
                for branch in (True, False):
                    fit = shells.shell_fit(radii, [1, 1], target, target, positive_eh=branch)
                    self.assertFalse(fit.feasible)
                    if ratio <= 1:
                        self.assertEqual(fit.conflict, (0, 1))

    def test_domain(self):
        for x, ratio in ((0, 1), (1, -1), ("nan", 1), (1, "inf")):
            with self.assertRaises(ValueError):
                shells.empirical_twin_fraction(x, ratio, positive_eh=True)

    def test_no_twin_fractional_residual(self):
        with mp.workdps(90):
            x = mp.mpf("1e-40")
            target = x / (-mp.expm1(-mp.sqrt(x)))
            rational, simple = history.spherical_force_limits(x, 0)
            for pair, leading in ((rational, mp.sqrt(x) / 4), (simple, x / 24)):
                residual = pair.ordinary / target - 1
                self.assertLess(abs(residual / leading - 1), mp.mpf("1e-18"))


class ExteriorSpeedTest(unittest.TestCase):
    def test_against_independent_shell_intervals(self):
        with mp.workdps(55):
            for radii in ((1, 2), (1, 2, 4), (".25", ".5", 1, 3, 10)):
                rs = tuple(map(mp.mpf, radii))
                xs = [1 / r**2 for r in rs]
                for ratio in map(mp.mpf, (".5", 1, "1.1", 4)):
                    target = [x / (-mp.expm1(-mp.sqrt(x / ratio))) for x in xs]
                    for branch in (True, False):
                        fit = shells.exterior_speed_fit(xs, ratio, positive_eh=branch)
                        for x, g, err in zip(xs, target, fit.signed_speed_errors):
                            pair = history.spherical_force_limits(x, x * fit.twin_fraction)[int(not branch)]
                            self.assertLess(abs(mp.sqrt(pair.ordinary / g) - 1 - err), mp.mpf("1e-45"))
                        for sign in (-1, 1):
                            eps = fit.max_speed_error + sign * mp.mpf("1e-30")
                            lower = [g * max(0, 1 - eps) ** 2 for g in target]
                            upper = [g * (1 + eps) ** 2 for g in target]
                            result = shells.shell_fit(rs, [1] * len(rs), lower, upper, positive_eh=branch)
                            self.assertEqual(result.feasible, sign > 0)

    def test_asymptotic_speed_error(self):
        with mp.workdps(65):
            x = mp.mpf("1e-36")
            for branch, leading in ((True, mp.sqrt(x) / 32), (False, x / 128)):
                # r_outer = 2 r_inner, hence x_outer = x_inner / 4.
                fit = shells.exterior_speed_fit([x, x / 4], 1, positive_eh=branch)
                self.assertLess(abs(fit.max_speed_error / leading - 1), mp.mpf("1e-16"))

    def test_boundary(self):
        self.assertEqual(shells.exterior_speed_fit([1, ".25"], 4, positive_eh=True).twin_fraction, 0)
        for xs in ([], [1], [1, 1], [1, 2], [1, -1]):
            with self.assertRaises(ValueError):
                shells.exterior_speed_fit(xs, 1, positive_eh=False)
