import unittest

import numpy as np

from .fdm_continuity import REDSHIFTS, relative_closure


class RelativeContinuityTest(unittest.TestCase):
    def setUp(self):
        a = 1 / (1 + REDSHIFTS)
        self.delta = np.array([[3.0], [-2.0]]) * a**2
        self.velocity = 2 * self.delta

    def test_known_growth(self):
        report = relative_closure(self.delta, self.velocity, "test")
        self.assertLess(max(row["relative_error"] for row in report), 2e-6)

    def test_wrong_sign_scale_order_and_copied_velocity(self):
        for v in (-self.velocity, self.velocity / 2, self.velocity[:, ::-1], self.velocity * 0):
            with self.assertRaises(ValueError):
                relative_closure(self.delta, v, "test")

    def test_bad_time_grid(self):
        with self.assertRaises(ValueError):
            relative_closure(self.delta[:, :-1], self.velocity[:, :-1], "test")
