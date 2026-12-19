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


class ReaderModes(unittest.TestCase):
    def setUp(self):
        self.k = 2 * np.pi * 0.67 / 25 * np.array([0.5, 1.0, 7.0, 8.0, 16.0])
        self.delta = np.array([1.0e5, 2.0, -3.0, 4.0, 1.0e5])[:, None] / (1 + REDSHIFTS) ** 2

    def rows(self, b, w, vb, vw):
        from .fdm_continuity import reader_modes

        return reader_modes(self.k, b, w, vb, vw)

    def test_sign_stencil_and_cancellation(self):
        d = self.delta
        rows = self.rows(d, -d, 2 * d, -2 * d)
        self.assertEqual(len(rows), 9)
        self.assertEqual({r["status"] for r in rows}, {"consistent"})
        for r in rows:
            if r["vector"] == [0, 0, 8]:
                self.assertAlmostEqual(r["response"], 2 / np.pi)
            if r["vector"] == [2, -3, 6]:
                self.assertLess(r["gas_minus_wave_growth"], 0)
        rows = self.rows(d, d * (1 - 1.0e-8), 2 * d, 2 * d * (1 - 1.0e-8))
        self.assertEqual({r["status"] for r in rows}, {"unresolved_precision"})

    def test_global_pass_hides_sign_flip(self):
        d = self.delta
        v = 2 * d
        v[2] *= -1
        relative_closure(d, v, "test")
        rows = self.rows(d, d * 0, v, d * 0)
        self.assertEqual([r["z"] for r in rows if r["status"] == "mismatch"], [99, 49, 19])
        self.assertTrue(all(r["vector"] == [2, -3, 6] for r in rows if r["status"] == "mismatch"))

    def test_common_shift_invisible_to_relative_growth(self):
        d = self.delta
        reference = self.rows(d, -d, 2 * d, -2 * d)
        shifted = self.rows(d, -d, 2 * d + 1, -2 * d + 1)
        for original, changed in zip(reference, shifted, strict=True):
            self.assertEqual(changed["status"], "consistent")
            self.assertAlmostEqual(original["gas_minus_wave_velocity"], changed["gas_minus_wave_velocity"])
            for key in ("gas_velocity", "wave_velocity"):
                self.assertAlmostEqual(changed[key] - original[key], 1.0)
