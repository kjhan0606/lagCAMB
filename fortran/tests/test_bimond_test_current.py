"""Synthetic geodesic and continuity tests. No archived history is read."""

import sys
import unittest
from pathlib import Path

import mpmath as mp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
from bimond_test_current import response

FIELDS = ["zeta", "phihat", "zetahat", "ellhat", "chi"]
ORDER = FIELDS + [name + "_dot" for name in FIELDS]


def sample(t):
    matrix = mp.zeros(10)
    matrix[1, 0] = 1 + t**2
    matrix[2, 1] = 2 + t
    matrix[3, 1] = 3 * t
    shift = mp.zeros(2, 10)
    shift[0, 2] = 100
    shift[1, 2] = t**2
    # X=2, X/b^2=1+t. Ordinary scale and shift must have no effect.
    state = [5, mp.log(2 / (1 + t)) / 2, mp.log(2), 0, 0, 0]
    return dict(tau=t, background_log_state=state, fundamental_matrix=matrix.tolist(), shift=shift.tolist())


class PassiveTwin(unittest.TestCase):
    def test_quadratic_forcing(self):
        with mp.workdps(60):
            for count in (3, 5, 9):
                data = [sample(mp.mpf(i) / (count - 1)) for i in range(count)]
                result = response(data, 3, ORDER)
                # p=6t+2t^3. Integral (1+t)p = 3+2+1/2+2/5.
                for key, expected in [
                    ("density_contrast", ["-17.7", -5, 1, 1, "-4.5"]),
                    ("covariant_momentum", [8, 0, 0, 0, 1]),
                    ("coordinate_velocity", [16, 0, -1, 0, 2]),
                ]:
                    for index, value in zip((0, 1, 2, 10, 11), expected, strict=True):
                        self.assertLess(abs(result[key][index] - mp.mpf(value)), mp.mpf("1e-50"))
                self.assertFalse(result["physical_transfer_functions"])
                self.assertFalse(result["backreaction"])

    def test_exponential_lapse_convergence(self):
        # b=1, X=exp(t), phihat=1, k=1. The exact solution has delta=-p^2/2.
        with mp.workdps(60):
            previous = None
            for panels in (1, 2, 4, 8):
                data = []
                for i in range(2 * panels + 1):
                    t = mp.mpf(i) / (2 * panels)
                    row = sample(t)
                    row["background_log_state"] = [0, 0, t, 0, 0, 1]
                    row["fundamental_matrix"][1][0] = 1
                    data.append(row)
                result = response(data, 1, ORDER)
                self.assertEqual(result["panels"], panels)
                p = mp.e - 1
                errors = [abs(result["covariant_momentum"][0] - p), abs(result["density_contrast"][0] + p**2 / 2)]
                if previous:
                    for old, new in zip(previous, errors, strict=True):
                        self.assertTrue(15 < old / new < 17)
                previous = errors

    def test_invalid_basis(self):
        rows = [sample(mp.mpf(i)) for i in range(3)]
        for grid, k, order in [(rows[:2], 1, ORDER), (rows, 0, ORDER), (rows, 1, ORDER[::-1])]:
            with self.assertRaises(ValueError):
                response(grid, k, order)
        rows[1]["tau"] = ".6"
        with self.assertRaisesRegex(ValueError, "midpoint"):
            response(rows, 1, ORDER)
        rows[1]["tau"] = "nan"
        with self.assertRaisesRegex(ValueError, "Nonfinite"):
            response(rows, 1, ORDER)
