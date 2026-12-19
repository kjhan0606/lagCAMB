"""Regression for compilation of the expanded BIMOND dust reconstruction."""

import sys
import unittest
from pathlib import Path
from types import SimpleNamespace

import mpmath as mp
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from bimond_scalar import ScalarReductionError, ScalarSystem


class ScalarSumTest(unittest.TestCase):
    def test_long_sum_real_complex_and_precision_reuse(self):
        cache = SimpleNamespace(_compiled={})
        x = sp.Symbol("x")
        poly = sp.Add(*(x**i for i in range(4096)))
        for digits in (40, 80):
            with mp.workdps(digits):
                for z in (mp.mpf("0.99"), mp.mpc("-0.999", "0.01")):
                    value = ScalarSystem._evaluate(cache, "long", poly, {x: z})
                    self.assertLess(abs(value - (1 - z**4096) / (1 - z)), 10000 * mp.eps)
        self.assertEqual(len(cache._compiled), 1)
        with self.assertRaises(ScalarReductionError):
            ScalarSystem._evaluate(cache, "long", poly, {})

    def test_matrix_and_small_sum_keep_shapes(self):
        cache = SimpleNamespace(_compiled={})
        x = sp.Symbol("x")
        self.assertEqual(ScalarSystem._evaluate(cache, "short", x + 1, {x: 2}), 3)
        matrix = sp.Matrix([x, x + 1])
        self.assertEqual(ScalarSystem._evaluate(cache, "column", matrix, {x: 2}), mp.matrix([2, 3]))


if __name__ == "__main__":
    unittest.main()
