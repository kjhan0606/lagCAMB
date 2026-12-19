import unittest

import sympy as sp
from verify_bimond_scalar_band import audit, certificate, exact_coefficients, negative_count, sign


class BandTests(unittest.TestCase):
    def test_log_and_radical_coefficients(self):
        k = sp.Symbol("k")
        x = 10**12 * sp.log(2)
        matrix = sp.Matrix([[x, k * sp.sqrt(2)], [k * sp.sqrt(2), -x]])
        self.assertEqual(exact_coefficients(matrix), [1, 0, -(x**2) - 2 * k**2])
        self.assertEqual(certificate(matrix, k)["lower_k"], 0)
        self.assertEqual(negative_count(matrix.subs(k, 10)), 1)

    def test_exact_signs(self):
        self.assertEqual(sign(sp.log(2) - sp.Rational(69, 100)), 1)
        self.assertEqual(sign(sp.sqrt(2) - 2 / sp.sqrt(2)), 0)
        self.assertEqual(sign(sp.log(2) ** 2 - sp.Rational(1, 2)), -1)
        with self.assertRaises(ValueError):
            sign(sp.pi)

    def test_inertia_subtracts_shift(self):
        k = sp.Symbol("k")
        result = audit(sp.diag(-3, -2, 4), sp.Matrix([[0], [0], [k]]), sp.diag(-1), k)
        self.assertEqual(result["negatives_at_k10"], 2)
        self.assertEqual(result["certified_interval"], "k>0")
        self.assertEqual(negative_count(sp.Matrix([[0, 1], [1, 0]])), 1)

    def test_singularities_limit_the_claim(self):
        k = sp.Symbol("k")
        for root, lower in ((0, 0), (3, 10), (10, None), (55, None)):
            self.assertEqual(certificate(sp.diag(k**2 - root**2), k)["lower_k"], lower)
        result = audit(sp.eye(1), sp.ones(1), sp.diag(k**2 - 55**2), k)
        self.assertIsNone(result["certified_interval"])
        with self.assertRaises(ValueError):
            certificate(sp.diag(k), k)
