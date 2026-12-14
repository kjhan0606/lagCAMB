"""Algebraic fixtures for the positive EH principal tensor operator."""

import unittest
from pathlib import Path

import mpmath as mp
from verify_bimond_scalar_history import load_module

history = load_module("test_bimond_history_module", Path(__file__).resolve().parents[2] / "camb/bimond_history.py")


class CharacteristicTest(unittest.TestCase):
    def test_unequal_cones(self):
        with mp.workdps(60):
            p = history.positive_eh_tensor_vector((0, -mp.log(2) / 2, mp.log(2) / 2), 1 / mp.sqrt(8))
            k, g = p.tensor_kinetic, p.tensor_gradient
            self.assertLess(abs(mp.det(g - k) + p.m**2 * (1 - p.s)**2), mp.mpf("1e-55"))
            slow, fast = history.tensor_characteristics(p)
            self.assertTrue(0 < slow < 1 < fast < 1 / p.s)
            self.assertLess(abs(slow * fast - mp.det(g) / mp.det(k)), mp.mpf("1e-55"))
            for root in (slow, fast):
                self.assertLess(abs(mp.det(g - root * k)), mp.mpf("1e-55"))

    def test_coincident_cones(self):
        p = history.positive_eh_tensor_vector((0, 0, 0), "0.25")
        self.assertIsNone(p.vector_relative_kinetic)
        for root in history.tensor_characteristics(p):
            self.assertAlmostEqual(float(root), 1)

    def test_indefinite_gradient(self):
        p = history.positive_eh_tensor_vector((0, 0, 0), "0.75")
        with self.assertRaises(history.HistoryDomainError):
            history.tensor_characteristics(p)
