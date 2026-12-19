"""Synthetic wavenumber dependence and exact interior failure cases."""

import unittest

import mpmath as mp
import sympy as sp
from bimond_kinetic_band import check_powers, determinant_ratio, kinetic_band
from test_bimond_coupled_twin import fixture
from verify_bimond_coupled_twin import operator_inertia


class KineticBand(unittest.TestCase):
    def test_interior_double_root(self):
        with mp.workdps(75):
            out = determinant_ratio(mp.eye(2), -mp.eye(2), -1, 3)
            self.assertEqual(out["status"], "possible_zero")
            self.assertEqual(out["at_t"], 1)
            self.assertEqual(out["minimum"], 0)

    def test_direct_determinants(self):
        with mp.workdps(75):
            m = mp.matrix([[2, 3, 0], [3, 1, 1], [0, 1, 7]])
            u = mp.matrix([[1, 2], [2, -2]])
            out = determinant_ratio(m, u, -1, 5)
            for t in (-1, 0, 1, 3, 5):
                changed = m.copy()
                changed[1:, 1:] += t * u
                predicted = 1 + t * out["linear"] + t**2 * out["quadratic"]
                self.assertLess(abs(mp.det(changed) / mp.det(m) - predicted), 1.0e-65)

    def test_coupled_fixture(self):
        with mp.workdps(75):
            system, values = fixture(True)
            op = system.evaluate(values)
            out = kinetic_band(op, operator_inertia(op))
            self.assertEqual(out["status"], "constant_index")
            for k in (1, 100, 1000):
                actual = operator_inertia(system.evaluate(dict(values, k=k)))
                self.assertEqual(out["negative_directions"], actual["reduced_negative"])
            system.blocks["Ay"][0, 0] += system.symbols["k"] ** 4
            with self.assertRaises(ValueError):
                check_powers(system)

    def test_interior_change_of_inertia(self):
        with mp.workdps(75):
            system, values = fixture(True)
            # Kd_00=1 and Ay_00=1, so K_eff,00=1-k^2/100.
            k = system.symbols["k"]
            system.blocks["Kd"][0, 0] = sp.S.One
            system.blocks["Ay"][0, 0] = sp.S.One
            system.blocks["C"][0, 0] = k / 10
            op = system.evaluate(values)
            index = operator_inertia(op)
            far = operator_inertia(system.evaluate(dict(values, k=20)))
            self.assertEqual(far["reduced_negative"], index["reduced_negative"] + 1)
            self.assertEqual(kinetic_band(op, index, high=9)["status"], "constant_index")
            out = kinetic_band(op, index, high=20)
            self.assertEqual(out["status"], "unresolved")
            self.assertEqual(out["bordered"]["status"], "possible_zero")
            self.assertEqual(out["shifts"]["status"], "positive")
            self.assertIsNone(out["negative_directions"])
            partition = out["partition"]
            self.assertEqual(partition["candidates"][0]["source"], "bordered")
            self.assertLess(abs(partition["candidates"][0]["k"] - 10), mp.mpf("1e-60"))
            for sub in partition["open_intervals"]:
                direct = operator_inertia(system.evaluate(dict(values, k=sub["k_probe"])))
                self.assertEqual(sub["negative_directions"], direct["reduced_negative"])

    def test_shift_pole(self):
        with mp.workdps(75):
            system, values = fixture(True)
            k = system.symbols["k"]
            system.blocks["Ay"][0, 0] = 1 - k**2 / 100
            system.blocks["C"][0, 0] = k / 10
            op = system.evaluate(values)
            out = kinetic_band(op, operator_inertia(op), high=20)
            partition = out["partition"]
            self.assertEqual([x["source"] for x in partition["candidates"]], ["bordered", "shifts"])
            self.assertLess(abs(partition["candidates"][1]["k"] - 10), mp.mpf("1e-60"))
            for sub in partition["open_intervals"]:
                direct = operator_inertia(system.evaluate(dict(values, k=sub["k_probe"])))
                self.assertEqual(sub["negative_directions"], direct["reduced_negative"])
            self.assertIsNone(kinetic_band(op, operator_inertia(op), high=10)["partition"])

    def test_two_roots_and_degeneracy(self):
        from bimond_kinetic_band import candidate_roots

        with mp.workdps(75):
            for diag in ((-1, -1), (-1, 0)):
                ratio = determinant_ratio(mp.eye(2), mp.diag(diag), -1, 1)
                self.assertIsNone(candidate_roots(ratio, -1, 1))
            ratio = determinant_ratio(mp.eye(2), mp.diag([-1, -2]), -1, 2)
            self.assertEqual(candidate_roots(ratio, -1, 2), [mp.mpf("0.5"), 1])
