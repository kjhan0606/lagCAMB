"""Manufactured evolving action checks for the bordered vector equations."""

import sys
import unittest
from pathlib import Path

import mpmath as mp

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from bimond_vector_evolution import bordered_vector_rhs


class BorderedVectorTest(unittest.TestCase):
    def test_time_dependent_action_with_conserved_sources(self):
        with mp.workdps(70):
            t = mp.mpf("0.4")
            a, ad = 3 + t, mp.mpf(1)
            c, cd = 1 + t / 5, mp.mpf(1) / 5
            q, r, vq, vr = map(mp.mpf, ("0.2", "-0.3", "0.6", "0.4"))
            po, pt = mp.mpf("0.3"), mp.mpf("-0.1")
            p = po + pt
            shift = -(p + c * vq) / a
            K = mp.matrix([[1, 0, 0], [0, 0, 0], [0, 0, 1]])
            B = mp.matrix([[0, c, 0], [0, 0, 0], [0, 0, 0]])
            D = mp.matrix([[0, 0, 0], [0, a, 0], [0, 0, 0]])
            Bd = mp.matrix([[0, cd, 0], [0, 0, 0], [0, 0, 0]])
            Dd = mp.matrix([[0, 0, 0], [0, ad, 0], [0, 0, 0]])
            zeros = mp.matrix(3)
            state = mp.matrix([q, r, vq, vr, shift])
            source = mp.matrix([0, p, -pt])
            out, diag = bordered_vector_rhs(K, B, D, zeros, Bd, zeros, Dd, state, source)
            mass = 1 - c**2 / a
            mass_dot = -2 * c * cd / a + c**2 * ad / a**2
            expected_a = (p * (cd / a - c * ad / a**2) - mass_dot * vq) / mass
            expected_sdot = -(cd * vq + c * expected_a) / a + (p + c * vq) * ad / a**2
            expected = mp.matrix([vq, vr, expected_a, -pt, expected_sdot])
            self.assertLess(mp.norm(out - expected), mp.mpf("1e-60"))
            self.assertLess(diag["constraint_residual"], mp.mpf("1e-60"))
            self.assertLess(diag["linear_residual"], mp.mpf("1e-60"))
            state[4] += mp.mpf("0.01")
            with self.assertRaisesRegex(ValueError, "constraint"):
                bordered_vector_rhs(K, B, D, zeros, Bd, zeros, Dd, state, source)

    def test_regular_crossing_of_zero_shift_coefficient(self):
        with mp.workdps(70):
            c, cd, ad = mp.mpf("1.2"), mp.mpf("0.2"), mp.mpf(1)
            p, pt, shift = mp.mpf("0.3"), mp.mpf("-0.1"), mp.mpf("0.4")
            vq, vr = -p / c, mp.mpf("0.15")
            K = mp.matrix([[1, 0, 0], [0, 0, 0], [0, 0, 1]])
            B = mp.matrix([[0, c, 0], [0, 0, 0], [0, 0, 0]])
            Bd = mp.matrix([[0, cd, 0], [0, 0, 0], [0, 0, 0]])
            Dd = mp.matrix([[0, 0, 0], [0, ad, 0], [0, 0, 0]])
            zero = mp.matrix(3)
            out, diag = bordered_vector_rhs(K, B, zero, zero, Bd, zero, Dd,
                                            mp.matrix([0, 0, vq, vr, shift]), mp.matrix([0, p, -pt]))
            acceleration = -(cd * vq + ad * shift) / c
            shift_rate = -(acceleration + cd * shift) / c
            self.assertLess(mp.norm(out - mp.matrix([vq, vr, acceleration, -pt, shift_rate])), mp.mpf("1e-60"))
            self.assertTrue(mp.isfinite(diag["bordered_condition"]))

    def test_refuses_singular_bordered_system(self):
        with mp.workdps(70):
            zeros = mp.matrix(3)
            with self.assertRaisesRegex(ValueError, "Singular bordered"):
                bordered_vector_rhs(zeros, zeros, zeros, zeros, zeros, zeros, zeros,
                                    mp.matrix(5, 1), mp.matrix(3, 1))


if __name__ == "__main__":
    unittest.main()
