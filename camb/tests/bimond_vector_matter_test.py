"""Independent particle-action and symmetry checks for transverse dust."""

import sys
import unittest
from pathlib import Path

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from bimond_vector_matter import transverse_dust_action, transverse_dust_routhian


class TransverseDustTest(unittest.TestCase):
    def test_expansion_of_relativistic_worldline(self):
        epsilon = sp.symbols("epsilon", real=True)
        mass, scale, lapse = sp.symbols("mass scale lapse", positive=True)
        shift, speed = sp.symbols("shift speed", real=True)
        # Evaluate -m sqrt(-g_mu_nu dx^mu/dt dx^nu/dt) independently
        # from the metric, including the quadratic shift in g_00.
        g00 = -lapse**2 + scale**2 * epsilon**2 * shift**2
        g01 = scale**2 * epsilon * shift
        g11 = scale**2
        exact = -mass * sp.sqrt(-g00 - 2 * g01 * epsilon * speed - g11 * epsilon**2 * speed**2)
        coefficient = sp.diff(exact, epsilon, 2).subs(epsilon, 0) / 2
        actual = transverse_dust_action(mass, scale, lapse, shift, speed)
        self.assertEqual(sp.simplify(coefficient - actual), 0)

    def test_common_spatial_gauge_and_independent_momenta(self):
        m, mt, a, b, lapse = sp.symbols("m mt a b lapse", positive=True)
        s, t, ud, utd, gauge_rate = sp.symbols("s t ud utd gauge_rate", real=True)
        ordinary = transverse_dust_action(m, a, 1, s, ud)
        twin = transverse_dust_action(mt, b, lapse, t, utd)
        total = ordinary + twin
        transformed = total.subs({s: s + gauge_rate, t: t + gauge_rate,
                                  ud: ud - gauge_rate, utd: utd - gauge_rate}, simultaneous=True)
        self.assertEqual(sp.expand(transformed - total), 0)
        self.assertEqual(sp.simplify(sp.diff(total, ud) - m * a**2 * (s + ud)), 0)
        self.assertEqual(sp.simplify(sp.diff(total, utd) - mt * b**2 * (t + utd) / lapse), 0)
        self.assertEqual(sp.diff(total, s) - sp.diff(total, ud), 0)
        self.assertEqual(sp.diff(total, t) - sp.diff(total, utd), 0)
        self.assertEqual(sp.diff(total, ud, utd), 0)

    def test_routhian_at_fixed_conserved_momentum(self):
        time = sp.symbols("time", real=True)
        mass, momentum = sp.symbols("mass momentum", positive=True)
        a = sp.Function("a")(time)
        lapse = sp.Function("lapse")(time)
        shift = sp.Function("shift")(time)
        speed = sp.symbols("speed", real=True)
        original = transverse_dust_action(mass, a, lapse, shift, speed)
        solved_speed = sp.solve(sp.diff(original, speed) - momentum, speed)[0]
        routhian = transverse_dust_routhian(mass, a, lapse, shift, momentum)
        self.assertEqual(sp.simplify((original - momentum * speed).subs(speed, solved_speed) - routhian), 0)
        self.assertEqual(sp.diff(routhian, shift), momentum)
        # The reconstructed momentum is constant even for evolving a and lapse.
        reconstructed = sp.diff(original, speed).subs(speed, solved_speed)
        self.assertEqual(sp.simplify(sp.diff(reconstructed, time)), 0)
        self.assertEqual(sp.simplify(sp.diff(original, shift).subs(speed, solved_speed) - momentum), 0)

    def test_label_volume_is_unchanged(self):
        x, y, z, time = sp.symbols("x y z time", real=True)
        displacement = sp.Function("displacement")(time, z)
        labels_to_positions = sp.Matrix([x + displacement, y, z])
        self.assertEqual(labels_to_positions.jacobian([x, y, z]).det(), 1)


if __name__ == "__main__":
    unittest.main()
