"""Algebraic fixtures for the positive EH principal tensor operator."""

import unittest
from pathlib import Path

import mpmath as mp
from verify_bimond_scalar_history import load_module

history = load_module("test_bimond_history_module", Path(__file__).resolve().parents[2] / "camb/bimond_history.py")


class InteractionTest(unittest.TestCase):
    def test_signed_primitive(self):
        # Integrate M' after Z' = Z*u**2. Dividing by Z keeps the
        # quadrature O(1) even when the primitive is far below epsilon.
        for precision in (40, 80):
            with mp.workdps(precision):
                interaction = history.SignedRationalInteraction()
                for arg in ("1e-200", "1e-60", "0.999999999", "1", "1.000000001", "100"):
                    magnitude = mp.mpf(arg)
                    expected = mp.quad(lambda u: 4 * u / (4 + mp.sqrt(magnitude) * u), [0, 1])
                    for z in (magnitude, -magnitude):
                        with self.subTest(z=z, precision=precision):
                            actual = interaction.jet(z)[0] / z
                            self.assertLess(abs(actual / expected - 1), 100 * mp.eps)

    def test_offset_and_domain(self):
        with mp.workdps(60):
            for z in (mp.mpf("-0.25"), mp.mpf("4")):
                base = history.SignedRationalInteraction().jet(z)
                shifted = history.SignedRationalInteraction(m0="1.25").jet(z)
                self.assertTrue(mp.almosteq(shifted[0] - base[0], mp.mpf("1.25")))
                self.assertEqual(shifted[1:], base[1:])
            for z in (0, mp.inf, -mp.inf, mp.nan):
                with self.assertRaises(history.HistoryDomainError):
                    history.SignedRationalInteraction().jet(z)


class SphericalTest(unittest.TestCase):
    def test_fluxes_and_sector_signs(self):
        with mp.workdps(90):
            interaction = history.SignedRationalInteraction()
            for a, b in (("2", "0"), ("0", "2"), ("3", "1"), ("1e-24", "0"), ("0", "1e24")):
                a, b = mp.mpf(a), mp.mpf(b)
                rational, simple = history.spherical_force_limits(a, b)
                y = rational.ordinary - rational.twin
                derivative = interaction.jet(y**2)[1]
                self.assertTrue(mp.almosteq(rational.ordinary + rational.twin, a + b))
                self.assertLess(abs(y * (1 - 2 * derivative) / (a - b) - 1), mp.mpf("1e-64"))
                self.assertTrue(mp.almosteq(simple.ordinary - simple.twin, a - b))
                expected = (a - b) * (mp.sqrt(1 + 4 / abs(a - b)) - 1) / 2
                self.assertLess(abs((simple.twin - b) / expected - 1), mp.mpf("1e-62"))

    def test_ordinary_source(self):
        rational, simple = history.spherical_force_limits(2, 0)
        self.assertEqual((rational.ordinary, rational.twin), (3, -1))
        self.assertTrue(mp.almosteq(simple.ordinary, 1 + mp.sqrt(3)))
        self.assertTrue(mp.almosteq(simple.twin, mp.sqrt(3) - 1))

    def test_equal_sector_limit_and_domains(self):
        for a in (0, 3):
            for pair in history.spherical_force_limits(a, a):
                self.assertEqual((pair.ordinary, pair.twin), (a, a))
        for bad in (-1, "nan", "inf"):
            with self.assertRaises(ValueError):
                history.spherical_force_limits(1, bad)


class CharacteristicTest(unittest.TestCase):
    def test_unequal_cones(self):
        with mp.workdps(60):
            p = history.positive_eh_tensor_vector((0, -mp.log(2) / 2, mp.log(2) / 2), 1 / mp.sqrt(8))
            k, g = p.tensor_kinetic, p.tensor_gradient
            self.assertLess(abs(mp.det(g - k) + p.m**2 * (1 - p.s) ** 2), mp.mpf("1e-55"))
            slow, fast = history.tensor_characteristics(p)
            self.assertTrue(0 < slow < 1 < fast < 1 / p.s)
            self.assertLess(abs(slow * fast - mp.det(g) / mp.det(k)), mp.mpf("1e-55"))
            for root in (slow, fast):
                self.assertLess(abs(mp.det(g - root * k)), mp.mpf("1e-55"))

    def test_ordinary_propagator(self):
        with mp.workdps(70):
            p = history.positive_eh_tensor_vector((0, -mp.log(2) / 2, mp.log(2) / 2), 1 / mp.sqrt(8))
            poles = history.ordinary_tensor_poles(p)
            k, g = p.tensor_kinetic, p.tensor_gradient
            self.assertEqual(len(poles), 2)
            for speed, weight in poles:
                self.assertGreater(weight, 0)
                other = sum(u for u, _ in poles) - speed
                cofactor = (g[1, 1] - speed * k[1, 1]) / (mp.det(k) * (other - speed))
                self.assertLess(abs(weight - cofactor), mp.mpf("1e-60"))
            self.assertLess(abs(sum(w for _, w in poles) - (k**-1)[0, 0]), mp.mpf("1e-60"))
            for u in (-1, 0, 1, 1 / p.s):
                value = sum(w / (speed - u) for speed, w in poles)
                self.assertLess(abs(value - ((g - u * k) ** -1)[0, 0]), mp.mpf("1e-60"))

    def test_coincident_cones(self):
        p = history.positive_eh_tensor_vector((0, 0, 0), "0.25")
        self.assertIsNone(p.vector_relative_kinetic)
        ((speed, weight),) = history.ordinary_tensor_poles(p)
        self.assertEqual(speed, 1)
        self.assertAlmostEqual(float(weight), 1.5)
        for root in history.tensor_characteristics(p):
            self.assertAlmostEqual(float(root), 1)

    def test_coincident_metrics_at_the_rational_zero_field_limit(self):
        with mp.workdps(90):
            geometry = (0, 0, 0)
            relative = mp.matrix([1, -1])
            shared = mp.matrix([1, 1])
            interaction = history.SignedRationalInteraction()
            for contrast in ("1e-4", "1e-14", "1e-30"):
                ordinary = 1 + mp.mpf(contrast) / 2
                twin = 1 - mp.mpf(contrast) / 2
                forces, _ = history.spherical_force_limits(ordinary, twin)
                y = forces.ordinary - forces.twin
                derivative = interaction.jet(y**2)[1]
                principal = history.positive_eh_tensor_vector(geometry, derivative)
                gap = (ordinary - twin) / y
                for matrix in (principal.tensor_kinetic, principal.tensor_gradient):
                    separation = (matrix * relative)[0]
                    self.assertLess(abs(separation / gap - 1), mp.mpf("1e-50"))
                ((speed, weight),) = history.ordinary_tensor_poles(principal)
                self.assertEqual(speed, 1)
                self.assertLess(abs(2 * weight / (1 + 1 / gap) - 1), mp.mpf("1e-50"))

            limit = history.positive_eh_tensor_vector(geometry, "0.5")
            for matrix in (limit.tensor_kinetic, limit.tensor_gradient):
                self.assertEqual(matrix * shared, shared)
                self.assertEqual(matrix * relative, mp.zeros(2, 1))
            with self.assertRaisesRegex(history.HistoryDomainError, "positive definite"):
                history.ordinary_tensor_poles(limit)

    def test_unresolved_cones(self):
        with mp.workdps(60):
            for step in ("1e-80", "-1e-80"):
                for metric in ((0, 0, step), (step, 1, 1)):
                    with self.assertRaisesRegex(history.HistoryDomainError, "Increase working precision"):
                        history.positive_eh_tensor_vector(metric, "0.25")
            # Subtracting log(a) from log(b) first can also erase a small separation.
            self.assertIsNone(history.tensor_vector_window(("-1e-80", 1, 1)))

    def test_near_coincident_vector_against_shift_solve(self):
        for step in ("1e-50", "-1e-50"):
            for derivative in ("0.25", "0.5"):
                with mp.workdps(160):
                    x = mp.exp(mp.mpf(step))
                    m = mp.sqrt(x) * mp.mpf(derivative)
                    block = mp.matrix([[1 - m, m], [m, 1 / x - m]])
                    source = mp.matrix([0, m * (1 - 1 / x**2)])
                    expected = -mp.fdot(source, mp.lu_solve(block, source))
                    determinant = mp.det(block)
                with mp.workdps(60):
                    p = history.positive_eh_tensor_vector((0, 0, step), derivative)
                    self.assertLess(abs(p.vector_shift_determinant / determinant - 1), mp.mpf("1e-55"))
                    self.assertLess(abs(p.vector_relative_kinetic / expected - 1), mp.mpf("1e-55"))

    def test_indefinite_gradient(self):
        p = history.positive_eh_tensor_vector((0, 0, 0), "0.75")
        with self.assertRaises(history.HistoryDomainError):
            history.tensor_characteristics(p)

    def test_window_against_unreduced_tensors_and_shift(self):
        with mp.workdps(60):
            interaction = history.SignedRationalInteraction()
            for r, s in (("1", ".25"), ("1.5", ".8"), (".85", ".6"), (".5", ".9"), ("1", "2")):
                q = (0, mp.log(r), mp.log(r) - mp.log(s) / 2)
                window = history.tensor_vector_window(q)
                for y in map(mp.mpf, (".01", ".1", ".5", "1", "2", "4", "6", "9")):
                    for sign in (-1, 1):
                        derivative = interaction.jet(sign * y**2)[1]
                        p = history.positive_eh_tensor_vector(q, derivative)
                        k, g = p.tensor_kinetic, p.tensor_gradient
                        direct = (
                            k[0, 0] > 0
                            and mp.det(k) > 0
                            and mp.det(g) > 0
                            and p.vector_relative_kinetic is not None
                            and p.vector_relative_kinetic > 0
                        )
                        self.assertEqual(window is not None and window[0] < y < window[1], direct)

    def test_open_boundaries(self):
        with mp.workdps(60):
            q = (0, mp.log(2), mp.log(4))
            lo, hi = history.tensor_vector_window(q)
            self.assertTrue(0 < lo < hi)
            for y, attr in ((lo, "gradient"), (hi, "shift")):
                p = history.positive_eh_tensor_vector(q, 2 / (4 + y))
                value = mp.det(p.tensor_gradient) if attr == "gradient" else p.vector_shift_determinant
                self.assertLess(abs(value), mp.mpf("1e-55"))

    def test_equal_metric_limit(self):
        with self.assertRaises(history.HistoryDomainError):
            history.tensor_vector_window((0, 0, 0))
        with mp.workdps(60):
            step = mp.mpf("1e-80")
            lo, hi = history.tensor_vector_window((0, 0, step))
            self.assertLess(abs(lo / step**2 - mp.mpf(".5")), mp.mpf("1e-23"))
            self.assertAlmostEqual(float(hi / step), 4.0)
            self.assertIsNone(history.tensor_vector_window((0, 0, -step)))
