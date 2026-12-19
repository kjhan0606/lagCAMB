import unittest

import numpy as np
from bimond_fourier import synthesize


class FourierMesh(unittest.TestCase):
    def test_signed_modes_and_conservative_divergence(self):
        modes = np.array([[0, 0, 1], [2, -1, 3], [-3, -2, 2], [1, 0, 0]])
        phi = np.array([0.0, -1.4, 0.83, np.pi / 2])
        amp = np.random.default_rng(117).normal(size=(4, 2, 3))
        for n in (7, 8):
            y = synthesize(n, modes, phi, amp)
            np.testing.assert_allclose(y.mean(axis=(0, 1, 2)), 0.0, atol=2.0e-14)
            np.testing.assert_allclose(synthesize(n, -modes, -phi, amp), y, atol=2.0e-14)
            for channel in range(3):
                faces = y[..., 1 + 3 * channel : 4 + 3 * channel]
                div = n * sum(faces[..., a] - np.roll(faces[..., a], 1, axis=2 - a) for a in range(3))
                if channel == 0:
                    np.testing.assert_allclose(div, -y[..., 0], atol=5.0e-14)
                # Continuum divergence averaged over each cell, independent of the FFT.
                coords = np.indices((n,) * 3)[::-1] + 0.5
                expected = np.zeros_like(div)
                for m, phase, v in zip(modes, phi, amp, strict=True):
                    wave = 2 * np.pi * np.linalg.norm(m)
                    angle = 2 * np.pi * np.einsum("i,izyx->zyx", m, coords) / n + phase
                    expected += wave * np.prod(np.sinc(m / n)) * np.cos(angle)[..., None] * v[:, channel]
                np.testing.assert_allclose(div, expected, atol=2.0e-13)

    def test_translation_and_zero_components(self):
        a = np.ones((1, 2, 3))
        y = synthesize(8, [[0, 2, 0]], [0.0], a)
        shifted = synthesize(8, [[0, 2, 0]], [-np.pi / 2], a)
        np.testing.assert_allclose(np.roll(y, 1, axis=1), shifted, atol=1.0e-14)
        np.testing.assert_array_equal(y[..., [1, 3, 4, 6, 7, 9]], 0.0)

    def test_reject_ambiguous_or_invalid_modes(self):
        for modes in (
            [[0, 0, 0]],
            [[0, 4, 1]],
            [[-4, 0, 0]],
            [[1.5, 0, 1]],
            [[1, 0, 0], [-1, 0, 0]],
            [[0, 1, 0], [0, 1, 0]],
        ):
            with self.assertRaises(ValueError):
                synthesize(8, modes, np.zeros(len(modes)), np.ones((len(modes), 2, 3)))
        for phi in (np.inf, np.nan, 1j):
            with self.assertRaises(ValueError):
                synthesize(8, [[1, 0, 0]], [phi], np.ones((1, 2, 3)))


class DensityClosure(unittest.TestCase):
    def setUp(self):
        from bimond_fourier import density_closure

        self.audit = density_closure
        self.rows = np.zeros((2, 2, 3, 12))
        self.rows[:, 0, 0, 0] = 1
        self.rows[:, 1, 0, 1] = 1
        self.rows[:, 0, 2, 0] = -2
        self.rows[:, 1, 2, 1] = -3

    def test_shared_weights(self):
        self.rows[1] *= 1.0e-7
        result = self.audit(self.rows)
        self.assertEqual(result["status"], "consistent_positive_coefficients")
        np.testing.assert_allclose(result["coefficients"], [2, 3])
        self.rows[1, 1, 2] *= 2
        self.assertEqual(self.audit(self.rows[1:])["status"], "consistent_positive_coefficients")
        shared = self.audit(self.rows)
        self.assertEqual(shared["status"], "outside_density_span")
        self.assertNotIn("witness", shared)

    def test_invisible_direction(self):
        self.rows[0, 0, 2, 4] = 0.3
        result = self.audit(self.rows[:1])
        self.assertEqual(result["status"], "outside_density_span")
        np.testing.assert_allclose(self.rows[0, :, 0] @ result["witness"], 0.0, atol=1.0e-12)
        self.assertAlmostEqual(result["relative_force_divergence"], 0.3)

    def test_sign_and_degeneracy(self):
        self.rows[:, 1, 2] *= -1
        self.assertEqual(self.audit(self.rows)["status"], "wrong_coefficient_sign")
        self.rows[:, 1, 0] = self.rows[:, 0, 0]
        self.assertEqual(self.audit(self.rows)["status"], "unresolved_count_rank")
        self.rows[:, 1, 2] = self.rows[:, 0, 2]
        self.assertEqual(self.audit(self.rows)["status"], "unresolved_relative_force")

    def test_decimal_control(self):
        from bimond_fourier import checked_closure

        sample = dict(scale_factor="0.5", ordinary_volume_chart={}, mesh_acceleration={})
        for i, name in enumerate(("ordinary", "twin")):
            sample["ordinary_volume_chart"][name + "_count"] = self.rows[0, i, 0].tolist()
            sample["mesh_acceleration"][name] = (2 * self.rows[0, i, 2]).tolist()
        sources = [(8, sample)]
        self.assertEqual(checked_closure(self.rows, sources * 2)["status"], "consistent_positive_coefficients")
        self.rows[0, 0, 2, 4] = 0.3
        self.assertEqual(checked_closure(self.rows[:1], sources)["status"], "unresolved_source_disagreement")
        sample["mesh_acceleration"]["ordinary"][4] = "0.6"
        result = checked_closure(self.rows[:1], sources)
        self.assertEqual(result["status"], "outside_density_span")
        self.assertAlmostEqual(float(result["producer"]["relative_force_divergence"]), 0.3)
        sample["mesh_acceleration"]["ordinary"][4] = "1000000000000000000.6"
        sample["mesh_acceleration"]["twin"][4] = "1000000000000000000"
        self.rows[0, :, 2, 4] = 5.0e17
        result = checked_closure(self.rows[:1], sources)
        self.assertEqual(result["status"], "unresolved_relative_force")
        self.assertGreater(float(result["producer"]["relative_errors"][0]), 0.08)

    def test_equal_mass_clock_and_sign(self):
        from bimond_fourier import equal_mass_closure

        def check(data):
            samples = []
            for mesh, (k, a) in zip(data, [(5, 0.5), (10, 1.0)], strict=True):
                chart, forces = {}, {}
                for i, label in enumerate(("ordinary", "twin")):
                    chart[label + "_count"] = mesh[i, 0].tolist()
                    forces[label] = (mesh[i, 2] / (k * a**4)).tolist()
                samples.append((k, dict(scale_factor=a, ordinary_volume_chart=chart, mesh_acceleration=forces)))
            return equal_mass_closure(data, samples)

        # Both unconstrained coefficients are positive but unequal.
        self.assertEqual(check(self.rows)["status"], "incompatible")
        self.rows[:, 1, 2, 1] = -2.0
        self.assertEqual(check(self.rows)["status"], "incompatible")
        self.rows[0, :, 2] *= 0.5
        result = check(self.rows)
        self.assertEqual(result["status"], "consistent")
        self.assertLess(float(result["tight"][0]), 2.0)
        self.assertGreater(float(result["tight"][1]), 2.0)
        self.rows[1, :, 2] *= 1 + 5.0e-8
        self.assertEqual(check(self.rows)["status"], "unresolved")
        self.rows[:, :, 2] *= -1
        self.assertEqual(check(self.rows)["status"], "incompatible")
        self.rows[:, 1, 0] = self.rows[:, 0, 0]
        self.assertEqual(check(self.rows)["status"], "unresolved_cancellation")

    def test_rational_sum_is_distinct_from_newtonian_difference(self):
        from bimond_fourier import equal_mass_closure

        def audit(channel, mesh=None):
            samples = []
            for data, (k, a) in zip(self.rows, [(5, 0.5), (10, 1.0)], strict=True):
                chart, forces = {}, {}
                for i, label in enumerate(("ordinary", "twin")):
                    chart[label + "_count"] = data[i, 0].tolist()
                    forces[label] = (data[i, 2] / (k * a**4)).tolist()
                samples.append((k, dict(scale_factor=a, ordinary_volume_chart=chart, mesh_acceleration=forces)))
            return equal_mass_closure(self.rows if mesh is None else mesh, samples, channel=channel)

        self.rows[:, 1, 2, 1] = -2.0
        self.rows[0, :, 2] *= 0.5
        # A differential correction leaves the Newtonian sum unchanged.
        self.rows[:, 0, 2, 4] = 3.0
        self.rows[:, 1, 2, 4] = -3.0
        self.assertEqual(audit("sum")["status"], "consistent")
        self.assertEqual(audit("difference")["status"], "incompatible")
        # A common correction instead leaves the Newtonian difference unchanged.
        self.rows[:, 1, 2, 4] = 3.0
        self.assertEqual(audit("difference")["status"], "consistent")
        result = audit("sum")
        self.assertEqual(result["status"], "incompatible")
        for data, row in zip(self.rows, result["endpoints"], strict=True):
            witness = row["zero_sum_count_witness"]
            coeff = np.asarray(witness["coefficients"], float)
            self.assertAlmostEqual(np.linalg.norm(coeff), 1.0)
            self.assertAlmostEqual(data[:, 0].sum(axis=0) @ coeff, 0.0)
            self.assertGreater(data[:, 2].sum(axis=0) @ coeff, 0.0)
        wrong = self.rows.copy()
        wrong[0, 1, 2, 4] *= -1
        self.assertEqual(audit("sum", wrong)["status"], "unresolved_projection")
        self.rows[:, 1, 0] = -self.rows[:, 0, 0]
        self.assertEqual(audit("sum")["status"], "unresolved_cancellation")
        with self.assertRaises(ValueError):
            audit("unknown")
