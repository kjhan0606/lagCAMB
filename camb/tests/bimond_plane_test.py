"""Small algebra and solver tests using synthetic coefficients."""

import sys
import unittest
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from bimond_plane import FrozenPlane, _periodic_inverse


def coefficients(**overrides):
    return {
        "a": 1.0,
        "b": 0.9,
        "X": 1.1,
        "U": 0.85,
        "V": 0.45,
        "W": 0.18,
        "a0bar": 0.8,
        "alpha": 1,
        "beta": 1,
        "trace_weight": 0.11,
        "sq_weight": -0.95,
        "trace_centre": -1.2,
        "sq_centre": 0.9,
        "trace_curvature": 0.05,
        "sq_curvature": 0.17,
        "mixed_curvature": 0.032,
        **overrides,
    }


class PlaneTests(unittest.TestCase):
    def test_invariants(self):
        # Independent scalar contraction with both lapse gradients and both shifts nonzero.
        p = coefficients()
        a, b, x, a0 = (p[key] for key in ("a", "b", "X", "a0bar"))
        v = np.array([0.12, -0.25, -0.04, 0.02, -0.06, 0.22, 0.11, -0.03])
        phi, s, zeta, ell, ph, t, zh, eh = v
        r = (b / (a * x)) ** 2
        f, d, j, lz = phi - ph, phi - ph / r, zeta - zh, ell - eh
        w, u, h, shift = -p["W"], p["U"] - p["V"], p["U"] - r * p["V"], -s + r * t
        upsilon = ((f - d) * (f - lz) + 2 * j * (f + d) + 2 * j * j) / a**2 - (w + u) * shift
        trace = (lz - 2 * j - d) ** 2 / a**2 - 2 * (3 * h - w) * shift - shift**2
        sq = 2 * (f - d) * (f - lz) / a**2 + 2 * (h - w) * shift
        expected = np.array([-upsilon / 2 + p["trace_weight"] * trace + p["sq_weight"] * sq, trace, sq]) / a0**2
        model = FrozenPlane(p)
        affine = np.r_[1, v]
        np.testing.assert_allclose(affine @ model.forms @ affine - model.forms[:, 0, 0], expected, atol=1e-13)

    def test_tangent_and_nulls(self):
        model = FrozenPlane(coefficients())
        v = np.array([[0.03, 0.04, -0.02, 0.08, -0.05, 0.01, 0.03, 0.02]])
        f, _, h = model.flux(v, tangent=True)
        np.testing.assert_allclose(f @ model.nulls, 0, atol=1e-13)
        np.testing.assert_allclose(h @ model.nulls, 0, atol=1e-13)
        eps = 1e-5
        numeric = (model.flux(v + eps * np.eye(8))[0] - model.flux(v - eps * np.eye(8))[0]) / (2 * eps)
        np.testing.assert_allclose(h[0], numeric, atol=2e-9)

    def test_flat(self):
        model = FrozenPlane(coefficients(b=1, X=1, U=0, V=0, W=0))
        u, t = 0.1, -0.3
        v = [[u, 0, -u, -u, t, 0, -t, -t]]
        f, z, _ = model.flux(v)
        np.testing.assert_allclose(z, ((u - t) / 0.8) ** 2)
        correction = 4 * (u - t) / (4 + np.sqrt(z[0]))
        np.testing.assert_allclose(f[0], [-2 * u + correction, 0, 0, 0, -2 * t - correction, 0, 0, 0], atol=1e-13)
        with self.assertRaises(ValueError):
            model.linear_response()
        with self.assertRaises(ValueError):
            model.periodic([0.1, 0], 8)

    def test_periodic(self):
        model = FrozenPlane(coefficients())
        source = np.array([0.003, -0.001])
        result = model.periodic(source, 16)
        np.testing.assert_allclose(result.gradients.mean(axis=0), 0, atol=1e-14)
        # A vanishing offset for the shift would violate periodicity in this example.
        self.assertGreater(abs(result.flux_offset[1]), 1e-10)
        forcing = np.sin(2 * np.pi * np.arange(16) / 16)[:, None] * (model.source @ source)
        np.testing.assert_allclose(model.flux(result.gradients)[0], forcing + result.flux_offset, atol=5e-12)
        negative = model.periodic(-source, 16)
        np.testing.assert_allclose(negative.gradients, np.roll(result.gradients, 8, axis=0), atol=1e-12)

    def test_periodic_mean_cancellation(self):
        # Unit singular values and equal inertia at both phases do not imply
        # a unique periodic integration constant.
        h = np.diag([-1.0, 1.0, 1.0, -1.0, 1.0, 1.0])
        other = h[[1, 0, 2, 3, 4, 5]][:, [1, 0, 2, 3, 4, 5]]
        with self.assertRaisesRegex(ArithmeticError, "mean-gradient"):
            _periodic_inverse(np.stack([h, other]))
        with self.assertRaisesRegex(ArithmeticError, "mean-gradient"):
            _periodic_inverse(np.stack([h, other * (1 + 1e-14)]))
        with self.assertRaisesRegex(ArithmeticError, "invert"):
            _periodic_inverse(np.stack([h, np.zeros_like(h)]))

    def test_reject(self):
        with self.assertRaises(ValueError):
            FrozenPlane(coefficients(alpha=-1))
        with self.assertRaises(ValueError):
            FrozenPlane(coefficients(X=0))
        model = FrozenPlane(coefficients())
        with self.assertRaises(ValueError):
            model.periodic([1.0, np.nan], 16)
        with self.assertRaises(ValueError):
            model.periodic([1.0, 0], 10)


if __name__ == "__main__":
    unittest.main()
