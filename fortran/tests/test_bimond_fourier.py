import unittest

import numpy as np

from bimond_fourier import synthesize


class FourierMesh(unittest.TestCase):
    def test_signed_modes_and_conservative_divergence(self):
        modes = np.array([[0, 0, 1], [2, -1, 3], [-3, -2, 2], [1, 0, 0]])
        phi = np.array([0., -1.4, 0.83, np.pi / 2])
        amp = np.random.default_rng(117).normal(size=(4, 2, 3))
        for n in (7, 8):
            y = synthesize(n, modes, phi, amp)
            np.testing.assert_allclose(y.mean(axis=(0, 1, 2)), 0., atol=2.e-14)
            np.testing.assert_allclose(synthesize(n, -modes, -phi, amp), y, atol=2.e-14)
            for channel in range(3):
                faces = y[..., 1+3*channel:4+3*channel]
                div = n * sum(faces[..., a]-np.roll(faces[..., a], 1, axis=2-a) for a in range(3))
                if channel == 0:
                    np.testing.assert_allclose(div, -y[..., 0], atol=5.e-14)
                # Continuum divergence averaged over each cell, independent of the FFT.
                coords = np.indices((n,)*3)[::-1] + .5
                expected = np.zeros_like(div)
                for m, phase, v in zip(modes, phi, amp, strict=True):
                    wave = 2 * np.pi * np.linalg.norm(m)
                    angle = 2 * np.pi * np.einsum("i,izyx->zyx", m, coords) / n + phase
                    expected += wave * np.prod(np.sinc(m/n)) * np.cos(angle)[..., None] * v[:, channel]
                np.testing.assert_allclose(div, expected, atol=2.e-13)

    def test_translation_and_zero_components(self):
        a = np.ones((1, 2, 3))
        y = synthesize(8, [[0, 2, 0]], [0.], a)
        shifted = synthesize(8, [[0, 2, 0]], [-np.pi/2], a)
        np.testing.assert_allclose(np.roll(y, 1, axis=1), shifted, atol=1.e-14)
        np.testing.assert_array_equal(y[..., [1, 3, 4, 6, 7, 9]], 0.)

    def test_reject_ambiguous_or_invalid_modes(self):
        for modes in ([[0, 0, 0]], [[0, 4, 1]], [[-4, 0, 0]], [[1.5, 0, 1]],
                      [[1, 0, 0], [-1, 0, 0]], [[0, 1, 0], [0, 1, 0]]):
            with self.assertRaises(ValueError):
                synthesize(8, modes, np.zeros(len(modes)), np.ones((len(modes), 2, 3)))
        for phi in (np.inf, np.nan, 1j):
            with self.assertRaises(ValueError):
                synthesize(8, [[1, 0, 0]], [phi], np.ones((1, 2, 3)))
