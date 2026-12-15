import os
import sys
import unittest
from pathlib import Path
from unittest.mock import patch

import numpy as np

from bimond_fourier import synthesize


@unittest.skipUnless(os.environ.get("BIMOND_LAGRAMSES"), "Requires the lagRamses chart")
class Current(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        mesh = Path(os.environ["BIMOND_LAGRAMSES"]).resolve() / "tests" / "bimond"
        with patch.object(sys, "path", [str(mesh), *sys.path]):
            import bimond_cic_current
            import bimond_particle_mix

        cls.audit = bimond_cic_current
        cls.mix = bimond_particle_mix

    def response(self, offset):
        modes = np.array([[1, 1, 0], [0, 1, 2]])
        amplitudes = np.zeros((2, 2, 3))
        amplitudes[0, :, 0] = offset
        amplitudes[1, :, 1] = [2., -2.]
        field = synthesize(8, modes, [.31, -.23], amplitudes)
        _, output = self.mix.particle_mix(field, modes, np.zeros((2, 8**3)))
        return output["current"]["sectors"]

    def test_velocity_only(self):
        data = self.response(0.)
        ordinary = data["ordinary"]
        self.assertGreater(ordinary["rate_max"], 0.01)
        self.assertLess(ordinary["finite_minus_linear_max"], 1e-13)
        self.assertAlmostEqual(data["ordinary_minus_twin"]["rate_max"], 2 * ordinary["rate_max"])

    def test_transverse_transport(self):
        data = self.response(.4)
        self.assertGreater(data["ordinary"]["finite_minus_linear_max"], 1e-5)
        for sector in data.values():
            self.assertLess(sector["continuity_error_max"], 1e-12)

    def test_swapped_drifts(self):
        original = self.audit.particles

        def swap(vertex, amplitude):
            position, drift, force = original(vertex, amplitude)
            return position, drift[::-1], force

        with patch.object(self.audit, "particles", swap), self.assertRaises(AssertionError):
            self.response(.4)

    def test_boundary(self):
        d = np.zeros((64, 3))
        d[0, 0] = -.125
        with self.assertRaises(ValueError):
            self.audit.current(d, np.ones_like(d))
