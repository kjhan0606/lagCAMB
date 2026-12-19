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
        amplitudes[1, :, 1] = [2.0, -2.0]
        field = synthesize(8, modes, [0.31, -0.23], amplitudes)
        _, output = self.mix.particle_mix(field, modes, np.zeros((2, 8**3)))
        return output["current"]["sectors"]

    def test_velocity_only(self):
        data = self.response(0.0)
        ordinary = data["ordinary"]
        self.assertGreater(ordinary["rate_max"], 0.01)
        self.assertLess(ordinary["finite_minus_linear_max"], 1e-13)
        self.assertAlmostEqual(data["ordinary_minus_twin"]["rate_max"], 2 * ordinary["rate_max"])

    def test_transverse_transport(self):
        data = self.response(0.4)
        self.assertGreater(data["ordinary"]["finite_minus_linear_max"], 1e-5)
        for sector in data.values():
            self.assertLess(sector["continuity_error_max"], 1e-12)

    def test_swapped_drifts(self):
        original = self.audit.particles

        def swap(vertex, amplitude):
            position, drift, force = original(vertex, amplitude)
            return position, drift[::-1], force

        with patch.object(self.audit, "particles", swap), self.assertRaises(AssertionError):
            self.response(0.4)

    def test_boundary(self):
        d = np.zeros((64, 3))
        d[0, 0] = -0.125
        with self.assertRaises(ValueError):
            self.audit.current(d, np.ones_like(d))

    def curvature(self, velocity, acceleration):
        modes = np.array([[1, 1, 0], [0, 1, 2]])
        amplitudes = np.zeros((2, 2, 3))
        amplitudes[0, :, 1] = [velocity, -velocity]
        amplitudes[1, :, 2] = [acceleration, -acceleration]
        fields = synthesize(8, modes, [0.31, -0.23], amplitudes)
        _, output = self.mix.particle_mix(fields, modes, np.zeros((2, 8**3)))
        return output["current"]["curvature"]

    def test_curvature_parity(self):
        self.assertEqual(self.curvature(0, 0)["status"], "static")
        for velocity, acceleration in [(0, 2), (1, 0), (1, 2)]:
            data = self.curvature(velocity, acceleration)["sectors"]
            ordinary, relative = data["ordinary"], data["ordinary_minus_twin"]
            self.assertEqual(ordinary["streaming_max"] > 1e-8, bool(velocity))
            self.assertEqual(ordinary["acceleration_max"] > 1e-8, bool(acceleration))
            self.assertAlmostEqual(relative["acceleration_max"], 2 * ordinary["acceleration_max"])
            self.assertLess(relative["streaming_max"], 1e-13)
            self.assertLess(relative["error_max"], 4e-12)

    def test_reversed_acceleration(self):
        original = self.audit.particles

        def reverse(vertex, amplitude):
            position, drift, force = original(vertex, amplitude)
            return position, drift, -force

        with patch.object(self.audit, "particles", reverse), self.assertRaises(AssertionError):
            self.curvature(1, 2)

    def test_displaced_three_axis_curvature(self):
        modes = np.array([[1, 1, 1], [0, 1, -2]])
        amplitudes = np.random.default_rng(915).normal(size=(2, 2, 3))
        fields = synthesize(8, modes, [0.35, -0.29], amplitudes)
        vertex = self.mix.vertex_fields(fields)
        report = self.audit.audit_curvature(vertex, fields)
        for row in report["sectors"].values():
            self.assertGreater(row["streaming_max"], 1e-8)
            self.assertGreater(row["acceleration_max"], 1e-8)
            self.assertLess(row["error_max"], 4e-12)

    def test_common_amplitude_and_clock(self):
        left = np.zeros((2, 64, 3, 3))
        right = left.copy()
        # dtau = 0.25, a0=0.5, a1=1. Code drift grows from 1 to 3.
        # Trapezoidal displacement = (4+3)/8 and kick = (8+8)/8.
        left[0, 0, :, 0] = [0.125, 1.0, 2.0]
        right[0, 0, :, 0] = [1.0, 3.0, 8.0]
        out = self.audit.interval_transport(left, right, [[0.0, 0.5], [0.25, 1.0]])
        self.assertEqual(out["amplitude"], 0.01)
        self.assertEqual(out["ordinary"], out["ordinary_minus_twin"])
        self.assertGreater(out["ordinary"]["count_change_max"], 0.0)
        for key, value in out["ordinary"].items():
            if "error" in key:
                self.assertLess(value, 1.0e-13)
        wrong = self.audit.interval_transport(left, right, [[0.0, 1.0], [0.25, 1.0]])
        for key in ("count", "displacement", "drift"):
            self.assertGreater(wrong["ordinary"][key + "_trapezoid_error_max"], 1.0e-4)

    def test_chord_across_periodic_seam(self):
        left, right = np.random.default_rng(1234).normal(size=(2, 2, 64, 3, 3))
        left[1], right[1] = left[0], right[0]
        out = self.audit.interval_transport(left, right, [[0.0, 0.5], [0.1, 0.6]])
        self.assertLess(out["ordinary"]["chord_error_max"], 1.0e-13)
        self.assertEqual(max(out["ordinary_minus_twin"].values()), 0.0)
        with self.assertRaises(ValueError):
            self.audit.interval_transport(left, right, [[0.0, 0.5], [0.0, 0.6]])
