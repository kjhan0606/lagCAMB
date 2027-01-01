"""Interface and algebraic limit checks for the shared FLRW scalar diagnostic."""

import os
import sys
import unittest
from pathlib import Path

import mpmath as mp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
from bimond_shared_dust import SharedDust  # noqa: E402


class SharedDustTest(unittest.TestCase):
    def test_input_domain(self):
        for args in [(0, 0, 1), (1, -1, 1), (2, 1, 0), (1, 0, "inf")]:
            with self.assertRaises(ValueError):
                SharedDust(*args)
        model = SharedDust(1, 0, 1)
        for a, state in [(0, [0] * 4), (1, [1, 2]), (1, [0, 0, "nan", 1])]:
            with self.assertRaises(ValueError):
                model.evaluate(a, state)

    def test_gr_growing_mode(self):
        # a=1, H=1, k=3. The constant-potential solution has U=2 and D=-11 for Psi=1.
        rates, fields = SharedDust(3, 0, 3).evaluate(1, (1, 2, 0, 0))
        self.assertEqual(rates, (0, 3, 0, 0))
        self.assertEqual(fields["ordinary"], fields["twin"])
        self.assertEqual(fields["ordinary"]["proper_density_contrast"], -8)
        self.assertEqual(fields["ordinary"]["coordinate_number"], -11)
        self.assertEqual(fields["ordinary"]["coordinate_velocity"], 2)

    def test_exchange_and_momenta(self):
        with mp.workdps(60):
            model = SharedDust(5, 1, 7)
            a = mp.mpf("1.2")
            rates, fields = model.evaluate(a, (1, 2, -3, 4))
            reverse, swapped = model.evaluate(a, (1, 2, 3, -4))
            self.assertEqual(rates, (*reverse[:2], -reverse[2], -reverse[3]))
            for name, other, target in (("ordinary", "twin", 4), ("twin", "ordinary", 0)):
                branch = fields[name]
                self.assertEqual(branch, swapped[other])
                canonical = a**2 * (branch["coordinate_velocity"] + branch["shift"])
                self.assertLess(abs(canonical - target), mp.mpf("1e-53"))
                count = branch["proper_density_contrast"] + 2 * branch["zeta"] + branch["ell"]
                self.assertLess(abs(count - branch["coordinate_number"]), mp.mpf("1e-53"))

    def test_relative_dust(self):
        rates, fields = SharedDust(1, 0, 5).evaluate(2, (0, 0, 2, 8))
        self.assertEqual(rates, (0, 0, 10, 10))
        ordinary = fields["ordinary"]
        self.assertEqual(ordinary["phi"], 1)
        self.assertEqual(ordinary["coordinate_number"], 1)
        self.assertEqual(ordinary["proper_density_contrast"], -2)
        self.assertEqual(ordinary["coordinate_velocity"], -1)
        self.assertEqual(ordinary["shift"], 2)

    def test_zero_mobility(self):
        rates, fields = SharedDust(2, 1, 3).evaluate(1, (0, 0, 2, 6))
        self.assertEqual(rates[2], 0)
        self.assertEqual(fields["ordinary"]["shift"], 3)
        self.assertEqual(fields["ordinary"]["coordinate_velocity"], 0)

    def test_ordinary_clock_and_volume(self):
        with mp.workdps(65):
            model = SharedDust(5, 1, 7)
            for a in (mp.mpf("0.5"), mp.mpf("1.3")):
                rho, h = model.background(a)
                state = mp.matrix([1, 3, -2, 5])
                rates, fields = model.evaluate(a, state)
                chart = model.ordinary_volume_chart(a, [state])
                time_shift = (state[1] + state[3] / 2) / model.k
                spatial = 3 * (fields["ordinary"]["zeta"] - h * time_shift)
                for name in ("ordinary", "twin"):
                    count = chart[name + "_count"][0]
                    self.assertLess(abs(fields[name]["coordinate_number"] - spatial - count), mp.mpf("1e-57"))
                    if name == "ordinary":
                        self.assertLess(
                            abs(fields[name]["proper_density_contrast"] + 3 * h * time_shift - count), 1e-57
                        )

                    def moved(t, sector=name):
                        at = a + a * h * t
                        sample = model.evaluate(at, state + t * mp.matrix(rates))[1]
                        clock = time_shift + t * fields["ordinary"]["phi"]
                        volume = 3 * (sample["ordinary"]["zeta"] - (h - rho * t / 2) * clock)
                        return sample[sector]["coordinate_number"] - volume

                    residual = mp.diff(moved, 0) + model.k * chart[name + "_dz_dtau"][0]
                    self.assertLess(abs(residual), mp.mpf("1e-53"))

    def test_chart_long_wave(self):
        # Direct subtraction of O(1) terms loses this common density at ordinary precision.
        model = SharedDust(1, 0, "1e-40")
        chart = model.ordinary_volume_chart(1, [[1, 2, 0, 0]])
        self.assertEqual(chart["ordinary_count"], [-2 * model.k**2])
        self.assertEqual(chart["twin_dz_dtau"], [2])
        with self.assertRaises(ValueError):
            model.ordinary_volume_chart(1, [])

    @unittest.skipUnless(os.environ.get("BIMOND_LAGRAMSES"), "requires a pinned lagRamses tree")
    def test_native_unit_box(self):
        import numpy as np

        sys.path.insert(0, str(Path(os.environ["BIMOND_LAGRAMSES"]) / "tests/bimond"))
        try:
            from current_units import C_KMS, CurrentUnits
        finally:
            sys.path.pop(0)
        # At a=1/2 choose a box of coordinate length 2 and a code tick of 1/4.
        model = SharedDust(1, 0, 2 * mp.pi)
        chart = model.ordinary_volume_chart("0.5", [[0, 1, 0, 0], [0, 0, 2, 0]])
        consumer = CurrentUnits(0.5, 1, C_KMS * 1e5, 0.25)
        response = consumer.mode(chart, float(model.k), 16)
        self.assertEqual(response["cycles"], 2)
        np.testing.assert_allclose(response["drift"][:, 0], [0.5, 0.5])
        np.testing.assert_allclose(-4 * np.pi * response["displacement"][:, 1], [-2, -4])
        np.testing.assert_allclose(response["count_rate"][:, 0], [-2 * np.pi, -2 * np.pi])

    def test_singular_interval(self):
        model = SharedDust(1, 1, 3)
        for start, end in ((1, "0.5"), ("0.5", 1)):
            with self.assertRaisesRegex(ValueError, "crosses"):
                model.check_interval(start, end)
        model.check_interval("0.1", "0.85")
        SharedDust(1, 0, 3).check_interval("0.1", 100)
        with mp.workdps(60):
            with self.assertRaisesRegex(ValueError, "Singular"):
                model.evaluate(mp.root((1 + mp.sqrt(3)) / 4, 3), (0, 0, 1, 0))


if __name__ == "__main__":
    unittest.main()
