"""Interface and algebraic limit checks for the shared FLRW scalar diagnostic."""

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
