"""Compare log propagation with direct evolution of the two dust currents."""

import sys
import unittest
from pathlib import Path

import mpmath as mp
from scipy.integrate import solve_ivp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
from bimond_dust_growth import RegularMatterMode  # noqa: E402
from bimond_early_growth import early_growth  # noqa: E402
from bimond_shared_dust import SharedDust  # noqa: E402


class EarlyGrowthTest(unittest.TestCase):
    def test_matter(self):
        for k in (0.01, 3, 10000):
            model = SharedDust(3, 0, k)
            a, b = (RegularMatterMode.at(model, x) for x in (0.01, 0.04))
            result = early_growth(model, a.a, b.a)
            self.assertAlmostEqual(result.log_gain, float(b.log_gain_from(a)), delta=2e-8)
            self.assertAlmostEqual(result.final_w_over_d, float(b.a * b.slope), delta=1e-12)

    def test_direct(self):
        model = SharedDust(3, 6, 5)

        def rhs(a, state):
            rates, _ = model.evaluate(a, (0, 0, *state))
            _, h = model.background(a)
            return [float(rate / (a * h)) for rate in rates[2:]]

        # At a=1e-8 the vacuum fraction is 2e-24. Use the matter branch here.
        seed = RegularMatterMode.at(SharedDust(3, 0, 5), 1e-8)
        direct = solve_ivp(
            rhs, (1e-8, 0.45), seed.state(0, 1)[2:], t_eval=[0.1, 0.45], method="DOP853", rtol=1e-12, atol=1e-16
        )
        self.assertTrue(direct.success)
        d, w = direct.y
        result = early_growth(model, 0.1, 0.45)
        self.assertAlmostEqual(result.log_gain, float(mp.log(d[1] / d[0])), delta=1e-10)
        self.assertAlmostEqual(result.initial_w_over_d, w[0] / d[0], delta=1e-11)
        self.assertAlmostEqual(result.final_w_over_d, w[1] / d[1], delta=1e-11)

    def test_domain(self):
        model = SharedDust(1, 2, 3)
        self.assertEqual(early_growth(model, 0.1, 0.1).log_gain, 0)
        for a, b in [(0.1, 0.5), (0.2, 0.1), (0, 0.2), (0.2, 1)]:
            with self.assertRaises(ValueError):
                early_growth(model, a, b)


if __name__ == "__main__":
    unittest.main()
