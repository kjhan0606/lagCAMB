"""Synthetic dust-current tests. No archived history is evaluated."""

import unittest

import mpmath as mp
from verify_bimond_dust_current import current, integrate


class CurrentTests(unittest.TestCase):
    def test_polynomial_rules(self):
        with mp.workdps(65):
            h = mp.mpf("0.17")
            for n in range(8):

                def values(order):
                    return [mp.diff(lambda t: (1 + t) ** n, x, order) for x in (-h, 0, h)]

                approx = integrate(values(0), values(1), values(2), h)
                exact = ((1 + h) ** (n + 1) - (1 - h) ** (n + 1)) / (n + 1)
                for key, degree in (("cubic", 3), ("quintic", 5), ("septic", 7)):
                    if n <= degree:
                        self.assertLess(abs(approx[key] - exact), mp.mpf("1e-60"))

    def test_signed_flux_and_volume(self):
        with mp.workdps(65):
            samples = []
            for t in (0, 1, 2):
                rho = mp.mpf(3) / (1 + t) ** 3
                zeta = mp.matrix(10, 10)
                shift = mp.matrix(2, 10)
                density = mp.matrix(1, 10)
                for j in range(10):
                    zeta[0, j] = (j + 1) * t
                    shift[0, j] = j - 2
                    shift[1, j] = 1000
                    density[0, j] = rho * (7 + t * (10 * (j - 2) - 3 * (j + 1)))
                samples.append(
                    dict(
                        tau=t,
                        dust_density=rho,
                        fundamental_matrix=zeta.tolist(),
                        shift=shift.tolist(),
                        shift_dot=mp.zeros(2, 10).tolist(),
                        shift_ddot=mp.zeros(2, 10).tolist(),
                        dust_density_basis_response=density.tolist(),
                    )
                )
            report = current(samples, 10)
            self.assertLess(mp.norm(report["residual"]), mp.mpf("1e-60"))
            self.assertGreater(report["relative_reversed_flow"], 1)
            self.assertGreater(report["relative_omitted_volume"], 0)
            samples[1]["tau"] = "0.9"
            with self.assertRaisesRegex(ValueError, "midpoint"):
                current(samples, 10)
