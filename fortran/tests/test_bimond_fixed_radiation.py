"""Manufactured coupled responses. No archived or cosmological inputs."""

import json
import unittest

import mpmath as mp
from bimond_fixed_radiation import audit, serialized


def fixture():
    names = ["zeta", "phihat", "zetahat", "ellhat", "chi", "D_twin"]
    zero = mp.zeros(1, 12)
    e = mp.eye(12)
    samples = []
    with mp.workdps(70):
        force = 3 * e[4, :] + 2 * e[6, :] + e[9, :]
        for t in (mp.mpf(0), mp.mpf("0.0005"), mp.mpf("0.001")):
            delta = -10 * (t * e[2, :] + t**2 / 2 * force)
            chart = dict(ordinary_count=list(e[0, :] + delta), twin_count=list(e[1, :] - 10 * t * e[3, :]),
                         ordinary_dz_dtau=list(e[2, :] + t * force), twin_dz_dtau=list(e[3, :]),
                         proper_minus_count_difference=list(e[6, :]), proper_minus_count_difference_rate=list(e[7, :]))
            flux = dict(volume_ordinary_count=dict(integral=list(delta)),
                        volume_twin_count=dict(integral=list(-10 * t * e[3, :])))
            samples.append(dict(tau=t, ordinary_volume_chart=chart, transport=flux,
                                mesh_acceleration=dict(ordinary=list(force), twin=list(zero))))
    return json.loads(json.dumps(serialized(dict(basis=names + [s + "_dot" for s in names], k=10,
                                                cases=[dict(branch=i, samples=samples) for i in (1, -1)]), 45)))


class RadiationTest(unittest.TestCase):
    def test_nested_constraints(self):
        for case in audit(fixture()):
            for test, rank, square in zip(case["tests"].values(), (4, 6, 8), (14, 5, 1), strict=True):
                self.assertEqual(test["rank"], rank)
                start, mid, end = test["evolution"]
                self.assertAlmostEqual(float(start["acceleration"]**2), square)
                self.assertAlmostEqual(float(end["number_gap"] / mid["number_gap"]), 4.)
                self.assertLess(abs(end["continuity_error"]), 1.e-35)
                if rank >= 6:
                    self.assertLess(abs(test["witness"][4]), 1.e-35)

    def test_radiation_only(self):
        report = fixture()
        report["cases"][0]["samples"][0]["mesh_acceleration"]["ordinary"] = list(mp.eye(12)[10, :])
        tests = audit(report)[0]["tests"]
        self.assertEqual(tests["currents"]["status"], "independent_response")
        self.assertEqual(tests["fixed_radiation"]["status"], "consistent_with_span")
        self.assertNotIn("evolution", tests["fixed_radiation"])

    def test_reordered(self):
        report = fixture()
        report["basis"].reverse()
        with self.assertRaises(ValueError):
            audit(report)
