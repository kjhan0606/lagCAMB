"""Synthetic checks of acceleration information beyond initial particle data."""

import unittest

import mpmath as mp
from bimond_force_memory import audit, missing
from test_bimond_mesh_modes import example


class ForceMemory(unittest.TestCase):
    def test_fixed_force_suffices(self):
        for case in audit(example())["cases"]:
            self.assertEqual(case["dust_only"]["additional_linear_data"], 1)
            self.assertEqual(case["fixed_radiation_volume"]["additional_linear_data"], 1)
            self.assertEqual(case["fixed_initial_forces"]["additional_linear_data"], 0)

    def test_delayed_response(self):
        data = example()
        for case in data["cases"]:
            for j, sample in enumerate(case["samples"]):
                f = sample["mesh_acceleration"]
                f["ordinary"][5] = j
                f["twin"][8] = j * (j - 1)
        for case in audit(data)["cases"]:
            self.assertEqual(case["fixed_radiation_volume"]["additional_linear_data"], 3)
            delay = case["fixed_initial_forces"]
            self.assertEqual(delay["additional_linear_data"], 2)
            self.assertLess(delay["leakage"], 1.0e-25)
            self.assertGreater(mp.norm(delay["force_response"]), 0)
            self.assertEqual(case["fixed_two_epochs"]["additional_linear_data"], 1)

    def test_ambiguous_rank(self):
        with mp.workdps(75):
            e = mp.eye(12)
            test = missing([e[0, :]], [e[0, :] + mp.mpf("1e-23") * e[1, :]])
            self.assertEqual(test["status"], "unresolved_rank")
            self.assertNotIn("additional_linear_data", test)

    def test_reject_wrong_clock(self):
        data = example()
        data["cases"][0]["samples"][1]["tau"] = ".0006"
        with self.assertRaises(ValueError):
            audit(data)

    def test_common_relative_and_shared(self):
        for twin_sign, counts in ((1, (1, 0, 0)), (-1, (0, 1, 0)), (0, (0, 0, 1))):
            data = example()
            for case in data["cases"]:
                for j, sample in enumerate(case["samples"]):
                    f = sample["mesh_acceleration"]
                    f["ordinary"][5] = j
                    f["twin"][5] = j * twin_sign
            for case in audit(data)["cases"]:
                result = case["delayed_channels"]
                self.assertEqual(result["status"], "resolved")
                self.assertEqual(tuple(result[key] for key in ("common_only", "relative_only", "shared")), counts)

    def test_delayed_relative_transport(self):
        data = example()
        with mp.workdps(65):
            for case in data["cases"]:
                for s in case["samples"]:
                    t = mp.mpf(s["tau"])
                    # a=1, relative acceleration t, drift t^2/2, count -k t^3/6.
                    for sector, sign in (("ordinary", 1), ("twin", -1)):
                        s["mesh_acceleration"][sector][5] = sign * t / 2
                        chart = s["ordinary_volume_chart"]
                        chart[sector + "_dz_dtau"][5] = sign * t**2 / 4
                        count = -sign * 10 * t**3 / 12
                        chart[sector + "_count"][5] = count
                        s["transport"]["volume_" + sector + "_count"]["integral"][5] = count
                    chart["proper_minus_count_difference"][5] = t**2
            for case in audit(data)["cases"]:
                result = case["delayed_channels"]["relative"]
                first, mid, last = result["evolution"]
                self.assertLess(abs(first["acceleration"]), 1.0e-25)
                self.assertAlmostEqual(float(abs(last["acceleration"])), 0.001)
                self.assertAlmostEqual(float(last["number_gap"] / mid["number_gap"]), 8.0)
                self.assertAlmostEqual(float(abs(last["proper_density_gap"] - last["number_gap"])), 1.0e-6)
                self.assertLess(abs(last["continuity_error"]), 1.0e-35)

    def test_cancellation(self):
        data = example()
        for case in data["cases"]:
            for s in case["samples"][1:]:
                s["mesh_acceleration"]["twin"] = list(s["mesh_acceleration"]["ordinary"])
                s["mesh_acceleration"]["twin"][5] = "1e-28"
        for case in audit(data)["cases"]:
            channels = case["delayed_channels"]
            self.assertEqual(channels["relative"]["status"], "unresolved_cancellation")
            self.assertNotIn("shared", channels)
