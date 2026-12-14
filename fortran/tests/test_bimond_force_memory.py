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
            self.assertLess(delay["leakage"], 1.e-25)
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
