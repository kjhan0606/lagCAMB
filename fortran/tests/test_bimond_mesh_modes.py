"""Exercise the JSON handoff on manufactured dust currents only."""

import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import mpmath as mp
from bimond_mesh_modes import evaluate
from test_bimond_fixed_radiation import fixture


def example():
    data = fixture()
    data.update(physical_transfer_functions=False, primordial_initial_modes=False)
    for case in data["cases"]:
        for s in case["samples"]:
            s["scale_factor"] = "1"
            t = float(s["tau"])
            zeros = [0] * 12
            f = s["mesh_acceleration"]
            f.update(ordinary_shift=f["ordinary"], twin_shift=zeros, twin_lapse=zeros, twin_clock=zeros)
            free = [0] * 12
            free[3] = t
            s["canonical_drift"] = dict(
                ordinary_factor=t,
                twin_factor=t,
                free=free,
                driven=zeros,
                chart_shift=zeros,
                displacement=free,
                common_clock_bias=zeros,
            )
    return data


class MeshTest(unittest.TestCase):
    @unittest.skipUnless(os.environ.get("BIMOND_LAGRAMSES"), "set BIMOND_LAGRAMSES to the pinned tree")
    def test_handoff(self):
        here = Path(__file__).resolve().parent
        mesh = Path(os.environ["BIMOND_LAGRAMSES"]).resolve() / "tests" / "bimond" / "mesh_replay.py"
        with tempfile.TemporaryDirectory() as tmp:
            root = Path(tmp)
            data = example()
            (root / "coupled.json").write_text(json.dumps(data))
            cmd = [sys.executable, "-B"]
            subprocess.run([*cmd, here / "bimond_fixed_radiation.py"], cwd=root, check=True)
            with (root / "mesh_replay.json").open("x") as out:
                subprocess.run([*cmd, mesh, "coupled.json"], stdout=out, cwd=root, check=True)
            subprocess.run([*cmd, here / "bimond_mesh_modes.py"], cwd=root, check=True)
            results = json.loads((root / "mesh_modes.json").read_text())
            for branch in results:
                test = branch["tests"]["fixed_radiation_and_twin_volume"]
                self.assertAlmostEqual(float(test["reference"]["count"]), -5e-6, delta=1e-19)
                self.assertAlmostEqual(float(test["reference"]["drift"]), 0.01 / (2 * float(mp.pi)))
                for step in ("one_step", "two_steps"):
                    for term in test[step].values():
                        self.assertTrue(term["error_below_signal"])
                        self.assertLess(abs(float(term["error"])), 1e-17)
            controls = json.loads((root / "fixed_radiation.json").read_text())
            replay = json.loads((root / "mesh_replay.json").read_text())
            with mp.workdps(60):
                replay["cases"][0]["two_steps"]["count"][1][9] = 1.0
                changed = evaluate(data, controls, replay)[0]["tests"]["fixed_radiation_and_twin_volume"]
                self.assertFalse(changed["two_steps"]["count"]["error_below_signal"])
                self.assertAlmostEqual(float(changed["two_steps"]["count"]["error"]), -1.0)
                with self.assertRaises(ValueError):
                    evaluate(data, controls[::-1], replay)
