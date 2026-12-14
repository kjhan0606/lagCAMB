"""Exercise the serialized high-precision producer and the RAMSES unit-box consumer."""

import json
import os
import subprocess
import sys
import tempfile
import unittest
from pathlib import Path

import mpmath as mp
from bimond_chart_step import transport
from test_bimond_chart_step import fixture
from verify_bimond_scalar_history import serialized


class Bridge(unittest.TestCase):
    @unittest.skipUnless(os.environ.get("BIMOND_LAGRAMSES"), "set BIMOND_LAGRAMSES to the pinned tree")
    def test_chart_replay(self):
        mesh = Path(os.environ["BIMOND_LAGRAMSES"]).resolve() / "tests" / "bimond" / "chart_replay.py"
        fields = ["zeta", "phihat", "zetahat", "ellhat", "chi", "D_twin"]
        labels = fields + [s + "_dot" for s in fields]
        cases = []
        with mp.workdps(75):
            for sign in (1, -1):
                frames = fixture(sign * mp.mpf(".25"))
                result = transport(labels, frames)
                samples = []
                for i, (_, _, chart, forces) in enumerate(frames):
                    force = {k: list(v) for k, v in forces.items()}
                    force.update(ordinary_shift=force["ordinary"], twin_lapse=force["twin"],
                                 twin_clock=[0] * 12, twin_shift=[0] * 12)
                    samples.append(dict(tau=mp.mpf(i) / 2000, scale_factor=mp.mpf(5 + i) / 10,
                                        ordinary_volume_chart={k: list(v) for k, v in chart.items()},
                                        mesh_acceleration=force))
                cases.append(dict(branch=sign, samples=samples, chart_transport=result))
            data = serialized(dict(basis=labels, k=10, cases=cases, physical_transfer_functions=False,
                                   primordial_initial_modes=False), 45)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "coupled.json"
            path.write_text(json.dumps(data, allow_nan=False))
            raw = subprocess.check_output([sys.executable, "-B", mesh, path], cwd=tmp)
        for case in json.loads(raw)["cases"]:
            for i, step in enumerate(case["steps"], 1):
                self.assertLess(step["max_abs_error_difference"], 1.e-14)
                self.assertAlmostEqual(step["drift_error"][0][8],
                                       case["branch"] * i * .25 * ((5 + i) / 10)**2 * 10 / (2 * float(mp.pi)))
