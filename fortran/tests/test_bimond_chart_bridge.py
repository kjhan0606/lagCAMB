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
        for bias in (0., .25):
            with self.subTest(bias=bias):
                self.check_transport(bias)

    def check_transport(self, bias):
        mesh = Path(os.environ["BIMOND_LAGRAMSES"]).resolve() / "tests" / "bimond" / "chart_replay.py"
        fields = ["zeta", "phihat", "zetahat", "ellhat", "chi", "D_twin"]
        labels = fields + [s + "_dot" for s in fields]
        cases = []
        with mp.workdps(75):
            for sign in (1, -1):
                frames = fixture(sign * mp.mpf(bias))
                result = transport(labels, frames)
                samples = []
                for i, (_, _, chart, forces) in enumerate(frames):
                    force = {k: list(v) for k, v in forces.items()}
                    force.update(ordinary_shift=force["ordinary"], twin_lapse=force["twin"],
                                 twin_clock=[0] * 12, twin_shift=[0] * 12)
                    samples.append(dict(tau=mp.mpf(i) / 2000, scale_factor=mp.mpf(5 + i) / 10,
                                        ordinary_volume_chart={k: list(v) for k, v in chart.items()},
                                        mesh_acceleration=force))
                cases.append(dict(branch=sign, initial={"branch": sign}, samples=samples, chart_transport=result))
            data = serialized(dict(basis=labels, k=10, cases=cases, physical_transfer_functions=False,
                                   primordial_initial_modes=False), 45)
        with tempfile.TemporaryDirectory() as tmp:
            path = Path(tmp) / "coupled.json"
            path.write_text(json.dumps(data, allow_nan=False))
            raw = subprocess.check_output([sys.executable, "-B", mesh, path], cwd=tmp)
            source = mesh.parents[2] / "patch" / "lagRamses" / "bimond_chart.f90"
            lib = Path(tmp) / "chart.so"
            subprocess.run(["gfortran", "-std=f2008", "-O2", "-fcheck=all", "-fPIC", "-shared",
                            source, source.with_name("bimond_chart_fields.f90"), "-o", lib],
                           cwd=tmp, check=True)
            output = subprocess.check_output([sys.executable, "-B", mesh.with_name("compiled_chart.py"), path, lib],
                                             cwd=tmp)
            lattice = subprocess.check_output(
                [sys.executable, "-B", mesh.with_name("lattice_chart.py"), path, lib], cwd=tmp
            )
            fields = subprocess.check_output(
                [sys.executable, "-B", mesh.with_name("chart_field_replay.py"), path, lib, "--particles"], cwd=tmp
            )
            sys.path.insert(0, str(mesh.parent))
            try:
                from bimond_two_scales import replay
            finally:
                sys.path.pop(0)
            low = json.loads(path.read_text())
            low["k"] = 5
            with mp.workdps(75):
                for case in low["cases"]:
                    case["chart_transport"] = serialized(transport(labels, fixture()), 45)
            dual = replay([low, data], lib)
            self.assertEqual(dual["endpoint_status"], "mismatch" if bias else "matched")
            self.assertEqual(len(dual["steps"]), 8)
            self.assertEqual(len(dual["density_closure"]), 4)
            self.assertEqual(len(dual["equal_mass_history"]), 2)
            for test in dual["equal_mass_history"]:
                self.assertEqual(test["status"], "unverified_endpoint" if bias else "incompatible")
            for point in dual["density_closure"]:
                self.assertEqual(point["status"], "unverified_endpoint" if bias else "evaluated")
                if not bias:
                    self.assertEqual(set(point["by_k"]), {"5", "10"})
            for step in dual["steps"]:
                self.assertLess(max(map(max, step["combined_field_errors"])), 1.e-11)
                drift = step["endpoint"]["count_rate"]["ordinary_minus_twin"]
                self.assertEqual(drift["status"], "mismatch" if bias and step["k"] == 10 else "matched")
            low["cases"][0]["samples"][1]["tau"] = "0.005"
            with self.assertRaisesRegex(ValueError, "clocks"):
                replay([low, data], lib)
            with self.assertRaisesRegex(ValueError, "increasing"):
                replay([data, low], lib)
        field_report = json.loads(fields)
        self.assertEqual(field_report["endpoint_status"], "mismatch" if bias else "matched")
        steps = field_report["steps"]
        for step in steps:
            for key in ("count", "count_rate", "acceleration_divergence"):
                row = step["endpoint"][key]["ordinary_minus_twin"]
                a = (5 + step["epoch"]) / 10
                error = step["branch"] * step["epoch"] * bias
                expected = {"count": 0., "count_rate": -10 * a**2 * error,
                            "acceleration_divergence": -10 * a**4 * error}[key]
                self.assertAlmostEqual(row["signed_errors"][8], expected, delta=1.e-12)
                self.assertEqual(row["status"], "mismatch" if expected else "matched")
                self.assertEqual(len(row["signed_errors"]), 12)
                vertex = step["vertex_cic_tangent"][key]["ordinary_minus_twin"]
                self.assertAlmostEqual(vertex["signed_errors"][8], expected, delta=1.e-12)
                self.assertEqual(vertex["status"], row["status"])
        self.assertEqual([(r["branch"], r["epoch"]) for r in steps], [(1, 1), (1, 2), (-1, 1), (-1, 2)])
        for step in steps:
            for sector in step["field_errors"]:
                self.assertEqual(len(sector), 10)
                self.assertLess(max(sector), 1.e-11)
        embeddings = json.loads(lattice)["embeddings"]
        self.assertEqual(len(embeddings), 4)
        for row in embeddings:
            self.assertEqual([branch["branch"] for branch in row["branches"]], [1, -1])
            for branch in row["branches"]:
                self.assertEqual(branch["status"], "compared")
                self.assertEqual(len(branch["max_scaled_errors"]), 2)
                self.assertLess(max(branch["max_scaled_errors"]), 1.e-12)
        compiled = json.loads(output)
        for case in compiled["cases"]:
            self.assertEqual(case["status"], "compared")
            for step in case["steps"]:
                self.assertLess(step.pop("fortran_max_scaled_difference"), 1.e-12)
                self.assertEqual(len(step.pop("fortran_vs_numpy_scaled_rows")), 14)
                for got, want in zip(step.pop("fortran_endpoint_scaled_errors"), step["scaled_row_errors"], strict=True):
                    self.assertAlmostEqual(got, want, delta=1.e-12)
        self.assertEqual(compiled, json.loads(raw))
        for case in json.loads(raw)["cases"]:
            for i, step in enumerate(case["steps"], 1):
                self.assertLess(step["max_abs_error_difference"], 1.e-14)
                self.assertAlmostEqual(step["drift_error"][0][8],
                                       case["branch"] * i * bias * ((5 + i) / 10)**2 * 10 / (2 * float(mp.pi)))
