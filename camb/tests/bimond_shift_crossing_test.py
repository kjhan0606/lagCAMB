"""Regression tests for sampled singularities of the BIMOND shift reduction."""

import importlib.util
import json
from pathlib import Path
import sys
from types import SimpleNamespace
import unittest

import mpmath as mp

ROOT = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location("bimond_history_under_test", ROOT / "camb/bimond_history.py")
history_module = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = history_module
spec.loader.exec_module(history_module)
HistoryDomainError = history_module.HistoryDomainError
ScalarHistory = history_module.ScalarHistory
check_shift_samples = history_module.check_shift_samples


def operator(value):
    return SimpleNamespace(
        blocks={"Ay": mp.matrix([[value]])},
        kinetic_inverse=mp.eye(1),
        damping=mp.matrix(1),
        stiffness=mp.matrix(1),
    )


class Background:
    dps = 80
    end_time = mp.mpf(1)
    on_shell_tolerance = mp.mpf("1e-40")
    system = SimpleNamespace(dynamic_fields=("x",))

    def __init__(self, root):
        self.root = root

    def operator(self, time):
        return operator(time - self.root)


class ShiftCrossingTests(unittest.TestCase):
    def test_recorded_crossing(self):
        report = json.loads((ROOT / "fortran/tests/bimond_validation_2026-11-07/"
                             "kinetic_crossing_1779696/crossing.json").read_text())
        samples = report["samples"][:2]
        with self.assertRaisesRegex(HistoryDomainError, "changes sign"):
            check_shift_samples([(mp.mpf(row["time"]), operator(mp.mpf(row["shift"]))) for row in samples])

    def test_history_rejects_crossing_between_collocation_samples(self):
        with self.assertRaisesRegex(HistoryDomainError, "changes sign"):
            ScalarHistory(Background(mp.mpf("0.4")), steps=1, stages=2)

    def test_non_crossing_history_and_singular_endpoint(self):
        history = ScalarHistory(Background(mp.mpf("-1")), steps=1, stages=2)
        self.assertEqual(history.endpoint_matrices[-1], mp.matrix([[1, 1], [0, 1]]))
        with self.assertRaisesRegex(HistoryDomainError, "Singular shift block"):
            check_shift_samples([(mp.mpf(0), operator(mp.mpf(0)))])


if __name__ == "__main__":
    unittest.main()
