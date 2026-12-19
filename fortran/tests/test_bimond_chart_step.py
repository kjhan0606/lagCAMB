"""Manufactured coupled linear maps, including delayed acceleration and a changing chart."""

import unittest

import mpmath as mp
from bimond_chart_step import CURRENTS, transport


def fixture(bias=0):
    frames = []
    eye = mp.eye(12)
    for i in range(3):
        fine = eye.copy()
        fine[0, 2] = i
        fine[2, 8] = i
        fine[0, 8] = mp.mpf(i * i) / 2
        coarse = fine.copy()
        coarse[2, 8] += i * bias
        chart = {key: fine[j, :].copy() for j, key in enumerate(CURRENTS)}
        chart["twin_count"] += i * fine[7, :]
        forces = dict(ordinary=fine[8, :], twin=fine[2, :] - fine[3, :])
        frames.append((fine, coarse, chart, forces))
    return frames


class ChartStep(unittest.TestCase):
    labels = [f"X{i}" for i in range(12)]

    def test_delayed_force(self):
        with mp.workdps(60):
            result = transport(self.labels, fixture())
            self.assertEqual(result["coordinates"], list(CURRENTS) + self.labels[4:])
            state = mp.eye(12)[:, 8]
            for i, step in enumerate(result["steps"], 1):
                state = mp.matrix(step["transition"]) * state
                self.assertEqual(state[0], mp.mpf(i * i) / 2)
                force = mp.matrix(step["force_from_state"]) * state
                self.assertEqual(list(force), [1, i])
                self.assertLess(max(step["scaled_row_errors"]), mp.mpf("1e-50"))

    def test_no_intermediate_reset(self):
        with mp.workdps(60):
            steps = transport(self.labels, fixture(mp.mpf(".25")))["steps"]
            self.assertAlmostEqual(float(steps[-1]["scaled_row_errors"][2]), 0.5 / 5**0.5)
            self.assertAlmostEqual(float(steps[-1]["scaled_row_errors"][5]), 0.5 / 6**0.5)

    def test_named_history(self):
        frames = fixture()
        with mp.workdps(75):
            for i, (_, _, _, forces) in enumerate(frames):
                forces["ordinary"] = mp.eye(12)[8, :] + i * mp.eye(12)[9, :]
                forces["twin"] = -i * mp.eye(12)[9, :]
            response = transport(self.labels, frames)["auxiliary_response"]
            self.assertEqual(response["status"], "evaluated")
            witnesses = {w["coordinate"]: w for w in response["witnesses"]}
            self.assertEqual(len(witnesses), 8)
            for witness in witnesses.values():
                self.assertAlmostEqual(float(mp.norm(witness["direction"])), 1.0)
                self.assertLess(witness["leakage"], mp.mpf("1e-25"))
                for key in ("count", "drift"):
                    self.assertEqual(witness["history"][0]["responses"][key]["status"], "silent")
            self.assertEqual(witnesses["X8"]["first_resolved_force_epoch"], 0)
            self.assertEqual(witnesses["X9"]["first_resolved_force_epoch"], 1)
            self.assertIsNone(witnesses["X11"]["first_resolved_force_epoch"])
            late = witnesses["X9"]["history"][2]["responses"]["force"]
            self.assertEqual(late["relative"], 4)
            self.assertEqual(late["transport_error"], 0)

    def test_fixed_currents_need_nontrivial_scalar_combination(self):
        with mp.workdps(75):
            frames = fixture()
            frames[0][2]["ordinary_count"][4] = mp.mpf(".5")
            result = transport(self.labels, frames)["auxiliary_response"]
            witness = next(w for w in result["witnesses"] if w["coordinate"] == "X4")
            self.assertAlmostEqual(float(witness["direction"][0] / witness["direction"][4]), -0.5)
            self.assertLess(abs(witness["history"][0]["responses"]["count"]["ordinary"]), 1.0e-40)
            self.assertAlmostEqual(float(witness["history"][1]["responses"]["count"]["ordinary"]), -1 / 5**0.5)

    def test_auxiliary_transport_error(self):
        with mp.workdps(75):
            result = transport(self.labels, fixture(mp.mpf(".25")))["auxiliary_response"]
            witness = next(w for w in result["witnesses"] if w["coordinate"] == "X8")
            second = witness["history"][1]["responses"]
            self.assertEqual(second["drift"]["status"], "transport_mismatch")
            self.assertEqual(second["force"]["status"], "transport_mismatch")
            self.assertEqual(second["force"]["transport_error"], mp.mpf(".25"))
        with mp.workdps(30):
            response = transport(self.labels, fixture())["auxiliary_response"]
            self.assertEqual(response["status"], "insufficient_precision")

    def test_singular(self):
        with mp.workdps(60):
            for i, status in enumerate(("dependent_currents", "unresolved_chart")):
                frames = fixture()
                frames[i][2]["ordinary_count"] = frames[i][2]["twin_count"]
                self.assertEqual(transport(self.labels, frames)["status"], status)
            frames = fixture()
            frames[2][0][3, 3] = 0
            self.assertEqual(transport(self.labels, frames)["status"], "unresolved_fundamental")
