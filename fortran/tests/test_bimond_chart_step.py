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
            self.assertAlmostEqual(float(steps[-1]["scaled_row_errors"][2]), .5 / 5**.5)
            self.assertAlmostEqual(float(steps[-1]["scaled_row_errors"][5]), .5 / 6**.5)

    def test_singular(self):
        with mp.workdps(60):
            for i, status in enumerate(("dependent_currents", "unresolved_chart")):
                frames = fixture()
                frames[i][2]["ordinary_count"] = frames[i][2]["twin_count"]
                self.assertEqual(transport(self.labels, frames)["status"], status)
            frames = fixture()
            frames[2][0][3, 3] = 0
            self.assertEqual(transport(self.labels, frames)["status"], "unresolved_fundamental")
