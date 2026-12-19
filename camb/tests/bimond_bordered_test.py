"""Algebra and convergence tests for undivided scalar-shift evolution."""

import importlib.util
import sys
import unittest
from pathlib import Path
from types import SimpleNamespace

import mpmath as mp

ROOT = Path(__file__).resolve().parents[2]
spec = importlib.util.spec_from_file_location("bimond_history_bordered_test", ROOT / "camb/bimond_history.py")
history = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = history
spec.loader.exec_module(history)


def scalar(value):
    return mp.matrix([[value]])


def test_operator(time):
    return SimpleNamespace(
        blocks={
            "Kd": scalar(1),
            "Bd": scalar(0),
            "Dd": scalar(0),
            "C": scalar(1),
            "E": scalar(0),
            "Ay": scalar(time - mp.mpf("0.5")),
        },
        derivatives={
            "Kd": scalar(0),
            "Bd": scalar(0),
            "Dd": scalar(0),
            "C": scalar(0),
            "E": scalar(0),
            "Ay": scalar(1),
        },
    )


class Background:
    dps = 60
    end_time = mp.mpf(1)
    max_condition = mp.mpf("1e30")
    on_shell_tolerance = mp.mpf("1e-40")

    def operator(self, time):
        assert time == 0
        op = test_operator(time)
        return SimpleNamespace(kinetic=scalar(3), blocks=op.blocks, auxiliary_inverse=scalar(-2))

    def unreduced_operator(self, time):
        return test_operator(time)


class SmoothBackground(Background):
    """The same time-varying system on an interval away from the pole."""

    end_time = mp.mpf("0.25")
    system = SimpleNamespace(dynamic_fields=("x",))

    def operator(self, time):
        op = test_operator(time)
        ay = op.blocks["Ay"][0, 0]
        kinetic = 1 - 1 / ay
        return SimpleNamespace(
            blocks=op.blocks,
            kinetic=scalar(kinetic),
            kinetic_inverse=scalar(1 / kinetic),
            auxiliary_inverse=scalar(1 / ay),
            damping=scalar(1 / ay**2),
            stiffness=scalar(0),
        )


class BorderedTests(unittest.TestCase):
    def test_constraint_derivative_through_shift_zero(self):
        for t in (mp.mpf(0), mp.mpf("0.5"), mp.mpf(1)):
            op = test_operator(t)
            matrix, constraint, _, residual = history.bordered_first_order_matrix(op, mp.mpf("1e30"))
            gradient_dot = mp.matrix([[0, 0, 1]])
            self.assertLess(mp.norm(gradient_dot + constraint * matrix), mp.mpf("1e-14"))
            self.assertLess(residual, mp.mpf("1e-14"))

    def test_matches_schur_equation_away_from_crossing(self):
        with mp.workdps(60):
            op = test_operator(mp.mpf("0.1"))
            matrix, constraint, _, _ = history.bordered_first_order_matrix(op, mp.mpf("1e30"))
            ay = op.blocks["Ay"][0, 0]
            embed = mp.matrix([[1, 0], [0, 1], [0, -1 / ay]])
            kinetic = 1 - 1 / ay
            kinetic_dot = 1 / ay**2
            schur = mp.matrix([[0, 1], [0, -kinetic_dot / kinetic]])
            self.assertLess(mp.norm(constraint * embed), mp.mpf("1e-50"))
            self.assertLess(mp.norm(matrix[:2, :] * embed - schur), mp.mpf("1e-50"))

    def test_multifield_equivalence_with_time_dependent_couplings(self):
        with mp.workdps(60):
            K = mp.matrix([[4, 1], [1, 3]])
            B = mp.matrix([[0, 1], [-2, 0]])
            D = mp.matrix([[2, 1], [1, 5]])
            C, E, Ay = mp.matrix([[1], [2]]), mp.matrix([[3], [-1]]), scalar(5)
            dotK = mp.matrix([[1, 2], [2, 1]])
            dotB = mp.matrix([[1, -1], [2, 0]])
            dotC, dotE, dotAy = mp.matrix([[2], [-1]]), mp.matrix([[1], [4]]), scalar(3)
            op = SimpleNamespace(
                blocks=dict(Kd=K, Bd=B, Dd=D, C=C, E=E, Ay=Ay),
                derivatives=dict(Kd=dotK, Bd=dotB, C=dotC, E=dotE, Ay=dotAy),
            )
            matrix, constraint, _, residual = history.bordered_first_order_matrix(op, mp.mpf("1e30"))
            ai = Ay**-1
            aidot = -ai * dotAy * ai
            kred = K - C * ai * C.T
            bred = B - C * ai * E.T
            dred = D - E * ai * E.T
            kdot = dotK - dotC * ai * C.T - C * aidot * C.T - C * ai * dotC.T
            bdot = dotB - dotC * ai * E.T - C * aidot * E.T - C * ai * dotE.T
            schur = mp.zeros(4)
            schur[:2, 2:] = mp.eye(2)
            schur[2:, :2] = -(kred**-1) * (bdot - dred)
            schur[2:, 2:] = -(kred**-1) * (kdot + bred - bred.T)
            embed = mp.zeros(5, 4)
            embed[:4, :] = mp.eye(4)
            embed[4:, :2], embed[4:, 2:] = -ai * E.T, -ai * C.T
            constraint_dot = mp.zeros(1, 5)
            constraint_dot[:, :2], constraint_dot[:, 2:4], constraint_dot[:, 4:] = dotE.T, dotC.T, dotAy
            self.assertLess(residual, mp.mpf("1e-50"))
            self.assertLess(mp.norm(constraint * embed), mp.mpf("1e-50"))
            self.assertLess(mp.norm(constraint_dot + constraint * matrix), mp.mpf("1e-50"))
            self.assertLess(history.bordered_constraint_derivative_residual(op, matrix, constraint), mp.mpf("1e-50"))
            self.assertLess(mp.norm(matrix[:4, :] * embed - schur), mp.mpf("1e-50"))

    def test_evolution_crosses_shift_zero_and_converges(self):
        with mp.workdps(60):
            coarse = history.BorderedScalarHistory(Background(), steps=8, stages=3)
            fine = history.BorderedScalarHistory(Background(), steps=16, stages=3)
            exact = mp.matrix([[1, 3 + 3 * mp.log(mp.mpf(1) / 3)], [0, -3], [0, 6]])
            ec = mp.norm(coarse.endpoint_matrices[-1] - exact)
            ef = mp.norm(fine.endpoint_matrices[-1] - exact)
            self.assertLess(ef, ec / 20)
            self.assertLess(ef, mp.mpf("1e-5"))
            self.assertLess(fine.maximum_shift_constraint, coarse.maximum_shift_constraint)
            self.assertLess(fine.maximum_shift_constraint, mp.mpf("1e-5"))
            self.assertLess(fine.maximum_constraint_derivative_residual, mp.mpf("1e-50"))

    def test_graded_mesh_and_dense_output(self):
        for invalid in (0, -1, 1.5, True):
            with self.assertRaises(ValueError):
                history.BorderedScalarHistory(Background(), steps=8, grading=invalid)
        with mp.workdps(60):
            errors = []
            for steps in (8, 16):
                path = history.BorderedScalarHistory(Background(), steps=steps, stages=3, grading=3)
                self.assertEqual(path.endpoint_times[1], mp.mpf(1) / steps**3)
                for i, t in enumerate(path.endpoint_times):
                    y, dy = path.evaluate(t)
                    self.assertLess(mp.norm(y - path.endpoint_matrices[i]), mp.mpf("1e-50"))
                    right = path.steps[min(i, steps - 1)]
                    self.assertLess(mp.norm(dy - right.evaluate(t)[1]), mp.mpf("1e-50"))
                for step in path.steps:
                    t = step.start + step.width / 3
                    self.assertLess(mp.norm(path.evaluate(t)[0] - step.evaluate(t)[0]), mp.mpf("1e-50"))
                exact = mp.matrix([[1, 3 + 3 * mp.log(mp.mpf(1) / 3)], [0, -3], [0, 6]])
                errors.append(mp.norm(path.evaluate(1)[0] - exact))
            self.assertLess(errors[1], errors[0] / 10)

    def test_integrated_history_matches_reduced_history_before_pole(self):
        with mp.workdps(60):
            bg = SmoothBackground()
            errors = []
            for steps in (4, 8):
                reduced = history.ScalarHistory(bg, steps=steps, stages=3)
                bordered = history.BorderedScalarHistory(bg, steps=steps, stages=3)
                errors.append(mp.norm(bordered.endpoint_matrices[-1][:2, :] - reduced.endpoint_matrices[-1]))
            self.assertLess(errors[1], errors[0] / 20)
            self.assertLess(errors[1], mp.mpf("1e-8"))

    def test_two_auxiliary_shifts(self):
        with mp.workdps(60):
            K = mp.matrix([[4, 1], [1, 3]])
            B = mp.matrix([[0, 1], [-2, 0]])
            D = mp.matrix([[2, 1], [1, 5]])
            C = mp.matrix([[1, 2], [0, 1]])
            E = mp.matrix([[1, -1], [2, 3]])
            ay = mp.matrix([[3, 1], [1, 2]])
            dk = mp.matrix([[1, 2], [2, 1]])
            db = mp.matrix([[1, -1], [2, 0]])
            dc = mp.matrix([[2, -1], [-1, 3]])
            de = mp.matrix([[1, 4], [4, 2]])
            da = mp.matrix([[3, 1], [1, 1]])
            op = SimpleNamespace(
                blocks=dict(Kd=K, Bd=B, Dd=D, C=C, E=E, Ay=ay), derivatives=dict(Kd=dk, Bd=db, C=dc, E=de, Ay=da)
            )
            matrix, constraint, _, residual = history.bordered_first_order_matrix(op, mp.mpf("1e30"))
            ai = ay**-1
            aidot = -ai * da * ai
            kred = K - C * ai * C.T
            bred = B - C * ai * E.T
            dred = D - E * ai * E.T
            kdot = dk - dc * ai * C.T - C * aidot * C.T - C * ai * dc.T
            bdot = db - dc * ai * E.T - C * aidot * E.T - C * ai * de.T
            reduced = mp.zeros(4)
            reduced[:2, 2:] = mp.eye(2)
            reduced[2:, :2] = -(kred**-1) * (bdot - dred)
            reduced[2:, 2:] = -(kred**-1) * (kdot + bred - bred.T)
            embed = mp.zeros(6, 4)
            embed[:4, :] = mp.eye(4)
            embed[4:, :2], embed[4:, 2:] = -ai * E.T, -ai * C.T
            self.assertLess(residual, mp.mpf("1e-50"))
            self.assertLess(mp.norm(constraint * embed), mp.mpf("1e-50"))
            self.assertLess(mp.norm(matrix[:4, :] * embed - reduced), mp.mpf("1e-50"))

    def test_singular_bordered_system_is_rejected(self):
        op = test_operator(mp.mpf("1.5"))
        with self.assertRaisesRegex(history.HistoryDomainError, "bordered scalar"):
            history.bordered_first_order_matrix(op, mp.mpf("1e30"))

    def test_original_euler_lagrange_equations_at_shift_zero(self):
        with mp.workdps(60):
            op = test_operator(mp.mpf("0.5"))
            op.dps = 60
            op.system = SimpleNamespace(fields=("x", "y"), dynamic_indices=(0,), auxiliary_indices=(1,))
            op.raw_coefficients = lambda: dict(
                K=mp.matrix([[1, 0], [0, 0]]),
                Kdot=mp.zeros(2),
                B=mp.matrix([[0, 1], [0, 0]]),
                Bdot=mp.zeros(2),
                D=mp.zeros(2),
            )
            matrix, _, _, _ = history.bordered_first_order_matrix(op, mp.mpf("1e30"))
            state = mp.matrix([[0], [0], [3]])
            residual, relative = history.bordered_original_equations(op, state, matrix * state)
            self.assertLess(mp.norm(residual), mp.mpf("1e-50"))
            self.assertLess(relative, mp.mpf("1e-50"))
            state[1] = 1
            residual, _ = history.bordered_original_equations(op, state, matrix * state)
            self.assertGreater(abs(residual[1]), mp.mpf("0.5"))


if __name__ == "__main__":
    unittest.main()
