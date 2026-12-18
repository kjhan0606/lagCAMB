"""Compare bordered and reduced BIMOND dynamics on an archived background."""

import json
from pathlib import Path
import sys

import mpmath as mp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
from bimond_history import (BackgroundHistory, BorderedScalarHistory, bordered_first_order_matrix,
                            bordered_original_equations, first_order_matrix)
from verify_bimond_evolving_dust import END, K, make_action, reduction, validate_corrections


def relative(left, right):
    return mp.norm(left - right) / max(1, mp.norm(left), mp.norm(right))


with mp.workdps(80):
    case = json.loads(Path("case_01.json").read_text())
    action = make_action("scalar", include_matter=True)
    validate_corrections(action)
    system, algebraic = reduction(action, trace=True)
    assert algebraic
    bg = BackgroundHistory(
        system, case["parameters"], k=K, end_time=END, dps=80, degree=32,
        background_tolerance="1e-52", on_shell_tolerance="1e-30", max_condition="1e40",
    )
    checks = []
    for time in (mp.mpf(0), mp.mpf("0.000000625")):
        reduced = bg.operator(time)
        full = bg.unreduced_operator(time)
        matrix, constraint, condition, residual = bordered_first_order_matrix(full, bg.max_condition)
        n, m = reduced.kinetic.rows, full.blocks["Ay"].rows
        embed = mp.zeros(2 * n + m, 2 * n)
        embed[:2 * n, :] = mp.eye(2 * n)
        embed[2 * n:, :n] = -reduced.auxiliary_inverse * full.blocks["E"].T
        embed[2 * n:, n:] = -reduced.auxiliary_inverse * full.blocks["C"].T
        mismatch = relative(matrix[:2 * n, :] * embed, first_order_matrix(reduced))
        constraint_error = mp.norm(constraint * embed) / max(1, mp.norm(constraint) * mp.norm(embed))
        assert mismatch < mp.mpf("1e-30") and constraint_error < mp.mpf("1e-30")
        checks.append(dict(time=mp.nstr(time, 40), shift=mp.nstr(full.blocks["Ay"][0, 0], 40),
                           relative_mismatch=mp.nstr(mismatch, 40),
                           constraint=mp.nstr(constraint_error, 40), condition=mp.nstr(condition, 40),
                           solve_residual=mp.nstr(residual, 40)))
        print("OPERATOR_CHECK", mp.nstr(time, 10), flush=True)
    assert mp.mpf(checks[0]["shift"]) < 0 < mp.mpf(checks[1]["shift"])
    runs = []
    for count in (1, 2):
        path = BorderedScalarHistory(bg, steps=count, stages=2)
        runs.append(path)
        print("BORDERED_STEPS", count, flush=True)
    equations = []
    for path in runs:
        rows = []
        for time in (mp.mpf(0), bg.end_time / 2, bg.end_time):
            state, derivative = path.evaluate(time)
            operator = bg.unreduced_operator(time)
            residual, scaled = bordered_original_equations(operator, state, derivative)
            n = operator.blocks["Kd"].rows
            kinematic = relative(derivative[:n, :], state[n:2 * n, :])
            rows.append(dict(time=mp.nstr(time, 40), absolute=mp.nstr(mp.norm(residual), 40),
                             scaled=mp.nstr(scaled, 40), kinematic=mp.nstr(kinematic, 40)))
        equations.append(rows)
    report = dict(candidate=1, k=K, end=END, checks=checks,
                  relative_endpoint_difference=mp.nstr(relative(runs[0].endpoint_matrices[-1],
                                                               runs[1].endpoint_matrices[-1]), 40),
                  constraint_drift=[mp.nstr(path.maximum_shift_constraint, 40) for path in runs],
                  dense_defect=[mp.nstr(path.maximum_dense_defect_relative, 40) for path in runs],
                  bordered_condition=[mp.nstr(path.maximum_bordered_condition, 40) for path in runs],
                  original_equations=equations,
                  scope="Numerical diagnostic only; no claim of physical stability or a transfer function.")
    Path("bordered.json").write_text(json.dumps(report, indent=2) + "\n")
