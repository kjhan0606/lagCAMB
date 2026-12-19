"""Compare bordered and reduced BIMOND dynamics on an archived background."""

import json
import sys
from pathlib import Path

import mpmath as mp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
from bimond_history import (
    BackgroundHistory,
    BorderedScalarHistory,
    bordered_first_order_matrix,
    bordered_original_equations,
    first_order_matrix,
)
from verify_bimond_evolving_dust import END, K, make_action, reduction, validate_corrections


def relative(left, right):
    return mp.norm(left - right) / max(1, mp.norm(left), mp.norm(right))


with mp.workdps(80):
    counts = tuple(map(int, sys.argv[1:])) if len(sys.argv) > 1 else (1, 2)
    if len(counts) != 2 or counts[0] <= 0 or counts[1] != 2 * counts[0]:
        raise ValueError("Supply two positive step counts with the second twice the first")
    case = json.loads(Path("case_01.json").read_text())
    action = make_action("scalar", include_matter=True)
    validate_corrections(action)
    system, algebraic = reduction(action, trace=True)
    assert algebraic
    bg = BackgroundHistory(
        system,
        case["parameters"],
        k=K,
        end_time=END,
        dps=80,
        degree=32,
        background_tolerance="1e-52",
        on_shell_tolerance="1e-30",
        max_condition="1e40",
    )
    checks = []
    for time in (mp.mpf(0), mp.mpf("0.000000625")):
        reduced = bg.operator(time)
        full = bg.unreduced_operator(time)
        matrix, constraint, condition, residual = bordered_first_order_matrix(full, bg.max_condition)
        n, m = reduced.kinetic.rows, full.blocks["Ay"].rows
        embed = mp.zeros(2 * n + m, 2 * n)
        embed[: 2 * n, :] = mp.eye(2 * n)
        embed[2 * n :, :n] = -reduced.auxiliary_inverse * full.blocks["E"].T
        embed[2 * n :, n:] = -reduced.auxiliary_inverse * full.blocks["C"].T
        mismatch = relative(matrix[: 2 * n, :] * embed, first_order_matrix(reduced))
        constraint_error = mp.norm(constraint * embed) / max(1, mp.norm(constraint) * mp.norm(embed))
        assert mismatch < mp.mpf("1e-30") and constraint_error < mp.mpf("1e-30")
        checks.append(
            dict(
                time=mp.nstr(time, 40),
                shift=mp.nstr(full.blocks["Ay"][0, 0], 40),
                relative_mismatch=mp.nstr(mismatch, 40),
                constraint=mp.nstr(constraint_error, 40),
                condition=mp.nstr(condition, 40),
                solve_residual=mp.nstr(residual, 40),
            )
        )
        print("OPERATOR_CHECK", mp.nstr(time, 10), flush=True)
    assert mp.mpf(checks[0]["shift"]) < 0 < mp.mpf(checks[1]["shift"])
    runs = []
    for count in counts:
        path = BorderedScalarHistory(bg, steps=count, stages=2)
        runs.append(path)
        endpoint = path.endpoint_matrices[-1]
        partial = dict(
            steps=count,
            end=END,
            endpoint=[[mp.nstr(endpoint[i, j], 45) for j in range(endpoint.cols)] for i in range(endpoint.rows)],
            constraint_drift=mp.nstr(path.maximum_shift_constraint, 45),
            dense_defect=mp.nstr(path.maximum_dense_defect_relative, 45),
            bordered_condition=mp.nstr(path.maximum_bordered_condition, 45),
            derivative_residual=mp.nstr(path.maximum_constraint_derivative_residual, 45),
        )
        if count == 2 and Path("prior_bordered.json").exists():
            prior = json.loads(Path("prior_bordered.json").read_text())
            for key, source in (
                ("constraint_drift", "constraint_drift"),
                ("dense_defect", "dense_defect"),
                ("bordered_condition", "bordered_condition"),
            ):
                actual, reference = mp.mpf(partial[key]), mp.mpf(prior[source][1])
                assert abs(actual - reference) <= mp.mpf("1e-8") * max(abs(reference), mp.mpf("1e-50"))
        Path(f"steps_{count}.json").write_text(json.dumps(partial, indent=2) + "\n")
        print("BORDERED_STEPS", count, flush=True)
    equations = []
    for path in runs:
        rows = []
        for time in (mp.mpf(0), bg.end_time / 2, bg.end_time):
            state, derivative = path.evaluate(time)
            operator = bg.unreduced_operator(time)
            residual, scaled = bordered_original_equations(operator, state, derivative)
            n = operator.blocks["Kd"].rows
            kinematic = relative(derivative[:n, :], state[n : 2 * n, :])
            rows.append(
                dict(
                    time=mp.nstr(time, 40),
                    absolute=mp.nstr(mp.norm(residual), 40),
                    scaled=mp.nstr(scaled, 40),
                    kinematic=mp.nstr(kinematic, 40),
                )
            )
        equations.append(rows)
    report = dict(
        candidate=1,
        k=K,
        end=END,
        steps=counts,
        checks=checks,
        relative_endpoint_difference=mp.nstr(
            relative(runs[0].endpoint_matrices[-1], runs[1].endpoint_matrices[-1]), 40
        ),
        constraint_drift=[mp.nstr(path.maximum_shift_constraint, 40) for path in runs],
        dense_defect=[mp.nstr(path.maximum_dense_defect_relative, 40) for path in runs],
        bordered_condition=[mp.nstr(path.maximum_bordered_condition, 40) for path in runs],
        original_equations=equations,
        scope="Numerical diagnostic only; no claim of physical stability or a transfer function.",
    )
    Path("bordered.json").write_text(json.dumps(report, indent=2) + "\n")
