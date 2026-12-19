"""Measure BIMOND time refinement on one common grid spanning the shift crossing."""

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
)
from verify_bimond_evolving_dust import END, K, make_action, reduction, validate_corrections


def relative(left, right):
    return mp.norm(left - right) / max(1, mp.norm(left), mp.norm(right))


def measure(bg, points, counts, grading=1):
    previous = None
    results = []
    for count in counts:
        path = BorderedScalarHistory(bg, steps=count, stages=4, grading=grading)
        states = []
        residuals = []
        for time, operator in points:
            state, derivative = path.evaluate(time)
            states.append(state)
            _, scaled = bordered_original_equations(operator, state, derivative)
            n = operator.blocks["Kd"].rows
            velocity = relative(derivative[:n, :], state[n : 2 * n, :])
            residuals.append({"time": time, "equations": scaled, "kinematics": velocity})
        # At t=0 distinguish the ODE evaluated on the prescribed state
        # from the derivative of the interpolating polynomial.
        initial = states[0]
        op = points[0][1]
        matrix, _, _, _ = bordered_first_order_matrix(op, bg.max_condition)
        rhs = matrix * initial
        n = op.blocks["Kd"].rows
        _, initial_residual = bordered_original_equations(op, initial, rhs)
        initial_velocity = relative(rhs[:n, :], initial[n : 2 * n, :])
        assert max(initial_residual, initial_velocity) < bg.on_shell_tolerance
        record = {
            "initial_rhs_equations": initial_residual,
            "initial_rhs_kinematics": initial_velocity,
            "steps": count,
            "grading": grading,
            "first_step": path.steps[0].width,
            "common_grid": residuals,
            "max_constraint": path.maximum_shift_constraint,
            "max_dense_defect": path.maximum_dense_defect_relative,
            "max_condition": path.maximum_bordered_condition,
            "max_linear_residual": path.maximum_linear_solve_residual,
        }
        if previous is not None:
            changes = [relative(x, y) for x, y in zip(states, previous, strict=True)]
            record.update(endpoint_change=changes[-1], max_change=max(changes))
            record["changes"] = changes
        previous = states
        results.append(record)
        Path(f"refinement_{count}.json").write_text(json.dumps(record, default=number, allow_nan=False) + "\n")
        print("GAUSS4", count, "initial defect", mp.nstr(residuals[0]["kinematics"], 9), flush=True)
    return results


def number(x):
    if not mp.isfinite(x):
        raise ValueError("Nonfinite integration diagnostic")
    return mp.nstr(x, 40)


if __name__ == "__main__":
    if sys.argv[1:] not in ([], ["refine"], ["graded"]):
        raise ValueError("Expected no argument, refine or graded")
    counts = (4, 8, 16, 32) if sys.argv[1:] else (1, 2, 4)
    with mp.workdps(80):
        case = json.loads(Path("case_01.json").read_text())
        action = make_action("scalar", include_matter=True)
        validate_corrections(action)
        system, algebraic = reduction(action, trace=True)
        assert algebraic
        background = BackgroundHistory(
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
        # The first two intervals resolve the previously bracketed sign change.
        times = [background.end_time * i / 32 for i in (0, 1, 2, 3, 5, 9, 13, 17, 21, 25, 29, 32)]
        if sys.argv[1:]:
            # Off-grid points remain interior for every dyadic refinement.
            times += [background.end_time * i / 64 for i in (1, 3, 5, 7, 15, 31, 47, 63)]
            times.sort()
        grid = [(t, background.unreduced_operator(t)) for t in times]
        shifts = [op.blocks["Ay"][0, 0] for _, op in grid]
        assert shifts[0] < 0 < shifts[times.index(background.end_time / 16)]
        report = {
            "candidate": 1,
            "k": K,
            "end": END,
            "stages": 4,
            "shift": shifts,
            "measurements": measure(background, grid, counts, grading=3 if sys.argv[1:] == ["graded"] else 1),
            "scope": "Local numerical refinement only. No stability or transfer-function inference.",
        }
        Path("gauss4.json").write_text(json.dumps(report, default=number, indent=2, allow_nan=False) + "\n")
