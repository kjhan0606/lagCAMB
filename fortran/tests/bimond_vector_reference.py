"""Independent time integration of the sourced candidate-1 vector fixture."""

import json
from pathlib import Path

import mpmath as mp
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import BarycentricInterpolator


def integrate_reference(point, initial, end, source):
    """Eliminate S before integration. Share the background and bordered operator with collocation."""
    path = Path("fortran/tests/bimond_validation_2026-11-07/vector_history_refined_1782216/vector_history.json")
    prior = json.loads(path.read_text())
    if prior["candidate"] != 1 or prior["retuned"] or prior["k"] != 10000 or mp.mpf(prior["end"]) != end:
        raise ValueError("Unexpected reference fixture")
    for archived, actual in ((prior["initial"], initial), (prior["sources"], source)):
        if mp.norm(mp.matrix([mp.mpf(x) for x in archived]) - actual) > mp.mpf("1e-40"):
            raise ValueError("Fixture mismatch")

    # Use normalized time and scale both velocities by 1/k.
    scales = np.array([1, 1, 1e-4, 1e-4, 1])
    y0 = np.array(list(initial), dtype=float)[:4] * scales[:4]
    times = np.arange(33) / 32
    samples = []
    nodes = []
    for j in range(65):
        t = mp.mpf(j / 64) if j in (0, 64) else (1 - mp.cos(mp.pi * j / 64)) / 2
        matrix, constraint, _, _ = point(t * end)
        if j % 8 == 0:
            print(f"VECTOR_REFERENCE_NODE {j}/64", flush=True)
        if abs(constraint[0, 4]) <= mp.mpf("1e-20") * max(1, mp.norm(constraint)):
            raise ValueError("Cannot eliminate the common shift")
        lift = mp.zeros(6, 5)
        for col, index in enumerate((0, 1, 2, 3, 5)):
            lift[index, col] = 1
            lift[4, col] = -constraint[0, index] / constraint[0, 4]
        reduced = matrix[:4, :] * lift * end
        block = np.array(reduced.tolist() + [list(lift[4, :])], dtype=float)
        samples.append(block * scales[:, None] / scales[None, :])
        nodes.append(float(t))
    samples = np.asarray(samples)
    nodes = np.asarray(nodes)

    def error(left, right):
        def norm(x):
            return np.linalg.norm(x, axis=1)

        return norm(left - right) / np.maximum(norm(left), norm(right))

    rows = []
    for degree in (16, 32, 64):
        stride = 64 // degree
        weights = (-1.0) ** np.arange(degree + 1)
        weights[[0, -1]] *= 0.5
        op = BarycentricInterpolator(nodes[::stride], samples[::stride], wi=weights)

        def integrate(tolerance):
            def rhs(t, y):
                return op(t)[:4] @ np.append(y, 1.0)

            solution = solve_ivp(rhs, (0, 1), y0, method="DOP853", t_eval=times, rtol=tolerance, atol=tolerance * 1e-8)
            if not solution.success or not np.isfinite(solution.y).all():
                raise ValueError(solution.message)
            shift = np.sum(op(times)[:, 4, :4] * solution.y.T, axis=1) + op(times)[:, 4, 4]
            return np.column_stack((solution.y.T, shift))

        loose, tight = integrate(1e-9), integrate(1e-12)
        row = dict(degree=degree, tolerance_change=error(loose, tight).tolist(), scaled_states=tight.tolist())
        if rows:
            row["degree_change"] = error(tight, np.asarray(rows[-1]["scaled_states"])).tolist()
        if stride > 1:
            held = slice(stride // 2, None, stride)
            actual = samples[held].reshape(degree, -1)
            row["held_out_matrix_change"] = error(actual, op(nodes[held]).reshape(degree, -1)).tolist()
        rows.append(row)
    comparisons = {}
    for history in prior["histories"]:
        n = history["steps"]
        if n not in (8, 16, 32):
            raise ValueError("Unexpected trajectory length")
        state = np.array(history["endpoint_states"], dtype=float)[:, :5] * scales
        comparisons[n] = error(state, tight[::32 // n]).tolist()
    report = dict(method="DOP853, algebraic shift, Chebyshev interpolation of shared operator",
                  scope="Short candidate-1 time integration check only. No transfer function or stability claim.",
                  normalized_times=times.tolist(), interpolation=rows, uniform_scaled_relative_errors=comparisons)
    Path("vector_reference.json").write_text(json.dumps(report, indent=2, allow_nan=False) + "\n")
