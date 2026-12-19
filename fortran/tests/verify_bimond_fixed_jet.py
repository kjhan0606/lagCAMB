"""Local scalar feasibility at fixed rational jet and free supplementary 2x2 Hessian."""

import json
from pathlib import Path

import mpmath as mp
import sympy as sp
from bimond_scalar import ScalarReductionError
from verify_bimond_combined_argument import initial_values
from verify_bimond_curvature_nullspace import structural_derivatives
from verify_bimond_independent_curvatures import fixture_prepare, make_action, validate_corrections
from verify_bimond_scalar_history import serialized
from verify_bimond_sq_interaction import GEOMETRIES, operator_signs, reduction, tensor_matrices

NAMES = ("trace_curvature", "sq_curvature", "mixed_curvature")


def augmented(op):
    k, c, a = (op.blocks[key] for key in ("Kd", "C", "Ay"))
    assert a.rows == 1
    w = mp.zeros(k.rows + 1)
    w[: k.rows, : k.rows], w[: k.rows, k.rows :] = k, c
    w[k.rows :, : k.rows], w[k.rows :, k.rows :] = c.T, a
    return w


def complete(w, changes):
    # P spans the common kernel and Q the two adjustable directions.
    gram = sum((d.T * d / mp.norm(d) ** 2 for d in changes), mp.zeros(w.rows))
    eig, axes = mp.eigsy(gram)
    n = w.rows - 2
    if abs(eig[n]) < mp.mpf("1e-30") or max(abs(x) for x in eig[:n]) > mp.mpf("1e-45"):
        return dict(status="unresolved_rank")
    p, q = axes[:, :n], axes[:, n:]
    assert all(mp.norm(d * p) < mp.mpf("1e-35") * mp.norm(d) for d in changes)
    a, b, c = p.T * w * p, p.T * w * q, q.T * w * q
    eigen = list(mp.eigsy(a, eigvals_only=True))
    tol = max(1, mp.norm(w)) * mp.mpf("1e-25")
    report = dict(compressed_eigenvalues=eigen)
    if min(map(abs, eigen)) <= tol:
        return dict(report, status="unresolved_compression")
    negative = sum(x < 0 for x in eigen)
    if negative >= 2:
        return dict(report, status="multiple_negative")
    schur = c - b.T * (a**-1) * b
    shift = q.T[:, w.rows - 1 :]
    # With one negative in A, positivity after eliminating S requires
    # both a positive Schur complement and a negative auxiliary diagonal.
    floor = w[w.rows - 1, w.rows - 1] - (shift.T * schur * shift)[0]
    report["shift_floor"] = floor
    if negative and floor > tol:
        return dict(report, status="positive_shift_floor")
    if negative and abs(floor) <= tol:
        return dict(report, status="unresolved_floor")
    target = -floor / (2 * max(1, mp.norm(shift) ** 2)) if negative else max(1, mp.norm(w))

    def pack(m):
        return mp.matrix([m[0, 0], m[0, 1], m[1, 1]])

    columns = [pack(q.T * d * q) for d in changes]
    mapping = mp.matrix([[column[i] for column in columns] for i in range(3)])
    if mp.cond(mapping) > mp.mpf("1e25"):
        return dict(report, status="unresolved_mapping")
    weights = mp.lu_solve(mapping, pack(target * mp.eye(2) - schur))
    return dict(report, status="candidate", weights=list(weights))


def check_completion():
    # Two fixed coordinates, two adjustable coordinates including the shift.
    e = mp.eye(4)
    u, v = e[:, 2], e[:, 3]
    changes = [u * u.T, v * v.T, u * v.T + v * u.T]
    for first, second, expected in ((-1, -1, "multiple_negative"), (1, 1, "candidate"), (-1, 1, "candidate")):
        w = mp.diag([first, second, 1, 1])
        w[0, 3] = w[3, 0] = 2
        result = complete(w, changes)
        assert result["status"] == expected
        if expected == "candidate":
            for weight, change in zip(result["weights"], changes, strict=True):
                w += weight * change
            reduced = w[:3, :3] - w[:3, 3:] * w[3:, :3] / w[3, 3]
            assert min(mp.eigsy(reduced, eigvals_only=True)) > 0
    w = mp.diag([-1, 1, 1, 1])
    w[1, 3] = w[3, 1] = 2
    assert complete(w, changes)["status"] == "positive_shift_floor"


def main():
    check_completion()
    print("FIXED_JET_SYNTHETIC_CHECKED", flush=True)
    action = make_action("scalar", include_matter=True)
    validate_corrections(action)
    tensor = tensor_matrices(combined_argument=True)
    system, algebraic = reduction(action, trace=True)
    _, derivatives = structural_derivatives(system, action)
    assert algebraic and derivatives is not None
    print("FIXED_JET_STRUCTURE_CHECKED", flush=True)
    rows = []
    for index, geometry in enumerate(GEOMETRIES):
        for sign in (-1, 1):
            for trace in (sp.Rational(1, 10), sp.S.One):
                for sq in (sp.S.NegativeOne, sp.S.Zero, sp.S.One):
                    cases, _ = initial_values(
                        system, geometry, trace, sq, sign, prepare=fixture_prepare(action, (0, 0, 0))
                    )
                    for root, values, density in cases:
                        if density <= 0:
                            continue
                        key = dict(geometry=index, branch=sign, trace=str(trace), sq=str(sq), root=root)
                        values[system.symbols["k"]] = mp.mpf(10)
                        try:
                            op = system.evaluate(values, dps=70, max_condition="1e30")
                        except ScalarReductionError as exc:
                            rows.append(dict(key, status="baseline_rejected", reason=str(exc)))
                            continue
                        changes = [
                            system._evaluate("fixed_" + name, derivatives[name], op.background) for name in NAMES
                        ]
                        result = complete(augmented(op), changes)
                        rows.append(dict(key, **result))
                        if result["status"] != "candidate":
                            continue
                        trial = dict(values)
                        fixture_prepare(action, result["weights"])(system, trial)
                        tests = {}
                        rows[-1]["tests"] = tests
                        for k in (10, 100, 1000):
                            trial[system.symbols["k"]] = mp.mpf(k)
                            try:
                                updated = system.evaluate(trial, dps=70, max_condition="1e30")
                            except ScalarReductionError as exc:
                                tests[k] = dict(status="rejected", reason=str(exc))
                                continue
                            if k == 10:
                                predicted = augmented(op)
                                for coefficient, change in zip(result["weights"], changes, strict=True):
                                    predicted += coefficient * change
                                error = mp.norm(predicted - augmented(updated))
                                assert error < mp.mpf("1e-38") * max(1, mp.norm(predicted))
                            signs = operator_signs(updated, tensor)
                            del signs["_operator"]
                            tests[k] = signs
        print("FIXED_JET_GEOMETRY", index, len(rows), flush=True)
    if not rows:
        raise ValueError("No positive density cases")
    Path("fixed_jet.json").write_text(json.dumps(serialized(rows, 45), indent=2) + "\n")


if __name__ == "__main__":
    with mp.workdps(80):
        main()
