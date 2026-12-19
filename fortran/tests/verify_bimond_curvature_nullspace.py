"""Find kinetic directions unaffected by the tested BIMOND Hessian coefficients."""

import json
from pathlib import Path

import mpmath as mp
import sympy as sp
from bimond_scalar import ScalarReductionError
from verify_bimond_combined_argument import initial_values
from verify_bimond_independent_curvatures import anchor, fixture_prepare, make_action, validate_corrections
from verify_bimond_scalar_history import serialized
from verify_bimond_sq_interaction import GEOMETRIES, reduction

PARAMETERS = ("Msecond", "trace_curvature", "sq_curvature", "mixed_curvature")


def normalized_rows(matrix):
    rows = []
    for i in range(matrix.rows):
        v = mp.matrix([matrix[i, j] for j in range(matrix.cols)])
        norm = mp.norm(v)
        if norm > mp.mpf("1e-45"):
            rows.append(v / norm)
    return rows


def certificate(system, op, derivatives, augmented=False):
    Kd, C, Ay = (op.blocks[name] for name in ("Kd", "C", "Ay"))
    n = Kd.rows
    if augmented:
        # At the fixed background, this map solves the original common shift
        # constraint. Only used if the entire augmented block is proved
        # independent of background accelerations and higher derivatives.
        projection = mp.matrix(n + Ay.rows, n)
        for i in range(n):
            projection[i, i] = 1
        auxiliary = -op.auxiliary_inverse * C.T
        for i in range(Ay.rows):
            for j in range(n):
                projection[n + i, j] = auxiliary[i, j]
        kinetic = op.kinetic
        rows = []
        for key, matrix in derivatives.items():
            value = system._evaluate("certificate_aug_" + key, matrix, op.background)
            rows += normalized_rows(value * projection)
    else:
        # The y=0 direction remains a solution of the auxiliary equation if
        # C^T v is zero for every value of the Hessian coefficients, even when
        # the auxiliary coefficient Ay changes with background acceleration.
        rows = normalized_rows(C.T)
        for key, matrix in derivatives.items():
            value = system._evaluate("certificate_zero_" + key, matrix, op.background)
            rows += normalized_rows(value)
        kinetic = Kd
    gram = mp.zeros(n)
    for row in rows:
        gram += row * row.T
    spectrum, basis = mp.eigsy(gram)
    columns = [i for i, value in enumerate(spectrum) if abs(value) < mp.mpf("1e-38")]
    if not columns:
        return dict(dimension=0, negative=False, gram_eigenvalues=list(spectrum))
    null = mp.matrix([[basis[i, j] for j in columns] for i in range(n)])
    projected = null.T * kinetic * null
    eigenvectors = mp.eigsy(projected)
    eigenvalues, vectors = eigenvectors
    direction = null * vectors[:, 0]
    residual = max((abs((row.T * direction)[0]) for row in rows), default=mp.mpf(0))
    negative = eigenvalues[0] < -mp.mpf("1e-20") * max(1, mp.norm(kinetic)) and residual < mp.mpf("1e-28")
    return dict(
        dimension=len(columns),
        negative=bool(negative),
        gram_eigenvalues=list(spectrum),
        projected_eigenvalues=list(eigenvalues),
        direction=list(direction),
        constraint_residual=residual,
        relative_kinetic=(direction.T * kinetic * direction)[0] / max(1, mp.norm(kinetic)),
    )


def augment(K, C, A):
    return K.row_join(C).col_join(C.T.row_join(A))


def structural_derivatives(system, action):
    s = system.symbols
    centres = anchor(action)
    keys = [s[name] for name in PARAMETERS]
    K, C, A = (system.blocks[name].subs(centres, simultaneous=True).applyfunc(sp.expand) for name in ("Kd", "C", "Ay"))
    high = [s[name] for name in ("Mthird", "Mfourth", "U_acc", "V_acc", "W_acc", "U_jerk", "V_jerk", "W_jerk")]
    if any(item.has(*high) for item in list(K) + list(C)):
        raise AssertionError("Kinetic or velocity-shift block depends on higher background derivatives")
    # All Hessian coefficients are varied with fixed centre, rates and first
    # interaction derivatives. Substituting the centre does not differentiate it.
    for block in (K, C):
        for p in keys:
            for q in keys:
                if any(sp.diff(item, p, q) != 0 for item in block):
                    raise AssertionError("Non-affine kinetic or velocity-shift block")
    derivatives = {}
    for name, p in zip(PARAMETERS, keys, strict=True):
        derivatives[name + "_K"] = K.diff(p)
        derivatives[name + "_C"] = C.diff(p).T
    augmented = None
    if not any(item.has(*high) for item in A):
        W = augment(K, C, A)
        if all(sp.diff(item, p, q) == 0 for item in W for p in keys for q in keys):
            augmented = {name: W.diff(p) for name, p in zip(PARAMETERS, keys, strict=True)}
    return derivatives, augmented


def main():
    with mp.workdps(80):
        action = make_action("scalar", include_matter=True)
        validate_corrections(action)
        system, algebraic = reduction(action, trace=True)
        if not algebraic:
            raise AssertionError("The common shift must be algebraic")
        derivatives, augmented = structural_derivatives(system, action)
        print("CURVATURE_NULLSPACE_STRUCTURAL_CHECKED augmented=" + str(augmented is not None), flush=True)
        rows = []
        for index, geometry in enumerate(GEOMETRIES):
            for sign in (-1, 1):
                for trace in (sp.Rational(1, 10), sp.S.One):
                    for sq in (sp.S.NegativeOne, sp.S.Zero, sp.S.One):
                        cases, status = initial_values(
                            system, geometry, trace, sq, sign, prepare=fixture_prepare(action, (0, 0, 0))
                        )
                        for root, values, density in cases:
                            if density <= 0:
                                continue
                            for k in (10, 100, 1000):
                                values[system.symbols["k"]] = mp.mpf(k)
                                try:
                                    operator = system.evaluate(values, dps=70, max_condition="1e30")
                                except ScalarReductionError as error:
                                    rows.append(
                                        dict(
                                            geometry=index,
                                            branch=sign,
                                            trace=str(trace),
                                            sq=str(sq),
                                            root=root,
                                            k=k,
                                            status="rejected",
                                            reason=str(error),
                                        )
                                    )
                                    continue
                                zero = certificate(system, operator, derivatives)
                                full = (
                                    certificate(system, operator, augmented, augmented=True)
                                    if augmented is not None
                                    else None
                                )
                                rows.append(
                                    dict(
                                        geometry=index,
                                        branch=sign,
                                        trace=str(trace),
                                        sq=str(sq),
                                        root=root,
                                        k=k,
                                        status="regular",
                                        zero_shift=zero,
                                        augmented=full,
                                    )
                                )
            selected = [r for r in rows if r["geometry"] == index and r["status"] == "regular"]
            print(
                f"geometry={index} regular={len(selected)} zero_shift_negative={sum(r['zero_shift']['negative'] for r in selected)} "
                f"augmented_negative={sum(bool(r['augmented'] and r['augmented']['negative']) for r in selected)}",
                flush=True,
            )
        regular = [r for r in rows if r["status"] == "regular"]
        report = dict(
            regular=len(regular),
            zero_shift_negative=sum(r["zero_shift"]["negative"] for r in regular),
            augmented_negative=sum(bool(r["augmented"] and r["augmented"]["negative"]) for r in regular),
            augmented_available=augmented is not None,
            parameters=PARAMETERS,
            records=rows,
        )
        if not regular:
            raise AssertionError("No regular local operators")
        Path("curvature_nullspace.json").write_text(json.dumps(serialized(report, 45), indent=2) + "\n")
        print(
            "CURVATURE_NULLSPACE_REPORT",
            len(regular),
            report["zero_shift_negative"],
            report["augmented_negative"],
            flush=True,
        )


if __name__ == "__main__":
    main()
