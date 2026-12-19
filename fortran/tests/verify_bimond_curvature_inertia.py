"""Hessian-independent inertia bounds for the constrained BIMOND kinetic form."""

import json
from pathlib import Path

import mpmath as mp
import sympy as sp
from bimond_scalar import ScalarReductionError
from verify_bimond_combined_argument import initial_values
from verify_bimond_curvature_nullspace import structural_derivatives
from verify_bimond_independent_curvatures import fixture_prepare, make_action, validate_corrections
from verify_bimond_scalar_history import serialized
from verify_bimond_sq_interaction import GEOMETRIES, reduction


def zero(expression):
    """Test a symbolic identity, never a finite coefficient tolerance."""
    expression = sp.expand(expression)
    return expression == 0 or sp.cancel(expression) == 0


def exact_common_basis(system, derivatives):
    """Verify a universal subspace and certify that it exhausts the generic kernel."""
    order = tuple(map(str, system.dynamic_fields + system.auxiliary_fields))
    if order != ("zeta", "phihat", "R_shift", "zetahat", "ellhat", "chi", "D_twin", "S"):
        raise AssertionError(f"Unexpected augmented scalar order {order}")
    # For h = 2*zetahat_dot + ellhat_dot and r = b**2/(a*X)**2, the
    # first-order invariant gradients involve only phihat_dot,
    # 3*zeta_dot - h, and 3*zeta_dot - r*h - (1-r)*k*S. Use their
    # common kernel as an ansatz, then test the actual reduced blocks.
    k = system.symbols["k"]
    e = sp.eye(8)
    basis = sp.Matrix.hstack(
        e[:, 2], e[:, 5], e[:, 6], e[:, 3] - 2 * e[:, 4], k * (e[:, 0] + e[:, 3] + e[:, 4]) + 3 * e[:, 7]
    )
    if basis.extract([2, 5, 6, 3, 7], range(5)).det() != 3:
        raise AssertionError("The polynomial basis must be independent for all backgrounds")
    for name, matrix in derivatives.items():
        if any(not zero(entry) for entry in matrix * basis):
            raise AssertionError(f"Nonzero symbolic kernel residual for {name}")
        print(f"BIMOND_INERTIA_KERNEL_CHECKED derivative={name}", flush=True)

    # Five independent columns bound the stacked rank above by three.
    # One nonzero exact minor proves the matching generic lower bound.
    # Exceptional backgrounds may have additional null directions.
    point = dict(a=1, b=1, X=4, a0bar=1, U=2, V=1, W=1, k=1, trace_weight=0, sq_weight=0)
    names = ("Msecond", "trace_curvature", "sq_curvature")
    columns = [0, 1, 7]
    minor = sp.Matrix.vstack(*(derivatives[name].extract([1], columns) for name in names))
    witness = minor.xreplace({system.symbols[name]: sp.Integer(value) for name, value in point.items()})
    determinant = witness.det()
    if not isinstance(determinant, sp.Rational) or determinant == 0:
        raise AssertionError(f"Missing exact nonzero rank witness {determinant}")
    certificate = dict(point=point, derivatives=names, row=1, columns=columns, determinant=str(determinant))
    return basis, minor.rows, certificate


def ortho_columns(matrix):
    """Orthonormalize a finite evaluated symbolic basis with a rank check."""
    columns = []
    for i in range(matrix.cols):
        vector = matrix[:, i]
        norm = mp.norm(vector)
        if not mp.isfinite(norm) or norm == 0:
            raise ValueError("Invalid evaluated symbolic basis")
        vector /= norm
        # Reorthogonalize because the physical variables have different scales.
        for _ in range(2):
            for axis in columns:
                vector -= axis * (axis.T * vector)[0]
        norm = mp.norm(vector)
        if norm < mp.mpf("1e-30"):
            raise ValueError("Symbolic basis lost numerical rank at this fixture")
        columns.append(vector / norm)
    return mp.matrix([[column[i] for column in columns] for i in range(matrix.rows)])


def inertia_bound(system, operator, basis, derivatives, fixed_auxiliary):
    Kd, C, Ay = (operator.blocks[name] for name in ("Kd", "C", "Ay"))
    W = mp.matrix(Kd.rows + Ay.rows)
    W[: Kd.rows, : Kd.rows] = Kd
    W[: Kd.rows, Kd.rows :] = C
    W[Kd.rows :, : Kd.rows] = C.T
    W[Kd.rows :, Kd.rows :] = Ay
    if Ay.rows != 1:
        raise AssertionError("The current inference is for one invertible auxiliary shift")
    evaluated = system._evaluate("inertia_exact_basis", basis, operator.background)
    P = ortho_columns(evaluated)
    max_residual = mp.mpf(0)
    for name, matrix in derivatives.items():
        D = system._evaluate("inertia_derivative_" + name, matrix, operator.background)
        max_residual = max(max_residual, mp.norm(D * P) / max(1, mp.norm(D)))
    if max_residual > mp.mpf("1e-38"):
        raise AssertionError("Evaluated symbolic kernel violates a derivative")
    A = P.T * W * P
    spectrum = list(mp.eigsy(A, eigvals_only=True))
    scale = max(1, mp.norm(W))
    # Strictly negative numerical directions are counted. Near-zero eigenvalues
    # are not certificates of exact singularity. The kernel identities above
    # are symbolic and do not depend on this sign threshold.
    definite = sum(value < -mp.mpf("1e-20") * scale for value in spectrum)
    stronger_sign = sum(value < -mp.mpf("1e-26") * scale for value in spectrum)
    if definite != stronger_sign:
        raise ValueError("Negative inertia unresolved across the two sign tolerances")
    auxiliary_can_remove = 0 if fixed_auxiliary and Ay[0, 0] > 0 else 1
    lower = max(0, definite - auxiliary_can_remove)
    actual = list(mp.eigsy(operator.kinetic, eigvals_only=True))
    actual_count = sum(value < 0 for value in actual)
    if lower > actual_count:
        raise AssertionError("Inertia lower bound exceeds the directly reduced negative index")
    return dict(
        exact_basis_dimension=P.cols,
        derivative_residual=max_residual,
        compression_eigenvalues=[value / scale for value in spectrum],
        compression_negative=definite,
        fixed_auxiliary_positive=bool(fixed_auxiliary and Ay[0, 0] > 0),
        auxiliary_value=Ay[0, 0],
        reduced_negative_lower_bound=lower,
        baseline_reduced_negative=actual_count,
    )


def main():
    with mp.workdps(80):
        print("BIMOND_INERTIA_ACTION_STARTED", flush=True)
        action = make_action("scalar", include_matter=True)
        validate_corrections(action)
        print("BIMOND_INERTIA_ACTION_CHECKED REDUCTION_STARTED", flush=True)
        system, algebraic = reduction(action, trace=True)
        if not algebraic:
            raise AssertionError("The common shift must be algebraic")
        print("BIMOND_INERTIA_REDUCTION_CHECKED STRUCTURAL_DERIVATIVES_STARTED", flush=True)
        _, derivatives = structural_derivatives(system, action)
        if derivatives is None:
            raise AssertionError("The augmented form must be affine and jet-independent")
        print("BIMOND_INERTIA_AFFINE_CHECKED KERNEL_STARTED", flush=True)
        basis, rank, witness = exact_common_basis(system, derivatives)
        fixed_auxiliary = all(zero(matrix[-1, -1]) for matrix in derivatives.values())
        symbolic = dict(
            structural_rank=rank,
            generic_rank_witness=witness,
            exact_basis_columns=basis.cols,
            fixed_auxiliary=fixed_auxiliary,
            symbolic_basis=[[str(basis[i, j]) for j in range(basis.cols)] for i in range(basis.rows)],
        )
        Path("curvature_inertia_symbolic.json").write_text(json.dumps(symbolic, indent=2) + "\n")
        print(f"BIMOND_INERTIA_SYMBOLIC_CHECKED rank={rank} basis={basis.cols}", flush=True)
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
                            for k in (10, 100, 1000):
                                values[system.symbols["k"]] = mp.mpf(k)
                                key = dict(geometry=index, branch=sign, trace=str(trace), sq=str(sq), root=root, k=k)
                                try:
                                    op = system.evaluate(values, dps=70, max_condition="1e30")
                                except ScalarReductionError as exc:
                                    rows.append(dict(key, status="rejected", reason=str(exc)))
                                    continue
                                try:
                                    bound = inertia_bound(system, op, basis, derivatives, fixed_auxiliary)
                                except (ValueError, ZeroDivisionError) as exc:
                                    rows.append(dict(key, status="unresolved_basis", reason=str(exc)))
                                else:
                                    rows.append(dict(key, status="regular", **bound))
            regular = [r for r in rows if r["geometry"] == index and r["status"] == "regular"]
            print(
                f"geometry={index} regular={len(regular)} forced_negative="
                f"{sum(r['reduced_negative_lower_bound'] > 0 for r in regular)}",
                flush=True,
            )
        regular = [r for r in rows if r["status"] == "regular"]
        report = dict(
            **symbolic,
            regular=len(regular),
            unresolved_basis=sum(r["status"] == "unresolved_basis" for r in rows),
            forced_negative=sum(r["reduced_negative_lower_bound"] > 0 for r in regular),
            records=rows,
        )
        if not regular:
            raise AssertionError("No evaluated regular common-kernel fixture")
        Path("curvature_inertia.json").write_text(json.dumps(serialized(report, 45), indent=2) + "\n")
        print("BIMOND_INERTIA_REPORT", report["regular"], report["forced_negative"], flush=True)


if __name__ == "__main__":
    main()
