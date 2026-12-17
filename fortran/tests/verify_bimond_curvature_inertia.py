"""Hessian-independent inertia bounds for the constrained BIMOND kinetic form."""

import json
from pathlib import Path

import mpmath as mp
import sympy as sp

from verify_bimond_combined_argument import initial_values
from verify_bimond_curvature_nullspace import structural_derivatives
from verify_bimond_independent_curvatures import fixture_prepare, make_action, validate_corrections
from verify_bimond_scalar_history import serialized
from verify_bimond_sq_interaction import GEOMETRIES, reduction
from bimond_scalar import ScalarReductionError


def zero(expression):
    """Test a symbolic identity, never a finite coefficient tolerance."""
    expression = sp.expand(expression)
    return expression == 0 or sp.cancel(expression) == 0


def exact_common_basis(derivatives):
    """Construct a symbolic subspace on which every Hessian derivative vanishes."""
    size = next(iter(derivatives.values())).rows
    basis = sp.eye(size)
    independent = []
    for name, matrix in derivatives.items():
        for index in range(size):
            row = matrix[index, :]
            if all(zero(entry) for entry in row * basis):
                continue
            independent.append(row.applyfunc(sp.factor_terms))
            # Only the selected independent rows enter the small symbolic
            # nullspace problem. Check every remaining row by exact algebra.
            null = sp.Matrix.vstack(*independent).nullspace(simplify=True)
            if not null:
                raise ValueError("No symbolic common Hessian kernel")
            basis = sp.Matrix.hstack(*null).applyfunc(sp.factor_terms)
        print(f"Exact kernel after {name}: dimension {basis.cols}", flush=True)
    for matrix in derivatives.values():
        if any(not zero(entry) for entry in matrix * basis):
            raise AssertionError("The symbolic subspace is not Hessian-independent")
    return basis, len(independent)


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
    W[:Kd.rows, :Kd.rows] = Kd
    W[:Kd.rows, Kd.rows:] = C
    W[Kd.rows:, :Kd.rows] = C.T
    W[Kd.rows:, Kd.rows:] = Ay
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
        action = make_action("scalar", include_matter=True)
        validate_corrections(action)
        system, algebraic = reduction(action, trace=True)
        if not algebraic:
            raise AssertionError("The common shift must be algebraic")
        _, derivatives = structural_derivatives(system, action)
        if derivatives is None:
            raise AssertionError("The augmented form must be affine and jet-independent")
        basis, rank = exact_common_basis(derivatives)
        fixed_auxiliary = all(zero(matrix[-1, -1]) for matrix in derivatives.values())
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
            print(f"geometry={index} regular={len(regular)} forced_negative="
                  f"{sum(r['reduced_negative_lower_bound'] > 0 for r in regular)}", flush=True)
        regular = [r for r in rows if r["status"] == "regular"]
        report = dict(
            structural_rank=rank,
            exact_basis_columns=basis.cols,
            fixed_auxiliary=fixed_auxiliary,
            symbolic_basis=[[str(basis[i, j]) for j in range(basis.cols)] for i in range(basis.rows)],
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
