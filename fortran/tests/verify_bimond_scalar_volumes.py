"""Locate negative kinetic directions by restricting rates after both shift constraints."""
import faulthandler
import json
from pathlib import Path

import sympy as sp
from verify_bimond_scalar_band import audit, exact_coefficients, negative_count, physical_blocks, sign
from verify_bimond_scalar_operator import load_module


def inertia_at_anchor(matrix, k):
    # Count inertia also when a restricted subspace contains null directions.
    signs = [sign(x) for x in exact_coefficients(matrix.subs(k, 10))]
    zeros = next(i for i, value in enumerate(reversed(signs)) if value)
    nonzero = [value for value in signs if value]
    negative = sum(a != b for a, b in zip(nonzero, nonzero[1:]))
    return [matrix.rows - negative - zeros, negative, zeros]


def probe(system, branch):
    k = system.symbols["k"]
    print("REDUCTION_READY", branch, flush=True)
    kd, coupling, shifts = physical_blocks(system, branch)
    print("BLOCKS_READY", branch, flush=True)
    faulthandler.dump_traceback_later(30, repeat=True)
    if list(map(str, system.dynamic_fields)) != ["zeta", "phihat", "zetahat", "ellhat", "chi"]:
        raise ValueError("Unexpected rate basis")
    if kd.has(k):
        raise ValueError("The bare velocity Hessian depends on k")
    basis = sp.eye(5)
    ordinary, lapse, transverse, longitudinal, radiation = basis.columnspace()
    twin = transverse + longitudinal
    shear = transverse - 2 * longitudinal
    volume = sp.Matrix.hstack(ordinary, twin, lapse)
    # Homogeneous rates are (U,V,W). Spatial averaging supplies the factor of 1/2.
    diff = 2 * volume.T * system.blocks["Kd"] * volume - system.background_hessian
    if any(sp.expand(x) != 0 and sp.simplify(x) != 0 for x in diff):
        raise ValueError("Isotropic rate block disagrees with the background Hessian")
    if radiation.T * coupling != sp.zeros(1, 2) or kd[:4, 4] != sp.zeros(4, 1) or sign(kd[4, 4]) != 1:
        raise ValueError("Radiation is not an isolated positive kinetic direction")
    if volume.T * kd * shear != sp.zeros(3, 1) and any(sp.simplify(x) != 0 for x in volume.T * kd * shear):
        raise ValueError("Trace and trace-free rates mix before shift elimination")
    # A restriction is a quadratic-form test. It need not define a closed dynamical subsystem.
    subspaces = {
        "ordinary": [ordinary],
        "twin": [twin],
        "equal_expansion": [ordinary + twin],
        "opposite_expansion": [ordinary - twin],
        "both_expansions": [ordinary, twin],
        "expansions_and_lapse": [ordinary, twin, lapse],
        "shear": [shear],
        "spatial": [ordinary, twin, shear],
        "metric": [ordinary, twin, shear, lapse],
        "all": list(basis.columnspace()),
    }
    print("ISOTROPIC_IDENTITY", branch, flush=True)
    shift_n = negative_count(shifts.subs(k, 10))
    print("SHIFT_NEGATIVES", branch, shift_n, flush=True)
    rows = {}
    for name, columns in subspaces.items():
        P = sp.Matrix.hstack(*columns)
        A, B = P.T * kd * P, P.T * coupling
        bordered = A.row_join(B).col_join(B.T.row_join(shifts))
        before = inertia_at_anchor(A, k)
        pos, neg, zero = inertia_at_anchor(bordered, k)
        after = [pos - (shifts.rows - shift_n), neg - shift_n, zero]
        if min(after) < 0 or sum(after) != len(columns):
            raise ValueError("Invalid inertia subtraction")
        entry = dict(bare=before, reduced_at_10=after)
        if zero == 0:
            result = audit(A, B, shifts, k)
            if result["negatives_at_k10"] != after[1]:
                raise ValueError("Characteristic-polynomial counts disagree")
            entry["interval"] = result["certified_interval"]
            entry["bordered"] = result["bordered"]
            if name == "all":
                entry["shifts"] = result["shifts"]
        rows[name] = entry
        print(branch, name, before, after, entry.get("interval"), flush=True)
    if rows["all"]["reduced_at_10"] != [3, 2, 0]:
        raise ValueError("Original kinetic signature not reproduced")
    faulthandler.cancel_dump_traceback_later()
    return dict(branch=branch, shift_negatives_at_10=shift_n, restrictions=rows)


if __name__ == "__main__":
    root = Path(__file__).resolve().parents[2]
    generator = load_module("volume_generator", root / "camb/bimond_symbolic.py")
    implementation = load_module("volume_scalar", root / "camb/bimond_scalar.py")
    system = implementation.constrained_scalar_system(generator.quadratic_action("scalar", include_matter=True))
    report = dict(order=["positive", "negative", "zero"], isotropic_hessian_identity=True,
                  branches=[probe(system, branch) for branch in (1, -1)],
                  scope="Two original local backgrounds, no twin dust or supplementary invariants.")
    Path("scalar_volumes.json").write_text(json.dumps(report, indent=2) + "\n")
