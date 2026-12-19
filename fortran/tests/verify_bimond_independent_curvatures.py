"""Test supplementary BIMOND Hessian directions absent from a single combined argument."""

import argparse
import json
from pathlib import Path

import mpmath as mp
import sympy as sp
from bimond_scalar import ScalarReductionError
from bimond_symbolic import principal_part, quadratic_action
from verify_bimond_combined_argument import check_argument, initial_values
from verify_bimond_scalar_history import require, serialized
from verify_bimond_scalar_operator import derivative_check
from verify_bimond_sq_interaction import GEOMETRIES, operator_signs, reduction, tensor_matrices

CURVATURES = [
    (0, 0, 0),
    (1, 0, 0),
    (10, 0, 0),
    (-1, 0, 0),
    (-10, 0, 0),
    (0, 1, 0),
    (0, 10, 0),
    (0, -1, 0),
    (0, -10, 0),
    (1, 1, 0),
    (10, 10, 0),
    (-1, -1, 0),
    (-10, -10, 0),
    (1, 1, 1),
    (1, 1, -1),
    (10, 10, 10),
    (10, 10, -10),
    (1, -1, 0),
    (-1, 1, 0),
    (0, 0, 1),
    (0, 0, -1),
]


def make_action(sector, **kwargs):
    return quadratic_action(
        sector,
        trace_interaction=True,
        sq_interaction=True,
        combined_argument=True,
        independent_curvatures=True,
        **kwargs,
    )


def anchor(action):
    sy = action.symbols
    return {
        sy["trace_centre"]: sp.diff(action.Z0, sy["trace_weight"]),
        sy["sq_centre"]: sp.diff(action.Z0, sy["sq_weight"]),
    }


def validate_corrections(action):
    # At the anchor, the added action is exactly a Hessian of the two
    # first-order invariant perturbations. Its zeroth and first orders vanish.
    sy = action.symbols
    centres = anchor(action)
    curvature_names = ("trace_curvature", "sq_curvature", "mixed_curvature")
    zero = {sy[name]: 0 for name in curvature_names}
    for order in (action.lagrangian0, action.lagrangian1):
        if sp.expand((order - order.subs(zero)).subs(centres, simultaneous=True)) != 0:
            raise AssertionError("Curvature correction changed anchored background or tadpole")
    volume = sp.sqrt(sy["X"]) * (sy["a"] * sy["b"]) ** sp.Rational(3, 2)
    a0 = sy["a0bar"]
    trace1 = sp.diff(action.Z1, sy["trace_weight"])
    sq1 = sp.diff(action.Z1, sy["sq_weight"])
    expected = (
        a0**2
        * volume
        * (
            sy["trace_curvature"] * trace1**2 / 2
            + sy["sq_curvature"] * sq1**2 / 2
            + sy["mixed_curvature"] * trace1 * sq1
        )
    )
    correction = action.lagrangian2 - action.lagrangian2.subs(zero)
    if sp.expand(correction.subs(centres, simultaneous=True) - expected) != 0:
        raise AssertionError("Anchored action does not reproduce independent invariant Hessians")
    # The added term carries no tensor perturbation at first order about FLRW.
    tensor = make_action("tensor")
    tzero = {tensor.symbols[name]: 0 for name in curvature_names}
    delta = principal_part(tensor) - principal_part(tensor).subs(tzero)
    if sp.expand(delta.subs(anchor(tensor), simultaneous=True)) != 0:
        raise AssertionError("Anchored independent curvatures changed the tensor principal action")


def fixture_prepare(action, curvature):
    def prepare(system, values):
        for symbol, expression in anchor(action).items():
            values[symbol] = system._evaluate("anchor_" + str(symbol), expression, values)
        for name, value in zip(("trace_curvature", "sq_curvature", "mixed_curvature"), curvature, strict=True):
            values[system.symbols[name]] = mp.mpf(value)

    return prepare


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--geometry", type=int, choices=range(len(GEOMETRIES)), required=True)
    args = parser.parse_args()
    geometry = GEOMETRIES[args.geometry]
    with mp.workdps(80):
        action = make_action("scalar", include_matter=True)
        check_argument(action)
        validate_corrections(action)
        tensor = tensor_matrices(combined_argument=True)
        print("INDEPENDENT_CURVATURE_BACKGROUND_AND_TENSOR_CHECKED", flush=True)
        system, algebraic = reduction(action, trace=True)
        if not algebraic:
            raise AssertionError("The common shift lost its algebraic constraint")
        print("INDEPENDENT_CURVATURE_CONSTRAINTS_CHECKED", flush=True)
        # These weights cover low and order-unity trace couplings and both
        # signs of the second invariant on the regular combined-action scan.
        rows = []
        differentiated = False
        for sign in (-1, 1):
            for trace in (sp.Rational(1, 10), sp.S.One):
                for sq in (sp.S.NegativeOne, sp.S.Zero, sp.S.One):
                    for curvature in CURVATURES:
                        cases, status = initial_values(
                            system, geometry, trace, sq, sign, prepare=fixture_prepare(action, curvature)
                        )
                        for index, values, density in cases:
                            case = dict(
                                branch=sign,
                                trace=str(trace),
                                sq=str(sq),
                                curvature=curvature,
                                root=index,
                                W=values[system.symbols["W"]],
                                dust_density=density,
                                status=status,
                            )
                            if density <= 0:
                                rows.append(dict(case, status="nonpositive_matter"))
                                continue
                            for wave in (100, 1000):
                                values[system.symbols["k"]] = mp.mpf(wave)
                                try:
                                    op = system.evaluate(values, dps=70, max_condition="1e30")
                                except ScalarReductionError as exc:
                                    rows.append(dict(case, k=wave, status="rejected", reason=str(exc)))
                                    continue
                                entry = operator_signs(op, tensor)
                                entry.pop("_operator")
                                if curvature != (0, 0, 0) and not differentiated:
                                    residuals = derivative_check(system, op)
                                    for error in residuals:
                                        require(error, "1e-24", "Independent-curvature background derivative check")
                                    entry["on_shell_block_derivative_residuals"] = residuals
                                    differentiated = True
                                rows.append(dict(case, k=wave, **entry))
                print(f"branch={sign:+d} trace={trace} records={len(rows)}", flush=True)
        regular = [r for r in rows if r["status"] == "regular"]
        passing = [
            r
            for r in regular
            if all(r[name][:2] == (0, 0) for name in ("scalar_kinetic", "tensor_kinetic", "tensor_gradient"))
        ]
        if not regular or not differentiated:
            raise AssertionError("No validated independent-curvature local fixtures")
        report = dict(geometry=list(map(str, geometry)), regular=len(regular), passing=len(passing), records=rows)
        Path("independent_curvatures.json").write_text(json.dumps(serialized(report, 40), indent=2) + "\n")
        print(f"INDEPENDENT_CURVATURE_REPORT regular={len(regular)} passing={len(passing)}", flush=True)


if __name__ == "__main__":
    main()
