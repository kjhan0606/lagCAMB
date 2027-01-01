"""Reduce the relative tensor equation on a shared flat FLRW solution."""

import json
import sys
from pathlib import Path

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
from bimond_symbolic import quadratic_action


def equal(expression, expected, quantity):
    difference = sp.factor(expression - expected)
    if difference != 0:
        raise AssertionError(f"Unexpected {quantity}: {difference}")


def constraint():
    action = quadratic_action(
        "tensor",
        trace_interaction=True,
        sq_interaction=True,
        combined_argument=True,
        independent_curvatures=True,
    )
    sy = action.symbols
    a, expansion = sy["a"], sy["U"]
    expansion_dot = sp.Symbol("U_dot", real=True)
    common, common_dot, common_z = sp.symbols("h_common h_common_dot h_common_z", real=True)
    relative, relative_dot, relative_z = sp.symbols("h_relative h_relative_dot h_relative_z", real=True)
    shared = {sy["b"]: a, sy["X"]: 1, sy["V"]: expansion, sy["W"]: 0, sy["alpha"]: 1, sy["beta"]: 1}
    equal(action.Z0.subs(shared), 0, "background connection invariant")
    equal(action.Z1.subs(shared), 0, "first-order connection invariant")

    fields = {}
    for pair, mean, difference in zip(
        (action.fields, action.time_derivatives, action.spatial_derivatives),
        (common, common_dot, common_z),
        (relative, relative_dot, relative_z),
        strict=True,
    ):
        fields.update(zip(pair, (mean + difference / 2, mean - difference / 2), strict=True))

    original = action.lagrangian2.subs(shared).subs(fields, simultaneous=True)
    trace_centre, sq_centre = sy["trace_centre"], sy["sq_centre"]
    trace_curv, sq_curv, mixed_curv = (sy[name] for name in ("trace_curvature", "sq_curvature", "mixed_curvature"))
    constant = trace_curv * trace_centre**2 / 2 + sq_curv * sq_centre**2 / 2 + mixed_curv * trace_centre * sq_centre
    reference = original.subs(
        {
            sy["Mprime"]: 0,
            sy["Msecond"]: 0,
            trace_curv: 0,
            sq_curv: 0,
            mixed_curv: 0,
            sy["Mbar"]: sy["Mbar"] + constant,
        },
        simultaneous=True,
    )
    interaction = sp.expand((original.subs({sy["Mprime"]: sp.Rational(1, 2), sy["Msecond"]: 0}) - reference) / a**3)
    effective_sq_weight = sy["sq_weight"] / 2 - sq_curv * sq_centre - mixed_curv * trace_centre

    # The reference is two on-shell GR tensor actions with the same flat FLRW
    # metric, isotropic background stress and the constant vacuum energy.
    gr_relative = (relative_dot**2 - relative_z**2 / a**2) / 8
    combined = sp.expand(gr_relative + interaction)
    mixed = (2 * effective_sq_weight - sp.Rational(1, 2)) * expansion
    bare = -effective_sq_weight * expansion**2
    equal(combined, mixed * relative * relative_dot + bare * relative**2, "full relative tensor action")

    # Integrate a**3 * mixed * h_relative * h_relative_dot by parts in ordinary dust time.
    dot = sp.diff(mixed, expansion) * expansion_dot
    reduced = sp.factor(bare - (dot + 3 * expansion * mixed) / 2)
    weight = sp.Symbol("effective_sq_weight", real=True)
    expected = (sp.Rational(1, 4) - weight) * expansion_dot + (sp.Rational(3, 4) - 4 * weight) * expansion**2
    equal(reduced, expected.subs(weight, effective_sq_weight), "algebraic tensor coefficient")
    equal(reduced.subs({expansion: 0, expansion_dot: 0}), 0, "flat static tensor coefficient")
    singular_weights = {}
    for background, slope, target in (
        ("radiation", -2, sp.Rational(1, 8)),
        ("matter", -sp.Rational(3, 2), sp.Rational(3, 20)),
        ("de_sitter", 0, sp.Rational(3, 16)),
    ):
        coefficient = sp.factor(expected.subs(expansion_dot, slope * expansion**2) / expansion**2)
        if sp.solve(coefficient, weight) != [target]:
            raise AssertionError(f"Unexpected zero of the tensor coefficient during {background}")
        singular_weights[background] = str(target)

    return {
        "assumptions": "Coincident flat FLRW solutions, equal background stresses, positive Einstein-Hilbert terms",
        "effective_sq_weight": str(effective_sq_weight),
        "relative_action_over_a_cubed": str(combined),
        "algebraic_coefficient": str(expected),
        "effective_sq_weight_for_zero_coefficient": singular_weights,
    }


if __name__ == "__main__":
    print(json.dumps(constraint(), indent=2))
