"""Assess a nonlinear BIMOND interaction with two extra scalars inside M."""

import argparse
import json
from dataclasses import replace
from pathlib import Path

import mpmath as mp
import sympy as sp
from bimond_history import SignedRationalInteraction
from bimond_scalar import ScalarReductionError
from bimond_symbolic import quadratic_action
from verify_bimond_scalar_history import require, serialized
from verify_bimond_scalar_operator import derivative_check
from verify_bimond_sq_interaction import (
    GEOMETRIES,
    check_sq,
    check_trace,
    operator_signs,
    reduction,
    relative_shift_check,
    tensor_matrices,
)


def check_argument(action):
    """Check both extra contractions and the nonlinear quadratic Taylor expansion."""
    sy = action.symbols
    a, b, X, a0 = (sy[name] for name in ("a", "b", "X", "a0bar"))
    volume = sp.sqrt(X) * (a * b) ** sp.Rational(3, 2)
    contracted = replace(action, lagrangian0=a0**2 * volume * action.Z0, lagrangian2=a0**2 * volume * action.Z2)
    check_trace(contracted)
    check_sq(contracted)
    flat = {a: 1, b: 1, X: 1, sy["U"]: 0, sy["V"]: 0, sy["W"]: 0}
    for name in ("trace_weight", "sq_weight"):
        lhs = sp.diff(action.lagrangian2, sy[name]).subs(flat, simultaneous=True)
        rhs = sy["Mprime"] * sp.diff(contracted.lagrangian2, sy[name]).subs(flat, simultaneous=True)
        if sp.expand(lhs - rhs) != 0:
            raise AssertionError("The combined interaction does not reproduce the static weak-field variation")


def number(value):
    return mp.mpf(str(sp.sympify(value).evalf(mp.mp.dps + 5)))


def w_roots(coefficients, target):
    """Both real branches of the background interaction-argument equation."""
    a, b, c = coefficients
    c -= target
    tolerance = mp.mpf("1e-50") * max(1, abs(a), abs(b), abs(c))
    if abs(a) <= tolerance:
        return ([] if abs(b) <= tolerance else [-c / b]), "linear"
    discriminant = b * b - 4 * a * c
    if discriminant <= tolerance:
        return [], "no_regular_real_root"
    root = mp.sqrt(discriminant)
    return [(-b - root) / (2 * a), (-b + root) / (2 * a)], "quadratic"


def initial_values(system, geometry, trace, sq, sign, *, prepare=None):
    """Resolve all real relative-lapse-rate roots and the equal-mass constraint."""
    sy = system.symbols
    r, X = map(number, geometry)
    target = sign * (4 * (mp.sqrt(2) - 1)) ** 2
    inputs = {
        sy[key]: mp.mpf(value)
        for key, value in (
            ("a", 1),
            ("a0bar", 1),
            ("U", 1),
            ("V", "0.5"),
            ("alpha", 1),
            ("beta", 1),
            ("radiation_rate", 1),
            ("radiation_kappa", mp.mpf(2) / 75),
            ("dust_density", 0),
            ("twin_mass", 0),
        )
    }
    inputs.update({sy["b"]: r, sy["X"]: X, sy["sq_weight"]: number(sq)})
    if "trace_weight" in sy:
        inputs[sy["trace_weight"]] = number(trace)
    inputs.update(
        zip(
            (sy[name] for name in ("Mbar", "Mprime", "Msecond", "Mthird", "Mfourth")),
            SignedRationalInteraction().jet(target),
        )
    )
    W = sy["W"]
    poly = sp.Poly(system.z, W)
    if poly.degree() > 2:
        raise ValueError("Expected a quadratic homogeneous interaction argument")
    coefficients = system._evaluate("combined_W_polynomial", sp.Matrix([poly.nth(i) for i in (2, 1, 0)]), inputs)
    roots, status = w_roots(coefficients, target)
    cases = []
    for index, root in enumerate(roots):
        values = dict(inputs)
        values[W] = root
        z = system._evaluate("combined_Z", system.z, values)
        require(abs(z - target) / max(1, abs(target)), "1e-55", "Background argument root")
        if prepare is not None:
            prepare(system, values)
        rho, mass = sy["dust_density"], sy["twin_mass"]
        E0 = system._evaluate("combined_energy", system.energy, values)
        values.update({rho: mp.mpf(1), mass: mp.mpf(1)})
        E1 = system._evaluate("combined_energy", system.energy, values)
        if E1 == E0:
            raise ValueError("Unresolved matter constraint coefficient")
        density = -E0 / (E1 - E0)
        values.update({rho: density, mass: density})
        cases.append((index, values, density))
    return cases, status


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--geometry", type=int, choices=range(len(GEOMETRIES)), required=True)
    args = parser.parse_args()
    geometry = GEOMETRIES[args.geometry]
    with mp.workdps(80):
        action = quadratic_action(
            "scalar", include_matter=True, trace_interaction=True, sq_interaction=True, combined_argument=True
        )
        check_argument(action)
        tensor = tensor_matrices(combined_argument=True)
        print("COMBINED_ARGUMENT_BACKGROUND_STATIC_TENSOR_CHECKED", flush=True)
        extended, extended_gate = reduction(action, trace=True)
        sq_only, sq_gate = reduction(action, trace=False)
        if not extended_gate:
            raise AssertionError("Common shift is not algebraic for the combined argument")
        isolated = relative_shift_check(extended, combined_argument=True)
        print(
            f"COMBINED_ARGUMENT_CONSTRAINTS_CHECKED isolated_relative_shift={isolated} sq_only_gate={sq_gate}",
            flush=True,
        )
        weights = [sp.Rational(x) for x in ("1/100", "1/10", "1/2", "1", "2", "10")]
        if not isolated:
            weights = [-x for x in weights] + weights
        sq_weights = [sp.Rational(x) for x in ("-2", "-1/2", "-1/10", "-1/100", "0", "1/100", "1/10", "1/2", "2")]
        systems = [(extended, weights)] + ([(sq_only, [sp.S.Zero])] if sq_gate else [])
        records = []
        for system, traces in systems:
            differentiated = False
            for sign in (-1, 1):
                for trace in traces:
                    for sq in sq_weights:
                        cases, status = initial_values(system, geometry, trace, sq, sign)
                        base = dict(branch=sign, trace=str(trace), sq=str(sq), equation=status)
                        if not cases:
                            records.append(dict(base, status="no_regular_real_root"))
                        for index, values, density in cases:
                            case = dict(base, root=index, W=values[system.symbols["W"]], dust_density=density)
                            if density <= 0:
                                records.append(dict(case, status="nonpositive_matter"))
                                continue
                            for wave in (10, 100, 1000):
                                values[system.symbols["k"]] = mp.mpf(wave)
                                try:
                                    op = system.evaluate(values, dps=70, max_condition="1e30")
                                except ScalarReductionError as exc:
                                    records.append(dict(case, k=wave, status="rejected", reason=str(exc)))
                                    continue
                                entry = operator_signs(op, tensor)
                                entry.pop("_operator")
                                if not differentiated:
                                    residuals = derivative_check(system, op)
                                    for error in residuals:
                                        require(error, "1e-24", "Combined argument derivative check")
                                    entry["on_shell_block_derivative_residuals"] = residuals
                                    differentiated = True
                                records.append(dict(case, k=wave, **entry))
                    print(f"branch={sign:+d} trace={trace} records={len(records)}", flush=True)
        regular = [r for r in records if r["status"] == "regular"]
        if not regular:
            raise AssertionError("No regular physical local fixtures")
        passing = [
            r
            for r in regular
            if all(r[name][:2] == (0, 0) for name in ("scalar_kinetic", "tensor_kinetic", "tensor_gradient"))
        ]
        report = dict(
            geometry=list(map(str, geometry)),
            isolated_relative_shift=isolated,
            sq_only_algebraic_gate=sq_gate,
            regular=len(regular),
            passing=len(passing),
            records=records,
        )
        with Path("combined_argument.json").open("x") as output:
            json.dump(serialized(report, 40), output, indent=2)
            output.write("\n")
        print(f"COMBINED_ARGUMENT_REPORT regular={len(regular)} passing={len(passing)}", flush=True)


if __name__ == "__main__":
    main()
