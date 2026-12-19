"""Test two independent galactic-limit-preserving BIMOND interaction invariants."""

import argparse
import json
import sys
from dataclasses import replace
from pathlib import Path

import mpmath as mp
import sympy as sp
from verify_bimond_scalar_history import require, serialized
from verify_bimond_scalar_operator import derivative_check
from verify_bimond_trace_interaction import check_trace, equal_mass_fixture

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
from bimond_scalar import ScalarReductionError, constrained_scalar_system
from bimond_symbolic import principal_part, quadratic_action

GEOMETRIES = (
    (1 / sp.sqrt(2), sp.sqrt(2)),
    (sp.S.One, sp.Integer(2)),
    (sp.S.One, sp.sqrt(2)),
)


def check_sq(action):
    """Check the homogeneous S_q contraction and static potential variation independently."""
    sy = action.symbols
    weight = sy["sq_weight"]
    a, b, X, U, V, W = (sy[name] for name in ("a", "b", "X", "U", "V", "W"))
    A = U - b**2 * V / (a * X) ** 2
    B = U - V
    volume = sp.sqrt(X) * (a * b) ** sp.Rational(3, 2)
    expected = 3 * volume * (A - B) * (A + B + 2 * W)
    if sp.expand(sp.diff(action.lagrangian0, weight) - expected) != 0:
        raise AssertionError("S_q does not reproduce the independently contracted homogeneous invariant")
    # In the common-Minkowski weak-field limit S_q is a divergence for a
    # constant coefficient, not identically zero as a local quadratic density.
    # In particular its time-derivative momentum can be nonzero on a static
    # metric. Test the Euler--Lagrange variation including both derivatives.
    q, qt, qz = action.fields, action.time_derivatives, action.spatial_derivatives
    qtt = tuple(sp.Symbol(f"{field}_tt", real=True) for field in q)
    qtz = tuple(sp.Symbol(f"{field}_tz", real=True) for field in q)
    qzz = tuple(sp.Symbol(f"{field}_zz", real=True) for field in q)
    variables = q + qt + qz
    flat = {a: 1, b: 1, X: 1, U: 0, V: 0, W: 0}
    extra = sp.expand(sp.diff(action.lagrangian2, weight).subs(flat, simultaneous=True))
    for field, temporal, spatial in zip(q, qt, qz):
        p_t, p_z = sp.diff(extra, temporal), sp.diff(extra, spatial)
        dt = sum(sp.diff(p_t, variable) * rate for variable, rate in zip(variables, qt + qtt + qtz))
        dz = sum(sp.diff(p_z, variable) * rate for variable, rate in zip(variables, qz + qtz + qzz))
        if sp.expand(sp.diff(extra, field) - dt - dz) != 0:
            raise AssertionError("Constant S_q has a nonzero common-Minkowski Euler--Lagrange variation")
    # Also preserve the pointwise static single-potential value of S_q.
    dp, dh = sp.symbols("potential_gradient twin_potential_gradient", real=True)
    spatial = dict(zip(map(str, q), qz))
    static = dict.fromkeys(variables, 0)
    static.update(
        {
            spatial["phi"]: dp,
            spatial["zeta"]: -dp,
            spatial["ell"]: -dp,
            spatial["phihat"]: dh,
            spatial["zetahat"]: -dh,
            spatial["ellhat"]: -dh,
        }
    )
    if sp.expand(extra.subs(static, simultaneous=True)) != 0:
        raise AssertionError("The S_q invariant is nonzero in the leading static single-potential solution")


def tensor_matrices(*, combined_argument=False):
    """Principal kinetic and gradient matrices for the full two-invariant action."""
    action = quadratic_action(
        "tensor", trace_interaction=True, sq_interaction=True, combined_argument=combined_argument
    )
    sy = action.symbols
    a, b, X = (sy[name] for name in ("a", "b", "X"))
    principal = principal_part(action)
    time, space = action.time_derivatives, action.spatial_derivatives
    K = (sp.hessian(principal, time) * 2 / a**3).applyfunc(sp.expand)
    G = (-sp.hessian(principal, space) * 2 / a).applyfunc(sp.expand)
    mixed = sp.Matrix([[sp.diff(principal, t, z) for z in space] for t in time])
    if any(sp.expand(item) != 0 for item in mixed):
        raise AssertionError("Unexpected mixed time-space principal tensor term")
    s = (b / a / X) ** 2
    t = (b / a) ** 3 / X
    m = sp.sqrt(X) * (b / a) ** sp.Rational(3, 2) * sy["Mprime"]
    expected_K = sp.Matrix([[1 - m, m * s], [m * s, t + m * (1 - 2 * s)]])
    expected_G = sp.Matrix([[1 - m, m], [m, t / s - m]])
    baseline = {sy["alpha"]: 1, sy["beta"]: 1, sy["trace_weight"]: 0, sy["sq_weight"]: 0}
    for actual, expected in ((K, expected_K), (G, expected_G)):
        if any(sp.expand(item) != 0 for item in actual.subs(baseline) - expected):
            raise AssertionError("Tensor normalization does not reproduce the known rational-action principal matrix")
    if any(sp.diff(item, sy["trace_weight"]) != 0 for item in list(K) + list(G)):
        raise AssertionError("Trace invariant unexpectedly enters the principal tensor matrices")
    if any(sp.diff(item, sy["sq_weight"]) != 0 for item in G):
        raise AssertionError("S_q unexpectedly changes the tensor gradient matrix")
    volume = sp.sqrt(X) * (a * b) ** sp.Rational(3, 2)
    A = (time[0] - s * time[1]) / 2
    B = (time[0] - time[1]) / 2
    expected_sq = volume * (-5 * B**2 + 6 * A * B - A**2)
    if combined_argument:
        expected_sq *= sy["Mprime"]
    if sp.expand(sp.diff(principal, sy["sq_weight"]) - expected_sq) != 0:
        raise AssertionError("The tensor S_q term differs from its direct velocity contraction")
    symbols = tuple(sorted(K.free_symbols | G.free_symbols, key=str))
    return symbols, sp.lambdify(symbols, (K, G), modules="mpmath", cse=True)


def reduction(action, *, trace):
    if not trace:
        weight = action.symbols["trace_weight"]
        action = replace(
            action,
            symbols={k: v for k, v in action.symbols.items() if k != "trace_weight"},
            lagrangian0=action.lagrangian0.subs(weight, 0),
            lagrangian1=action.lagrangian1.subs(weight, 0),
            lagrangian2=action.lagrangian2.subs(weight, 0),
            Z0=action.Z0.subs(weight, 0),
            Z1=action.Z1.subs(weight, 0),
            Z2=action.Z2.subs(weight, 0),
        )
    system = constrained_scalar_system(action, twin_dust=True)
    q, dq = map(sp.Matrix, (system.fields, system.velocities))
    blocks = system.raw_blocks
    rebuilt = (dq.T * blocks["K"] * dq)[0] / 2 + (dq.T * blocks["B"] * q)[0] + (q.T * blocks["D"] * q)[0] / 2
    if sp.expand(rebuilt - system.lagrangian) != 0:
        raise AssertionError("Raw coefficients do not reproduce the extended action")
    return system, all(sp.expand(item) == 0 for item in system.auxiliary_gates)


def relative_shift_check(system, *, combined_argument=False):
    """Determine whether the relative shift is an exact isolated kinetic direction."""
    i = tuple(map(str, system.dynamic_fields)).index("R_shift")
    sy = system.symbols
    a, b, X = (sy[name] for name in ("a", "b", "X"))
    expected = sy["trace_weight"] * a**2 * sp.sqrt(X) * (a * b) ** sp.Rational(3, 2)
    if combined_argument:
        expected *= sy["Mprime"]
    K, C = (system.blocks[name] for name in ("Kd", "C"))
    return bool(
        sp.expand(K[i, i] - expected) == 0
        and all(K[i, j] == 0 for j in range(K.cols) if j != i)
        and all(C[i, j] == 0 for j in range(C.cols))
    )


def eigen_signs(matrix):
    eig = list(mp.eigsy(matrix, eigvals_only=True))
    threshold = max(abs(x) for x in eig) * mp.mpf("1e-35")
    return len([x for x in eig if x < -threshold]), len([x for x in eig if abs(x) <= threshold]), min(eig)


def sample(system, fixture, trace, sq, wave, tensor):
    sy = system.symbols
    weights = {sy["sq_weight"]: sq}
    if "trace_weight" in sy:
        weights[sy["trace_weight"]] = trace
    values = {symbol: sp.sympify(value).subs(weights) for symbol, value in fixture.items()}
    values.update(weights)
    values[sy["k"]] = wave
    if any(values[sy[name]].evalf(60) <= 0 for name in ("dust_density", "twin_mass")):
        return {"status": "nonpositive_matter"}
    try:
        op = system.evaluate(values, dps=65, max_condition="1e30")
    except ScalarReductionError as exc:
        return {"status": "rejected", "reason": str(exc)}
    return operator_signs(op, tensor)


def operator_signs(op, tensor):
    sy = op.system.symbols
    symbols, tensor_function = tensor
    background = {str(k): v for k, v in op.background.items()}
    background.setdefault("trace_weight", mp.mpf(0))
    K, G = tensor_function(*(background[str(symbol)] for symbol in symbols))
    return {
        "status": "regular",
        "scalar_kinetic": eigen_signs(op.kinetic),
        "tensor_kinetic": eigen_signs(K),
        "tensor_gradient": eigen_signs(G),
        "dust_density": op.background[sy["dust_density"]],
        "energy_residual": op.diagnostics["energy_residual"],
        "tadpole_residual": op.diagnostics["tadpole_residual"],
        "_operator": op,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--geometry", type=int, choices=range(len(GEOMETRIES)), required=True)
    args = parser.parse_args()
    geometry = dict(zip(("scale_ratio", "twin_lapse"), GEOMETRIES[args.geometry]))
    with mp.workdps(75):
        action = quadratic_action("scalar", include_matter=True, trace_interaction=True, sq_interaction=True)
        check_trace(action)
        check_sq(action)
        tensor = tensor_matrices()
        print("SQ_STATIC_BACKGROUND_TENSOR_CHECKED", flush=True)
        extended, extended_gate = reduction(action, trace=True)
        sq_only, sq_gate = reduction(action, trace=False)
        if not extended_gate:
            raise AssertionError("Common shift is not algebraic on the two-invariant branch")
        isolated = relative_shift_check(extended)
        print(f"SQ_SCALAR_REDUCTIONS_CHECKED isolated_relative_shift={isolated} sq_only_gate={sq_gate}", flush=True)
        records = []
        weights = [sp.Rational(x) for x in ("1/100", "1/10", "1/2", "1", "2", "10")]
        if not isolated:
            weights = [-x for x in weights] + weights
        sq_weights = [
            sp.Rational(x)
            for x in ("-10", "-2", "-1", "-1/2", "-1/10", "-1/100", "0", "1/100", "1/10", "1/2", "1", "2", "10")
        ]
        systems = [(extended, weights)]
        if sq_gate:
            systems.append((sq_only, [sp.S.Zero]))
        for system, traces in systems:
            for sign in (-1, 1):
                fixture = equal_mass_fixture(system, sign, **geometry)
                differentiated = False
                for trace in traces:
                    for sq in sq_weights:
                        # A zero trace coefficient uses the two-algebraic-shift system.
                        for wave in (10, 100, 1000):
                            entry = sample(system, fixture, trace, sq, wave, tensor)
                            op = entry.pop("_operator", None)
                            if op is not None and not differentiated:
                                residuals = derivative_check(system, op)
                                for value in residuals:
                                    require(value, "1e-24", "Sq model derivative check")
                                entry["on_shell_block_derivative_residuals"] = residuals
                                differentiated = True
                            records.append(dict(branch=sign, trace=str(trace), sq=str(sq), k=wave, **entry))
                    print(f"branch={sign:+d} trace={trace} samples={len(records)}", flush=True)
        regular = [r for r in records if r["status"] == "regular"]
        passing = [
            r
            for r in regular
            if all(r[name][:2] == (0, 0) for name in ("scalar_kinetic", "tensor_kinetic", "tensor_gradient"))
        ]
        if not regular:
            raise AssertionError("No regular physical fixtures")
        report = dict(
            geometry={k: str(v) for k, v in geometry.items()},
            isolated_relative_shift=isolated,
            sq_only_algebraic_gate=sq_gate,
            regular=len(regular),
            passing=len(passing),
            records=records,
        )
        with Path("sq_interaction.json").open("x") as output:
            json.dump(serialized(report, 40), output, indent=2)
            output.write("\n")
        print(f"SQ_INTERACTION_REPORT regular={len(regular)} passing={len(passing)}", flush=True)


if __name__ == "__main__":
    main()
