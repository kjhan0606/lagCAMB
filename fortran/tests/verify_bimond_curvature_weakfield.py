"""Audit centred curvature terms in a restricted static weak-field limit.

This computes only the contribution of the added independent-curvature
polynomial to the leading quadratic derivative action about common Minkowski.
It does not establish an on-shell background or the full nonlinear MOND law.
"""

from dataclasses import replace
import json
from pathlib import Path
import sys

import mpmath as mp
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
from bimond_symbolic import principal_part, quadratic_action


def evaluate(expr, supplied):
    symbols = sorted(expr.free_symbols, key=str)
    missing = [str(s) for s in symbols if str(s) not in supplied]
    if missing:
        raise ValueError(f"Missing curvature inputs: {missing}")
    return sp.lambdify(symbols, expr, modules="mpmath", cse=True)(*(supplied[str(s)] for s in symbols))


with mp.workdps(80):
    action = quadratic_action("scalar", trace_interaction=True, sq_interaction=True,
                              combined_argument=True, independent_curvatures=True)
    sy = action.symbols
    curvature = ("trace_curvature", "sq_curvature", "mixed_curvature")
    zero = {sy[name]: 0 for name in curvature}
    flat = {sy[name]: value for name, value in (("a", 1), ("b", 1), ("X", 1),
                                                 ("U", 0), ("V", 0), ("W", 0))}
    delta0 = sp.expand((action.lagrangian0 - action.lagrangian0.subs(zero)).subs(flat, simultaneous=True))
    delta2 = sp.expand((action.lagrangian2 - action.lagrangian2.subs(zero)).subs(flat, simultaneous=True))
    derivative_action = principal_part(replace(action, lagrangian2=delta2))
    q, qt, qz = action.fields, action.time_derivatives, action.spatial_derivatives
    qtt = tuple(sp.Symbol(f"{field}_tt", real=True) for field in q)
    qtz = tuple(sp.Symbol(f"{field}_tz", real=True) for field in q)
    qzz = tuple(sp.Symbol(f"{field}_zz", real=True) for field in q)
    variables = q + qt + qz
    gradients = dict(zip(map(str, q), qz))
    second = dict(zip(map(str, q), qzz))
    gp, gt, hp, ht = sp.symbols("ordinary_gradient twin_gradient ordinary_curvature twin_curvature", real=True)
    static = dict.fromkeys(variables + qtt + qtz + qzz, 0)
    for name, sign in (("phi", 1), ("zeta", -1), ("ell", -1)):
        static[gradients[name]], static[second[name]] = sign * gp, sign * hp
    for name, sign in (("phihat", 1), ("zetahat", -1), ("ellhat", -1)):
        static[gradients[name]], static[second[name]] = sign * gt, sign * ht
    residuals = {}
    for field, temporal, spatial in zip(q, qt, qz, strict=True):
        pt, pz = sp.diff(derivative_action, temporal), sp.diff(derivative_action, spatial)
        dt = sum(sp.diff(pt, v) * rate for v, rate in zip(variables, qt + qtt + qtz, strict=True))
        dz = sum(sp.diff(pz, v) * rate for v, rate in zip(variables, qz + qtz + qzz, strict=True))
        equation = sp.expand((sp.diff(derivative_action, field) - dt - dz).subs(static, simultaneous=True))
        if equation != 0:
            residuals[str(field)] = equation
    cases = []
    for candidate in (0, 1):
        params = json.loads(Path(f"case_{candidate:02d}.json").read_text())["parameters"]
        values = {key: mp.mpf(value) for key, value in params.items()}
        s, t = values["trace_centre"], values["sq_centre"]
        ks, kt, kst = (values[name] for name in ("trace_curvature", "sq_curvature", "mixed_curvature"))
        offset = (ks * s**2 + kt * t**2 + 2 * kst * s * t) / 2
        grad_s, grad_t = -ks * s - kst * t, -kt * t - kst * s
        actual = evaluate(delta0, values)
        expected = values["a0bar"]**2 * offset
        independent_gradients = [evaluate(-sp.diff(delta0, sy[name]) / sy["a0bar"]**2, values)
                                 for name in ("trace_centre", "sq_centre")]
        if any(abs(actual_gradient - expected_gradient) > mp.mpf("1e-65") * max(1, abs(expected_gradient))
               for actual_gradient, expected_gradient in zip(independent_gradients, (grad_s, grad_t), strict=True)):
            raise ValueError("Curvature invariant gradient disagrees with background variation")
        if abs(actual - expected) > mp.mpf("1e-65") * max(1, abs(actual), abs(expected)):
            raise ValueError("Minkowski background correction disagrees with its curvature polynomial")
        field_coefficients = {}
        for field, expression in residuals.items():
            ordinary = expression.subs({gp: 0, gt: 0, hp: 1, ht: 0}, simultaneous=True)
            twin = expression.subs({gp: 0, gt: 0, hp: 0, ht: 1}, simultaneous=True)
            field_coefficients[field] = [mp.nstr(evaluate(ordinary, values), 45),
                                         mp.nstr(evaluate(twin, values), 45)]
        cases.append(dict(candidate=candidate, minkowski_background_correction=mp.nstr(actual, 45),
                          invariant_gradient_trace=mp.nstr(grad_s, 45), invariant_gradient_sq=mp.nstr(grad_t, 45),
                          derivative_equation_coefficients=field_coefficients))
    report = dict(nonzero_derivative_equations={key: sp.sstr(expr) for key, expr in residuals.items()},
                  restricted_derivative_correction_zero=not residuals, cases=cases,
                  scope="Common Minkowski, static single-potential ansatz, quadratic derivative contribution "
                        "of the centred independent-curvature polynomial only. No background solution, "
                        "full nonlinear weak-field matching, or cosmological evolution is established.")
    Path("curvature_weakfield.json").write_text(json.dumps(report, indent=2) + "\n")
