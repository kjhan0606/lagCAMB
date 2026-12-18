"""Isolate a vacuum-offset adjustment of centred BIMOND curvature terms.

Only the explicit polynomial correction is examined. The full rational
interaction is not Taylor-expanded at its nonanalytic Z=0 point.
"""

import json
from pathlib import Path
import sys

import mpmath as mp
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
from bimond_symbolic import quadratic_action


def evaluate(expr, supplied):
    symbols = sorted(expr.free_symbols, key=str)
    missing = [str(symbol) for symbol in symbols if str(symbol) not in supplied]
    if missing:
        raise ValueError(f"Missing tuning parameters: {missing}")
    return sp.lambdify(symbols, expr, modules="mpmath", cse=True)(*(supplied[str(s)] for s in symbols))


with mp.workdps(80):
    action = quadratic_action("scalar", trace_interaction=True, sq_interaction=True,
                              combined_argument=True, independent_curvatures=True)
    sy = action.symbols
    names = ("trace_curvature", "sq_curvature", "mixed_curvature")
    zero = {sy[name]: 0 for name in names}
    flat = {sy[name]: value for name, value in (("a", 1), ("b", 1), ("X", 1),
                                                 ("U", 0), ("V", 0), ("W", 0))}
    c1, c2 = sy["trace_centre"], sy["sq_centre"]
    h1, h2, h12 = (sy[name] for name in names)
    offset = (h1 * c1**2 + h2 * c2**2 + 2 * h12 * c1 * c2) / 2
    field = dict(zip(map(str, action.fields), action.fields, strict=True))
    exponent = (field["phi"] + 2 * field["zeta"] + field["ell"]
                + field["phihat"] + 2 * field["zetahat"] + field["ellhat"]) / 2
    volume = (sp.S.One, exponent, exponent**2 / 2)
    differences = [sp.expand((part - part.subs(zero)).subs(flat, simultaneous=True))
                   for part in (action.lagrangian0, action.lagrangian1, action.lagrangian2)]
    tuned = [sp.expand(part - sy["a0bar"]**2 * offset * volume[i]) for i, part in enumerate(differences)]
    if tuned[0] != 0 or tuned[1] != 0:
        raise ValueError("Vacuum offset does not cancel the correction background and tadpole")
    trace2 = sp.diff(action.Z2, sy["trace_weight"]).subs(flat, simultaneous=True)
    sq2 = sp.diff(action.Z2, sy["sq_weight"]).subs(flat, simultaneous=True)
    expected2 = -sy["a0bar"]**2 * ((h1 * c1 + h12 * c2) * trace2
                                    + (h2 * c2 + h12 * c1) * sq2)
    if sp.expand(tuned[2] - expected2) != 0:
        raise ValueError("Tuned curvature quadratic action does not match invariant expansion")
    q, qt, qz = action.fields, action.time_derivatives, action.spatial_derivatives
    qtt = tuple(sp.Symbol(f"{item}_tt", real=True) for item in q)
    qtz = tuple(sp.Symbol(f"{item}_tz", real=True) for item in q)
    qzz = tuple(sp.Symbol(f"{item}_zz", real=True) for item in q)
    variables = q + qt + qz
    first, second = dict(zip(map(str, q), qz)), dict(zip(map(str, q), qzz))
    gp, gt, hp, ht = sp.symbols("ordinary_gradient twin_gradient ordinary_curvature twin_curvature", real=True)
    static = dict.fromkeys(variables + qtt + qtz + qzz, 0)
    for name, sign in (("phi", 1), ("zeta", -1), ("ell", -1)):
        static[first[name]], static[second[name]] = sign * gp, sign * hp
    for name, sign in (("phihat", 1), ("zetahat", -1), ("ellhat", -1)):
        static[first[name]], static[second[name]] = sign * gt, sign * ht
    residuals = {}
    for item, temporal, spatial in zip(q, qt, qz, strict=True):
        pt, pz = sp.diff(tuned[2], temporal), sp.diff(tuned[2], spatial)
        dt = sum(sp.diff(pt, v) * rate for v, rate in zip(variables, qt + qtt + qtz, strict=True))
        dz = sum(sp.diff(pz, v) * rate for v, rate in zip(variables, qz + qtz + qzz, strict=True))
        eq = sp.expand((sp.diff(tuned[2], item) - dt - dz).subs(static, simultaneous=True))
        if eq != 0:
            residuals[str(item)] = sp.sstr(eq)
    # A constant change in M enters the original FLRW action through the
    # mixed volume, independent of its expansion rates. Its energy-constraint
    # change is therefore minus that Lagrangian change at fixed background.
    volume_coefficient = sp.diff(action.lagrangian0, sy["Mbar"])
    mixed_volume = sp.sqrt(sy["X"]) * (sy["a"] * sy["b"])**sp.Rational(3, 2)
    if sp.expand(volume_coefficient - sy["a0bar"]**2 * mixed_volume) != 0:
        raise ValueError("Mbar does not multiply the expected background volume")
    if any(sp.diff(volume_coefficient, sy[name]) != 0 for name in ("U", "V", "W")):
        raise ValueError("Mbar has unexpected background-rate dependence")
    cases = []
    for candidate in (0, 1):
        params = json.loads(Path(f"case_{candidate:02d}.json").read_text())["parameters"]
        values = {key: mp.mpf(value) for key, value in params.items()}
        shift = -evaluate(offset, values)
        energy_change = -evaluate(volume_coefficient, values) * shift
        cases.append(dict(candidate=candidate, interaction_constant_shift=mp.nstr(shift, 45),
                          fixed_FLRW_energy_constraint_change=mp.nstr(energy_change, 45)))
    report = dict(correction_background_zero=True, correction_tadpole_zero=True,
                  full_quadratic_correction_identity=True, static_equation_residuals=residuals,
                  static_correction_zero=not residuals, cases=cases,
                  scope="Only the centred curvature correction with a separate global M0 shift on common "
                        "Minkowski. A constant shift changes the original FLRW energy constraint at fixed "
                        "background; a new solution is required. No full vacuum solution, nonlinear "
                        "rational M limit or cosmological transfer function is established.")
    Path("flat_tuning.json").write_text(json.dumps(report, indent=2) + "\n")
