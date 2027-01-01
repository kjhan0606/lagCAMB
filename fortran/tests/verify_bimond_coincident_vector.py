"""Vary all four transverse fields on a common on-shell solution, before fixing the common gauge."""

import json
import sys
from pathlib import Path

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
from bimond_coincident import effective_weights, relative_coefficients  # noqa: E402
from bimond_symbolic import quadratic_action  # noqa: E402
from bimond_vector_matter import transverse_dust_routhian  # noqa: E402


def check_zero(value, label):
    residual = sp.factor(value)
    if residual != 0:
        raise AssertionError(f"{label} residual {residual}")


def constraint():
    action = quadratic_action(
        "vector", trace_interaction=True, sq_interaction=True, combined_argument=True, independent_curvatures=True
    )
    sy = action.symbols
    a, h = sy["a"], sy["U"]
    hd, k = sp.symbols("H_dot k", real=True)
    shared = {sy["b"]: a, sy["X"]: 1, sy["V"]: h, sy["W"]: 0, sy["alpha"]: 1, sy["beta"]: 1}
    check_zero(action.Z0.subs(shared), "background Z")
    check_zero(action.Z1.subs(shared), "linear Z")

    # The square of the linear variation of Z vanishes identically.
    # Include the constant vacuum stress in the total on-shell pressure below.
    u, v, r, s, j = (sy[n] for n in ("trace_centre", "sq_centre", "trace_curvature", "sq_curvature", "mixed_curvature"))
    shared[sy["Mprime"]] = sp.Rational(1, 2)
    shared[sy["Mbar"]] = -(r * u**2 + s * v**2 + 2 * j * u * v) / 2
    t, q = effective_weights(sy["trace_weight"], sy["sq_weight"], u, v, r, s, j)
    c, shift, p, y = fields = sp.symbols("c shift p y", real=True)
    cd, sd, pd, yd = rates = sp.symbols("c_dot shift_dot p_dot y_dot", real=True)
    accelerations = sp.symbols("c_ddot shift_ddot p_ddot y_ddot", real=True)
    chain = [(a, a * h), (h, hd), *zip(fields, rates, strict=True), *zip(rates, accelerations, strict=True)]

    def dt(value):
        return sum(sp.diff(value, name) * rate for name, rate in chain)

    amplitudes = (c + p / 2, shift + y / (2 * a), c - p / 2, shift - y / (2 * a))
    # Sum values a quarter period apart for the exact quadratic mode average.
    gravity = action.lagrangian2.subs(shared)
    avg = 0
    for cosine, sine in [(1, 0), (0, 1)]:
        mapping = {}
        for i, amp in enumerate(amplitudes):
            phase, dz = (cosine, -k * sine) if i % 2 == 0 else (sine, k * cosine)
            mapping[action.fields[i]] = phase * amp
            mapping[action.time_derivatives[i]] = phase * dt(amp)
            mapping[action.spatial_derivatives[i]] = dz * amp
        avg += gravity.xreplace(mapping) / 2
    pressure = -(2 * hd + 3 * h**2)
    avg -= a**3 * pressure * (amplitudes[0] ** 2 + amplitudes[2] ** 2) / 4
    po, pt = sp.symbols("P_o P_t", real=True)
    for momentum, metric_shift in ((po, amplitudes[1]), (pt, amplitudes[3])):
        # Spatial average of sin^2 is already included in the mode momentum.
        avg += transverse_dust_routhian(1, a, 1, metric_shift, momentum)
    avg = sp.expand(avg)

    def equation(i):
        return dt(sp.diff(avg, rates[i])) - sp.diff(avg, fields[i])

    b, coeff = relative_coefficients(h, hd, q)
    shear = cd - k * shift
    flux = t * (yd + 4 * h * y + k * p / a)
    expected = (
        dt(a**3 * shear / 2),
        k * a**3 * shear / 2 - po - pt,
        -(a**3) * (b * p + k * flux / a),
        a**3 * (dt(flux) - h * flux - coeff * y) - (po - pt) / (2 * a),
    )
    for i, field in enumerate(fields):
        check_zero(equation(i) - expected[i], str(field))
    check_zero(dt(equation(1)) - k * equation(0), "common gauge identity")
    return {
        "background": "common flat FLRW, identical isotropic stresses, positive EH, Mprime(0)=1/2",
        "source": "conserved transverse momenta, no radiation vorticity or anisotropic stress",
        "trace_coefficient": str(t),
        "sq_coefficient": str(q),
        "B": str(b),
        "C": str(coeff),
        "equation_residuals": {str(field): 0 for field in fields},
        "common_gauge_identity": 0,
    }


if __name__ == "__main__":
    print(json.dumps(constraint(), indent=2))
