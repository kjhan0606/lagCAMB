"""Vary the nonanalytic term before evaluating the regular mode at its crest."""

import json
import sys
from pathlib import Path

import mpmath as mp
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
from bimond_dust_growth import RegularMatterMode  # noqa: E402
from bimond_shared_dust import SharedDust  # noqa: E402
from bimond_symbolic import quadratic_action  # noqa: E402


def require_zero(value, name):
    residual = sp.factor(value)
    if residual != 0:
        raise AssertionError(f"{name} residual {residual}")


def crest():
    action = quadratic_action("scalar")
    sy = action.symbols
    a, h, a0 = sy["a"], sy["U"], sy["a0bar"]
    k, d, w, c, s = sp.symbols("k D W_relative cosine sine", real=True)
    if set(sy.values()).intersection((k, d, w, c, s)):
        raise AssertionError("Wave variables must be independent of the metric background")
    b = sp.expand(a0**2 * action.Z2.subs({sy["b"]: a, sy["X"]: 1, sy["V"]: h, sy["W"]: 0}))
    # The dust-only solution has relative lapse and spatial amplitudes D,
    # and a contravariant shift difference 2 W/a^2.
    rate = k * w / a**2
    flow = [(a, a * h), (h, -3 * h**2 / 2), (d, rate), (w, k * d)]

    def dt(expression):
        return sum(sp.diff(expression, field) * speed for field, speed in flow)

    def dz(expression):
        return k * (c * sp.diff(expression, s) - s * sp.diff(expression, c))

    mode = {}
    for i, field in enumerate(action.fields):
        amplitude = (d * c if i % 4 != 1 else 2 * w * s / a**2) * (1 if i < 4 else -1) / 2
        mode[field] = amplitude
        mode[action.time_derivatives[i]] = dt(amplitude)
        mode[action.spatial_derivatives[i]] = dz(amplitude)

    def relative_gradient(variables):
        gradient = (sp.diff(b, variables[0]) - sp.diff(b, variables[4])) / 2
        return sp.factor(gradient.xreplace(mode))

    # Work locally. Averaging B over a period before taking sqrt(abs(B)) would
    # erase the derivatives of the coupling and mix phases of opposite sign.
    direct, temporal, spatial = map(
        relative_gradient, (action.fields, action.time_derivatives, action.spatial_derivatives)
    )
    wave = sp.factor(b.xreplace(mode))
    origin = {c: 1, s: 0}
    peak = wave.subs(origin)
    require_zero(peak - rate**2, "B at crest")
    # Vary -a^3 B sqrt(abs(B))/(12 a0), then divide by a^3 sqrt(abs(B))/(8 a0).
    reduced = -direct + 3 * h * temporal + dt(temporal) + dz(spatial)
    reduced += (dt(wave) * temporal + dz(wave) * spatial) / (2 * wave)
    result = sp.factor(reduced.subs(origin))
    expected = 4 * h * rate + k**2 * d / a**2
    require_zero(result - expected, "relative lapse variation")
    # Check the action itself using independent lapse, time and space variations.
    # B is positive near the crest. Take all derivatives before fixing the phase.
    jets = sp.symbols("epsilon epsilon_t epsilon_z", real=True)
    perturbed = mode.copy()
    for variables, jet in zip((action.fields, action.time_derivatives, action.spatial_derivatives), jets, strict=True):
        perturbed[variables[0]] += jet / 2
        perturbed[variables[4]] -= jet / 2
    local = -(a**3) * b.xreplace(perturbed) ** sp.Rational(3, 2) / (12 * a0)
    partial = [sp.diff(local, j).subs(dict.fromkeys(jets, 0)) for j in jets]
    raw = (partial[0] - dt(partial[1]) - dz(partial[2])).subs(origin)
    positive = {v: sp.Symbol(str(v), positive=True) for v in (a, w, k)}
    require_zero((raw - a**3 * rate * expected / (8 * a0)).subs(positive), "direct action variation")
    # For positive D and W, normalize the magnitude by rho*D/2.
    ratio = result * rate / (8 * a0) / (3 * h**2 * d / 2)
    require_zero(ratio - rate * expected / (12 * h**2 * a0 * d), "relative source normalization")
    return {
        "B": str(wave),
        "B_at_crest": str(peak),
        "scaled_lapse_variation": str(result),
        "ratio_positive_D_W": str(sp.factor(ratio)),
    }


def growth():
    # Illustrative matter background. H_ref is the inverse time unit, not
    # the Hubble rate at a=1 of this zero-vacuum solution.
    h_ref = mp.mpf("67.36")
    light_speed = mp.mpf("299792.458")
    a0 = mp.mpf("1.2e-8") * mp.mpf("3.0856775814913673e19") / (light_speed * 10**5 * h_ref)
    box = 25 * 100 / h_ref
    mass = 3 * mp.mpf("0.0493017")
    target = mp.mpf("0.011699877790578905")
    measurements = []
    for j in [1, 8, 64, 512, 2048]:
        k = 2 * mp.pi * j * light_speed / (h_ref * box)
        model = SharedDust(mass, 0, k)
        early = RegularMatterMode.at(model, "0.01")
        late = RegularMatterMode.at(model, target)
        for mode in (early, late):
            # Use a local rescaling rather than taking the difference of two large logs.
            def state(a):
                sample = RegularMatterMode.at(model, a)
                return sample.state(1, mp.exp(sample.log_gain_from(mode)))

            rhs, _ = model.evaluate(mode.a, state(mode.a))
            for i, expected in enumerate(rhs):
                measured = mode.a * mode.h * mp.diff(lambda x: state(x)[i], mode.a)
                if abs(measured - expected) > mp.mpf("1e-48") * max(1, abs(expected)):
                    raise AssertionError(f"Dust evolution mismatch in mode {j}, amplitude {i}")
        first_y, first_ratio = early.crest_scales(a0)
        last_y, last_ratio = late.crest_scales(a0)
        limit = mp.mpf("0.01")
        measurements.append(
            {
                "cycles": j,
                "log10_gain": late.log_gain_from(early) / mp.log(10),
                "initial_D_at_one_percent_now": limit / first_ratio,
                "log10_initial_D_at_one_percent_later": late.log_initial_ceiling(early, a0, limit) / mp.log(10),
                "sqrt_Z_at_one_percent_now": first_y * limit / first_ratio,
                "sqrt_Z_at_one_percent_later": last_y * limit / last_ratio,
            }
        )
    return {
        "a0_over_c_Href": a0,
        "end_a": target,
        "per_sector_mass": mass,
        "samples": measurements,
        "scope": "zero vacuum, regular mode only, crest of one wave, linear extrapolation, no initial-condition output",
    }


if __name__ == "__main__":
    with mp.workdps(85):
        report = {"symbolic": crest(), "regular_matter": growth()}
        print(json.dumps(report, default=lambda x: mp.nstr(x, 28), indent=2))
