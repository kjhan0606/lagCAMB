"""Check the shared dust response against the unreduced BIMOND scalar action."""

import json
import sys
from pathlib import Path

import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
from bimond_scalar import twin_dust_action  # noqa: E402
from bimond_shared_dust import _response  # noqa: E402
from bimond_symbolic import quadratic_action  # noqa: E402


def zero(expression, name):
    residual = sp.factor(expression)
    if residual != 0:
        raise AssertionError(f"{name} residual {residual}")
    return 0


def verify():
    action = quadratic_action("scalar")
    sy = action.symbols
    a, h = sy["a"], sy["U"]
    rho, k = sp.symbols("rho k", positive=True)
    vacuum = 3 * h**2 - rho
    shared = {sy["b"]: a, sy["X"]: 1, sy["V"]: h, sy["W"]: 0, sy["alpha"]: 1, sy["beta"]: 1}
    zero(action.Z0.subs(shared), "background argument")
    zero(action.Z1.subs(shared), "linear argument")
    shared.update({sy["Mprime"]: sp.Rational(1, 2), sy["Mbar"]: -2 * vacuum / sy["a0bar"] ** 2})
    gravity = sp.expand(action.lagrangian2.subs(shared))
    if gravity.has(sy["Msecond"]):
        raise AssertionError("Msecond must drop out before evaluation at vanishing argument")

    # Average the complete quadratic form over the spatial phase.
    lagrangian = 0
    for cosine, sine in [(1, 0), (0, 1)]:
        waves = {}
        for i, field in enumerate(action.fields):
            phase, dz = (sine, k * cosine) if i % 4 == 1 else (cosine, -k * sine)
            waves[field] = phase * field
            waves[action.time_derivatives[i]] = phase * action.time_derivatives[i]
            waves[action.spatial_derivatives[i]] = dz * field
        lagrangian += gravity.xreplace(waves) / 2

    fields = action.fields + sp.symbols("D_o D_t", real=True)
    speeds = action.time_derivatives + sp.symbols("D_o_dot D_t_dot", real=True)
    accelerations = tuple(sp.Symbol(f"{name}_ddot", real=True) for name in fields)
    for n, offset in enumerate((0, 4), 8):
        lagrangian += twin_dust_action(rho * a**3, a, 1, k, fields[offset], fields[offset + 1], fields[n], speeds[n])
    lagrangian = sp.expand(lagrangian)
    background = [(a, a * h), (h, -rho / 2), (rho, -3 * h * rho)]
    chain = background + list(zip(fields, speeds, strict=True)) + list(zip(speeds, accelerations, strict=True))

    def dt(expr, flow=chain):
        return sum(sp.diff(expr, variable) * rate for variable, rate in flow)

    def vary(form, i):
        return sp.expand(dt(sp.diff(form, speeds[i])) - sp.diff(form, fields[i]))

    # Vary all ten fields independently. Neither isotropy nor a gauge is imposed here.
    equations = [vary(lagrangian, i) for i in range(10)]
    pairs = [(0, 4), (1, 5), (2, 6), (3, 7), (8, 9)]
    f, shift, z, ell, number = (fields[i] - fields[j] for i, j in pairs)
    number_dot = speeds[8] - speeds[9]
    time_ricci = vacuum - rho / 2
    space_ricci = vacuum + rho / 2
    relative = (
        a**3
        / 16
        * (
            time_ricci * (-f + 2 * z + ell) ** 2
            + space_ricci * (2 * (f + ell) ** 2 + (f + 2 * z - ell) ** 2 - 2 * a**2 * shift**2)
            + 2 * rho * (a**2 * (shift - number_dot / k) ** 2 - f**2 - 2 * f * number)
        )
    )
    relative_residuals = {}
    for i, j in pairs:
        relative_residuals[str(fields[i])] = zero(
            (equations[i] - equations[j]) / 2 - vary(relative, i), f"relative {fields[i]}"
        )

    # Substitute the runtime reconstruction only after variation. The state
    # variables, H, rho, k and a remain independent symbolic quantities.
    # The metric already names the background rates U and W. SymPy otherwise
    # treats equal names with equal assumptions as the same differentiation variable.
    state = sp.symbols("Psi U D W", cls=sp.Dummy, real=True)
    if set(state).intersection(sy.values()) or len(set(state)) != len(state):
        raise AssertionError("Dust amplitudes must be independent of each other and the background")
    rates, sectors = _response(a, h, rho, vacuum, k, *state)
    flow = background + list(zip(state, rates, strict=True))

    def derivative(expr):
        return sp.factor(dt(expr, flow))

    values = {}
    continuity = {}
    for n, (model, offset) in enumerate((("ordinary", 0), ("twin", 4)), 8):
        sample = sectors[model]
        for i, key in enumerate(("phi", "shift", "zeta", "ell"), offset):
            values[fields[i]] = sample[key]
        values[fields[n]] = sample["coordinate_number"]
        continuity[model] = zero(derivative(values[fields[n]]) + k * sample["coordinate_velocity"], model)
    for field, speed, accel in zip(fields, speeds, accelerations, strict=True):
        values[speed] = derivative(values[field])
        values[accel] = derivative(values[speed])
    residuals = {
        str(name): zero(eq.xreplace(values), f"on shell {name}") for name, eq in zip(fields, equations, strict=True)
    }
    # Check the sign of the relative second derivative directly in the matter limit.
    matter = {rho: 3 * h**2}
    zero((derivative(rates[2]) + 2 * h * rates[2] - (k / a) ** 2 * state[2]).subs(matter), "dust growth")
    return {
        "action": "bare positive EH, shared flat FLRW, equal irrotational dust densities and mixed vacuum",
        "relative_action_residuals": relative_residuals,
        "continuity_residuals": continuity,
        "full_equation_residuals": residuals,
        "matter_difference_equation": "D_ddot + 2 H D_dot - (k/a)^2 D = 0",
        "scope": "infinitesimal modes at fixed finite comoving k, no primordial normalization or radiation",
    }


if __name__ == "__main__":
    print(json.dumps(verify(), indent=2))
