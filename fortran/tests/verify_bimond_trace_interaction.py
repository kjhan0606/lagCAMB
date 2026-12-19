"""Check a second BIMOND invariant while retaining the rational galactic force law."""

import json
import sys
from pathlib import Path

import mpmath as mp
import sympy as sp
from verify_bimond_scalar_history import require, serialized
from verify_bimond_scalar_operator import derivative_check, established_fixture

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
from bimond_scalar import ScalarReductionError, constrained_scalar_system
from bimond_symbolic import quadratic_action


def check_trace(action):
    """Independently evaluate the homogeneous contraction and static Newtonian variation."""
    sy = action.symbols
    weight = sy["trace_weight"]
    a, b, X, U, V, W = (sy[name] for name in ("a", "b", "X", "U", "V", "W"))
    expected = -sp.sqrt(X) * (a * b) ** sp.Rational(3, 2) * (W + 3 * (U - b**2 * V / (a * X) ** 2)) ** 2
    if sp.expand(sp.diff(action.lagrangian0, weight) - expected) != 0:
        raise AssertionError("Trace invariant disagrees with the homogeneous contraction")

    fields = dict(zip(map(str, action.fields), action.spatial_derivatives))
    dp, dh = sp.symbols("potential_gradient twin_potential_gradient", real=True)
    static = dict.fromkeys(action.fields + action.time_derivatives + action.spatial_derivatives, 0)
    static.update(
        {
            a: 1,
            b: 1,
            X: 1,
            U: 0,
            V: 0,
            W: 0,
            fields["phi"]: dp,
            fields["zeta"]: -dp,
            fields["ell"]: -dp,
            fields["phihat"]: dh,
            fields["zetahat"]: -dh,
            fields["ellhat"]: -dh,
        }
    )
    extra = sp.diff(action.lagrangian2, weight)
    variables = action.fields + action.time_derivatives + action.spatial_derivatives
    variations = [extra, *(sp.diff(extra, q) for q in variables)]
    if any(sp.expand(item.subs(static, simultaneous=True)) != 0 for item in variations):
        raise AssertionError("Trace invariant changes the leading static single-potential solution")


def equal_mass_fixture(system, sign, **geometry):
    """Solve the modified common-lapse constraint at equal ordinary and twin coordinate masses."""
    values = established_fixture(system, sign, **geometry)
    sy = system.symbols
    rho, mass = sy["dust_density"], sy["twin_mass"]
    roots = sp.solve(values[sy["a"]] ** 3 * values[rho] - mass, mass)
    if len(roots) != 1:
        raise ValueError("No unique equal-coordinate-mass constraint solution")
    values[mass] = roots[0]
    values[rho] = values[rho].subs(mass, roots[0])
    return values


def sample(system, fixture, weight, wave):
    sy = system.symbols
    values = {symbol: sp.sympify(value).subs(sy["trace_weight"], weight) for symbol, value in fixture.items()}
    values.update({sy["trace_weight"]: weight, sy["k"]: wave})
    if any(values[sy[name]].evalf(60) <= 0 for name in ("dust_density", "twin_mass")):
        return {"status": "nonpositive_matter", "dust_density": str(values[sy["dust_density"]].evalf(20))}
    try:
        op = system.evaluate(values, dps=75, max_condition="1e35")
    except ScalarReductionError as exc:
        return {"status": "rejected", "reason": str(exc)}
    eig = mp.eigsy(op.kinetic, eigvals_only=True)
    threshold = max(abs(x) for x in eig) * mp.mpf("1e-40")
    return {
        "status": "regular",
        "kinetic_eigenvalues": list(eig),
        "negative": sum(x < -threshold for x in eig),
        "zero": sum(abs(x) <= threshold for x in eig),
        "dust_density": op.background[sy["dust_density"]],
        "diagnostics": op.diagnostics,
        "_operator": op,
    }


def main():
    with mp.workdps(75):
        action = quadratic_action("scalar", include_matter=True, trace_interaction=True)
        check_trace(action)
        print("TRACE_NR_AND_BACKGROUND_CHECKED", flush=True)
        system = constrained_scalar_system(action, twin_dust=True)
        if system.auxiliary_indices != (1,) or len(system.dynamic_indices) != 7:
            raise AssertionError("Unexpected extended shift count")
        if any(sp.expand(item) != 0 for item in system.auxiliary_gates):
            raise AssertionError("Common shift remains in the velocity Hessian")
        q, dq = map(sp.Matrix, (system.fields, system.velocities))
        blocks = system.raw_blocks
        rebuilt = (dq.T * blocks["K"] * dq)[0] / 2 + (dq.T * blocks["B"] * q)[0] + (q.T * blocks["D"] * q)[0] / 2
        if sp.expand(rebuilt - system.lagrangian) != 0:
            raise AssertionError("Raw coefficients do not reproduce the extended action")
        print("TRACE_CONSTRAINED_ACTION_CHECKED", flush=True)
        positive_weights = ("1/1000", "1/100", "1/10", "1/2", "1", "2", "10")
        weights = [sign * sp.Rational(x) for sign in (-1, 1) for x in positive_weights]
        records = []
        for sign in (-1, 1):
            fixture = equal_mass_fixture(system, sign)
            differentiated = False
            for weight in weights:
                for wave in (10, 100, 1000):
                    entry = sample(system, fixture, weight, wave)
                    op = entry.pop("_operator", None)
                    if op is not None and not differentiated:
                        residuals = derivative_check(system, op)
                        for value in residuals:
                            require(value, "1e-25", "Trace model derivative check")
                        entry["on_shell_block_derivative_residuals"] = residuals
                        differentiated = True
                    records.append(dict(branch=sign, weight=str(weight), k=wave, **entry))
                print(f"branch={sign:+d} trace_weight={weight} last_status={entry['status']}", flush=True)
        regular = [entry for entry in records if entry["status"] == "regular"]
        if not regular:
            raise AssertionError("No regular extended-action fixtures were evaluated")
        report = dict(
            scope="constant ordinary-metric S3 extension, equal-coordinate-mass local FLRW fixtures",
            static_single_potential_variation_zero=True,
            homogeneous_trace_check=True,
            common_shift_algebraic=True,
            dynamic_fields=list(map(str, system.dynamic_fields)),
            regular=len(regular),
            positive_kinetic=sum(entry["negative"] == 0 and entry["zero"] == 0 for entry in regular),
            records=records,
        )
        with Path("trace_interaction.json").open("x") as stream:
            json.dump(serialized(report, 45), stream, indent=2)
            stream.write("\n")
        print(f"TRACE_INTERACTION_REPORT regular={report['regular']} positive={report['positive_kinetic']}", flush=True)


if __name__ == "__main__":
    main()
