"""Check transverse dust constraints in a frozen BIMOND principal system.

This diagnostic adds two conserved pressureless currents to the previously
verified gravitational principal equations. It is local to one background;
it does not include radiation vorticity or time-dependent lower-order terms.
"""

import json
import sys
from pathlib import Path

import mpmath as mp
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
from bimond_history import SignedRationalInteraction
from bimond_symbolic import principal_part, quadratic_action
from bimond_vector_matter import transverse_dust_action


def numeric(expression, supplied):
    symbols = sorted(expression.free_symbols, key=str)
    missing = [str(symbol) for symbol in symbols if str(symbol) not in supplied]
    if missing:
        raise ValueError(f"Missing vector coefficients: {missing}")
    return sp.lambdify(symbols, expression, modules="mpmath", cse=True)(*(supplied[str(symbol)] for symbol in symbols))


def relative_residual(matrix, vector):
    return mp.norm(matrix * vector) / max(1, mp.norm(matrix) * mp.norm(vector))


with mp.workdps(80):
    if len(sys.argv) > 2 or (len(sys.argv) == 2 and sys.argv[1] != "--retuned"):
        raise ValueError("Expected no arguments or --retuned")
    retuned = len(sys.argv) == 2
    candidate = 0 if retuned else 1
    params = json.loads(Path(f"case_{candidate:02d}.json").read_text())["parameters"]
    prior = json.loads(Path("reference_vector.json").read_text())
    values = {key: mp.mpf(value) for key, value in params.items()}
    action = quadratic_action(
        "vector", trace_interaction=True, sq_interaction=True, combined_argument=True, independent_curvatures=True
    )
    z = numeric(action.Z0, values)
    shift = mp.mpf(0)
    if retuned:
        archived = json.loads(Path("retuned_background.json").read_text())["records"][0]
        if archived["status"] != "local_scalar_operator_evaluated" or not prior.get("retuned"):
            raise ValueError("Retuned candidate or vector reference was not verified")
        s, q = values["trace_centre"], values["sq_centre"]
        hs, hq, hm = (values[name] for name in ("trace_curvature", "sq_curvature", "mixed_curvature"))
        shift = -(hs * s**2 + hq * q**2 + 2 * hm * s * q) / 2
        if abs(shift - mp.mpf(archived["shift"])) > mp.mpf("1e-42"):
            raise ValueError("Retuned interaction shift differs from archived background")
        values["dust_density"] = values["twin_mass"] = mp.mpf(archived["refitted_equal_coordinate_density"])
        if values["dust_density"] <= 0:
            raise ValueError("Retuned dust density must be positive")
    for name, value in zip(
        ("Mbar", "Mprime", "Msecond"), SignedRationalInteraction(m0=mp.nstr(shift, 85)).jet(z)[:3], strict=True
    ):
        values[name] = value
    P, S, Q, T = action.fields
    Pd, Sd, Qd, Td = action.time_derivatives
    Pz, Sz, Qz, Tz = action.spatial_derivatives
    u, v, ud, vd = sp.symbols("u v ud vd", real=True)
    k = sp.Symbol("k", positive=True)
    cosine, sine = sp.symbols("mode_cosine mode_sine", real=True)
    modes = {
        P: P * cosine,
        Pd: Pd * cosine,
        Pz: -k * P * sine,
        Q: Q * cosine,
        Qd: Qd * cosine,
        Qz: -k * Q * sine,
        S: S * sine,
        Sd: Sd * sine,
        Sz: k * S * cosine,
        T: T * sine,
        Td: Td * sine,
        Tz: k * T * cosine,
    }
    raw = sp.expand(principal_part(action).subs(modes, simultaneous=True))
    gravity = sp.expand((raw.subs({cosine: 1, sine: 0}) + raw.subs({cosine: 0, sine: 1})) / 2)
    a, b, lapse = (action.symbols[name] for name in ("a", "b", "X"))
    rho, twin_mass = sp.symbols("dust_density twin_mass", positive=True)
    # Average sin(z)^2 = 1/2. The scalar fixture's dust_density is physical;
    # its conserved comoving mass is rho*a^3. twin_mass is already comoving.
    matter = (transverse_dust_action(rho * a**3, a, 1, S, ud) + transverse_dust_action(twin_mass, b, lapse, T, vd)) / 2
    lagrangian = gravity + matter
    fields, rates = (P, S, Q, T, u, v), (Pd, Sd, Qd, Td, ud, vd)
    kinetic = sp.hessian(lagrangian, rates)
    mixed = sp.Matrix([[sp.diff(lagrangian, x, y) for y in fields] for x in rates])
    potential = sp.hessian(lagrangian, fields)
    gravity_kinetic = sp.hessian(gravity, rates)
    gravity_mixed = sp.Matrix([[sp.diff(gravity, x, y) for y in fields] for x in rates])
    gravity_potential = sp.hessian(gravity, fields)
    results = []
    for reference in prior["principal_frozen_coefficients"]:
        wave = mp.mpf(reference["k"])
        values["k"] = wave
        K, B, D = (numeric(x, values) for x in (kinetic, mixed, potential))
        GK, GB, GD = (numeric(x, values) for x in (gravity_kinetic, gravity_mixed, gravity_potential))
        if K[4, 4] <= 0 or K[5, 5] <= 0 or K[4, 5] != 0 or K[5, 4] != 0:
            raise ValueError("The independent dust kinetic coefficients must be positive")
        if len(reference["growing_modes"]) != 1:
            raise ValueError("Expected one archived positive-rate vector branch")
        expected = reference["growing_modes"][0]
        rate = wave * mp.mpf(expected["rate_over_k"])
        gauge_checks, elimination_checks = [], []
        for trial in (mp.mpf(0), wave / 3, wave):
            matrix = K * trial**2 + (B - B.T) * trial - D
            gauge = mp.matrix([wave, trial, wave, trial, -1, -1])
            residual = relative_residual(matrix, gauge)
            if residual > mp.mpf("1e-60"):
                raise ValueError("Combined gravitational and dust gauge identity failed")
            gauge_checks.append(mp.nstr(residual, 45))
            if trial != 0:
                dust = matrix[4:6, 4:6]
                reduced = matrix[:4, :4] - matrix[:4, 4:6] * dust**-1 * matrix[4:6, :4]
                reference_gravity = GK[:4, :4] * trial**2 + (GB - GB.T)[:4, :4] * trial - GD[:4, :4]
                error = mp.norm(reduced - reference_gravity) / max(1, mp.norm(reference_gravity))
                if error > mp.mpf("1e-60"):
                    raise ValueError("Eliminating conserved dust momenta did not recover gravity")
                elimination_checks.append(mp.nstr(error, 45))
        matrix = K * rate**2 + (B - B.T) * rate - D
        q = mp.mpf(expected["gauge_invariant_Q_minus_P"])
        r = mp.mpf(expected["gauge_invariant_S_minus_T"])
        base = mp.matrix([0, 0, q, -r, 0, r / rate])
        common = mp.matrix([0, 1, 0, 1, -1 / rate, -1 / rate])
        coefficients = matrix * common
        row = max(range(6), key=lambda i: abs(coefficients[i]))
        if abs(coefficients[row]) <= mp.mpf("1e-65"):
            raise ValueError("Cannot reconstruct the common shift")
        mode = base - (matrix * base)[row] / coefficients[row] * common
        residual = relative_residual(matrix, mode)
        if residual > mp.mpf("1e-40"):
            raise ValueError("Reference growth mode fails the coupled frozen equations")
        momentum_ordinary = rate * mode[4] + mode[1]
        momentum_twin = rate * mode[5] + mode[3]
        if max(abs(momentum_ordinary), abs(momentum_twin)) > mp.mpf("1e-60"):
            raise ValueError("Dust momentum constraints were not satisfied")
        # At zero rate the conserved momenta need not vanish. Solve the
        # static gravitational constraints for each independent unit source;
        # the displacement itself is linear in time and drops out of the action.
        static_gravity = -GD[:4, :4]
        indices = (1, 2, 3)  # P=0, solve for S,Q,T.
        gauge_fixed = mp.matrix([[static_gravity[i, j] for j in indices] for i in indices])
        source_checks = []
        for po, pt in ((mp.mpf(1), mp.mpf(0)), (mp.mpf(0), mp.mpf(1))):
            source = mp.matrix([0, po, 0, pt])
            solution = mp.lu_solve(gauge_fixed, mp.matrix([source[i] for i in indices]))
            position = mp.matrix([0, solution[0], solution[1], solution[2], 0, 0])
            velocity = mp.matrix([0, 0, 0, 0, po / K[4, 4] - solution[0], pt / K[5, 5] - solution[2]])
            velocity_term = (B - B.T) * velocity
            position_term = D * position
            equation = velocity_term - position_term
            scale = max(1, mp.norm(D) * mp.norm(position), mp.norm(B - B.T) * mp.norm(velocity))
            error = mp.norm(equation) / scale
            row_errors = [abs(equation[i]) / max(1, abs(velocity_term[i]), abs(position_term[i])) for i in range(6)]
            time_dependence = mp.norm(D * velocity) / max(1, mp.norm(D) * mp.norm(velocity))
            momenta = [K[4, 4] * (velocity[4] + position[1]), K[5, 5] * (velocity[5] + position[3])]
            momentum_errors = [abs(momenta[0] - po), abs(momenta[1] - pt)]
            if (
                error > mp.mpf("1e-60")
                or max(row_errors) > mp.mpf("1e-60")
                or time_dependence > mp.mpf("1e-60")
                or max(momentum_errors) > mp.mpf("1e-60")
            ):
                raise ValueError("Static sourced transverse dust constraints failed")
            source_checks.append(
                dict(
                    ordinary_momentum=mp.nstr(po),
                    twin_momentum=mp.nstr(pt),
                    equation_residual=mp.nstr(error, 45),
                    row_residuals=[mp.nstr(value, 45) for value in row_errors],
                    momentum_errors=[mp.nstr(value, 45) for value in momentum_errors],
                    linear_time_coefficient_residual=mp.nstr(time_dependence, 45),
                    S=mp.nstr(solution[0], 45),
                    Q=mp.nstr(solution[1], 45),
                    T=mp.nstr(solution[2], 45),
                )
            )
        results.append(
            dict(
                k=int(wave),
                rate_over_k=expected["rate_over_k"],
                gauge_residuals=gauge_checks,
                dust_elimination_residuals=elimination_checks,
                zero_rate_sources=source_checks,
                dust_kinetic_coefficients=[mp.nstr(K[4, 4], 45), mp.nstr(K[5, 5], 45)],
                mode_residual=mp.nstr(residual, 45),
                ordinary_momentum_residual=mp.nstr(K[4, 4] * momentum_ordinary, 45),
                twin_momentum_residual=mp.nstr(K[5, 5] * momentum_twin, 45),
                gauge_invariant_Q_minus_P=expected["gauge_invariant_Q_minus_P"],
                gauge_invariant_S_minus_T=expected["gauge_invariant_S_minus_T"],
            )
        )
    report = dict(
        candidate=candidate,
        retuned=retuned,
        interaction_constant_shift=mp.nstr(shift, 45),
        ordinary_dust_density=mp.nstr(values["dust_density"], 45),
        twin_comoving_mass=mp.nstr(values["twin_mass"], 45),
        time="0",
        waves=results,
        scope="Frozen gravitational principal terms plus conserved transverse pressureless dust; "
        "no radiation vorticity or time-dependent lower-order evolution.",
    )
    Path("vector_matter.json").write_text(json.dumps(report, indent=2) + "\n")
