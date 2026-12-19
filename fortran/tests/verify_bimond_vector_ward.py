"""Check the unfixed finite-k vector gauge identity on an on-shell background.

The homogeneous radiation contribution is included explicitly. This does not
supply radiation vorticity or a complete Boltzmann hierarchy.
"""

import json
import sys
from pathlib import Path

import mpmath as mp
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
from bimond_history import SignedRationalInteraction
from verify_bimond_independent_curvatures import make_action
from verify_bimond_sq_interaction import reduction


def numeric(expression, values):
    symbols = sorted(expression.free_symbols, key=str)
    missing = [str(symbol) for symbol in symbols if symbol not in values]
    if missing:
        raise ValueError(f"Missing Ward coefficients: {missing}")
    fn = sp.lambdify(symbols, expression, modules="mpmath", cse=True)
    return fn(*(values[s] for s in symbols))


def ward_blocks(K, B, D, Kd, Bd, Kdd, Bdd, Dd, wave):
    H, G = Kd + B - B.T, Bd - D
    Hd, Gd = Kdd + Bd - Bd.T, Bdd - Dd
    u, v = mp.matrix([[1, 0, 1, 0]]), mp.matrix([[0, 1, 0, 1]])
    pieces = [(-v * K,), (wave * u * K, -v * (Kd + H)), (wave * u * H, -v * (Hd + G)), (wave * u * G, -v * Gd)]
    result = []
    for terms in pieces:
        value = sum(terms[1:], terms[0].copy())
        scale = max(1, *(mp.norm(term) for term in terms))
        result.append(mp.norm(value) / scale)
    return result


with mp.workdps(80):
    if len(sys.argv) > 2 or (len(sys.argv) == 2 and sys.argv[1] != "--retuned"):
        raise ValueError("Expected no arguments or --retuned")
    retuned = len(sys.argv) == 2
    candidate = 0 if retuned else 1
    params = json.loads(Path(f"case_{candidate:02d}.json").read_text())["parameters"]
    scalar = make_action("scalar", include_matter=True)
    system, algebraic = reduction(scalar, trace=True)
    if not algebraic:
        raise ValueError("Scalar background common shift is not algebraic")
    print("WARD_BACKGROUND_SYSTEM_READY", flush=True)
    action = make_action("vector")
    if action.Z0 != system.z:
        raise ValueError("Vector and background actions do not match")
    P, S, Q, T = action.fields
    Pd, Sd, Qd, Td = action.time_derivatives
    Pz, Sz, Qz, Tz = action.spatial_derivatives
    k = system.symbols["k"]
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
    raw = sp.expand(action.lagrangian2.subs(modes, simultaneous=True))
    gravity = sp.expand((raw.subs({cosine: 1, sine: 0}) + raw.subs({cosine: 0, sine: 1})) / 2)
    sy = system.symbols
    # a^3*kappa*rate^4/4 is the background radiation pressure action.
    # sqrt(det(gamma)) contributes -P^2/2, and spatial averaging adds 1/2.
    radiation = -(sy["a"] ** 3) * sy["radiation_kappa"] * sy["radiation_rate"] ** 4 * P**2 / 16
    lagrangian = gravity + radiation
    fields, velocities = (P, S, Q, T), (Pd, Sd, Qd, Td)
    K = sp.hessian(lagrangian, velocities)
    B = sp.Matrix([[sp.diff(lagrangian, v, q) for q in fields] for v in velocities])
    D = sp.hessian(lagrangian, fields)
    Kd, Bd, Dd = (block.applyfunc(system.dt) for block in (K, B, D))
    Kdd, Bdd = (block.applyfunc(system.dt) for block in (Kd, Bd))
    print("WARD_UNFIXED_COEFFICIENTS_READY", flush=True)
    values = {sy[key]: mp.mpf(value) for key, value in params.items() if key in sy}
    values[k] = mp.mpf(10000)
    z = system._evaluate("ward_z", system.z, values)
    shift = mp.mpf(0)
    if retuned:
        archived = json.loads(Path("retuned_background.json").read_text())["records"][0]
        if archived["status"] != "local_scalar_operator_evaluated":
            raise ValueError("The retuned candidate has not passed the local background screen")
        s, q = values[sy["trace_centre"]], values[sy["sq_centre"]]
        hs, hq, hm = (values[sy[name]] for name in ("trace_curvature", "sq_curvature", "mixed_curvature"))
        shift = -(hs * s**2 + hq * q**2 + 2 * hm * s * q) / 2
        if abs(shift - mp.mpf(archived["shift"])) > mp.mpf("1e-42"):
            raise ValueError("The retuned shift differs from the archived value")
    for name, value in zip(
        ("Mbar", "Mprime", "Msecond", "Mthird", "Mfourth"),
        SignedRationalInteraction(m0=mp.nstr(shift, 85)).jet(z),
        strict=True,
    ):
        values[sy[name]] = value
    if retuned:
        values[sy["dust_density"]] = values[sy["twin_mass"]] = mp.mpf(0)
        energy0 = system._evaluate("ward_retuned_energy", system.energy, values)
        density = -energy0 / (1 + values[sy["X"]])
        if density <= 0 or abs(density - mp.mpf(archived["refitted_equal_coordinate_density"])) > mp.mpf("1e-42"):
            raise ValueError("The retuned positive density could not be reconstructed")
        values[sy["dust_density"]] = values[sy["twin_mass"]] = density
    background = system.evaluate(values, dps=80, tolerance="1e-30", max_condition="1e40", reduce=False)
    blocks = [numeric(expr, background.background) for expr in (K, B, D, Kd, Bd, Kdd, Bdd, Dd)]
    errors = ward_blocks(*blocks, values[k])
    if not all(mp.isfinite(error) for error in errors) or max(errors) > mp.mpf("1e-30"):
        raise ValueError("Unfixed vector gauge identity failed on the supplied background")
    radiation_D = sp.hessian(radiation, fields)
    radiation_Ddot = radiation_D.applyfunc(system.dt)
    no_rad = blocks.copy()
    no_rad[2] -= numeric(radiation_D, background.background)
    no_rad[7] -= numeric(radiation_Ddot, background.background)
    omitted = ward_blocks(*no_rad, values[k])
    if not all(mp.isfinite(error) for error in omitted) or max(omitted) <= mp.mpf("1e-30"):
        raise ValueError("Radiation omission did not change the gauge identity at this fixture")
    u, v = mp.matrix([[1, 0, 1, 0]]), mp.matrix([[0, 1, 0, 1]])
    G, Gd = no_rad[4] - no_rad[2], no_rad[6] - no_rad[7]
    omitted_row = values[k] * u * G - v * Gd
    expected = (
        -values[k]
        * background.background[sy["a"]] ** 3
        * background.background[sy["radiation_kappa"]]
        * background.background[sy["radiation_rate"]] ** 4
        / 8
    )
    if abs(omitted_row[0, 0] - expected) > mp.mpf("1e-30") * max(1, abs(expected)) or max(
        abs(omitted_row[0, i]) for i in (1, 2, 3)
    ) > mp.mpf("1e-30") * max(1, abs(expected)):
        raise ValueError("Omitted-radiation Ward residual does not match the analytic prediction")
    report = dict(
        candidate=candidate,
        retuned=retuned,
        interaction_constant_shift=mp.nstr(shift, 45),
        ordinary_dust_density=mp.nstr(values[sy["dust_density"]], 45),
        time="0",
        k="10000",
        gauge_identity="k*(E_P+E_Q)-d(E_S+E_T)/dt=0",
        derivative_orders=[3, 2, 1, 0],
        relative_residuals_by_derivative=[mp.nstr(x, 45) for x in errors],
        omitted_radiation_residuals=[mp.nstr(x, 45) for x in omitted],
        omitted_radiation_P_unscaled=mp.nstr(omitted_row[0, 0], 45),
        omitted_radiation_P_expected=mp.nstr(expected, 45),
        background_energy_residual=mp.nstr(background.diagnostics["energy_residual"], 45),
        background_tadpole_residual=mp.nstr(background.diagnostics["tadpole_residual"], 45),
        scope="One on-shell background, unfixed linear vector equations and homogeneous radiation only; "
        "no radiation vorticity, anisotropic stress or transfer functions.",
    )
    Path("vector_ward.json").write_text(json.dumps(report, indent=2) + "\n")
