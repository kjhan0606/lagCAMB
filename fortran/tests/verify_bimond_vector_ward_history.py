"""Unfixed finite-k vector Ward identity along the retuned background.

Homogeneous radiation is included; a radiation Boltzmann hierarchy, vector
vorticity and anisotropic stress are not. Three sampled times do not establish
stability, a primordial mode or a cosmological transfer function.
"""

import json
import sys
from pathlib import Path

import mpmath as mp
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
from bimond_history import BackgroundHistory
from bimond_retuned_fixture import retuned_fixture
from verify_bimond_independent_curvatures import make_action
from verify_bimond_sq_interaction import reduction


def compiler(expr):
    symbols = sorted(expr.free_symbols, key=str)
    fn = sp.lambdify(symbols, expr, modules="mpmath", cse=True)
    return lambda values: fn(*(values[symbol] for symbol in symbols))


def ward_blocks(K, B, D, Kd, Bd, Kdd, Bdd, Dd, wave):
    H, G = Kd + B - B.T, Bd - D
    Hd, Gd = Kdd + Bd - Bd.T, Bdd - Dd
    u, v = mp.matrix([[1, 0, 1, 0]]), mp.matrix([[0, 1, 0, 1]])
    terms = [(-v * K,), (wave * u * K, -v * (Kd + H)), (wave * u * H, -v * (Hd + G)), (wave * u * G, -v * Gd)]
    return [mp.norm(sum(part[1:], part[0].copy())) / max(1, *(mp.norm(x) for x in part)) for part in terms]


with mp.workdps(80):
    system, ok = reduction(make_action("scalar", include_matter=True), trace=True)
    if not ok:
        raise ValueError("The background common shift is not algebraic")
    params, interaction, shift = retuned_fixture(system)
    action = make_action("vector")
    if action.Z0 != system.z:
        raise ValueError("Background and vector actions disagree")
    print("WARD_HISTORY_SYSTEM_READY", flush=True)
    P, S, Q, T = action.fields
    Pd, Sd, Qd, Td = action.time_derivatives
    Pz, Sz, Qz, Tz = action.spatial_derivatives
    sy = system.symbols
    k = sy["k"]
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
    radiation = -(sy["a"] ** 3) * sy["radiation_kappa"] * sy["radiation_rate"] ** 4 * P**2 / 16
    fields, velocities = (P, S, Q, T), (Pd, Sd, Qd, Td)
    lagrangian = gravity + radiation
    K = sp.hessian(lagrangian, velocities)
    B = sp.Matrix([[sp.diff(lagrangian, v, q) for q in fields] for v in velocities])
    D = sp.hessian(lagrangian, fields)
    Kd, Bd, Dd = (x.applyfunc(system.dt) for x in (K, B, D))
    Kdd, Bdd = (x.applyfunc(system.dt) for x in (Kd, Bd))
    radiation_D = sp.hessian(radiation, fields)
    radiation_Ddot = radiation_D.applyfunc(system.dt)
    funcs = [compiler(x) for x in (K, B, D, Kd, Bd, Kdd, Bdd, Dd, radiation_D, radiation_Ddot)]
    print("WARD_HISTORY_COEFFICIENTS_READY", flush=True)
    bg = BackgroundHistory(
        system,
        params,
        k=10000,
        end_time="0.00001",
        dps=80,
        degree=24,
        background_tolerance="1e-52",
        on_shell_tolerance="1e-30",
        max_condition="1e40",
        interaction=interaction,
    )
    rows = []
    for time in (mp.mpf(0), bg.end_time / 2, bg.end_time):
        op = bg.unreduced_operator(time)
        local = op.background
        blocks = [fn(local) for fn in funcs]
        errors = ward_blocks(*blocks[:8], bg.k)
        if not all(mp.isfinite(error) for error in errors) or max(errors) > mp.mpf("1e-30"):
            raise ValueError("Vector gauge identity failed along the retuned background")
        no_rad = blocks[:8]
        no_rad[2] -= blocks[8]
        no_rad[7] -= blocks[9]
        omitted = ward_blocks(*no_rad, bg.k)
        if not all(mp.isfinite(error) for error in omitted) or max(omitted) <= mp.mpf("1e-30"):
            raise ValueError("Omitting radiation did not affect the Ward identity")
        u, v = mp.matrix([[1, 0, 1, 0]]), mp.matrix([[0, 1, 0, 1]])
        G, Gd = no_rad[4] - no_rad[2], no_rad[6] - no_rad[7]
        omitted_row = bg.k * u * G - v * Gd
        expected = -bg.k * local[sy["a"]] ** 3 * local[sy["radiation_kappa"]] * local[sy["radiation_rate"]] ** 4 / 8
        if abs(omitted_row[0, 0] - expected) > mp.mpf("1e-30") * max(1, abs(expected)) or max(
            abs(omitted_row[0, i]) for i in (1, 2, 3)
        ) > mp.mpf("1e-30") * max(1, abs(expected)):
            raise ValueError("Radiation omission has an unexpected Ward residual")
        dust_error = abs(local[sy["dust_density"]] * local[sy["a"]] ** 3 - bg.dust_constant)
        radiation_error = abs(local[sy["radiation_rate"]] * local[sy["a"]] - bg.radiation_constant)
        if max(dust_error, radiation_error) > mp.mpf("1e-55"):
            raise ValueError("Background continuity integral changed")
        _, z = bg.values_from_state(bg.state(time))
        rows.append(
            dict(
                time=mp.nstr(time, 45),
                z=mp.nstr(z, 45),
                ward_residuals=[mp.nstr(x, 45) for x in errors],
                omitted_radiation_residuals=[mp.nstr(x, 45) for x in omitted],
                omitted_P=mp.nstr(omitted_row[0, 0], 45),
                expected_omitted_P=mp.nstr(expected, 45),
                dust_integral_error=mp.nstr(dust_error, 45),
                radiation_integral_error=mp.nstr(radiation_error, 45),
                energy_residual=mp.nstr(op.diagnostics["energy_residual"], 45),
                tadpole_residual=mp.nstr(op.diagnostics["tadpole_residual"], 45),
            )
        )
        print("WARD_HISTORY_POINT", mp.nstr(time, 6), flush=True)
    report = dict(
        candidate=0,
        interaction_constant_shift=mp.nstr(shift, 45),
        k=10000,
        points=rows,
        scope="Three times on one short retuned background. Homogeneous radiation pressure is "
        "included; radiation vorticity, anisotropic stress, Boltzmann transfer functions "
        "and a cosmological stability verdict are not provided.",
    )
    Path("vector_ward_history.json").write_text(json.dumps(report, indent=2) + "\n")
