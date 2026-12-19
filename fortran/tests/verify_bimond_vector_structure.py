"""Inspect gravitational vector constraints for an extended BIMOND fixture.

This diagnostic fixes one common spatial gauge and computes the finite-k
quadratic gravitational matrices. It excludes matter vorticity and does not
classify physical modes or establish stability.
"""

import json
import sys
from pathlib import Path

import mpmath as mp
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
from bimond_history import SignedRationalInteraction
from bimond_symbolic import principal_part, quadratic_action


def numeric(expression, supplied):
    symbols = sorted(expression.free_symbols, key=str)
    missing = [str(symbol) for symbol in symbols if str(symbol) not in supplied]
    if missing:
        raise ValueError(f"Missing vector coefficients: {missing}")
    function = sp.lambdify(symbols, expression, modules="mpmath", cse=True)
    return function(*(supplied[str(symbol)] for symbol in symbols))


def matrix_rows(matrix):
    return [[mp.nstr(matrix[i, j], 45) for j in range(matrix.cols)] for i in range(matrix.rows)]


with mp.workdps(80):
    candidate = int(sys.argv[1]) if len(sys.argv) > 1 else 1
    retuned = len(sys.argv) == 3 and sys.argv[2] == "--retuned"
    if candidate not in (0, 1) or len(sys.argv) > 3 or (len(sys.argv) == 3 and not retuned):
        raise ValueError("Select archived candidate 0 or 1, optionally followed by --retuned")
    if retuned and candidate != 0:
        raise ValueError("Only the positive-density retuned candidate 0 is admitted")
    params = json.loads(Path(f"case_{candidate:02d}.json").read_text())["parameters"]
    values = {key: mp.mpf(value) for key, value in params.items()}
    action = quadratic_action(
        "vector", trace_interaction=True, sq_interaction=True, combined_argument=True, independent_curvatures=True
    )
    if sp.expand(action.Z1) != 0 or sp.expand(action.lagrangian1) != 0:
        raise ValueError("The transverse first-order action did not vanish")
    invariant_weights = ("trace_weight", "sq_weight")
    first_order_zero = {
        weight: sp.expand(sp.diff(action.Z1, action.symbols[weight])) == 0 for weight in invariant_weights
    }
    if not all(first_order_zero.values()):
        raise ValueError("A transverse invariant has a nonzero first-order variation")
    z = numeric(action.Z0, values)
    offsets = {}
    for weight, centre in (("trace_weight", "trace_centre"), ("sq_weight", "sq_centre")):
        invariant = numeric(sp.diff(action.Z0, action.symbols[weight]), values)
        difference = invariant - values[centre]
        if abs(difference) > mp.mpf("1e-65") * max(1, abs(invariant)):
            raise ValueError(f"The initial {centre} is not anchored to its invariant")
        offsets[centre] = mp.nstr(difference, 45)
    shift = mp.mpf(0)
    if retuned:
        s, q = values["trace_centre"], values["sq_centre"]
        hs, hq, hm = (values[name] for name in ("trace_curvature", "sq_curvature", "mixed_curvature"))
        shift = -(hs * s**2 + hq * q**2 + 2 * hm * s * q) / 2
        prior = json.loads(Path("retuned_background.json").read_text())["records"][candidate]
        if prior["status"] != "local_scalar_operator_evaluated" or abs(shift - mp.mpf(prior["shift"])) > mp.mpf(
            "1e-42"
        ):
            raise ValueError("Retuned shift does not agree with the archived positive-density background")
    for name, value in zip(
        ("Mbar", "Mprime", "Msecond"), SignedRationalInteraction(m0=mp.nstr(shift, 85)).jet(z)[:3], strict=True
    ):
        values[name] = value
    values["k"] = mp.mpf(10000)
    P, S, Q, T = action.fields
    Pd, Sd, Qd, Td = action.time_derivatives
    Pz, Sz, Qz, Tz = action.spatial_derivatives
    k = sp.Symbol("k", positive=True)
    cosine, sine = sp.symbols("mode_cosine mode_sine", real=True)
    fourier = {
        P: 0,
        Pd: 0,
        Pz: 0,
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

    def average(expression, modes=fourier):
        unaveraged = sp.expand(expression.subs(modes, simultaneous=True))
        return sp.expand((unaveraged.subs({cosine: 1, sine: 0}) + unaveraged.subs({cosine: 0, sine: 1})) / 2)

    lagrangian = average(action.lagrangian2)
    q, dq = (Q, S, T), (Qd, Sd, Td)
    if sp.Poly(lagrangian, *(q + dq)).total_degree() != 2:
        raise ValueError("Vector action is not quadratic in the perturbations")
    kinetic_symbolic = sp.hessian(lagrangian, dq)
    mixed_symbolic = sp.Matrix([[sp.diff(lagrangian, v, x) for x in q] for v in dq])
    potential_symbolic = sp.hessian(lagrangian, q)
    kinetic = numeric(kinetic_symbolic, values)
    mixed = numeric(mixed_symbolic, values)
    potential = numeric(potential_symbolic, values)
    if mp.norm(kinetic - kinetic.T) > mp.mpf("1e-65") * max(1, mp.norm(kinetic)):
        raise ValueError("Vector velocity Hessian is not symmetric")
    singular = mp.svd(kinetic, compute_uv=False)
    scale = max(singular)
    cutoff = max(mp.mpf("1e-65"), scale * mp.mpf("1e-40"))
    eigenvalues = mp.eigsy(kinetic, eigvals_only=True)
    # Change (Q,S,T) to (Q,S,R) with R=S-T. The common shift S is
    # algebraic only if its velocity Hessian row and self-mixed term
    # vanish identically. The latter avoids an uncomputed time derivative.
    change = sp.Matrix([[1, 0, 0], [0, 1, 0], [0, 1, -1]])
    k_new = sp.expand(change.T * kinetic_symbolic * change)
    b_new = sp.expand(change.T * mixed_symbolic * change)
    d_new = sp.expand(change.T * potential_symbolic * change)
    common_kinetic_zero = all(sp.expand(k_new[1, i]) == 0 for i in range(3))
    common_mixed_self_zero = sp.expand(b_new[1, 1]) == 0
    if not common_kinetic_zero or not common_mixed_self_zero:
        raise ValueError("The common-shift algebraic assumptions do not hold identically")
    k_eval, b_eval, d_eval = (numeric(expr, values) for expr in (k_new, b_new, d_new))
    dynamic = (0, 2)
    shift_coefficient = d_eval[1, 1]
    if abs(shift_coefficient) <= mp.mpf("1e-65"):
        raise ValueError("The common shift cannot be eliminated on this background")
    coupling = mp.matrix([b_eval[i, 1] - b_eval[1, i] for i in dynamic])
    bare = mp.matrix([[k_eval[i, j] for j in dynamic] for i in dynamic])
    reduced = bare - coupling * coupling.T / shift_coefficient
    reduced_eigenvalues = mp.eigsy(reduced, eigvals_only=True)
    # Freeze background coefficients and retain only terms with two
    # perturbation derivatives. This is a local principal-symbol diagnostic,
    # not the finite-frequency evolution on a time-dependent background.
    principal = average(principal_part(action))
    kp = change.T * sp.hessian(principal, dq) * change
    bp = change.T * sp.Matrix([[sp.diff(principal, v, x) for x in q] for v in dq]) * change
    dp = change.T * sp.hessian(principal, q) * change
    if any(sp.expand(kp[1, i]) != 0 for i in range(3)) or sp.expand(bp[1, 1]) != 0:
        raise ValueError("Principal common shift is not algebraic")
    unfixed_modes = dict(fourier)
    unfixed_modes.update({P: P * cosine, Pd: Pd * cosine, Pz: -k * P * sine})
    unfixed = average(principal_part(action), unfixed_modes)
    full_q, full_dq = (P, S, Q, T), (Pd, Sd, Qd, Td)
    full_k = sp.hessian(unfixed, full_dq)
    full_b = sp.Matrix([[sp.diff(unfixed, v, x) for x in full_q] for v in full_dq])
    full_d = sp.hessian(unfixed, full_q)
    roots = []
    for wave in (1000, 10000):
        values["k"] = mp.mpf(wave)
        km, bm, dm = (numeric(expr, values) for expr in (kp, bp, dp))
        a = dm[1, 1]
        if abs(a) <= mp.mpf("1e-65"):
            raise ValueError("Principal common-shift constraint is singular")
        c = mp.matrix([bm[i, 1] - bm[1, i] for i in dynamic])
        e = mp.matrix([dm[i, 1] for i in dynamic])
        kr = mp.matrix([[km[i, j] for j in dynamic] for i in dynamic]) - c * c.T / a
        br = mp.matrix([[bm[i, j] for j in dynamic] for i in dynamic]) - c * e.T / a
        dr = mp.matrix([[dm[i, j] for j in dynamic] for i in dynamic]) - e * e.T / a
        gyro = br - br.T
        p4 = mp.det(kr)
        p2 = (
            -(kr[0, 0] * dr[1, 1] + dr[0, 0] * kr[1, 1] - kr[0, 1] * dr[1, 0] - dr[0, 1] * kr[1, 0])
            - gyro[0, 1] * gyro[1, 0]
        )
        p0 = mp.det(dr)
        if abs(p4) <= mp.mpf("1e-65"):
            raise ValueError("Principal reduced kinetic form is singular")
        for trial in (mp.mpf(0), mp.mpf(wave) / 3, mp.mpf(wave)):
            actual = mp.det(kr * trial**2 + gyro * trial - dr)
            expected = p4 * trial**4 + p2 * trial**2 + p0
            if abs(actual - expected) > mp.mpf("1e-60") * max(1, abs(actual), abs(expected)):
                raise ValueError("Principal characteristic polynomial mismatch")
            full = mp.det(km * trial**2 + (bm - bm.T) * trial - dm)
            if abs(full + a * actual) > mp.mpf("1e-60") * max(1, abs(full), abs(a * actual)):
                raise ValueError("Full and shift-reduced vector determinants disagree")
        discriminant = p2**2 - 4 * p4 * p0
        squared_rates = [(-p2 + sign * mp.sqrt(discriminant)) / (2 * p4 * wave**2) for sign in (1, -1)]
        fk, fb, fd = (numeric(expr, values) for expr in (full_k, full_b, full_d))
        gauge_checks = []
        for trial in (mp.mpf(0), mp.mpf(wave) / 3, mp.mpf(wave)):
            raw = fk * trial**2 + (fb - fb.T) * trial - fd
            gauge = mp.matrix([wave, trial, wave, trial])
            error = mp.norm(raw * gauge) / max(1, mp.norm(raw) * mp.norm(gauge))
            if error > mp.mpf("1e-60"):
                raise ValueError("Unfixed vector principal equations fail the common gauge identity")
            gauge_checks.append(mp.nstr(error, 45))
        growing = [x for x in squared_rates if mp.im(x) == 0 and mp.re(x) > 0]
        mode_checks = []
        for squared in growing:
            rate = mp.sqrt(squared) * wave
            reduced_matrix = kr * rate**2 + gyro * rate - dr
            row = max(range(2), key=lambda i: mp.norm(reduced_matrix[i, :]))
            physical = mp.matrix([-reduced_matrix[row, 1], reduced_matrix[row, 0]])
            if mp.norm(physical) == 0:
                raise ValueError("Could not reconstruct a vector eigenmode")
            physical /= mp.norm(physical)
            common_shift = ((-c.T * rate - e.T) * physical)[0] / a
            Qmode, Rmode = physical[0], physical[1]
            mode = mp.matrix([0, common_shift, Qmode, common_shift - Rmode])
            raw = fk * rate**2 + (fb - fb.T) * rate - fd
            scale = max(1, mp.norm(raw) * mp.norm(mode))
            error, omitted = mp.norm(raw * mode) / scale, abs((raw * mode)[0]) / scale
            if error > mp.mpf("1e-55"):
                raise ValueError("Growing vector mode fails the unfixed principal equations")
            mode_checks.append(
                dict(
                    rate_over_k=mp.nstr(rate / wave, 45),
                    full_residual=mp.nstr(error, 45),
                    omitted_P_residual=mp.nstr(omitted, 45),
                    gauge_invariant_Q_minus_P=mp.nstr(Qmode, 45),
                    gauge_invariant_S_minus_T=mp.nstr(Rmode, 45),
                )
            )
        roots.append(
            dict(
                k=wave,
                reduced_kinetic=matrix_rows(kr),
                unfixed_gauge_residuals=gauge_checks,
                growing_modes=mode_checks,
                scaled_squared_rates=[
                    dict(real=mp.nstr(mp.re(x), 45), imag=mp.nstr(mp.im(x), 45)) for x in squared_rates
                ],
            )
        )
    report = dict(
        candidate=candidate,
        retuned=retuned,
        interaction_constant_shift=mp.nstr(shift, 45),
        time="0",
        k="10000",
        z=mp.nstr(z, 45),
        supplementary_centre_offsets=offsets,
        supplementary_first_order_zero=first_order_zero,
        variables=["Q", "S", "T"],
        gauge="P=0",
        kinetic=matrix_rows(kinetic),
        mixed=matrix_rows(mixed),
        potential=matrix_rows(potential),
        kinetic_eigenvalues=[mp.nstr(x, 45) for x in eigenvalues],
        kinetic_singular_values=[mp.nstr(x, 45) for x in singular],
        rank_cutoff=mp.nstr(cutoff, 45),
        numerical_rank=sum(x > cutoff for x in singular),
        shift_velocity_block=matrix_rows(kinetic[1:, 1:]),
        common_shift_kinetic_zero=common_kinetic_zero,
        common_shift_self_mixed_zero=common_mixed_self_zero,
        shift_coefficient=mp.nstr(shift_coefficient, 45),
        reduced_variables=["Q", "R=S-T"],
        reduced_kinetic=matrix_rows(reduced),
        reduced_kinetic_eigenvalues=[mp.nstr(x, 45) for x in reduced_eigenvalues],
        principal_frozen_coefficients=roots,
        scope="Gauge-fixed gravitational action only. Matter vorticity and physical constraint reduction are absent.",
    )
    reference = Path("reference_vector.json")
    if candidate == 0 and reference.is_file():
        prior = json.loads(reference.read_text())
        assert prior["candidate"] == (0 if retuned else 1)
        differences = []
        for actual, expected in zip(roots, prior["principal_frozen_coefficients"], strict=True):
            assert actual["k"] == expected["k"]
            for a, b in zip(actual["scaled_squared_rates"], expected["scaled_squared_rates"], strict=True):
                delta = mp.mpc(a["real"], a["imag"]) - mp.mpc(b["real"], b["imag"])
                differences.append(abs(delta))
        max_difference = max(differences)
        if max_difference > mp.mpf("1e-40"):
            raise ValueError("Candidates 0 and 1 disagree in their initial principal roots")
        key = (
            "maximum_absolute_root_difference_from_reference"
            if retuned
            else "maximum_absolute_root_difference_from_candidate_1"
        )
        report[key] = mp.nstr(max_difference, 45)
    Path("vector_structure.json").write_text(json.dumps(report, indent=2) + "\n")
