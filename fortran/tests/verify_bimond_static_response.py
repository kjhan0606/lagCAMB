"""Frozen high-k static two-source scalar response on one BIMOND background.

This solves only the derivative-principal gravitational action. It is not a
finite-k conserved-source cosmological solution or a nonlinear MOND solver.
"""

import json
import sys
from pathlib import Path

import mpmath as mp
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
from bimond_retuned_fixture import retuned_fixture
from bimond_symbolic import principal_part
from verify_bimond_independent_curvatures import make_action
from verify_bimond_sq_interaction import reduction


def compiler(expr):
    symbols = sorted(expr.free_symbols, key=str)
    fn = sp.lambdify(symbols, expr, modules="mpmath", cse=True)
    return lambda values: fn(*(values[s] for s in symbols))


def relative(value, *scales):
    return mp.norm(value) / max(mp.mpf("1e-70"), *(mp.norm(scale) for scale in scales))


def nonsingular_inverse(matrix, label):
    singular = mp.svd(matrix, compute_uv=False)
    condition = max(singular) / min(singular) if min(singular) > 0 else mp.inf
    if not mp.isfinite(condition) or condition > mp.mpf("1e35"):
        raise ValueError(f"{label} is singular or unresolved: {mp.nstr(condition, 12)}")
    return matrix**-1, condition


with mp.workdps(80):
    system, algebraic = reduction(make_action("scalar", include_matter=True), trace=True)
    if not algebraic:
        raise ValueError("The scalar common-shift background gate failed")
    params, interaction, shift = retuned_fixture(system)
    sy = system.symbols
    background_values = {sy[key]: mp.mpf(value) for key, value in params.items() if key in sy}
    z = system._evaluate("static_response_z", system.z, background_values)
    background_values.update(
        zip((sy[name] for name in ("Mbar", "Mprime", "Msecond", "Mthird", "Mfourth")), interaction.jet(z), strict=True)
    )
    background_values[sy["k"]] = mp.mpf(1000)
    background = system.evaluate(background_values, dps=80, tolerance="1e-30", max_condition="1e40", reduce=False)
    print("STATIC_RESPONSE_BACKGROUND_READY", flush=True)
    action = make_action("scalar", include_matter=False)
    if action.Z0 != system.z:
        raise ValueError("Source and background actions use different interaction arguments")
    phi, S, zeta, ell, phihat, T, zetahat, ellhat = action.fields
    k = sy["k"]
    cosine, sine = sp.symbols("mode_cosine mode_sine", real=True)
    spatial_modes = {
        phi: phi * cosine,
        S: S * sine,
        zeta: zeta * cosine,
        ell: ell * cosine,
        phihat: phihat * cosine,
        T: T * sine,
        zetahat: zetahat * cosine,
        ellhat: ellhat * cosine,
    }
    for field, derivative in zip(action.fields, action.spatial_derivatives, strict=True):
        spatial_modes[derivative] = k * field * cosine if field in (S, T) else -k * field * sine
    spatial_modes.update(dict.fromkeys(action.time_derivatives, sp.S.Zero))
    raw = sp.expand(principal_part(action).subs(spatial_modes, simultaneous=True))
    lagrangian = sp.expand((raw.subs({cosine: 1, sine: 0}) + raw.subs({cosine: 0, sine: 1})) / 2)
    D = sp.hessian(lagrangian, action.fields)
    matrix_fn = compiler(D)
    print("STATIC_RESPONSE_COEFFICIENTS_READY", flush=True)
    # Gauge 1: ordinary shift S=0, ordinary spatial ell=zeta.
    g1 = mp.zeros(8, 6)
    for col, row in enumerate((0, 2, 4, 5, 6, 7)):
        g1[row, col] = 1
    g1[3, 1] = 1
    # Gauge 2: twin shift T=0, twin spatial ellhat=zetahat.
    g2 = mp.zeros(8, 6)
    for col, row in enumerate((0, 1, 2, 3, 4, 6)):
        g2[row, col] = 1
    g2[7, 5] = 1
    # In the interaction-free GR control each sector has independent gauges.
    gg = mp.zeros(8, 4)
    for col, row in enumerate((0, 2, 4, 6)):
        gg[row, col] = 1
    gg[3, 1], gg[7, 3] = 1, 1

    def measure(local, wave, control=False):
        values = dict(local)
        values[sy["k"]] = mp.mpf(wave)
        if control:
            for name in ("Mprime", "Msecond", "trace_curvature", "sq_curvature", "mixed_curvature"):
                values[sy[name]] = mp.mpf(0)
        matrix = matrix_fn(values)
        source = mp.zeros(8, 2)
        # Conserved coordinate masses in the 8*pi*G action units; the
        # factor 1/2 is the real Fourier average. Both sector masses are
        # independently specified, not identified with perturbed velocities.
        source[0, 0], source[4, 1] = mp.mpf("0.5"), values[sy["X"]] / 2
        gauges = (gg,) if control else (g1, g2)
        solved, conditions, errors = [], [], []
        for gauge in gauges:
            reduced = gauge.T * matrix * gauge
            inverse, condition = nonsingular_inverse(reduced, "gauge-reduced static principal matrix")
            response = gauge * inverse * gauge.T * source
            error = relative(matrix * response - source, matrix * response, source)
            if error > mp.mpf("1e-30"):
                raise ValueError("Reconstructed static response failed an unfixed gravitational equation")
            solved.append(response)
            conditions.append(condition)
            errors.append(error)
        if control:
            result = solved[0]
            expected = mp.matrix([[-1 / (2 * values[sy["a"]] * wave**2), 0], [0, -1 / (2 * values[sy["b"]] * wave**2)]])
            actual = mp.matrix([[result[0, 0], result[0, 1]], [result[4, 0], result[4, 1]]])
            error = relative(actual - expected, actual, expected)
            if error > mp.mpf("1e-30"):
                raise ValueError("Two independent GR Poisson normalizations failed")
            return dict(
                wave=wave,
                poisson_error=mp.nstr(error, 45),
                raw_residual=mp.nstr(errors[0], 45),
                condition=mp.nstr(conditions[0], 45),
            )
        n1, n2 = mp.zeros(8, 1), mp.zeros(8, 1)
        n1[3], n1[7] = 1, 1
        n2[1], n2[5] = 1 / values[sy["a"]] ** 2, values[sy["X"]] ** 2 / values[sy["b"]] ** 2
        null_errors = [mp.norm(matrix * n) / max(mp.mpf("1e-70"), mp.norm(matrix) * mp.norm(n)) for n in (n1, n2)]
        if max(null_errors) > mp.mpf("1e-30") or max(
            abs((n.T * source)[i, j]) for n in (n1, n2) for i in range(1) for j in range(2)
        ) > mp.mpf("1e-50"):
            raise ValueError("The expected gauge null/source orthogonality failed")
        singular = sorted(list(mp.svd(matrix, compute_uv=False)), reverse=True)
        numerical_rank = sum(item > singular[0] * mp.mpf("1e-35") for item in singular)
        if numerical_rank != 6:
            raise ValueError(f"Expected exactly two common gauge null directions; rank={numerical_rank}")
        null_basis = mp.matrix([[n1[i], n2[i]] for i in range(8)])
        difference = solved[0] - solved[1]
        nongauge = difference - null_basis * (null_basis.T * null_basis) ** -1 * null_basis.T * difference
        nongauge_error = relative(nongauge, solved[0], solved[1])
        if nongauge_error > mp.mpf("1e-30"):
            raise ValueError("Gauge solutions differ outside the common gauge-null span")
        # Compare gauge-invariant lapse potentials only, not raw shifts.
        potentials = [mp.matrix([[v[0, 0], v[0, 1]], [v[4, 0], v[4, 1]]]) for v in solved]
        gauge_error = relative(potentials[0] - potentials[1], potentials[0], potentials[1])
        if gauge_error > mp.mpf("1e-30"):
            raise ValueError("The lapse response depends on the selected common gauge")
        # The symmetric response is in conjugate variables (phi, X*phihat).
        conjugate = mp.diag([1, values[sy["X"]]]) * potentials[0]
        symmetry = relative(conjugate - conjugate.T, conjugate)
        if symmetry > mp.mpf("1e-30"):
            raise ValueError("Conjugate source-response matrix is not symmetric")
        # For cosine potential modes, the sine-mode coordinate acceleration
        # coefficient is +k*phi/a² (and +k*X²*phihat/b² in the twin sector).
        acceleration = (
            wave * mp.diag([1 / values[sy["a"]] ** 2, values[sy["X"]] ** 2 / values[sy["b"]] ** 2]) * potentials[0]
        )

        def rows(mat):
            return [[mp.nstr(mat[i, j], 45) for j in range(mat.cols)] for i in range(mat.rows)]

        return dict(
            wave=wave,
            lapse_response=rows(potentials[0]),
            scaled_lapse_response=rows(wave**2 * potentials[0]),
            static_coordinate_acceleration_sine_coefficient=rows(acceleration),
            conjugate_response=rows(conjugate),
            gauge_residual=mp.nstr(gauge_error, 45),
            numerical_rank=numerical_rank,
            singular_values=[mp.nstr(item, 45) for item in singular],
            null_to_last_nonzero_ratio=mp.nstr(singular[6] / singular[5], 45),
            gauge_difference_outside_null_span=mp.nstr(nongauge_error, 45),
            conjugate_symmetry_error=mp.nstr(symmetry, 45),
            gauge_null_residuals=[mp.nstr(error, 45) for error in null_errors],
            original_equation_residuals=[mp.nstr(error, 45) for error in errors],
            reduced_conditions=[mp.nstr(condition, 45) for condition in conditions],
        )

    control = measure(background.background, 1000, control=True)
    print("STATIC_RESPONSE_GR_CONTROL", flush=True)
    samples = [measure(background.background, wave) for wave in (100, 1000)]
    report = dict(
        candidate=0,
        interaction_constant_shift=mp.nstr(shift, 45),
        z=mp.nstr(z, 45),
        source_convention="L_source=-(mu*phi+X*muhat*phihat)/2 after real-mode averaging",
        control=control,
        samples=samples,
        scope="One on-shell retuned unequal-FLRW background; static derivative-principal "
        "gravity, independent external coordinate mass perturbations. It omits "
        "finite-k source conservation, matter evolution and the nonlinear MOND "
        "transition, so is not a transfer function or lagRamses matching proof.",
    )
    Path("static_response.json").write_text(json.dumps(report, indent=2) + "\n")
