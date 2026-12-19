"""Short constrained vector histories on one evolving BIMOND background."""

import json
import platform
import sys
from pathlib import Path

import mpmath as mp
import sympy as sp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
from bimond_history import BackgroundHistory, CollocationStep, gauss_coefficients
from bimond_vector_evolution import bordered_vector_operator, vector_routhian
from verify_bimond_independent_curvatures import make_action
from verify_bimond_sq_interaction import reduction


def compiler(expr):
    symbols = sorted(expr.free_symbols, key=str)
    fn = sp.lambdify(symbols, expr, modules="mpmath", cse=True)
    return lambda values: fn(*(values[symbol] for symbol in symbols))


def relative(left, right):
    return mp.norm(left - right) / max(1, mp.norm(left), mp.norm(right))


def number(value):
    if not mp.isfinite(value):
        raise ValueError("Nonfinite vector history diagnostic")
    return mp.nstr(value, 40)


with mp.workdps(80):
    valid = ("--retuned-growth", "--refine-original", "--graded-original", "--reference-original")
    if len(sys.argv) > 2 or (len(sys.argv) == 2 and sys.argv[1] not in valid):
        raise ValueError(f"Expected no arguments or one of {valid}")
    retuned = len(sys.argv) == 2 and sys.argv[1] == "--retuned-growth"
    refine_original = len(sys.argv) == 2 and sys.argv[1] == "--refine-original"
    graded_original = len(sys.argv) == 2 and sys.argv[1] == "--graded-original"
    system, ok = reduction(make_action("scalar", include_matter=True), trace=True)
    if not ok:
        raise ValueError("Scalar background auxiliary gate failed")
    if retuned:
        from bimond_retuned_fixture import retuned_fixture

        params, interaction, shift = retuned_fixture(system)
    else:
        params = json.loads(Path("case_01.json").read_text())["parameters"]
        interaction, shift = None, mp.mpf(0)
    vector = vector_routhian(make_action("vector"), system)
    Bddot, Ddot = vector.bordered_derivatives(system)
    expressions = (vector.kinetic, vector.mixed, vector.potential, vector.kinetic_dot, vector.mixed_dot, Bddot, Ddot)
    functions = [compiler(expr) for expr in expressions]
    background = BackgroundHistory(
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
    source = mp.matrix([0, 0, 0]) if retuned else mp.matrix([0, mp.mpf("0.0000003"), mp.mpf("-0.0000002")])
    nodes, weights, tableau, polynomials, integrated = gauss_coefficients(3)
    cache = {}

    def point(time):
        if time not in cache:
            local = background.unreduced_operator(time).background
            blocks = [function(local) for function in functions]
            matrix, constraint, diagnostics = bordered_vector_operator(*blocks, source, max_condition="1e40")
            cache[time] = (matrix, constraint, diagnostics, blocks)
        return cache[time]

    initial_matrix, initial_constraint, _, _ = point(mp.mpf(0))
    if retuned:
        reference = json.loads(Path("reference_vector.json").read_text())
        if not reference.get("retuned") or reference["candidate"] != 0:
            raise ValueError("Reference is not the retuned candidate-0 vector result")
        (wave,) = (row for row in reference["principal_frozen_coefficients"] if row["k"] == 10000)
        (mode,) = wave["growing_modes"]
        rate = mp.mpf(10000) * mp.mpf(mode["rate_over_k"])
        amplitude = mp.mpf("0.0001")
        q0 = amplitude * mp.mpf(mode["gauge_invariant_Q_minus_P"])
        r0 = amplitude * mp.mpf(mode["gauge_invariant_S_minus_T"])
        initial = mp.matrix([q0, r0, rate * q0, rate * r0, 0, 1])
    else:
        initial = mp.matrix([mp.mpf("0.0001"), mp.mpf("-0.0001"), mp.mpf("0.0002"), mp.mpf("-0.0001"), 0, 1])
    shift_coefficient = initial_constraint[0, 4]
    if abs(shift_coefficient) <= mp.mpf("1e-40") * max(1, mp.norm(initial_constraint)):
        raise ValueError("Cannot construct the initial common shift reliably")
    initial[4] = -(initial_constraint * initial)[0] / shift_coefficient
    if abs((initial_constraint * initial)[0]) > mp.mpf("1e-30"):
        raise ValueError("Initial vector constraint is not satisfied")

    if sys.argv[1:] == ["--reference-original"]:
        from bimond_vector_reference import integrate_reference

        integrate_reference(point, initial, background.end_time, source)
        sys.exit(0)

    def constraint_error(constraint, state):
        absolute = abs((constraint * state)[0])
        scale = max(1, sum(abs(constraint[0, j] * state[j]) for j in range(state.rows)))
        return absolute, absolute / scale

    def evolve(steps):
        state = initial.copy()
        endpoint_states = [state.copy()]
        max_stage = max_endpoint = max_dense = max_dense_constraint = max_linear = max_condition = mp.mpf(0)
        max_absolute_stage = max_absolute_endpoint = max_absolute_dense = mp.mpf(0)
        max_original = mp.mpf(0)
        intervals = []
        for index in range(steps):
            print(f"VECTOR_HISTORY steps={steps} step={index + 1}/{steps}", flush=True)
            if graded_original:
                start = background.end_time * (mp.mpf(index) / steps) ** 2
                end = background.end_time * (mp.mpf(index + 1) / steps) ** 2
            else:
                start = background.end_time * index / steps
                end = background.end_time * (index + 1) / steps
            width = end - start
            times = [start + node * width for node in nodes]
            points = [point(t) for t in times]
            block, right = mp.eye(18), mp.zeros(18, 1)
            for i in range(3):
                right[6 * i : 6 * (i + 1), :] = state
                for j in range(3):
                    block[6 * i : 6 * (i + 1), 6 * j : 6 * (j + 1)] -= width * tableau[i, j] * points[j][0]
            stages = mp.lu_solve(block, right)
            linear = mp.norm(block * stages - right) / max(1, mp.norm(right), mp.norm(block) * mp.norm(stages))
            max_linear = max(max_linear, linear)
            if linear > mp.mpf("1e-30"):
                raise ValueError("Vector collocation solve failed its linear residual gate")
            derivatives = [points[i][0] * stages[6 * i : 6 * (i + 1), :] for i in range(3)]
            step = CollocationStep(start, width, state.copy(), derivatives, polynomials, integrated)
            interval_stage = interval_original = interval_dense = interval_dense_constraint = mp.mpf(0)
            for i, weight in enumerate(weights):
                y = stages[6 * i : 6 * (i + 1), :]
                absolute, scaled = constraint_error(points[i][1], y)
                max_stage, max_absolute_stage = max(max_stage, scaled), max(max_absolute_stage, absolute)
                interval_stage = max(interval_stage, scaled)
                max_condition = max(max_condition, points[i][2]["bordered_condition"])
                K, B, D, Kd, Bd, _, _ = points[i][3]
                position = mp.matrix([y[0], y[4], y[1]])
                velocity = mp.matrix([y[2], derivatives[i][4], y[3]])
                acceleration = mp.matrix([derivatives[i][2], 0, derivatives[i][3]])
                inertia = K * acceleration
                rate = (Kd + B - B.T) * velocity
                field = (Bd - D) * position
                original = mp.norm(inertia + rate + field - source) / max(
                    1, mp.norm(inertia), mp.norm(rate), mp.norm(field), mp.norm(source)
                )
                max_original = max(max_original, original)
                interval_original = max(interval_original, original)
                state += width * weight * derivatives[i]
            absolute, scaled = constraint_error(point(end)[1], state)
            max_endpoint, max_absolute_endpoint = max(max_endpoint, scaled), max(max_absolute_endpoint, absolute)
            endpoint_states.append(state.copy())
            # Three-stage Gauss includes the midpoint; use off-node points.
            component_defects = mp.zeros(6, 1)
            for fraction in (mp.mpf("0.25"), mp.mpf("0.75")):
                probe = start + width * fraction
                dense_state, dense_derivative = step.evaluate(probe)
                dense_point = point(probe)
                defect = relative(dense_derivative, dense_point[0] * dense_state)
                dense_rhs = dense_point[0] * dense_state
                for component in range(6):
                    den = max(1, abs(dense_derivative[component]), abs(dense_rhs[component]))
                    component_defects[component] = max(
                        component_defects[component], abs(dense_derivative[component] - dense_rhs[component]) / den
                    )
                max_dense = max(max_dense, defect)
                interval_dense = max(interval_dense, defect)
                absolute, scaled = constraint_error(dense_point[1], dense_state)
                max_dense_constraint = max(max_dense_constraint, scaled)
                interval_dense_constraint = max(interval_dense_constraint, scaled)
                max_absolute_dense = max(max_absolute_dense, absolute)
            midpoint = point(start + width / 2)
            Kmid, Bmid, Dmid, Kdmid, Bdmid, _, _ = midpoint[3]
            algebraic = (Bdmid - Dmid)[1, 1]
            matrix_change = relative(point(start)[0], point(end)[0])
            intervals.append(
                dict(
                    start=start,
                    end=end,
                    max_stage_constraint=interval_stage,
                    max_original_equation_residual=interval_original,
                    max_dense_defect=interval_dense,
                    max_dense_constraint=interval_dense_constraint,
                    dense_component_defects=list(component_defects),
                    matrix_relative_change=matrix_change,
                    common_shift_coefficient=algebraic,
                    bordered_condition=midpoint[2]["bordered_condition"],
                )
            )
        return dict(
            steps=steps,
            max_stage_constraint=max_stage,
            max_endpoint_constraint=max_endpoint,
            max_original_equation_residual=max_original,
            max_dense_defect=max_dense,
            max_dense_constraint=max_dense_constraint,
            max_absolute_stage_constraint=max_absolute_stage,
            max_absolute_endpoint_constraint=max_absolute_endpoint,
            max_absolute_dense_constraint=max_absolute_dense,
            max_linear_residual=max_linear,
            max_stage_bordered_condition=max_condition,
            endpoint_states=endpoint_states,
            intervals=intervals,
        )

    histories = []
    for steps in (8, 16, 32) if refine_original or graded_original else (2, 4, 8):
        result = evolve(steps)
        if refine_original and steps == 8:
            prior_path = Path("fortran/tests/bimond_validation_2026-11-07/vector_history_1781597/vector_history.json")
            prior = json.loads(prior_path.read_text())
            (old,) = (item for item in prior["histories"] if item["steps"] == 8)
            if prior["candidate"] != 1 or len(old["endpoint_states"]) != len(result["endpoint_states"]):
                raise ValueError("Archived original 8-step trajectory does not match this fixture")
            differences = [
                relative(mp.matrix([mp.mpf(v) for v in before]), after)
                for before, after in zip(old["endpoint_states"], result["endpoint_states"], strict=True)
            ]
            result["previous_8_step_endpoint_max_error"] = max(differences)
            if max(differences) > mp.mpf("1e-30"):
                raise ValueError("Refined run does not reproduce the archived 8-step trajectory")
        snapshot = dict(result)
        snapshot["endpoint_states"] = [list(state) for state in result["endpoint_states"]]
        Path(f"vector_history_steps_{steps}.json").write_text(
            json.dumps(snapshot, default=number, indent=2, allow_nan=False) + "\n"
        )
        histories.append(result)
        print(f"VECTOR_HISTORY_COMPLETED steps={steps}", flush=True)

    def scaled_state(state):
        return mp.matrix([state[0], state[1], state[2] / 10000, state[3] / 10000, state[4]])

    refinements = []
    for coarse, fine in zip(histories, histories[1:], strict=False):
        pairs = list(zip(coarse["endpoint_states"], fine["endpoint_states"][::2], strict=True))
        changes = [relative(a, b) for a, b in pairs]
        scaled_changes = []
        for left, right in pairs:
            a, b = scaled_state(left), scaled_state(right)
            scaled_changes.append(mp.norm(a - b) / max(mp.mpf("1e-70"), mp.norm(a), mp.norm(b)))
        refinements.append(
            dict(
                coarse_steps=coarse["steps"],
                fine_steps=fine["steps"],
                common_endpoint_changes=changes,
                scaled_vector_state_changes=scaled_changes,
            )
        )
    for result in histories:
        result["endpoint_states"] = [list(state) for state in result["endpoint_states"]]
    uniform_comparison = None
    if graded_original:
        uniform_path = Path(
            "fortran/tests/bimond_validation_2026-11-07/vector_history_refined_1782216/vector_history.json"
        )
        uniform = json.loads(uniform_path.read_text())
        if uniform["candidate"] != 1 or uniform["retuned"] or uniform["end"] != "0.00001":
            raise ValueError("Uniform reference is not the expected sourced fixture")
        (ref,) = (row for row in uniform["histories"] if row["steps"] == 32)
        uniform_comparison = []
        for result in histories:
            steps = result["steps"]
            samples = []
            for i, state in enumerate(result["endpoint_states"]):
                numerator = i * i * 32
                if numerator % (steps * steps):
                    continue
                j = numerator // (steps * steps)
                expected = mp.matrix([mp.mpf(v) for v in ref["endpoint_states"][j]])
                actual = mp.matrix(state)
                a, b = scaled_state(actual), scaled_state(expected)
                samples.append(
                    dict(
                        graded_index=i,
                        uniform_index=j,
                        relative_change=relative(actual, expected),
                        scaled_state_change=mp.norm(a - b) / max(mp.mpf("1e-70"), mp.norm(a), mp.norm(b)),
                    )
                )
            uniform_comparison.append(dict(steps=steps, common_endpoints=samples))
    frozen_endpoint = mp.expm(initial_matrix * background.end_time) * initial
    growth = None
    if retuned:

        def relative_metric_norm(state):
            return mp.sqrt(state[0] ** 2 + state[1] ** 2)

        growth = dict(
            initial_norm=relative_metric_norm(initial),
            final_norms=[relative_metric_norm(result["endpoint_states"][-1]) for result in histories],
            measured_norm_ratios=[
                relative_metric_norm(result["endpoint_states"][-1]) / relative_metric_norm(initial)
                for result in histories
            ],
            frozen_coefficient_ratio=mp.exp(rate * background.end_time),
            initial_rate_over_k=rate / 10000,
            note="The actual finite-k constrained initial shift is reconstructed; the frozen "
            "principal mode supplies relative metric positions and velocities only.",
        )
    report = dict(
        candidate=0 if retuned else 1,
        retuned=retuned,
        refine_original=refine_original,
        time_mesh="quadratic" if graded_original else "uniform",
        uniform_comparison=uniform_comparison,
        frozen_matrix_endpoint_difference=relative(mp.matrix(histories[-1]["endpoint_states"][-1]), frozen_endpoint),
        interaction_constant_shift=shift,
        k=10000,
        end=background.end_time,
        sources=list(source),
        growth=growth,
        initial=list(initial),
        histories=histories,
        refinements=refinements,
        runtime={"python": platform.python_version(), "mpmath": mp.__version__, "sympy": sp.__version__},
        background_energy_residual=background.maximum_constraint,
        background_tadpole_residual=background.maximum_tadpole,
        scope="One small vector state on a short background interval. "
        "No primordial modes, full radiation sector, or transfer functions.",
    )
    Path("vector_history.json").write_text(json.dumps(report, default=number, indent=2, allow_nan=False) + "\n")
