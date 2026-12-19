"""Local time evolution of initially stationary dust currents in the extended BIMOND system."""

import json
from pathlib import Path

import mpmath as mp
import sympy as sp
from bimond_history import BackgroundHistory, ScalarHistory, gauss_coefficients, shift_and_rate
from verify_bimond_combined_argument import initial_values
from verify_bimond_fixed_spectrum import quiet_subspace
from verify_bimond_independent_curvatures import fixture_prepare, make_action, validate_corrections
from verify_bimond_scalar_history import serialized
from verify_bimond_sq_interaction import GEOMETRIES, reduction

K = 10000
END = "0.00001"


def evolve(background, initial, steps):
    history = ScalarHistory(background, steps=steps, stages=4)
    n = initial.rows // 2
    nodes, weights, *_ = gauss_coefficients(history.stage_count)
    # The archived velocity components are derivatives in kt, while the
    # fundamental matrix acts on derivatives in tau.
    seed = initial.copy()
    seed[n:, :] *= K
    flux = mp.mpf(0)
    for step in history.steps:
        for node, weight in zip(nodes, weights, strict=True):
            time = step.start + node * step.width
            basis, _ = step.evaluate(time)
            shift, _ = shift_and_rate(background.operator(time), basis)
            flux += K * weight * step.width * (shift * seed)[0]
    state = history.endpoint_matrices[-1] * seed
    state[n:, :] /= K
    names = list(map(str, background.system.dynamic_fields))
    volume = 3 * (state[names.index("zeta")] - initial[names.index("zeta")])
    op = background.operator(background.end_time)
    rows, _ = quiet_subspace(op, K)
    return dict(
        state=list(state),
        final_rates=list(rows * state),
        integrated_shift=flux,
        volume_change=volume,
        ordinary_contrast_change=flux - volume,
        solve_residual=history.maximum_linear_solve_residual,
        dense_defect=history.maximum_dense_defect_relative,
    )


def run_case(action, system, row, frozen):
    assert all(row[k] == frozen[k] for k in ("geometry", "trace", "branch", "sq", "root"))
    assert frozen["state_fields"] == list(map(str, system.dynamic_fields))
    (point,) = (p for p in frozen["spectrum"] if p["k"] == K)
    (test,) = (p["excitation"] for p in point["projections"] if "excitation" in p)
    assert test["status"] == "resolved"
    initial = mp.matrix([mp.mpf(x) for x in test["initial_state"]])
    cases, _ = initial_values(
        system,
        GEOMETRIES[row["geometry"]],
        sp.Rational(row["trace"]),
        sp.Rational(row["sq"]),
        row["branch"],
        prepare=fixture_prepare(action, row["weights"]),
    )
    (values,) = (v for root, v, density in cases if root == row["root"] and density > 0)
    params = {str(key): mp.nstr(value, 85) for key, value in values.items() if not str(key).startswith("M")}
    bg = BackgroundHistory(
        system,
        params,
        k=K,
        end_time=END,
        dps=70,
        degree=18,
        background_tolerance="1e-48",
        on_shell_tolerance="1e-30",
        max_condition="1e40",
    )
    op = bg.operator(0)
    rows, _ = quiet_subspace(op, K)
    leakage = mp.norm(rows * initial) / mp.norm(rows)
    assert leakage < mp.mpf("1e-38")
    minimum = min(mp.eigsy(op.kinetic, eigvals_only=True))
    assert abs(minimum / mp.mpf(point["min_kinetic"]) - 1) < mp.mpf("1e-25")
    coarse = evolve(bg, initial, 1)
    fine = evolve(bg, initial, 2)
    final = bg.operator(bg.end_time)
    for key, value in bg.constants.items():
        assert final.background[system.symbols[key]] == value
    difference = abs(fine["ordinary_contrast_change"] - coarse["ordinary_contrast_change"])
    return dict(
        parameters=params,
        initial_leakage=leakage,
        coarse=coarse,
        fine=fine,
        absolute_difference=difference,
        final_background=list(bg.state(bg.end_time)),
        min_kinetic_final=min(mp.eigsy(final.kinetic, eigvals_only=True)),
        max_energy_residual=bg.maximum_constraint,
        max_tadpole_residual=bg.maximum_tadpole,
        max_conditions=bg.maximum_conditions,
    )


def main():
    rows = [r for r in json.loads(Path("fixed_jet.json").read_text()) if r["status"] == "candidate"]
    priors = json.loads(Path("prior.json").read_text())
    assert len(rows) == len(priors) == 12
    action = make_action("scalar", include_matter=True)
    validate_corrections(action)
    system, algebraic = reduction(action, trace=True)
    assert algebraic
    print("EVOLVING_DUST_REDUCTION_CHECKED", flush=True)
    for i, (row, prior) in enumerate(zip(rows, priors, strict=True)):
        result = run_case(action, system, row, prior)
        result.update(candidate=i, k=K, end_time=END)
        Path(f"case_{i:02d}.json").write_text(json.dumps(serialized(result, 45), indent=2) + "\n")
        print(
            i,
            mp.nstr(result["fine"]["ordinary_contrast_change"], 10),
            mp.nstr(result["absolute_difference"], 5),
            flush=True,
        )


if __name__ == "__main__":
    with mp.workdps(90):
        main()
