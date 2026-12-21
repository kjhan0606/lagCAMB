"""Propagate a real scalar eigenvector on the changing retuned background."""

import argparse
import json
import sys
from pathlib import Path

import mpmath as mp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
from bimond_history import BackgroundHistory, HistoryDomainError, ScalarHistory, first_order_matrix, gauss_coefficients
from bimond_retuned_fixture import retuned_fixture
from bimond_scalar import ScalarReductionError
from verify_bimond_independent_curvatures import make_action
from verify_bimond_retuned_lapse import reconstruct
from verify_bimond_scalar_history import serialized
from verify_bimond_sq_interaction import reduction


def fastest(op, k):
    # x and dx/d(k*tau) are dimensionless in the specified Fourier convention.
    transform = mp.diag([1] * 7 + [k] * 7)
    matrix = transform**-1 * first_order_matrix(op) * transform / k
    rates, vectors = mp.eig(matrix, left=False, right=True)
    j = max(range(len(rates)), key=lambda i: mp.re(rates[i]))
    rate = mp.re(rates[j])
    vector = vectors[:, j]
    vector /= max(vector, key=abs)
    seed = mp.matrix([mp.re(v) for v in vector])
    seed /= mp.norm(seed)
    err = mp.norm(matrix * seed - rate * seed) / max(1, abs(rate))
    if abs(mp.im(rates[j])) > mp.mpf("1e-38") or not mp.isfinite(err) or err > mp.mpf("1e-35"):
        raise ValueError("Fastest scalar eigenmode is complex or poorly resolved")
    return rate, seed, transform, err


def dust(op, state, k):
    record = reconstruct(op, list(state), k)
    record["twin_proper"] = state[6] - 2 * state[3] - state[4]
    record["twin_count"] = state[6] - 3 * state[0]
    record["shift_diagonal"] = op.blocks["Ay"][0, 0]
    return record


def integrate(bg, seed, transform, initial, steps):
    history = ScalarHistory(bg, steps=steps, stages=4)
    physical = transform * seed
    nodes, weights, *_ = gauss_coefficients(4)
    flux = mp.mpf(0)
    endpoints = []
    for index, step in enumerate(history.steps, start=1):
        for node, weight in zip(nodes, weights, strict=True):
            time = step.start + node * step.width
            op = bg.operator(time)
            state = step.evaluate(time)[0] * physical
            rhs = op.blocks["C"].T * state[7:, :] + op.blocks["E"].T * state[:7, :]
            flux -= bg.k * weight * step.width * (op.auxiliary_inverse * rhs)[0]
        if index % (steps // 4):
            continue
        op = bg.operator(history.endpoint_times[index])
        x = transform**-1 * history.endpoint_matrices[index] * physical
        rec = dust(op, x, bg.k)
        integral = flux - 3 * (x[0] - seed[0])
        diff = rec["delta"] - initial["delta"] - integral
        endpoints.append(
            dict(
                k_tau=bg.k * history.endpoint_times[index],
                norm=mp.norm(x),
                projection=mp.fdot(seed, x),
                ordinary_change=rec["delta"] - initial["delta"],
                continuity_change=integral,
                continuity_error=abs(diff),
                dust=rec,
                state=list(x),
            )
        )
    return dict(
        steps=steps,
        endpoints=endpoints,
        solve_residual=history.maximum_linear_solve_residual,
        dense_defect=history.maximum_dense_defect_relative,
    )


def measure(system, params, interaction, k, reference, prior_run=None):
    span = 4 if prior_run is not None else 2
    bg = BackgroundHistory(
        system,
        params,
        k=k,
        end_time=mp.nstr(mp.mpf(span) / k, 45),
        dps=80,
        degree=24,
        background_tolerance="1e-52",
        on_shell_tolerance="1e-30",
        max_condition="1e40",
        interaction=interaction,
    )
    start = bg.operator(0)
    rate, seed, transform, error = fastest(start, k)
    if k == reference["k"] and abs(rate - mp.mpf(reference["max_real_over_k"])) > mp.mpf("1e-40"):
        raise ValueError("The starting rate differs from the archived spectrum")
    initial = dust(start, seed, k)
    result = dict(
        k=k,
        end=bg.end_time,
        initial=initial,
        seed=list(seed),
        eigen_residual=error,
        rate_over_k=rate,
        frozen_gain=mp.exp(rate * bg.k * bg.end_time),
        runs=[],
    )
    print("START", k, mp.nstr(rate, 12), flush=True)
    try:
        for steps in (2 * span, 4 * span, 8 * span):
            run = integrate(bg, seed, transform, initial, steps)
            last = run["endpoints"][-1]
            if prior_run is not None:
                anchor = next(row for row in prior_run["runs"] if row["steps"] == steps // 2)["endpoints"][-1]
                middle = run["endpoints"][1]
                if abs(middle["k_tau"] - mp.mpf(anchor["k_tau"])) > mp.mpf("1e-35"):
                    raise ValueError("Checkpoint times differ")
                old_state = mp.matrix([mp.mpf(value) for value in anchor["state"]])
                error_at_anchor = mp.norm(mp.matrix(middle["state"]) - old_state) / mp.norm(old_state)
                if not mp.isfinite(error_at_anchor) or error_at_anchor > mp.mpf("1e-8"):
                    raise ValueError(f"Midpoint state disagrees with the archived first interval: {error_at_anchor}")
                run["relative_midpoint_error"] = error_at_anchor
                run["second_interval_gain"] = last["norm"] / middle["norm"]
            if result["runs"]:
                previous = result["runs"][-1]["endpoints"][-1]
                run["relative_step_change"] = (
                    mp.norm(mp.matrix(last["state"]) - mp.matrix(previous["state"])) / last["norm"]
                )
            result["runs"].append(run)
            print("GAIN", k, steps, mp.nstr(last["norm"], 14), mp.nstr(last["continuity_error"], 6), flush=True)
        result["status"] = "integrated"
    except (HistoryDomainError, ScalarReductionError) as exc:
        result.update(status="rejected", reason=str(exc))
    samples = list(bg._operator_cache.values())
    result.update(
        sample_count=len(samples),
        min_kinetic=min(min(mp.eigsy(op.kinetic, eigvals_only=True)) for op in samples),
        max_shift=max(op.blocks["Ay"][0, 0] for op in samples),
        maximum_energy_residual=bg.maximum_constraint,
        maximum_tadpole=bg.maximum_tadpole,
        conditions=bg.maximum_conditions,
    )
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--extend-from", type=Path)
    args = parser.parse_args()
    anchors = None
    if args.extend_from is not None:
        archive = json.loads(args.extend_from.read_text())
        anchors = {row["k"]: row for row in archive["measurements"] if row["status"] == "integrated"}
        if set(anchors) != {10000, 100000, 1000000}:
            raise ValueError("Missing short-interval result")
    prior = json.loads(Path("retuned_spectrum.json").read_text())
    (reference,) = (p for p in prior["spectrum"] if p["k"] == 10000 and p["dps"] == 80)
    system, algebraic = reduction(make_action("scalar", include_matter=True), trace=True)
    order = list(map(str, system.dynamic_fields))
    if not algebraic or order != ["zeta", "phihat", "R_shift", "zetahat", "ellhat", "chi", "D_twin"]:
        raise ValueError("Unexpected scalar basis")
    params, interaction, shift = retuned_fixture(system)
    report = dict(
        fields=order,
        interaction_constant_shift=shift,
        measurements=[],
        scope="One retuned background. Arbitrary linear eigenvector, no primordial normalization.",
    )
    for k in (10000, 100000, 1000000):
        report["measurements"].append(
            measure(system, params, interaction, k, reference, anchors[k] if anchors else None)
        )
        Path("retuned_growth.json").write_text(json.dumps(serialized(report, 45), indent=2) + "\n")


if __name__ == "__main__":
    with mp.workdps(80):
        main()
