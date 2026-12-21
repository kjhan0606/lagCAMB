"""Evolve the common spatial dilation over the same background interval at two wavelengths."""

import json
import sys
from pathlib import Path

import mpmath as mp

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "camb"))
from bimond_history import BackgroundHistory, ScalarHistory, gauss_coefficients
from bimond_retuned_fixture import retuned_fixture
from verify_bimond_independent_curvatures import make_action
from verify_bimond_retuned_lapse import reconstruct
from verify_bimond_scalar_history import serialized
from verify_bimond_sq_interaction import reduction


def measure(bg, time, state):
    op = bg.operator(time)
    sy = bg.system.symbols
    p, rate = state[:7, :], state[7:, :]
    dust = reconstruct(op, list(p) + list(rate / bg.k), bg.k)
    rec = op.reconstruct(p, rate)
    shift = rec.raw_position[bg.system.auxiliary_indices[0]]
    U, V = (op.background[sy[key]] for key in ("U", "V"))
    twin = p[6] - 2 * p[3] - p[4]
    # In ordinary dust time phi=0. The perfect radiation scalar has rho proportional to chi_dot_total**4.
    rad = 4 * rate[5] / op.background[sy["radiation_rate"]]
    return {
        "tau": time,
        "a": op.background[sy["a"]],
        "ordinary_delta": dust["delta"],
        "twin_delta": twin,
        "radiation_delta": rad,
        "twin_minus_common_density": twin - V / U * dust["delta"],
        "radiation_minus_common_density": rad - mp.mpf(4) / 3 * dust["delta"],
        "twin_minus_ordinary_current": shift - rate[6] / bg.k,
        "ordinary_number": dust["delta"] + 3 * p[0],
        "ordinary_curvature_change": p[0] - 1,
        "twin_transverse_curvature_change": p[3] - 1,
        "twin_longitudinal_curvature_change": p[4] - 1,
        "lapse_residual": dust["lapse_relative"],
        "equation_residual": dust["retained_relative"],
        "negative_kinetic_directions": dust["negative_kinetic"],
    }


def evolution(bg, seed, steps):
    history = ScalarHistory(bg, steps=steps, stages=4)
    rows = [measure(bg, mp.mpf(0), seed)]
    flux = mp.mpf(0)
    nodes, weights, *_ = gauss_coefficients(4)
    for i, step in enumerate(history.steps, 1):
        for node, weight in zip(nodes, weights, strict=True):
            time = step.start + node * step.width
            x = step.evaluate(time)[0] * seed
            op = bg.operator(time)
            rhs = op.blocks["C"].T * x[7:, :] + op.blocks["E"].T * x[:7, :]
            flux -= bg.k * step.width * weight * (op.auxiliary_inverse * rhs)[0]
        if i in (steps // 2, steps):
            row = measure(bg, history.endpoint_times[i], history.endpoint_matrices[i] * seed)
            row["integrated_number_change"] = flux
            row["continuity_error"] = abs(row["ordinary_number"] - rows[0]["ordinary_number"] - flux)
            rows.append(row)
    return rows


def main():
    parent = json.loads(Path("long_dilation.json").read_text())
    system, algebraic = reduction(make_action("scalar", include_matter=True), trace=True)
    names = list(map(str, system.dynamic_fields))
    if not algebraic or names != ["zeta", "phihat", "R_shift", "zetahat", "ellhat", "chi", "D_twin"]:
        raise ValueError("Unexpected reduced scalar coordinates")
    if list(map(str, system.auxiliary_fields)) != ["S"]:
        raise ValueError("Expected a single ordinary shift")
    params, interaction, _ = retuned_fixture(system)
    seed = mp.matrix([1, 0, 0, 1, 1, 0, 3] + [0] * 7)
    report = []
    for text in ("0.01", "0.001"):
        k = mp.mpf(text)
        bg = BackgroundHistory(
            system,
            params,
            k=text,
            end_time="0.004",
            dps=80,
            degree=24,
            background_tolerance="1e-52",
            on_shell_tolerance="1e-30",
            max_condition="1e40",
            interaction=interaction,
        )
        coarse, fine = (evolution(bg, seed, n) for n in (4, 8))
        (reference,) = (row for row in parent if mp.mpf(row["k"]) == k)
        for name in ("ordinary_delta", "twin_delta", "twin_minus_ordinary_current"):
            if abs(fine[0][name] - mp.mpf(reference[name])) > mp.mpf("1e-40"):
                raise ValueError(f"Initial {name} disagrees with the fixed-state diagnostic")
        # Differences are absolute per unit initial curvature, reported for each physical field.
        errors = {}
        for name in (
            "ordinary_curvature_change",
            "twin_transverse_curvature_change",
            "twin_longitudinal_curvature_change",
            "ordinary_delta",
            "twin_delta",
            "radiation_delta",
            "twin_minus_common_density",
            "radiation_minus_common_density",
            "twin_minus_ordinary_current",
        ):
            errors[name] = max(abs(x[name] - y[name]) for x, y in zip(coarse, fine, strict=True))
        if max(errors.values()) > mp.mpf("1e-10") or max(row["continuity_error"] for row in fine[1:]) > mp.mpf("1e-10"):
            raise ValueError(f"Time resolution or ordinary dust continuity failed at k={text}")
        print("DILATION_EVOLVED", text, flush=True)
        report.append(dict(k=k, rows=fine, absolute_time_resolution_errors=errors))
    Path("dilation_history.json").write_text(json.dumps(serialized(report, 45), indent=2) + "\n")


if __name__ == "__main__":
    with mp.workdps(80):
        main()
